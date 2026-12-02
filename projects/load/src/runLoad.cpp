#include "faceLoadDofs.h"
#include "pgoLogging.h"
#include "NewtonSolver.h"
#include "configFileJSON.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "initPredicates.h"
#include "linearPotentialEnergy.h"
#include "potentialEnergies.h"
#include "projectCheckpoint.h"
#include "runIPCSimSetup.h"
#include "runSimCliLogging.h"

#include <tbb/global_control.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace
{
using namespace pgo;
namespace ES = EigenSupport;
using Newton = NonlinearOptimization::NewtonSolver;

int runLoad(const char *filename, const std::filesystem::path &resume)
{
  ConfigFileJSON config(filename);
  const auto &json = config.handle();
  if (json.at("sim-type") != "static" || json.value("simulation-backend", "cpu") != "cpu" ||
      json.at("contact-model") != "ipc" || json.value("contact-friction-coeff", 0.) != 0 ||
      config.exist("ipc-external-objects") ||
      json.at("g").get<std::array<double, 3>>() != std::array<double, 3>{})
    throw std::invalid_argument("runLoad expects a static CPU shell, frictionless self IPC and zero gravity.");
  const auto &load = json.at("load");
  const auto axisName = load.at("axis").get<std::string>();
  const auto axis = std::string("xyz").find(axisName);
  const double totalForce = load.at("total-force").get<double>();
  const double tol = json.at("solver-eps").get<double>();
  const auto positiveInteger = [](const nlohmann::json &block, const char *key) {
    const auto &v = block.at(key);
    if (!v.is_number_integer() || v < 1 || v > std::numeric_limits<int>::max())
      throw std::invalid_argument(std::string(key) + " must be a positive integer.");
    return v.get<int>();
  };
  const int steps = positiveInteger(load, "load-steps");
  const int budget = positiveInteger(json, "solver-max-iter");
  const int threads = positiveInteger(json, "threads");
  if (axisName.size() != 1 || axis == std::string::npos || !std::isfinite(totalForce) || totalForce < 0 ||
      !(std::isfinite(tol) && tol > 0))
    throw std::invalid_argument("Require axis x/y/z, nonnegative total-force and positive solver-eps.");
  const tbb::global_control threadLimit(tbb::global_control::max_allowed_parallelism, threads);
  if (config.exist("load-vertices") || (config.exist("fixed-vertices") && !json.at("fixed-vertices").empty()))
    throw std::invalid_argument("runLoad selects both faces from the rest mesh; remove explicit vertex lists.");
  const auto identity = Checkpoint::checkpointIdentity(config);
  // The shared IPC builder requires an attachment list. Hard supports go directly to Newton.
  config["fixed-vertices"] = nlohmann::json::array();
  const auto output = std::filesystem::path(config.getResolvedPath("output", 1));
  std::filesystem::create_directories(output);

  Mesh::initPredicates();
  RunSim::applyLinearSolverConfig(config);
  auto ctx = RunIPCSim::buildShellIpcSimulation(config);
  ES::VXd u = ctx.initialDisplacement;
  if (!u.isZero(0))
    throw std::invalid_argument("runLoad starts from the rest mesh.");
  ctx.collisionHandler->validateCollisionFreeState(u);
  const auto &X = ctx.simulationRestPosition;
  const auto [fixed, top] = Load::selectFaceLoadDofs(X, static_cast<int>(axis));

  ES::VXd force = ES::VXd::Zero(X.size());
  const ES::VXd zeros = ES::VXd::Zero(fixed.size());
  auto total = std::make_shared<NonlinearOptimization::PotentialEnergies>(X.size());
  total->addPotentialEnergy(ctx.elasticEnergy);
  total->addPotentialEnergy(ctx.collisionHandler);
  // LinearPotentialEnergy references force, which is updated between load steps.
  total->addPotentialEnergy(std::make_shared<PredefinedPotentialEnergies::LinearPotentialEnergy>(force), -1.);
  total->init();
  std::cout << "bottom vertices=" << fixed.size()/3 << ", top vertices=" << top.size() << std::endl;
  auto appliedForce = [&](int step) { return -totalForce * (static_cast<double>(step) / steps); };
  auto setLoad = [&](int step) {
    for (int dof : top)
      force[dof] = appliedForce(step) / top.size();
  };
  int lastStep = 0;
  double residual = 0;
  if (!resume.empty()) {
    const auto report = Checkpoint::loadFrame(resume, identity, u);
    lastStep = report.at("step").get<int>();
    residual = report.at("free_residual_inf").get<double>();
    if (lastStep < 1 || lastStep > steps || report.at("applied_force") != appliedForce(lastStep) ||
        std::filesystem::canonical(resume).filename() != Checkpoint::frameName(lastStep) ||
        !(residual >= 0 && residual <= tol))
      throw std::runtime_error("Invalid load checkpoint step, force or residual.");
    for (int dof : fixed)
      if (u[dof] != 0)
        throw std::runtime_error("Load checkpoint violates the fixed supports.");
    ctx.collisionHandler->validateCollisionFreeState(u);
    setLoad(lastStep);
  }
  Checkpoint::checkOutputHistory(output, resume, lastStep);
  while (lastStep < steps) {
    const int step = lastStep + 1;
    setLoad(step);
    Newton solver(u.data(), {}, total, fixed, zeros.data());
    if (solver.solve(u.data(), budget, tol, 2) != Newton::SOLVE_CONVERGED) {
      std::cerr << "Load step " << step << " failed at total force " << appliedForce(step) << ": "
                << solver.getLastStopReason() << ", residual=" << solver.getLastGradientNorm() << '\n';
      return 1;
    }
    residual = solver.getLastGradientNorm();
    ctx.collisionHandler->validateCollisionFreeState(u);
    Checkpoint::saveFrame(output, identity, {
      { "step", step }, { "applied_force", appliedForce(step) },
      { "status", "converged" }, { "free_residual_inf", residual }
    }, u);
    lastStep = step;
    std::cout << "Accepted step " << step << ", total force=" << appliedForce(step)
              << ", residual=" << residual << std::endl;
  }
  ES::VXd gradient(X.size());
  total->gradient(u, gradient);
  double reaction = 0, mean = 0;
  for (int dof : fixed)
    if (dof % 3 == static_cast<int>(axis))
      reaction += gradient[dof];
  for (int dof : top)
    mean += u[dof];
  const nlohmann::json report = { { "axis", axisName }, { "load_steps", steps },
    { "bottom_vertices", fixed.size()/3 }, { "top_vertices", top.size() },
    { "applied_force", -totalForce }, { "force_per_top_vertex", force[top.front()] },
    { "free_residual_inf", residual }, { "bottom_reaction", reaction }, { "mean_top_displacement", mean / top.size() } };
  ES::MXd state = ES::MXd::Zero(u.size(), 3);
  state.col(0) = u;
  if (ES::writeMatrix((output / "deform0000.u").string().c_str(), state) != 0)
    throw std::runtime_error("Cannot write deform0000.u");
  const double scale = config.getDouble("scale", 1);
  for (int v = 0; v < ctx.surfaceMesh.numVertices(); ++v)
    ctx.surfaceMesh.pos(v) = (X.segment<3>(3 * v) + u.segment<3>(3 * v)) / scale;
  if (!ctx.surfaceMesh.save((output / "ret0000.obj").string()))
    throw std::runtime_error("Cannot write ret0000.obj");
  Checkpoint::writeReport(output / "load.json", report);
  return 0;
}
}  // namespace

int main(int argc, char **argv)
{
  if (argc != 2 && !(argc == 4 && std::string(argv[2]) == "--resume")) {
    std::cerr << "Usage: runLoad config.json [--resume FRAME_DIR]\n";
    return 2;
  }
  pgo::Logging::init();
  try {
    return runLoad(argv[1], argc == 4 ? argv[3] : "");
  }
  catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
