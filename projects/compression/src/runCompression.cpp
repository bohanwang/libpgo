#include "plateGeometry.h"
#include "pgoLogging.h"
#include "configuredThreadLimit.h"
#include "NewtonSolver.h"
#include "compressionCheckpoint.h"
#include "configFileJSON.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "initPredicates.h"
#include "platePenaltyEnergy.h"
#include "potentialEnergies.h"
#include "runIPCSimSetup.h"
#include "runSimCliLogging.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <iostream>

namespace
{
using namespace pgo;
namespace ES = EigenSupport;
using Compression::PlatePenaltyEnergy;

int runCompression(const char *filename, const std::filesystem::path &resume, bool newtonLog)
{
  ConfigFileJSON cfg(filename);
  const auto threadLimit = pgo::limitTbbThreads(pgo::configuredTbbThreads(cfg));
  std::cout << "tbb-max-parallelism=" << tbb::global_control::active_value(tbb::global_control::max_allowed_parallelism) << std::endl;
  const auto &compression = cfg.handle().at("compression");
  const auto axisName = compression.at("axis").get<std::string>();
  const auto axisIndex = std::string("xyz").find(axisName);
  if (axisName.size() != 1 || axisIndex == std::string::npos)
    throw std::invalid_argument("axis must be x, y or z.");
  const int axis = static_cast<int>(axisIndex);
  const double s = compression.at("s").get<double>(), k = compression.at("plate-stiffness").get<double>();
  const double tol = cfg.getDouble("solver-eps", 1);
  const int budget = cfg.getInt("solver-max-iter", 1);
  const double delta = compression.value("delta-s", s > 0 ? s : 1.0);
  if (!(delta > 0 && std::isfinite(delta)) || s / delta >= std::numeric_limits<int>::max())
    throw std::invalid_argument("delta-s must be finite, positive and yield a representable step count.");
  if (!(s >= 0 && s < 1 && tol > 0 && std::isfinite(tol) && budget > 0))
    throw std::invalid_argument("Require 0 <= s < 1 and positive solver limits.");
  if (cfg.handle().value("simulation-backend", "cpu") != "cpu" || cfg.getString("sim-type", 1) != "static" ||
      cfg.getString("contact-model", 1) != "ipc" || cfg.handle().value("contact-friction-coeff", 0.0) != 0 ||
      !cfg.handle().at("fixed-vertices").empty() || cfg.exist("ipc-external-objects") ||
      cfg.getValue<std::array<double, 3>>("g", 1) != std::array<double, 3>{})
    throw std::invalid_argument("runCompression expects a static CPU shell with only self IPC, frictionless plates and zero gravity.");

  Mesh::initPredicates();
  RunSim::applyLinearSolverConfig(cfg);
  auto ctx = RunIPCSim::buildShellIpcSimulation(cfg);
  ES::VXd u = ctx.initialDisplacement;
  if (!u.isZero(0))
    throw std::invalid_argument("Compression starts at rest.");
  ctx.collisionHandler->validateCollisionFreeState(u);
  const auto &rest = ctx.simulationRestPosition;
  const auto [bottomAtRest, topAtRest, fixed] = Compression::plateGeometryAtRest(rest, axis);
  auto lower = std::make_shared<PlatePenaltyEnergy>(rest, axis, bottomAtRest, k, true);
  auto upper = std::make_shared<PlatePenaltyEnergy>(rest, axis, topAtRest, k, false);
  auto total = std::make_shared<NonlinearOptimization::PotentialEnergies>(rest.size());
  total->addPotentialEnergy(ctx.elasticEnergy);
  total->addPotentialEnergy(ctx.collisionHandler);
  total->addPotentialEnergy(lower);
  total->addPotentialEnergy(upper);
  total->init();

  auto sample = [&](const ES::VXd &u) -> nlohmann::json {
    const auto lo = lower->measure(u), hi = upper->measure(u);
    return { { "shell", ctx.elasticEnergy->func(u) }, { "ipc", ctx.collisionHandler->func(u) },
      { "bottom_energy", lo.energy }, { "top_energy", hi.energy }, { "bottom_reaction", lo.reaction },
      { "top_reaction", hi.reaction }, { "bottom_vertices", lo.vertices }, { "top_vertices", hi.vertices } };
  };
  namespace fs = std::filesystem;
  const fs::path output = cfg.getResolvedPath("output", 1);
  fs::create_directories(output);
  const auto identity = Compression::checkpointIdentity(cfg);

  auto target = [&](int step) {
    const double scheduled = step * delta;
    // Snap an endpoint within roundoff to s to avoid a spurious final step.
    return s - scheduled <= 4 * std::numeric_limits<double>::epsilon() * s ? s : scheduled;
  };
  int lastStep = 0;
  double acceptedS = 0;
  nlohmann::json report;
  if (!resume.empty()) {
    report = Checkpoint::loadFrame(resume, identity, u, Compression::normalizeSavedCase);
    lastStep = report.at("step").get<int>();
    acceptedS = report.at("s").get<double>();
    if (lastStep <= 0 || lastStep == std::numeric_limits<int>::max() || acceptedS != target(lastStep) ||
        (lastStep > 1 && target(lastStep-1) >= acceptedS) || report.at("held") != fixed)
      throw std::runtime_error("Invalid checkpoint step or gauge.");
    for (int dof : fixed)
      if (u[dof] != 0)
        throw std::runtime_error("Checkpoint violates the lateral gauge.");
    ctx.collisionHandler->validateCollisionFreeState(u);
  }

  Checkpoint::checkOutputHistory(output, resume, lastStep);
  if (lastStep > 0 && acceptedS == s) {
    Checkpoint::writeReport(output / "compression.json", report);
    return 0;
  }
  using Newton = NonlinearOptimization::NewtonSolver;
  const ES::VXd zeros = ES::VXd::Zero(fixed.size());
  while (lastStep == 0 || acceptedS < s) {
    const int step = lastStep + 1;
    const double next = target(step);
    const double travel = 0.5 * next * (topAtRest - bottomAtRest);
    const double bottom = bottomAtRest + travel, top = topAtRest - travel;
    lower->setHeight(bottom);
    upper->setHeight(top);
    ES::VXd trial = u;
    report = { {"step", step}, {"s", next}, {"axis", axisName}, {"bottom", bottom}, {"top", top},
      {"held", fixed}, {"project-elastic-hessian", ctx.projectElasticHessian}, {"before", sample(u)} };
    Newton solver(trial.data(), {}, total, fixed, zeros.data());
    const int status = solver.solve(trial.data(), budget, tol, newtonLog ? 3 : 2);
    report["status"] = Newton::solveStatusName(status);
    report["residual"] = solver.getLastGradientNorm();
    report["stop_reason"] = solver.getLastStopReason();
    if (status != Newton::SOLVE_CONVERGED) {
      report["last_accepted_step"] = lastStep;
      Checkpoint::writeReport(output / "compression.json", report);
      return 1;
    }
    ctx.collisionHandler->validateCollisionFreeState(trial);
    report["after"] = sample(trial);
    Checkpoint::saveFrame(output, identity, report, trial);
    u.swap(trial);
    lastStep = step;
    acceptedS = next;
    Checkpoint::writeReport(output / "compression.json", report);
    std::cout << report.dump() << std::endl;
  }
  return 0;
}
}  // namespace

int main(int argc, char **argv)
{
  const bool newtonLog = argc > 2 && std::string(argv[argc - 1]) == "--newton-log";
  if (newtonLog)
    --argc;
  if (argc != 2 && !(argc == 4 && std::string(argv[2]) == "--resume")) {
    std::cerr << "Usage: runCompression config.json [--resume FRAME_DIR] [--newton-log]\n";
    return 2;
  }
  pgo::Logging::init();
  try {
    return runCompression(argv[1], argc == 4 ? argv[3] : "", newtonLog);
  }
  catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
