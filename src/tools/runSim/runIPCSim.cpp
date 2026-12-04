#include "configFileJSON.h"
#include "EigenSupport.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "implicitBackwardEulerTimeIntegrator.h"
#include "implicitBackwardEulerTimeIntegratorHelper.h"
#include "initPredicates.h"
#include "multiVertexPullingSoftConstraints.h"
#include "NewtonSolver.h"
#include "pgoLogging.h"
#include "runIPCSimSetup.h"
#include "runSimCliLogging.h"
#include "runSimStateIO.h"
#include "scopedProfileSection.h"

#include <argparse/argparse.hpp>
#include <fmt/format.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;

struct SolveMaxStepSummary
{
  double minFeasibleAlphaThisSolve = 1.0;
  double minLineSearchAlphaThisSolve = 1.0;
  double minEffectiveAlphaThisSolve = 1.0;
};

SolveMaxStepSummary currentSolveMaxStepSummary(const std::shared_ptr<pgo::Simulation::ImplicitBackwardEulerTimeIntegrator> &integrator)
{
  const auto internalEnergy = std::dynamic_pointer_cast<const pgo::Simulation::ImplicitBackwardEulerEnergy>(integrator->getInternalEnergy());
  if (!internalEnergy)
    return {};

  return {
    internalEnergy->getMinFeasibleAlphaThisSolve(),
    internalEnergy->getMinLineSearchAlphaThisSolve(),
    internalEnergy->getMinEffectiveAlphaThisSolve(),
  };
}

void resetSolveMaxStepSummary(const std::shared_ptr<pgo::Simulation::ImplicitBackwardEulerTimeIntegrator> &integrator)
{
  const auto internalEnergy = std::dynamic_pointer_cast<const pgo::Simulation::ImplicitBackwardEulerEnergy>(integrator->getInternalEnergy());
  if (internalEnergy)
    internalEnergy->resetSolveMaxStepStats();
}

void logRunIPCSimMaxStepSummary(
  const std::shared_ptr<pgo::SolidDeformationModel::DeformationModelEnergy> &elasticEnergy,
  const std::shared_ptr<pgo::Contact::CIPC::EmbeddedSurfaceIPCPotentialEnergy> &collisionHandler,
  const std::shared_ptr<pgo::Simulation::ImplicitBackwardEulerTimeIntegrator> &integrator)
{
  auto logger = pgo::Logging::lgr();
  if (!logger)
    return;

  const SolveMaxStepSummary summary = currentSolveMaxStepSummary(integrator);
  const auto materialClampCount = elasticEnergy->getMaterialClampCount();
  const auto contactClampCount = collisionHandler->getContactClampCount();

  if (logger->should_log(spdlog::level::info)) {
    SPDLOG_LOGGER_INFO(logger,
      "runIPCSim max-step summary: materialClampCount={} contactClampCount={} minMaterialFeasibleAlphaThisSolve={} minContactFeasibleAlphaThisSolve={} minFeasibleAlphaThisSolve={} minLineSearchAlphaThisSolve={} minEffectiveAlphaThisSolve={}",
      materialClampCount, contactClampCount,
      elasticEnergy->getMinMaterialFeasibleAlphaThisSolve(),
      collisionHandler->getMinContactFeasibleAlphaThisSolve(),
      summary.minFeasibleAlphaThisSolve,
      summary.minLineSearchAlphaThisSolve,
      summary.minEffectiveAlphaThisSolve);
  }
}

std::filesystem::path resolveRunIPCSimLogPath(const std::filesystem::path &outputFolder)
{
  return outputFolder / "runIPCSim.log";
}

void createOutputDirectory(const std::filesystem::path &outputFolder)
{
  std::error_code ec;
  std::filesystem::create_directories(outputFolder, ec);
  if (ec)
    throw std::runtime_error("Failed to create output folder `" + outputFolder.string() + "`: " + ec.message());
}

void logProfileSummary()
{
  auto logger = pgo::Logging::lgr();
  if (!logger || !logger->should_log(spdlog::level::info))
    return;

  const std::vector<pgo::Profiling::ProfileStat> stats = pgo::Profiling::snapshotProfileStatistics();
  SPDLOG_LOGGER_INFO(logger, "runIPCSim profiling summary:");
  for (const pgo::Profiling::ProfileStat &stat : stats) {
    SPDLOG_LOGGER_INFO(logger,
      "profile name={} callCount={} totalSeconds={} maxSeconds={}",
      stat.name, stat.callCount, stat.totalSeconds, stat.maxSeconds);
  }
}
}

int main(int argc, char *argv[])
{
  using namespace pgo;
  namespace ES = EigenSupport;

  // Config parsing and the error handler below log through Logging::lgr(),
  // so create the logger first; it is re-created once the config is read.
  pgo::Logging::init();

  argparse::ArgumentParser program("Run IPC Simulation");
  program.add_argument("config")
    .help("Config File")
    .required();
  program.add_argument("--log")
    .help("Write command-line output to a .log file next to the config file")
    .default_value(false)
    .implicit_value(true);

  try {
    program.parse_args(argc, argv);
  }
  catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << program;
    return 1;
  }

  const std::string configFilename = program.get<std::string>("config");
  const bool enableCliLog = program.get<bool>("--log");
  std::unique_ptr<RunSim::ScopedRunSimCliLogRedirect> logRedirect;
  bool enableProfiling = false;

  try {
    ConfigFileJSON jconfig;
    if (jconfig.open(configFilename.c_str()) != true)
      return 1;

    const ES::V3d extAcc = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("g", 1).data());
    const ES::V3d initialVel = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-vel", 1).data());
    const double timestep = jconfig.getDouble("timestep", 1);
    if (!std::isfinite(timestep) || timestep <= 0)
      throw std::invalid_argument("`timestep` must be finite and strictly positive.");
    const double scale = jconfig.getDouble("scale", 1);
    const double solverEps = jconfig.getDouble("solver-eps", 1);
    const int solverMaxIter = jconfig.getInt("solver-max-iter", 1);
    const std::array<double, 2> dampingParams = jconfig.getValue<std::array<double, 2>>("damping-params", 1);
    const int numSimSteps = jconfig.getInt("num-timestep", 1);
    const int frameGap = jconfig.getInt("dump-interval", 1);
    if (numSimSteps < 0 || frameGap < 1)
      throw std::invalid_argument("`num-timestep` must be non-negative and `dump-interval` must be positive.");
    const std::string simType = jconfig.getString("sim-type");
    if (simType != "dynamic")
      throw std::invalid_argument("runIPCSim phase1D only supports `sim-type = dynamic`.");
    const std::filesystem::path outputFolder = jconfig.getResolvedPath("output", 1);
    const bool restartFromU = jconfig.exist("restart-from-u") ? jconfig.getValue<bool>("restart-from-u", 1) : false;
    enableProfiling = jconfig.exist("profiling") ? jconfig.getValue<bool>("profiling", 1) : false;

    // Frames are overwritten in place; nothing else in the folder is touched,
    // so an output folder that also holds the inputs is safe.
    createOutputDirectory(outputFolder);

    if (enableCliLog) {
      const std::filesystem::path logPath = resolveRunIPCSimLogPath(outputFolder);
      logRedirect = std::make_unique<RunSim::ScopedRunSimCliLogRedirect>(logPath.string());
    }
    pgo::Logging::init(nullptr, RunSim::resolveConfiguredLogLevel(jconfig));

    if (!restartFromU) {
      std::cout << "restart-from-u=false; existing output files will be overwritten as frames are written." << std::endl;
    }
    if (enableProfiling) {
      pgo::Profiling::setProfilingEnabled(true);
      pgo::Profiling::resetProfileStatistics();
    }
    pgo::Mesh::initPredicates();

    const bool hasTetMesh = jconfig.exist("tet-mesh");
    const bool hasCubicMesh = jconfig.exist("cubic-mesh");
    const bool useVolumePath = hasTetMesh || hasCubicMesh;

    RunIPCSim::IpcSimulationContext context = useVolumePath
      ? RunIPCSim::buildVolumeIpcSimulation(jconfig)
      : RunIPCSim::buildShellIpcSimulation(jconfig);

    const int n3 = static_cast<int>(context.simulationRestPosition.size());
    const int surfn3 = static_cast<int>(context.surfaceRestPositions.size());
    const int n = n3 / 3;

    ES::VXd g(n3);
    for (int vi = 0; vi < n; ++vi)
      g.segment<3>(vi * 3) = extAcc;

    ES::VXd fext(n3);
    ES::mv(context.M, g, fext);

    std::shared_ptr<Simulation::ImplicitBackwardEulerTimeIntegrator> intg =
      std::make_shared<Simulation::ImplicitBackwardEulerTimeIntegrator>(context.M, context.elasticEnergy,
        dampingParams[0], dampingParams[1], timestep, solverMaxIter, solverEps);

    for (auto &pullingEnergy : context.pullingEnergies)
      intg->addImplicitForceModel(pullingEnergy, 0, 0);

    intg->setExternalForce(fext.data());

    ES::VXd u = ES::VXd::Zero(n3);
    ES::VXd uvel = ES::VXd::Zero(n3);
    ES::VXd uacc = ES::VXd::Zero(n3);
    ES::VXd usurf = ES::VXd::Zero(surfn3);

    for (int i = 0; i < n; ++i)
      uvel.segment<3>(i * 3) = initialVel;

    int frameStart = -1;
    if (restartFromU) {
      std::vector<int> staleFrames;
      const std::vector<int> candidates = RunSim::restartCandidateFrames(outputFolder, numSimSteps, &staleFrames);
      if (!staleFrames.empty())
        std::cout << fmt::format("Restart: deform{:04d}.u and {} later state file(s) are older than a lower frame's, left by "
                                 "an earlier run in this output; they are not continued from and are overwritten.",
                       staleFrames.front(), staleFrames.size() - 1)
                  << std::endl;
      for (int framei : candidates) {
        const std::string deformFilename = fmt::format("{}/deform{:04d}.u", outputFolder.string(), framei);

        ES::MXd uMat;
        if (ES::readMatrix(deformFilename.c_str(), uMat) != 0)
          throw std::runtime_error("Failed to read restart state: " + deformFilename);
        if (uMat.rows() != n3 || uMat.cols() < 3 || !uMat.leftCols(3).allFinite())
          throw std::runtime_error("Invalid restart state: " + deformFilename);

        frameStart = framei;
        u.noalias() = uMat.col(0);
        uvel.noalias() = uMat.col(1);
        uacc.noalias() = uMat.col(2);
        std::cout << "Restarting from frame " << framei << std::endl;
        break;
      }
    }

    if (frameStart < 0 && restartFromU)
      std::cout << "No restart state found in " << outputFolder << ". Starting from frame 0." << std::endl;
    else if (frameStart < 0)
      std::cout << "Starting from frame 0." << std::endl;

    // The barrier and CCD keep a collision-free surface collision-free; they
    // cannot separate triangles that already pass through each other, and a
    // pair at zero distance leaves no feasible step.
    try {
      context.collisionHandler->validateCollisionFreeState(u);
    }
    catch (const std::invalid_argument &err) {
      if (frameStart >= 0)
        throw std::runtime_error(fmt::format("The restart state of frame {} is not a valid IPC state: {}", frameStart, err.what()));
      throw std::runtime_error(fmt::format("The initial state is not a valid IPC state: {}", err.what()));
    }

    const double ratioDenom = numSimSteps > 1 ? static_cast<double>(numSimSteps - 1) : 1.0;

    bool executedStep = false;
    resetSolveMaxStepSummary(intg);
    context.elasticEnergy->resetMaterialMaxStepStats();
    context.collisionHandler->resetContactMaxStepStats();
    for (int framei = frameStart + 1; framei < numSimSteps; ++framei) {
      intg->clearGeneralImplicitForceModel();

      const double ratio = numSimSteps > 1 ? static_cast<double>(framei) / ratioDenom : 1.0;
      for (std::size_t pi = 0; pi < context.pullingEnergies.size(); ++pi) {
        const ES::VXd curTgt = context.pullingTargetRests[pi] * (1.0 - ratio) + context.pullingTargets[pi] * ratio;
        context.pullingEnergies[pi]->setTargetPos(curTgt.data());
        std::cout << "Frame " << framei << ", attachment " << pi << " target: " << curTgt.transpose().head(3) << std::endl;
      }

      context.elasticEnergy->resetMaterialMaxStepStats();
      context.collisionHandler->resetContactMaxStepStats();
      intg->addGeneralImplicitForceModel(context.collisionHandler, 0, 0);
      for (const auto &forceModel : context.extraGeneralImplicitForceModels)
        intg->addGeneralImplicitForceModel(forceModel, 0, 0);
      intg->setqState(u, uvel, uacc);
      intg->doTimestep(1, 3, 1);
      executedStep = true;
      intg->getq(u);
      intg->getqvel(uvel);
      intg->getqacc(uacc);
      logRunIPCSimMaxStepSummary(context.elasticEnergy, context.collisionHandler, intg);
      // With the Newton solver the integrator reports its status; a numerical
      // failure means the step produced no usable state.
      if (intg->getSolverOption() == Simulation::TimeIntegratorSolverOption::SO_NEWTON &&
        intg->getSolverReturn() == NonlinearOptimization::NewtonSolver::SOLVE_NUMERICAL_FAILURE)
        throw std::runtime_error(fmt::format("Frame {}: the Newton solve failed numerically.", framei));
      if (!u.allFinite() || !uvel.allFinite() || !uacc.allFinite())
        throw std::runtime_error(fmt::format("Frame {} produced a non-finite state.", framei));

      ES::MXd uMat(n3, 3);
      uMat.col(0) = u;
      uMat.col(1) = uvel;
      uMat.col(2) = uacc;
      // A restart reads the latest state file, so never leave one half-written.
      RunSim::saveStateFile(outputFolder / fmt::format("deform{:04d}.u", framei), uMat);

      if (framei % frameGap == 0) {
        Mesh::TriMeshGeo mesh = context.surfaceMesh;
        ES::mv(context.surfaceFromSimulationDispMap, u, usurf);
        const ES::VXd psurf = context.surfaceRestPositions + usurf;
        for (int vi = 0; vi < mesh.numVertices(); ++vi)
          mesh.pos(vi) = psurf.segment<3>(vi * 3) / scale;
        const std::string meshFilename = fmt::format("{}/ret{:04d}.obj", outputFolder.string(), framei / frameGap);
        if (!mesh.save(meshFilename))
          throw std::runtime_error("Failed to save surface mesh: " + meshFilename);
      }
    }

    if (!executedStep)
      logRunIPCSimMaxStepSummary(context.elasticEnergy, context.collisionHandler, intg);
    if (enableProfiling) {
      logProfileSummary();
      pgo::Profiling::setProfilingEnabled(false);
      pgo::Profiling::resetProfileStatistics();
    }
  }
  catch (const std::exception &err) {
    SPDLOG_LOGGER_ERROR(Logging::lgr(), "{}", err.what());
    if (logRedirect) {
      // The message above went to the log file; repeat it on the console.
      logRedirect.reset();
      std::cerr << err.what() << std::endl;
    }
    if (enableProfiling) {
      pgo::Profiling::setProfilingEnabled(false);
      pgo::Profiling::resetProfileStatistics();
    }
    return 1;
  }

  return 0;
}
