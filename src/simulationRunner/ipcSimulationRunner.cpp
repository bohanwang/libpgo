#include "configuredThreadLimit.h"
#include "simulationRunner.h"

#include "configFileJSON.h"
#include "EigenSupport.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "implicitBackwardEulerTimeIntegrator.h"
#include "initPredicates.h"
#include "linearPotentialEnergy.h"
#include "multiVertexPullingSoftConstraints.h"
#include "NewtonSolver.h"
#include "pgoLogging.h"
#include "potentialEnergies.h"
#include "runIPCSimSetup.h"
#include "runSimCliLogging.h"
#include "runSimTiming.h"
#ifdef PGO_HAS_CUDA_IPC
#  include "cudaIpcSimulationRunner.h"
#endif
#include <fmt/format.h>

#include <algorithm>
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

void saveSurface(const pgo::RunIPCSim::IpcSimulationContext &context,
  ES::ConstRefVecXd displacement, double scale, const std::filesystem::path &filename)
{
  ES::VXd surfaceDisplacement(context.surfaceRestPositions.size());
  ES::mv(context.surfaceFromSimulationDispMap, displacement, surfaceDisplacement);
  const ES::VXd surfacePositions = context.surfaceRestPositions + surfaceDisplacement;

  pgo::Mesh::TriMeshGeo mesh = context.surfaceMesh;
  for (int vi = 0; vi < mesh.numVertices(); ++vi)
    mesh.pos(vi) = surfacePositions.segment<3>(vi * 3) / scale;

  if (!mesh.save(filename.string()))
    throw std::runtime_error("Failed to save IPC surface output: " + filename.string());
}

}  // namespace

int pgo::SimulationRunner::runIPCSimulationFromConfig(
  const std::filesystem::path &configFilename, bool enableCliLog)
{
  return runIPCSimulationFromConfig(configFilename, enableCliLog, IPCSimulationRunOptions{});
}

int pgo::SimulationRunner::runIPCSimulationFromConfig(
  const std::filesystem::path &configFilename, bool enableCliLog,
  const IPCSimulationRunOptions &options)
{
  using namespace pgo;
  namespace ES = EigenSupport;

  // Declared outside the try block so that a failure is written to the log
  // file before the console is restored.
  std::unique_ptr<RunSim::ScopedRunSimCliLogRedirect> logRedirect;
  try {
    ConfigFileJSON jconfig;
    if (jconfig.open(configFilename.string().c_str()) != true)
      return 1;

    const auto threadLimit = pgo::limitTbbThreads(pgo::configuredTbbThreads(jconfig));
    const std::string backend = jconfig.exist("simulation-backend") ? jconfig.getString("simulation-backend") : "cpu";
    if (backend == "cuda") {
#ifdef PGO_HAS_CUDA_IPC
      return runCudaIPCSimulation(jconfig, enableCliLog, options);
#else
      throw std::invalid_argument("CUDA IPC is unavailable in this build; configure with PGO_ENABLE_CUDA=ON.");
#endif
    }
    if (backend != "cpu")
      throw std::invalid_argument("`simulation-backend` must be `cpu` or `cuda`.");
    RunSim::IPCSimulationTiming timing(options);

    const ES::V3d extAcc = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("g", 1).data());
    const double scale = jconfig.getDouble("scale", 1);
    const double solverEps = jconfig.getDouble("solver-eps", 1);
    const int solverMaxIter = jconfig.getInt("solver-max-iter", 1);
    const std::string simType = jconfig.getString("sim-type");
    if (simType != "dynamic" && simType != "static")
      throw std::invalid_argument("runIPCSim supports `sim-type` values `dynamic` and `static`.");
    const std::filesystem::path outputFolder = jconfig.getResolvedPath("output", 1);
    const bool restartFromU = jconfig.exist("restart-from-u") ? jconfig.getValue<bool>("restart-from-u", 1) : false;
    if (simType == "static" && restartFromU)
      throw std::invalid_argument("`restart-from-u=true` is only supported for dynamic IPC simulations.");

    std::filesystem::create_directories(outputFolder);

    if (enableCliLog) {
      const std::filesystem::path logPath = outputFolder / "runIPCSim.log";
      logRedirect = std::make_unique<RunSim::ScopedRunSimCliLogRedirect>(logPath.string());
    }
    // Logging is initialized by the process entry point; only the configured
    // level is applied here.
    pgo::Logging::setLevel(RunSim::resolveConfiguredLogLevel(jconfig));
    RunSim::applyLinearSolverConfig(jconfig);

    if (!restartFromU)
      std::cout << "restart-from-u=false; existing output files will be overwritten as frames are written." << std::endl;
    pgo::Mesh::initPredicates();

    const bool hasTetMesh = jconfig.exist("tet-mesh");
    const bool hasCubicMesh = jconfig.exist("cubic-mesh");
    const bool useVolumePath = hasTetMesh || hasCubicMesh;

    RunIPCSim::IpcSimulationContext context = useVolumePath ? RunIPCSim::buildVolumeIpcSimulation(jconfig) : RunIPCSim::buildShellIpcSimulation(jconfig);
    // Bit-reproducible elastic and contact assembly (fixed summation order);
    // off by default because the default paths avoid the extra buffers.
    const bool deterministicAssembly = jconfig.exist("deterministic-assembly") ? jconfig.getValue<bool>("deterministic-assembly", 1) : false;
    context.deformationModelAssemblerOwner->setDeterministic(deterministicAssembly);
    context.collisionHandler->setDeterministic(deterministicAssembly);
    std::cout << "deterministic-assembly=" << (deterministicAssembly ? "true" : "false") << std::endl;
    const bool frictionEnabled = context.collisionHandler->getFrictionCoeff() > 0;
    const int frictionIterations = jconfig.getValue<int>("ipc-friction-iterations", 0, 1);
    if (frictionIterations < 1)
      throw std::invalid_argument("`ipc-friction-iterations` must be a positive integer.");
    const double timestep = (simType == "dynamic" || frictionEnabled) ? jconfig.getDouble("timestep", 1) : 1.0;
    if (!std::isfinite(timestep) || timestep <= 0)
      throw std::invalid_argument("`timestep` must be finite and strictly positive.");
    std::cout << "IPC friction: mu=" << context.collisionHandler->getFrictionCoeff()
              << ", epsv=" << jconfig.getValue<double>("ipc-friction-epsv", 0, 1e-3)
              << ", iterations=" << frictionIterations << std::endl;

    const int n3 = static_cast<int>(context.simulationRestPosition.size());
    const int n = n3 / 3;
    if (context.initialDisplacement.size() != n3 || !context.initialDisplacement.allFinite())
      throw std::runtime_error("IPC setup produced an invalid initial displacement.");

    ES::VXd g(n3);
    for (int vi = 0; vi < n; ++vi)
      g.segment<3>(vi * 3) = extAcc;

    ES::VXd fext(n3);
    ES::mv(context.M, g, fext);

    if (simType == "static") {
      RunSim::IPCSimulationFrameTimer frameTiming(timing, 0);
      ES::VXd u = context.initialDisplacement;
      const std::filesystem::path statePath = outputFolder / "deform0000.u";
      context.collisionHandler->validateCollisionFreeState(u);

      auto externalForcesEnergy =
        std::make_shared<PredefinedPotentialEnergies::LinearPotentialEnergy>(fext);
      auto energyAll =
        std::make_shared<NonlinearOptimization::PotentialEnergies>(n3);
      energyAll->addPotentialEnergy(context.elasticEnergy);
      for (const auto &pullingEnergy : context.pullingEnergies)
        energyAll->addPotentialEnergy(pullingEnergy);
      // A static solve is one load increment, so a trajectory is applied at
      // its last key; release times do not apply.
      for (auto &trajectoryPulling : context.trajectoryPullings) {
        const ES::VXd target = trajectoryPulling.targetAt(trajectoryPulling.track.times.back());
        trajectoryPulling.energy->setTargetPos(target.data());
        energyAll->addPotentialEnergy(trajectoryPulling.energy);
      }
      energyAll->addPotentialEnergy(externalForcesEnergy, -1.0);
      energyAll->addPotentialEnergy(context.collisionHandler);
      energyAll->init();

      // A static solve is one load increment relative to the initial state.
      const ES::VXd reference = u;
      for (int iteration = 0; iteration < (frictionEnabled ? frictionIterations : 1); ++iteration) {
        if (frictionEnabled) {
          context.collisionHandler->updateFriction(reference, u, timestep);
          std::cout << "IPC friction iteration " << iteration << ": contacts="
                    << context.collisionHandler->getNumFrictionPairs() << std::endl;
        }
        NonlinearOptimization::NewtonSolver::SolverParam solverParam;
        NonlinearOptimization::NewtonSolver solver(
          u.data(), solverParam, energyAll, std::vector<int>(), nullptr);
        const int status = solver.solve(u.data(), solverMaxIter, solverEps, 2);
        frameTiming.recordSolve(status);
        if (RunSim::newtonStatusIsFatal(status,
              fmt::format("Static IPC solve, friction iteration {}", iteration)))
          return 1;
      }
      if (!u.allFinite())
        throw std::runtime_error("Static IPC solve produced non-finite displacement.");

      frameTiming.output([&]() {
        ES::MXd state = ES::MXd::Zero(n3, 3);
        state.col(0) = u;
        if (ES::writeMatrix(statePath.string().c_str(), state) != 0)
          throw std::runtime_error("Failed to save static IPC state: " + statePath.string());
        saveSurface(context, u, scale, outputFolder / "ret0000.obj");
      });
      frameTiming.finish(true, frameTiming.allSolvesConverged());
      return 0;
    }

    const ES::V3d initialVel = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-vel", 1).data());
    if (!initialVel.allFinite())
      throw std::invalid_argument("`init-vel` must contain exactly three finite values.");
    const std::array<double, 2> dampingParams = jconfig.getValue<std::array<double, 2>>("damping-params", 1);
    const int numSimSteps = jconfig.getInt("num-timestep", 1);
    const int frameGap = jconfig.getInt("dump-interval", 1);
    if (numSimSteps < 0 || frameGap < 1)
      throw std::invalid_argument("`num-timestep` must be non-negative and `dump-interval` must be positive.");

    std::shared_ptr<Simulation::ImplicitBackwardEulerTimeIntegrator> intg =
      std::make_shared<Simulation::ImplicitBackwardEulerTimeIntegrator>(context.M, context.elasticEnergy,
        dampingParams[0], dampingParams[1], timestep, solverMaxIter, solverEps);

    for (auto &pullingEnergy : context.pullingEnergies)
      intg->addImplicitForceModel(pullingEnergy, 0, 0);
    for (auto &trajectoryPulling : context.trajectoryPullings)
      intg->addImplicitForceModel(trajectoryPulling.energy, 0, 0);

    intg->setExternalForce(fext.data());

    ES::VXd u = context.initialDisplacement;
    ES::VXd uvel = ES::VXd::Zero(n3);
    ES::VXd uacc = ES::VXd::Zero(n3);

    for (int i = 0; i < n; ++i)
      uvel.segment<3>(i * 3) = initialVel;

    int frameStart = -1;
    if (restartFromU) {
      for (int framei = numSimSteps - 1; framei >= 0; --framei) {
        const std::filesystem::path deformPath = outputFolder / fmt::format("deform{:04d}.u", framei);
        const std::string deformFilename = deformPath.string();
        if (!std::filesystem::exists(deformPath))
          continue;

        ES::MXd uMat;
        if (ES::readMatrix(deformFilename.c_str(), uMat) != 0)
          throw std::runtime_error("Failed to read dynamic IPC restart state: " + deformFilename);
        if (uMat.rows() != n3 || uMat.cols() < 3 || !uMat.leftCols(3).allFinite())
          throw std::runtime_error("Invalid dynamic IPC restart state: " + deformFilename);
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

    // Kinematic external objects are frozen inside a frame and placed between
    // frames, as in the sampled runner. Placement is a function of the frame
    // index, so a restarted run sees the same object positions.
    const bool anyKinematicObjectMoves = std::any_of(
      context.kinematicExternalObjects.begin(), context.kinematicExternalObjects.end(),
      [](const RunIPCSim::IPCKinematicExternalObject &object) { return object.moves(); });
    // The first placement precedes the loop in the CPU route. Attribute its
    // cost to that first frame, matching subsequent frames and the CUDA route,
    // without changing the original placement/validation ordering.
    using TimingClock = RunSim::IPCSimulationFrameTimer::Clock;
    const auto initialPlacementBegin = timing.enabled() ? TimingClock::now() : TimingClock::time_point{};
    RunIPCSim::placeIPCKinematicObjects(*context.collisionHandler, context.kinematicExternalObjects,
      frameStart + 1, numSimSteps);
    context.collisionHandler->validateCollisionFreeState(u);
    const double initialPlacementSeconds = timing.enabled() ? std::chrono::duration<double>(TimingClock::now() - initialPlacementBegin).count() : 0.0;

    const double ratioDenom = numSimSteps > 1 ? static_cast<double>(numSimSteps - 1) : 1.0;

    int executedFrames = 0;
    for (int framei = frameStart + 1; framei < numSimSteps &&
         (options.maxFrames < 0 || executedFrames < options.maxFrames);
         ++framei) {
      RunSim::IPCSimulationFrameTimer frameTiming(timing, framei, framei == frameStart + 1 ? initialPlacementSeconds : 0.0);
      intg->clearGeneralImplicitForceModel();

      if (framei > frameStart + 1 && anyKinematicObjectMoves) {
        RunIPCSim::placeIPCKinematicObjects(*context.collisionHandler, context.kinematicExternalObjects,
          framei, numSimSteps);
        // The object jumped to its new placement. The barrier can push the
        // simulated surface away from it, but not out of it, so a placement
        // that lands inside the simulated surface is an error here.
        context.collisionHandler->validateCollisionFreeState(u);
      }

      const double ratio = numSimSteps > 1 ? static_cast<double>(framei) / ratioDenom : 1.0;
      for (std::size_t pi = 0; pi < context.pullingEnergies.size(); ++pi) {
        const ES::VXd curTgt = context.pullingTargetRests[pi] * (1.0 - ratio) + context.pullingTargets[pi] * ratio;
        context.pullingEnergies[pi]->setTargetPos(curTgt.data());
        std::cout << "Frame " << framei << ", attachment " << pi << " target: " << curTgt.transpose().head(3) << std::endl;
      }

      // Trajectory attachments: frame k is the state at t = k * timestep, the
      // same rule as the interpolated movement above. A released track keeps
      // its energy with zero stiffness, which is also what a restart sees.
      const double frameTime = static_cast<double>(framei) * timestep;
      for (auto &trajectoryPulling : context.trajectoryPullings) {
        if (!trajectoryPulling.track.isActiveAt(frameTime)) {
          if (!trajectoryPulling.released) {
            trajectoryPulling.energy->setCoeff(0.0);
            trajectoryPulling.released = true;
            std::cout << "Frame " << framei << ", trajectory attachment `" << trajectoryPulling.track.name
                      << "` released at t=" << frameTime << " s" << std::endl;
          }
          continue;
        }
        const ES::VXd target = trajectoryPulling.targetAt(frameTime);
        trajectoryPulling.energy->setTargetPos(target.data());
      }

      intg->addGeneralImplicitForceModel(context.collisionHandler, 0, 0);
      intg->setqState(u, uvel, uacc);
      if (frictionEnabled) {
        context.collisionHandler->updateFriction(u, u, timestep);
        std::cout << "IPC friction frame " << framei << ", iteration 0: contacts="
                  << context.collisionHandler->getNumFrictionPairs() << std::endl;
        intg->doTimestep(0, 3, 1);
        frameTiming.recordSolve(intg->getSolverReturn());
        if (RunSim::newtonStatusIsFatal(intg->getSolverReturn(), fmt::format("Frame {}, friction iteration 0", framei)))
          return 1;
        ES::VXd lagged = intg->getLastSolution();
        for (int iteration = 1; iteration < frictionIterations; ++iteration) {
          context.collisionHandler->updateFriction(u, lagged, timestep);
          std::cout << "IPC friction frame " << framei << ", iteration " << iteration
                    << ": contacts=" << context.collisionHandler->getNumFrictionPairs() << std::endl;
          NonlinearOptimization::NewtonSolver::SolverParam solverParam;
          NonlinearOptimization::NewtonSolver solver(
            lagged.data(), solverParam, intg->getInternalEnergy(), std::vector<int>(), nullptr);
          const int status = solver.solve(lagged.data(), solverMaxIter, solverEps, 2);
          frameTiming.recordSolve(status);
          if (RunSim::newtonStatusIsFatal(status,
                fmt::format("Frame {}, friction iteration {}", framei, iteration)))
            return 1;
        }
        // Commit only once: all lagging iterations share x_n, v_n and the same
        // incremental inertia/elastic potential, including on a restarted run.
        intg->setSolution(lagged);
        intg->proceedTimestep();
      }
      else {
        intg->doTimestep(1, 3, 1);
        frameTiming.recordSolve(intg->getSolverReturn());
        if (RunSim::newtonStatusIsFatal(intg->getSolverReturn(), fmt::format("Frame {}", framei)))
          return 1;
      }
      intg->getq(u);
      intg->getqvel(uvel);
      intg->getqacc(uacc);
      if (!u.allFinite() || !uvel.allFinite() || !uacc.allFinite())
        throw std::runtime_error("Dynamic IPC solve produced a non-finite state.");

      frameTiming.output([&]() {
        ES::MXd uMat(n3, 3);
        uMat.col(0) = u;
        uMat.col(1) = uvel;
        uMat.col(2) = uacc;
        const std::filesystem::path statePath = outputFolder / fmt::format("deform{:04d}.u", framei);
        if (ES::writeMatrix(statePath.string().c_str(), uMat) != 0)
          throw std::runtime_error("Failed to save dynamic IPC state: " + statePath.string());
        if (framei % frameGap == 0)
          saveSurface(context, u, scale,
            outputFolder / fmt::format("ret{:04d}.obj", framei / frameGap));
      });
      frameTiming.finish(true, frameTiming.allSolvesConverged());
      ++executedFrames;
    }
  }
  catch (const std::exception &err) {
    SPDLOG_LOGGER_ERROR(Logging::lgr(), "{}", err.what());
    if (logRedirect) {
      // The message above went to the log file; repeat it on the console.
      logRedirect.reset();
      std::cerr << err.what() << std::endl;
    }
    return 1;
  }

  return 0;
}
