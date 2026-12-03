#include "configFileJSON.h"
#include "EigenSupport.h"
#include "initPredicates.h"
#include "triMeshGeo.h"
#include "generateTetMeshMatrix.h"
#include "volumetricMesh.h"
#include "tetMesh.h"
#include "pgoLogging.h"
#include "geometryQuery.h"
#include "simulationMesh.h"
#include "deformationModelManager.h"
#include "tetMeshDeformationModel.h"
#include "plasticModel3DDeformationGradient.h"
#include "basicIO.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "multiVertexPullingSoftConstraints.h"
#include "implicitBackwardEulerTimeIntegrator.h"
#include "implicitBackwardEulerTimeIntegratorHelper.h"
#include "TRBDF2TimeIntegrator.h"
#include "generateMassMatrix.h"
#include "generateSurfaceMesh.h"
#include "barycentricCoordinates.h"
#include "triangleMeshExternalContactHandler.h"
#include "pointPenetrationEnergy.h"
#include "triangleMeshSelfContactHandler.h"
#include "pointTrianglePairCouplingEnergyWithCollision.h"
#include "linearPotentialEnergy.h"
#include "NewtonSolver.h"
#include "createTriMesh.h"
#include "finiteDifference.h"
#include "runSimCliLogging.h"
#include "runSimStateIO.h"
#include "runSimFEMSetup.h"
#include "runSimVolumeMeshIO.h"

#include <argparse/argparse.hpp>

#include <tbb/global_control.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <iostream>
#include <iterator>

namespace
{
// Config array entries are read through const json lookups, which must not
// see a missing key.
const nlohmann::json &requireEntryField(const nlohmann::json &entry, const char *field, const std::string &entryLabel)
{
  if (!entry.is_object() || !entry.contains(field))
    throw std::invalid_argument(entryLabel + " requires `" + field + "`.");
  return entry[field];
}

bool parseEnableMaterialMaxStep(const pgo::ConfigFileJSON &jconfig)
{
  return jconfig.exist("enable-material-max-step")
    ? jconfig.getValue<bool>("enable-material-max-step", 1)
    : true;
}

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

void logRunSimMaxStepSummary(const std::shared_ptr<pgo::SolidDeformationModel::DeformationModelEnergy> &elasticEnergy,
  const std::shared_ptr<pgo::Simulation::ImplicitBackwardEulerTimeIntegrator> &integrator)
{
  auto logger = pgo::Logging::lgr();
  if (!logger)
    return;

  const SolveMaxStepSummary summary = currentSolveMaxStepSummary(integrator);
  const auto materialClampCount = elasticEnergy->getMaterialClampCount();

  if (logger->should_log(spdlog::level::info)) {
    SPDLOG_LOGGER_INFO(logger,
      "runSim max-step summary: materialClampCount={} minMaterialFeasibleAlphaThisSolve={} minFeasibleAlphaThisSolve={} minLineSearchAlphaThisSolve={} minEffectiveAlphaThisSolve={}",
      materialClampCount,
      elasticEnergy->getMinMaterialFeasibleAlphaThisSolve(),
      summary.minFeasibleAlphaThisSolve,
      summary.minLineSearchAlphaThisSolve,
      summary.minEffectiveAlphaThisSolve);
  }
}
}

int main(int argc, char *argv[])
try {
  using namespace pgo;
  using namespace pgo::EigenSupport;
  namespace ES = EigenSupport;

  // Config parsing logs through Logging::lgr(), so create the logger first.
  pgo::Logging::init();

  tbb::global_control c(tbb::global_control::max_allowed_parallelism, std::min(64, (int)std::thread::hardware_concurrency()));
  tbb::global_control global_limit(tbb::global_control::thread_stack_size, 16 * 1024 * 1024);

  // git add subparser
  argparse::ArgumentParser program("Run Simulation");
  program.add_argument("config")
    .help("Config File")
    .required();
  program.add_argument("--log")
    .help("Write command-line output to a .log file next to the config file")
    .default_value(false)
    .implicit_value(true);

  try {
    program.parse_args(argc, argv);  // Example: ./main --color orange
  }
  catch (const std::exception &err) {
    std::cerr << err.what() << std::endl;
    std::cerr << program;
    return 1;
  }

  std::string configFilename = program.get<std::string>("config");
  const bool enableCliLog = program.get<bool>("--log");
  std::unique_ptr<RunSim::ScopedRunSimCliLogRedirect> logRedirect;

  ConfigFileJSON jconfig;
  if (jconfig.open(configFilename.c_str()) != true) {
    return 1;
  }

  if (enableCliLog) {
    try {
      const std::filesystem::path logPath = RunSim::deriveDefaultLogPathFromConfig(configFilename);
      logRedirect = std::make_unique<RunSim::ScopedRunSimCliLogRedirect>(logPath.string());
      pgo::Logging::init(nullptr, RunSim::resolveConfiguredLogLevel(jconfig));
    }
    catch (const std::exception &err) {
      std::cerr << err.what() << std::endl;
      return 1;
    }
  }
  else {
    pgo::Logging::init(nullptr, RunSim::resolveConfiguredLogLevel(jconfig));
  }
  pgo::Mesh::initPredicates();

  RunSim::ResolvedRunSimPaths resolvedPaths;

  // external acceleration
  ES::V3d extAcc = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("g", 1).data());

  // initial velocity
  ES::V3d initialVel = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-vel", 1).data());
  ES::V3d initialDisp = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-disp", 1).data());

  // scene scale
  double scale = jconfig.getDouble("scale", 1);

  // timestep
  double timestep = jconfig.getDouble("timestep", 1);
  if (!std::isfinite(timestep) || timestep <= 0)
    throw std::invalid_argument("`timestep` must be finite and strictly positive.");

  // contact param
  double contactK = jconfig.getDouble("contact-stiffness", 1);
  int contactSamples = jconfig.getInt("contact-sample", 1);
  double fricCoeff = jconfig.getDouble("contact-friction-coeff", 1);
  double velEps = jconfig.getDouble("contact-vel-eps", 1);

  // solver param
  double solverEps = jconfig.getDouble("solver-eps", 1);
  int solverMaxIter = jconfig.getInt("solver-max-iter", 1);

  // damping
  std::array<double, 2> dampingParams = jconfig.getValue<std::array<double, 2>>("damping-params", 1);

  // material
  std::string material = jconfig.getString("elastic-material");
  pgo::SolidDeformationModel::DeformationModelElasticMaterial elasticMat;
  if (material == "stable-neo") {
    elasticMat = pgo::SolidDeformationModel::DeformationModelElasticMaterial::STABLE_NEO;
  }
  else if (material == "stvk-vol") {
    elasticMat = pgo::SolidDeformationModel::DeformationModelElasticMaterial::STVK_VOL;
  }
  else {
    SPDLOG_LOGGER_ERROR(Logging::lgr(), "Unsupported elastic material: {}", material);
    return 1;
  }

  int numSimSteps = jconfig.getInt("num-timestep", 1);
  int frameGap = jconfig.getInt("dump-interval", 1);
  if (numSimSteps < 0 || frameGap < 1)
    throw std::invalid_argument("`num-timestep` must be non-negative and `dump-interval` must be positive.");

  // sim type
  std::string simType = jconfig.getString("sim-type");
  if (simType != "dynamic" && simType != "static")
    throw std::invalid_argument(fmt::format("`sim-type` must be \"dynamic\" or \"static\", not \"{}\".", simType));
  const bool restartFromU = jconfig.exist("restart-from-u") ? jconfig.getValue<bool>("restart-from-u", 1) : false;
  if (restartFromU && simType != "dynamic")
    throw std::invalid_argument("`restart-from-u=true` is only supported for dynamic simulations.");
  std::string outputFolder;

  std::unique_ptr<VolumetricMeshes::VolumetricMesh> volumetricMesh;
  try {
    resolvedPaths = RunSim::resolveRunSimPaths(jconfig);
    volumetricMesh = RunSim::loadValidatedVolumeMesh(RunSim::parseVolumeMeshInputConfig(jconfig), scale);
  }
  catch (const std::exception &err) {
    SPDLOG_LOGGER_ERROR(Logging::lgr(), "{}", err.what());
    return 1;
  }
  std::string surfaceMeshFilename = resolvedPaths.surfaceMeshFilename;
  outputFolder = resolvedPaths.outputPath;

  Mesh::TriMeshGeo surfaceMesh;
  if (surfaceMesh.load(surfaceMeshFilename) != true)
    return 1;

  for (int vi = 0; vi < surfaceMesh.numVertices(); vi++) {
    surfaceMesh.pos(vi) *= scale;
  }

  int surfn = surfaceMesh.numVertices();
  int surfn3 = surfn * 3;
  ES::VXd surfaceRestPositions(surfn3);
  for (int vi = 0; vi < surfn; vi++) {
    surfaceRestPositions.segment<3>(vi * 3) = surfaceMesh.pos(vi);
  }

  // initialize interpolation weights
  InterpolationCoordinates::BarycentricCoordinates bc(surfaceMesh.numVertices(), surfaceRestPositions.data(), volumetricMesh.get());
  ES::SpMatD W = bc.generateInterpolationMatrix();

  ES::SpMatD M;
  VolumetricMeshes::GenerateMassMatrix::computeMassMatrix(volumetricMesh.get(), M, true);

  RunSim::InitializedVolumetricSimulation initialized;
  try {
    initialized = RunSim::initializeVolumetricSimulation(*volumetricMesh, elasticMat,
      pgo::SolidDeformationModel::DeformationModelPlasticMaterial::VOLUMETRIC_DOF6,
      parseEnableMaterialMaxStep(jconfig));
  }
  catch (const std::exception &err) {
    SPDLOG_LOGGER_ERROR(Logging::lgr(), "{}", err.what());
    return 1;
  }

  std::shared_ptr<SolidDeformationModel::SimulationMesh> simMesh = initialized.simMesh;
  std::shared_ptr<SolidDeformationModel::DeformationModelManager> dmm = initialized.dmm;
  std::shared_ptr<SolidDeformationModel::DeformationModelAssembler> assembler = initialized.assembler;
  std::shared_ptr<SolidDeformationModel::DeformationModelEnergy> elasticEnergy = initialized.elasticEnergy;

  ES::VXd plasticity = initialized.plasticity;
  ES::VXd restPosition = initialized.restPosition;

  int n = simMesh->getNumVertices();
  int n3 = n * 3;
  int nele = simMesh->getNumElements();

  ES::VXd zero(n3);
  zero.setZero();

  ES::SpMatD K;
  elasticEnergy->createHessian(K);
  elasticEnergy->hessian(zero, K);

  // attachments
  std::vector<std::shared_ptr<ConstraintPotentialEnergies::MultipleVertexPulling>> pullingEnergies;
  std::vector<ES::VXd> pullingTargets, pullingTargetRests;
  int fixedVertexFileIndex = 0;
  for (const auto &fv : jconfig.handle()["fixed-vertices"]) {
    const std::string entryLabel = fmt::format("fixed-vertices[{}]", fixedVertexFileIndex);
    std::string filename = resolvedPaths.fixedVertexFilenames[fixedVertexFileIndex++];
    std::array<double, 3> movement = requireEntryField(fv, "movement", entryLabel).get<std::array<double, 3>>();
    double attachmentCoeff = requireEntryField(fv, "coeff", entryLabel).get<double>();

    std::vector<int> fixedVertices;
    if (BasicIO::read1DText(filename.c_str(), std::back_inserter(fixedVertices)) != 0) {
      return 1;
    }
    std::sort(fixedVertices.begin(), fixedVertices.end());
    // A vertex listed twice would be attached with twice the stiffness.
    if (const auto duplicates = std::unique(fixedVertices.begin(), fixedVertices.end()); duplicates != fixedVertices.end()) {
      SPDLOG_LOGGER_WARN(Logging::lgr(), "Fixed vertex file {} lists vertex IDs more than once ({} repeated entries); each vertex is attached once.",
        filename, std::distance(duplicates, fixedVertices.end()));
      fixedVertices.erase(duplicates, fixedVertices.end());
    }
    if (!fixedVertices.empty() && (fixedVertices.front() < 0 || fixedVertices.back() >= n))
      throw std::invalid_argument(fmt::format("Fixed vertex file {} has vertex IDs outside [0, {}).", filename, n));

    ES::VXd tgtVertexPositions(fixedVertices.size() * 3);
    ES::VXd tgtVertexRests(fixedVertices.size() * 3);
    for (int vi = 0; vi < (int)fixedVertices.size(); vi++) {
      tgtVertexPositions.segment<3>(vi * 3) = restPosition.segment<3>(fixedVertices[vi] * 3) + ES::Mp<ES::V3d>(movement.data());
      tgtVertexRests.segment<3>(vi * 3) = restPosition.segment<3>(fixedVertices[vi] * 3);
    }

    // initialize fixed constraints
    auto pullingEnergy = std::make_shared<ConstraintPotentialEnergies::MultipleVertexPulling>(K, restPosition.data(),
      (int)fixedVertices.size(), fixedVertices.data(), tgtVertexPositions.data(), nullptr, 1);
    pullingEnergy->setCoeff(attachmentCoeff);
    pullingEnergies.push_back(pullingEnergy);
    pullingTargets.push_back(tgtVertexPositions);
    pullingTargetRests.push_back(tgtVertexRests);
  }

  std::vector<std::string> kinematicObjectFilenames;
  std::vector<ES::V3d> kinematicObjectMovements;
  if (jconfig.exist("external-objects")) {
    auto jkinObjects = jconfig.handle()["external-objects"];
    int kinematicObjectFileIndex = 0;
    for (const auto &jko : jkinObjects) {
      const std::string entryLabel = fmt::format("external-objects[{}]", kinematicObjectFileIndex);
      std::string koFilename = resolvedPaths.externalObjectFilenames[kinematicObjectFileIndex++];
      kinematicObjectFilenames.push_back(koFilename);
      kinematicObjectMovements.push_back(ES::Mp<ES::V3d>(requireEntryField(jko, "movement", entryLabel).get<std::array<double, 3>>().data()));
    }
  }

  // initialize gravity
  ES::VXd g(n3);
  for (int vi = 0; vi < n; vi++) {
    g.segment<3>(vi * 3) = extAcc;
  }

  ES::VXd fext(n3);
  ES::mv(M, g, fext);

  if (simType == "dynamic") {
    // initialize contact
    std::vector<Mesh::TriMeshGeo> kinematicObjects;
    for (const auto &filename : kinematicObjectFilenames) {
      kinematicObjects.emplace_back();
      if (kinematicObjects.back().load(filename) != true) {
        return 1;
      }

      for (int vi = 0; vi < kinematicObjects.back().numVertices(); vi++) {
        kinematicObjects.back().pos(vi) *= scale;
      }
    }

    std::vector<Mesh::TriMeshRef> kinematicObjectsRef;
    for (int i = 0; i < (int)kinematicObjects.size(); i++) {
      kinematicObjectsRef.emplace_back(kinematicObjects[i]);
    }

    std::shared_ptr<Contact::TriangleMeshExternalContactHandler> externalContactHandler;
    std::shared_ptr<Contact::TriangleMeshSelfContactHandler> selfCD;
    if (kinematicObjectsRef.size() && contactK > 0) {
      externalContactHandler = std::make_shared<Contact::TriangleMeshExternalContactHandler>(surfaceMesh.positions(), surfaceMesh.triangles(), n3,
        kinematicObjectsRef, contactSamples, &bc.getEmbeddingVertexIndices(), &bc.getEmbeddingWeights());
    }

    if (contactK > 0) {
      selfCD = std::make_shared<Contact::TriangleMeshSelfContactHandler>(
        surfaceMesh.positions(), surfaceMesh.triangles(), n3, contactSamples, &bc.getEmbeddingVertexIndices(), &bc.getEmbeddingWeights());
    }

    std::shared_ptr<Simulation::ImplicitBackwardEulerTimeIntegrator> intg =
      std::make_shared<Simulation::ImplicitBackwardEulerTimeIntegrator>(M, elasticEnergy,
        dampingParams[0], dampingParams[1], timestep, solverMaxIter, solverEps);

    // std::shared_ptr<Simulation::TRBDF2TimeIntegrator> intg =
    //   std::make_shared<Simulation::TRBDF2TimeIntegrator>(M, elasticEnergy,
    //     dampingParams[0], dampingParams[1], 1, timestep, solverMaxIter, solverEps);

    // #if defined(PGO_HAS_KNITRO)
    //     intg->setSolverOption(Simulation::TimeIntegratorSolverOption::SO_KNITRO);
    //     intg->setSolverConfigFile("config.opt");
    // #endif

    for (auto pullingEnergy : pullingEnergies)
      intg->addImplicitForceModel(pullingEnergy, 0, 0);

    intg->setExternalForce(fext.data());

    ES::VXd curSurfacePos = surfaceRestPositions;
    ES::VXd x = restPosition, u(n3);
    ES::VXd uvel(n3), uacc(n3), usurf(surfn3);

    usurf.setZero();
    u.setZero();
    uvel.setZero();
    uacc.setZero();

    for (int i = 0; i < n; i++) {
      uvel.segment<3>(i * 3) = ES::V3d(initialVel[0], initialVel[1], initialVel[2]);
      u.segment<3>(i * 3) = ES::V3d(initialDisp[0], initialDisp[1], initialDisp[2]);
    }

    if (!std::filesystem::exists(outputFolder)) {
      std::filesystem::create_directories(outputFolder);
    }

    // restart-from-u=true resumes from the latest deformNNNN.u in the output
    // folder; otherwise the run starts at frame 0 and overwrites saved frames.
    int frameStart = -1;
    for (int framei = numSimSteps - 1; restartFromU && framei >= 0; framei--) {
      const std::string deformFilename = fmt::format("{}/deform{:04d}.u", outputFolder, framei);
      if (!std::filesystem::exists(deformFilename)) {
        continue;
      }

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

    if (!restartFromU) {
      std::cout << "restart-from-u=false; existing output files will be overwritten as frames are written." << std::endl;
    }
    else if (frameStart < 0) {
      std::cout << "No restart state found in " << outputFolder << ". Starting from frame 0." << std::endl;
    }

    ES::mv(W, u, usurf);

    // A single-step run applies the full attachment and object movement in
    // that step instead of dividing by zero.
    const double stepDenom = numSimSteps > 1 ? static_cast<double>(numSimSteps - 1) : 1.0;

    for (size_t eobji = 0; eobji < kinematicObjects.size(); eobji++) {
      // Objects start where the first simulated frame needs them; a single
      // step uses the full movement, matching the attachments' ratio of 1.
      const double startRatio = numSimSteps > 1 ? (frameStart + 1) / stepDenom : 1.0;
      ES::V3d movement = kinematicObjectMovements[eobji] * startRatio;
      for (int vi = 0; vi < kinematicObjects[eobji].numVertices(); vi++) {
        kinematicObjects[eobji].pos(vi) += movement;
      }
      // The handler only exists when contact is enabled (contact-stiffness > 0).
      if (externalContactHandler)
        externalContactHandler->updateExternalSurface(eobji, kinematicObjectsRef[eobji]);
    }

    bool executedStep = false;
    resetSolveMaxStepSummary(intg);
    elasticEnergy->resetMaterialMaxStepStats();
    for (int framei = frameStart + 1; framei < numSimSteps; framei++) {
      intg->clearGeneralImplicitForceModel();

      double ratio = numSimSteps > 1 ? (double)framei / stepDenom : 1.0;
      for (size_t pi = 0; pi < pullingEnergies.size(); pi++) {
        ES::VXd restTgt = pullingTargetRests[pi];
        ES::VXd curTgt = restTgt * (1 - ratio) + pullingTargets[pi] * ratio;
        pullingEnergies[pi]->setTargetPos(curTgt.data());

        std::cout << "Frame " << framei << ", attachment " << pi << " target: " << curTgt.transpose().head(3) << std::endl;
      }

      std::shared_ptr<Contact::PointPenetrationEnergy> extContactEnergy;
      Contact::PointPenetrationEnergyBuffer *extContactBuffer = nullptr;
      if (externalContactHandler) {
        externalContactHandler->execute(usurf.data());

        if (externalContactHandler->getNumCollidingSamples()) {
          extContactEnergy = externalContactHandler->buildContactEnergy();
          extContactBuffer = extContactEnergy->allocateBuffer();

          auto posFunc = [&restPosition](const EigenSupport::V3d &u, EigenSupport::V3d &p, int dofStart) {
            p = u + restPosition.segment<3>(dofStart);
          };

          auto lastPosFunc = [&restPosition, &u](const EigenSupport::V3d &x, EigenSupport::V3d &p, int dofStart) {
            p = u.segment<3>(dofStart) + restPosition.segment<3>(dofStart);
          };

          extContactEnergy->setComputePosFunction(posFunc);
          extContactEnergy->setBuffer(extContactBuffer);
          extContactEnergy->setCoeff(contactK);

          extContactEnergy->setFrictionCoeff(fricCoeff);
          extContactEnergy->setComputeLastPosFunction(lastPosFunc);
          extContactEnergy->setVelEps(velEps);
          extContactEnergy->setTimestep(timestep);

          // if (externalContactHandler->getNumCollidingSamples() > 500) {
          //   NonlinearOptimization::FiniteDifference fd(NonlinearOptimization::FiniteDifference::M_FIVE_POINT, 1e-6);
          //   double err[2];

          //  fd.testEnergy(extContactEnergy, true, true, -1, u.data(), 500, err, err + 1);

          //  std::cout << "External contact energy FD test, max rel error: grad " << err[0] << ", hess " << err[1] << std::endl;
          //  exit(1);
          //}

          intg->addGeneralImplicitForceModel(extContactEnergy, 0, 0);
        }
      }

      std::shared_ptr<Contact::PointTrianglePairCouplingEnergyWithCollision> selfContactEnergy;
      Contact::PointTrianglePairCouplingEnergyWithCollisionBuffer *selfContactEnergyBuf = nullptr;

      if (selfCD) {
        selfCD->execute(usurf.data());

        if (selfCD->getCollidingTrianglePair().size() > 0) {
          /*Mesh::TriMeshGeo m;
          for (int i = 0; i < (int)selfCD->getCollidingTrianglePair().size(); i++) {
            const auto &ccdData = selfCD->getCollidingTrianglePair()[i];

            m.addMesh(Mesh::createSingleTriangleMesh(
              surfaceMesh.pos(ccdData.triA, 0),
              surfaceMesh.pos(ccdData.triA, 1),
              surfaceMesh.pos(ccdData.triA, 2)));

            m.addMesh(Mesh::createSingleTriangleMesh(
              surfaceMesh.pos(ccdData.triB, 0),
              surfaceMesh.pos(ccdData.triB, 1),
              surfaceMesh.pos(ccdData.triB, 2)));
          }
          m.save("cd.obj");
          exit(1);*/

          selfCD->handleContactDCD(0, 100);

          selfContactEnergy = selfCD->buildContactEnergy();
          selfContactEnergy->setToPosFunction([&restPosition](const ES::V3d &x, ES::V3d &p, int offset) {
            p = x + restPosition.segment<3>(offset);
          });

          selfContactEnergy->setToLastPosFunction([&restPosition, &u](const ES::V3d &x, ES::V3d &p, int offset) {
            p = restPosition.segment<3>(offset) + u.segment<3>(offset);
          });

          selfContactEnergyBuf = selfContactEnergy->allocateBuffer();
          selfContactEnergy->setBuffer(selfContactEnergyBuf);
          selfContactEnergy->setCoeff(contactK);
          selfContactEnergy->computeClosestPosition(u.data());

          selfContactEnergy->setFrictionCoeff(fricCoeff);
          selfContactEnergy->setTimestep(timestep);
          selfContactEnergy->setVelEps(velEps);

          intg->addGeneralImplicitForceModel(selfContactEnergy, 0, 0);
        }
      }

      elasticEnergy->resetMaterialMaxStepStats();
      intg->setqState(u, uvel, uacc);

      intg->doTimestep(1, 2, 1);
      executedStep = true;

      intg->getq(u);
      intg->getqvel(uvel);
      intg->getqacc(uacc);
      logRunSimMaxStepSummary(elasticEnergy, intg);

      //double Ec = extContactEnergy ? extContactEnergy->func(u) : 0;
      //double Eelastic = elasticEnergy->func(u);
      //double Emass = 0.5 * uvel.transpose() * M * uvel;
      //double Etotal = Ec + Eelastic + Emass;
      //std::cout << "Frame " << framei << ": Eelastic = " << Eelastic << ", Ec = " << Ec << ", Emass = " << Emass << ", Etotal = " << Etotal << std::endl;

      if (extContactBuffer && extContactEnergy) {
        extContactEnergy->freeBuffer(extContactBuffer);
      }

      if (selfContactEnergyBuf && selfContactEnergy) {
        selfContactEnergy->freeBuffer(selfContactEnergyBuf);
      }

      // With the Newton solver the integrator reports its status; a numerical
      // failure means the step produced no usable state.
      if (intg->getSolverOption() == Simulation::TimeIntegratorSolverOption::SO_NEWTON &&
        intg->getSolverReturn() == NonlinearOptimization::NewtonSolver::SOLVE_NUMERICAL_FAILURE)
        throw std::runtime_error(fmt::format("Frame {}: the Newton solve failed numerically.", framei));
      if (!u.allFinite() || !uvel.allFinite() || !uacc.allFinite())
        throw std::runtime_error(fmt::format("Frame {} produced a non-finite state.", framei));

      ES::mv(W, u, usurf);

      if (framei % frameGap == 0) {
        ES::VXd psurf = surfaceRestPositions + usurf;

        Mesh::TriMeshGeo mesh = surfaceMesh;
        for (int vi = 0; vi < mesh.numVertices(); vi++) {
          mesh.pos(vi) = psurf.segment<3>(vi * 3) / scale;
        }
        const std::string meshFilename = fmt::format("{}/ret{:04d}.obj", outputFolder, framei / frameGap);
        if (!mesh.save(meshFilename))
          throw std::runtime_error("Failed to save surface mesh: " + meshFilename);
      }

      for (size_t eobji = 0; eobji < kinematicObjects.size(); eobji++) {
        ES::V3d movement = kinematicObjectMovements[eobji] / stepDenom;
        for (int vi = 0; vi < kinematicObjects[eobji].numVertices(); vi++) {
          kinematicObjects[eobji].pos(vi) += movement;
        }
        if (externalContactHandler)
          externalContactHandler->updateExternalSurface(eobji, kinematicObjectsRef[eobji]);
      }

      ES::MXd uMat(n3, 3);
      uMat.col(0) = u;
      uMat.col(1) = uvel;
      uMat.col(2) = uacc;

      // A restart reads the latest state file, so never leave one half-written.
      RunSim::saveStateFile(fmt::format("{}/deform{:04d}.u", outputFolder, framei), uMat);
    }

    if (!executedStep)
      logRunSimMaxStepSummary(elasticEnergy, intg);
  }
  else if (simType == "static") {
    if (contactK > 0) {
      SPDLOG_LOGGER_WARN(Logging::lgr(),
        "The static solve ignores contact: it includes only the elastic, attachment, and gravity energies.");
    }

    std::shared_ptr<PredefinedPotentialEnergies::LinearPotentialEnergy> externalForcesEnergy = std::make_shared<PredefinedPotentialEnergies::LinearPotentialEnergy>(fext);

    std::shared_ptr<NonlinearOptimization::PotentialEnergies> energyAll = std::make_shared<NonlinearOptimization::PotentialEnergies>(n3);
    energyAll->addPotentialEnergy(elasticEnergy);
    for (auto eng : pullingEnergies)
      energyAll->addPotentialEnergy(eng, 1.0);
    energyAll->addPotentialEnergy(externalForcesEnergy, -1.0);
    energyAll->init();

    NonlinearOptimization::NewtonSolver::SolverParam solverParam;

    ES::VXd u(n3);
    u.setZero();

    energyAll->printEnergy(u);

    NonlinearOptimization::NewtonSolver solver(u.data(), solverParam, energyAll, std::vector<int>(), nullptr);
    const int solverStatus = solver.solve(u.data(), solverMaxIter, solverEps, 2);
    if (solverStatus == NonlinearOptimization::NewtonSolver::SOLVE_NUMERICAL_FAILURE || !u.allFinite())
      throw std::runtime_error("The static solve failed: Newton reported a numerical failure or returned a non-finite state.");
    if (solverStatus == NonlinearOptimization::NewtonSolver::SOLVE_NOT_CONVERGED)
      SPDLOG_LOGGER_WARN(Logging::lgr(), "The static solve stopped before converging; the result may be inaccurate.");

    ES::VXd x = restPosition + u;

    ES::VXd xsurf(surfn3);
    ES::mv(W, x, xsurf);

    Mesh::TriMeshGeo meshOut = surfaceMesh;
    for (int vi = 0; vi < meshOut.numVertices(); vi++) {
      meshOut.pos(vi) = xsurf.segment<3>(vi * 3) / scale;
    }
    // `output` names the result mesh of a static solve.
    if (const std::filesystem::path folder = std::filesystem::path(outputFolder).parent_path(); !folder.empty())
      std::filesystem::create_directories(folder);
    if (!meshOut.save(outputFolder))
      throw std::runtime_error("Failed to save surface mesh: " + outputFolder);
  }

  return 0;
}
catch (const std::exception &err) {
  // Report config and runtime errors instead of terminating.
  std::cerr << err.what() << std::endl;
  return 1;
}
