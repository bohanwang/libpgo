#include "configFileJSON.h"
#include "EigenSupport.h"
#include "initPredicates.h"
#include "triMeshGeo.h"
#include "pgoLogging.h"
#include "geometryQuery.h"
#include "simulationMesh.h"
#include "deformationModelManager.h"
#include "basicIO.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "plasticModel.h"
#include "multiVertexPullingSoftConstraints.h"
#include "implicitBackwardEulerTimeIntegrator.h"
#include "TRBDF2TimeIntegrator.h"
#include "generateMassMatrix.h"
#include "generateSurfaceMesh.h"
#include "linearPotentialEnergy.h"
#include "NewtonSolver.h"
#include "createTriMesh.h"
#include "libiglInterface.h"
#include "CIPC.h"
#include "runSimCliLogging.h"
#include "runSimShellMaterial.h"
#include "runSimStateIO.h"
#include "triangleMeshExternalContactHandler.h"
#include "pointPenetrationEnergy.h"

#include <argparse/argparse.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>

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
}  // namespace

int main(int argc, char *argv[])
try {
  using namespace pgo;
  namespace ES = EigenSupport;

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

  if (enableCliLog) {
    try {
      const std::filesystem::path logPath = RunSim::deriveDefaultLogPathFromConfig(configFilename);
      logRedirect = std::make_unique<RunSim::ScopedRunSimCliLogRedirect>(logPath.string());
      pgo::Logging::init();
    }
    catch (const std::exception &err) {
      std::cerr << err.what() << std::endl;
      return 1;
    }
  }
  else {
    pgo::Logging::init();
  }
  pgo::Mesh::initPredicates();

  ConfigFileJSON jconfig;
  if (jconfig.open(configFilename.c_str()) != true) {
    return 1;
  }

  // surface mesh filename
  std::string surfaceMeshFilename = jconfig.getResolvedPath("surface-mesh", 1);

  // external acceleration
  ES::V3d extAcc = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("g", 1).data());

  // initial velocity
  ES::V3d initialVel = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-vel", 1).data());

  // timestep
  double timestep = jconfig.getDouble("timestep", 1);
  if (!std::isfinite(timestep) || timestep <= 0)
    throw std::invalid_argument("`timestep` must be finite and strictly positive.");
  double scale = jconfig.getDouble("scale", 1);
  if (!std::isfinite(scale) || scale <= 0)
    throw std::invalid_argument("`scale` must be finite and strictly positive.");

  double contactK = jconfig.getDouble("contact-stiffness", 1);
  int contactSamples = jconfig.getInt("contact-samples", 1);
  double fricCoeff = jconfig.getDouble("contact-friction-coeff", 1);
  double velEps = jconfig.getDouble("contact-vel-eps", 1);

  // mass per rest area
  const double arealDensity = RunSim::parseShellArealDensity(jconfig);

  // solver param
  double solverEps = jconfig.getDouble("solver-eps", 1);
  int solverMaxIter = jconfig.getInt("solver-max-iter", 1);

  // damping
  std::array<double, 2> dampingParams = jconfig.getValue<std::array<double, 2>>("damping-params", 1);

  // material
  std::string material = jconfig.getString("elastic-material");
  PGO_ALOG(material == "koiter-stvk");

  SolidDeformationModel::DeformationModelElasticMaterial elasticMat = SolidDeformationModel::DeformationModelElasticMaterial::KOITER_STVK;
  SolidDeformationModel::SimulationMeshENuhMaterial matParam(10000, 0.4, 0.001);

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

  // output
  std::string outputFolder = jconfig.getResolvedPath("output", 1);

  Mesh::TriMeshGeo surfaceMesh;
  if (surfaceMesh.load(surfaceMeshFilename) != true)
    return 1;

  // The shell is simulated at `scale`, like the external objects; output is
  // divided by it again.
  for (int vi = 0; vi < surfaceMesh.numVertices(); vi++) {
    surfaceMesh.pos(vi) *= scale;
  }

  int surfn = surfaceMesh.numVertices();
  int surfn3 = surfn * 3;
  ES::VXd surfaceRestPositions(surfn3);
  for (int vi = 0; vi < surfn; vi++) {
    surfaceRestPositions.segment<3>(vi * 3) = surfaceMesh.pos(vi);
  }

  Mesh::BoundingBox surfaceBox(surfaceMesh.positions());

  // initialize fem
  std::shared_ptr<SolidDeformationModel::SimulationMesh> simMesh(SolidDeformationModel::loadShellMesh(surfaceMesh, &matParam));
  std::shared_ptr<SolidDeformationModel::DeformationModelManager> dmm = std::make_shared<SolidDeformationModel::DeformationModelManager>();

  dmm->setMesh(simMesh.get(), nullptr, nullptr);
  dmm->init(pgo::SolidDeformationModel::DeformationModelPlasticMaterial::SHELL_FF_DOF0, elasticMat);
  dmm->setEnforceSPD(1);

  std::vector<double> elementWeights(simMesh->getNumElements(), 1.0);
  std::shared_ptr<SolidDeformationModel::DeformationModelAssembler> assembler =
    std::make_shared<SolidDeformationModel::DeformationModelAssembler>(dmm, elementWeights.data());

  int n = simMesh->getNumVertices();
  int n3 = n * 3;
  int nele = simMesh->getNumElements();

  ES::VXd elasticParams(5 * nele);
  for (int ei = 0; ei < nele; ei++)
    RunSim::fillShellElasticParams(RunSim::kShellMaterial, elasticParams.data() + ei * 5);

  ES::VXd restPosition(n3);
  for (int vi = 0; vi < n; vi++) {
    double p[3];
    simMesh->getVertex(vi, p);
    restPosition.segment<3>(vi * 3) = ES::V3d(p[0], p[1], p[2]);
  }

  std::shared_ptr<SolidDeformationModel::DeformationModelEnergy> elasticEnergy = std::make_shared<SolidDeformationModel::DeformationModelEnergy>(assembler, &restPosition, 0);
  elasticEnergy->setElasticParams(elasticParams);

  ES::VXd zero(n3);
  zero.setZero();

  ES::SpMatD K;
  elasticEnergy->createHessian(K);
  elasticEnergy->hessian(zero, K);

  // attachments
  std::vector<std::shared_ptr<ConstraintPotentialEnergies::MultipleVertexPulling>> pullingEnergies;
  std::vector<ES::VXd> pullingTargets, pullingTargetRests;
  int fixedVertexEntryIndex = 0;
  for (const auto &fv : jconfig.handle()["fixed-vertices"]) {
    const std::string entryLabel = fmt::format("fixed-vertices[{}]", fixedVertexEntryIndex++);
    std::string filename = jconfig.resolvePath(requireEntryField(fv, "filename", entryLabel).get<std::string>());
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

  ES::SpMatD M;
  libiglInterface::computeMassMatrix(surfaceMesh, M, 1, 1);
  M *= arealDensity;

  // initialize gravity
  ES::VXd g(n3);
  for (int vi = 0; vi < n; vi++) {
    g.segment<3>(vi * 3) = extAcc;
  }

  ES::VXd fext(n3);
  ES::mv(M, g, fext);

  std::vector<std::string> kinematicObjectFilenames;
  std::vector<ES::V3d> kinematicObjectMovements;
  if (jconfig.exist("external-objects")) {
    auto jkinObjects = jconfig.handle()["external-objects"];
    int kinematicObjectEntryIndex = 0;
    for (const auto &jko : jkinObjects) {
      const std::string entryLabel = fmt::format("external-objects[{}]", kinematicObjectEntryIndex++);
      std::string koFilename = jconfig.resolvePath(requireEntryField(jko, "filename", entryLabel).get<std::string>());
      kinematicObjectFilenames.push_back(koFilename);
      kinematicObjectMovements.push_back(ES::Mp<ES::V3d>(requireEntryField(jko, "movement", entryLabel).get<std::array<double, 3>>().data()));
    }
  }

  if (simType == "dynamic") {
    std::shared_ptr<Contact::CIPC::CIPCPotentialEnergy> collisionHandler =
      std::make_shared<Contact::CIPC::CIPCPotentialEnergy>(surfaceBox.sides().norm() * 1e-3,
        RunSim::shellHeuristicIPCKappa(RunSim::kShellMaterial), true);
    ES::MXd V;
    ES::MXi F;
    Mesh::triMeshGeoToMatrices(surfaceMesh, V, F);
    collisionHandler->setMesh(V, F);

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
    if (kinematicObjectsRef.size() && contactK > 0) {
      externalContactHandler = std::make_shared<Contact::TriangleMeshExternalContactHandler>(surfaceMesh.positions(), surfaceMesh.triangles(), n3,
        kinematicObjectsRef, contactSamples, nullptr, nullptr);
      // The sheet is open: whichever way its normal faces, a sample inside an
      // object is in contact.
      externalContactHandler->setTwoSidedSurface(true);
    }

    // initialize contact
    std::shared_ptr<Simulation::ImplicitBackwardEulerTimeIntegrator> intg =
      std::make_shared<Simulation::ImplicitBackwardEulerTimeIntegrator>(M, elasticEnergy,
        dampingParams[0], dampingParams[1], timestep, solverMaxIter, solverEps);

#if defined(PGO_HAS_KNITRO)
    intg->setSolverOption(Simulation::TimeIntegratorSolverOption::SO_KNITRO);
    intg->setSolverConfigFile("config.opt");
#endif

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

    // IPC keeps a collision-free surface collision-free; it cannot separate
    // triangles that already pass through each other.
    try {
      collisionHandler->validateCollisionFreeState(u);
    }
    catch (const std::invalid_argument &err) {
      if (frameStart >= 0)
        throw std::runtime_error(fmt::format("The restart state of frame {} is not a valid IPC state: {}", frameStart, err.what()));
      throw std::runtime_error(fmt::format("The initial state is not a valid IPC state: {}", err.what()));
    }

    usurf = u;

    // A single-step run applies the full attachment and object movement in
    // that step instead of dividing by zero.
    const double stepDenom = numSimSteps > 1 ? static_cast<double>(numSimSteps - 1) : 1.0;

    ES::VXd psurf = surfaceRestPositions + usurf;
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

    for (int framei = frameStart + 1; framei < numSimSteps; framei++) {
      intg->clearGeneralImplicitForceModel();

      if (framei > numSimSteps / 2) {
        intg->clearImplicitForceModel();
      }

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

      if (collisionHandler) {
        // psurf.noalias() = surfaceRestPositions + usurf;
        intg->addGeneralImplicitForceModel(collisionHandler, 0, 0);
      }

      intg->setqState(u, uvel, uacc);

      intg->doTimestep(1, 3, 1);

      intg->getq(u);
      intg->getqvel(uvel);
      intg->getqacc(uacc);

      // double Ec = extContactEnergy ? extContactEnergy->func(u) : 0;
      // double Eelastic = elasticEnergy->func(u);
      // double Emass = 0.5 * uvel.transpose() * M * uvel;
      // double Etotal = Ec + Eelastic + Emass;
      // std::cout << "Frame " << framei << ": Eelastic = " << Eelastic << ", Ec = " << Ec << ", Emass = " << Emass << ", Etotal = " << Etotal << std::endl;

      if (extContactBuffer && extContactEnergy) {
        extContactEnergy->freeBuffer(extContactBuffer);
      }

      // With the Newton solver the integrator reports its status; a numerical
      // failure means the step produced no usable state.
      if (intg->getSolverOption() == Simulation::TimeIntegratorSolverOption::SO_NEWTON &&
        intg->getSolverReturn() == NonlinearOptimization::NewtonSolver::SOLVE_NUMERICAL_FAILURE)
        throw std::runtime_error(fmt::format("Frame {}: the Newton solve failed numerically.", framei));
      if (!u.allFinite() || !uvel.allFinite() || !uacc.allFinite())
        throw std::runtime_error(fmt::format("Frame {} produced a non-finite state.", framei));

      usurf = u;

      ES::MXd uMat(n3, 3);
      uMat.col(0) = u;
      uMat.col(1) = uvel;
      uMat.col(2) = uacc;
      // A restart reads the latest state file, so never leave one half-written.
      RunSim::saveStateFile(fmt::format("{}/deform{:04d}.u", outputFolder, framei), uMat);

      if (framei % frameGap == 0) {
        psurf.noalias() = surfaceRestPositions + usurf;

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
    }
  }
  else if (simType == "static") {
    SPDLOG_LOGGER_WARN(Logging::lgr(),
      "The static solve ignores contact: it includes only the elastic, attachment, and gravity energies.");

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

    Mesh::TriMeshGeo meshOut = surfaceMesh;
    for (int vi = 0; vi < meshOut.numVertices(); vi++) {
      meshOut.pos(vi) = x.segment<3>(vi * 3) / scale;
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
