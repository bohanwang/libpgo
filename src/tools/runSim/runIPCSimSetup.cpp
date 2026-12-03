#include "runIPCSimSetup.h"

#include "EigenSupport.h"
#include "basicIO.h"
#include "barycentricCoordinates.h"
#include "configFileJSON.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "deformationModelManager.h"
#include "embeddedSurfaceFloorPotentialEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "generateMassMatrix.h"
#include "geometryQuery.h"
#include "libiglInterface.h"
#include "multiVertexPullingSoftConstraints.h"
#include "pgoLogging.h"
#include "runSimFEMSetup.h"
#include "runSimVolumeMeshIO.h"
#include "simulationMesh.h"
#include "ipc/core/surfaceIPCCore.h"
#include "volumetricMesh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pgo::RunIPCSim
{
namespace
{
namespace ES = pgo::EigenSupport;
using pgo::Contact::CIPC::FloorAxis;
using pgo::Contact::CIPC::FloorPenaltyParameters;

[[noreturn]] void throwConfigError(const std::string &message)
{
  throw std::invalid_argument(message);
}

void rejectIfPresent(const pgo::ConfigFileJSON &config, const char *field, const char *reason)
{
  if (config.exist(field))
    throwConfigError(std::string("runIPCSim phase1D does not support `") + field + "`: " + reason);
}

// Config array entries are read through const json lookups, which must not
// see a missing key.
const nlohmann::json &requireEntryField(const nlohmann::json &entry, const char *field, const std::string &entryLabel)
{
  if (!entry.is_object() || !entry.contains(field))
    throwConfigError(entryLabel + " requires `" + field + "`.");
  return entry[field];
}

double parseScale(const pgo::ConfigFileJSON &jconfig)
{
  const double scale = jconfig.getDouble("scale", 1);
  if (!std::isfinite(scale) || scale <= 0.0)
    throwConfigError("`scale` must be finite and strictly positive.");
  return scale;
}

// A surface vertex at a tet vertex (within 1e-10 of the mesh's bounding-box
// diagonal, which absorbs OBJ parsing roundoff) gets that vertex's exact
// selector row. Barycentric search can fail the containment test of every
// incident tet by roundoff and then extrapolate from a nearby tet.
ES::SpMatD snapCoincidentEmbedding(const ES::SpMatD &W, ES::ConstRefVecXd surfaceRest,
  const pgo::VolumetricMeshes::VolumetricMesh &mesh)
{
  ES::V3d low = ES::V3d::Constant(std::numeric_limits<double>::infinity()), high = -low;
  for (int v = 0; v < mesh.getNumVertices(); ++v) {
    low = low.cwiseMin(mesh.getVertex(v));
    high = high.cwiseMax(mesh.getVertex(v));
  }
  const double diagonal = (high - low).norm();
  if (!(diagonal > 0.0) || !std::isfinite(diagonal))
    return W;

  const double tolerance = 1e-10 * diagonal, cell = 4.0 * tolerance;
  struct CellHash
  {
    std::size_t operator()(const std::array<std::int64_t, 3> &c) const
    {
      return std::hash<std::int64_t>{}(c[0] * 73856093LL ^ c[1] * 19349663LL ^ c[2] * 83492791LL);
    }
  };
  auto cellOf = [&](const ES::V3d &p) {
    return std::array<std::int64_t, 3>{ static_cast<std::int64_t>(std::floor((p[0] - low[0]) / cell)),
      static_cast<std::int64_t>(std::floor((p[1] - low[1]) / cell)),
      static_cast<std::int64_t>(std::floor((p[2] - low[2]) / cell)) };
  };
  std::unordered_multimap<std::array<std::int64_t, 3>, int, CellHash> grid;
  grid.reserve(static_cast<std::size_t>(mesh.getNumVertices()));
  for (int v = 0; v < mesh.getNumVertices(); ++v)
    grid.emplace(cellOf(mesh.getVertex(v)), v);

  const Eigen::SparseMatrix<double, Eigen::RowMajor, int> rows = W;
  std::vector<ES::TripletD> entries;
  entries.reserve(static_cast<std::size_t>(rows.nonZeros()));
  for (Eigen::Index s = 0; s < surfaceRest.size() / 3; ++s) {
    const ES::V3d p = surfaceRest.segment<3>(3 * s);
    const auto c = cellOf(p);
    int match = -1;
    for (int dx = -1; dx <= 1 && match < 0; ++dx)
      for (int dy = -1; dy <= 1 && match < 0; ++dy)
        for (int dz = -1; dz <= 1 && match < 0; ++dz) {
          const auto range = grid.equal_range({ c[0] + dx, c[1] + dy, c[2] + dz });
          for (auto it = range.first; it != range.second; ++it)
            if ((mesh.getVertex(it->second) - p).norm() <= tolerance) {
              match = it->second;
              break;
            }
        }
    for (int axis = 0; axis < 3; ++axis) {
      const Eigen::Index row = 3 * s + axis;
      if (match >= 0)
        entries.emplace_back(static_cast<int>(row), 3 * match + axis, 1.0);
      else
        for (decltype(rows)::InnerIterator entry(rows, row); entry; ++entry)
          entries.emplace_back(static_cast<int>(row), static_cast<int>(entry.col()), entry.value());
    }
  }
  ES::SpMatD snapped(W.rows(), W.cols());
  snapped.setFromTriplets(entries.begin(), entries.end());
  return snapped;
}

ES::SpMatD makeIdentityEmbedding(int n3)
{
  std::vector<ES::TripletD> triplets;
  triplets.reserve(n3);
  for (int i = 0; i < n3; ++i)
    triplets.emplace_back(i, i, 1.0);

  ES::SpMatD W(n3, n3);
  W.setFromTriplets(triplets.begin(), triplets.end());
  return W;
}

void validateZeroInitialDisplacement(const pgo::ConfigFileJSON &jconfig)
{
  const ES::V3d initialDisp = ES::Mp<ES::V3d>(jconfig.getValue<std::array<double, 3>>("init-disp", 1).data());
  if (initialDisp.cwiseAbs().maxCoeff() > 0.0)
    throwConfigError("runIPCSim phase1D only accepts zero `init-disp`.");
}

Contact::CIPC::SurfaceIPCCore::Parameters makeShellIPCParams(
  const pgo::ConfigFileJSON &jconfig, const pgo::Mesh::BoundingBox &surfaceBox)
{
  constexpr double kShellYoungsModulus = 1000000.0;
  constexpr double kShellThickness = 3e-3;

  Contact::CIPC::SurfaceIPCCore::Parameters ipcParams;
  const bool ipcHeuristic = jconfig.exist("ipc-heuristic") ? jconfig.getValue<bool>("ipc-heuristic", 1) : false;
  if (ipcHeuristic) {
    ipcParams.dhat = surfaceBox.sides().norm() * 1e-3;
    ipcParams.kappa = kShellYoungsModulus * kShellThickness;
  }
  else {
    if (!jconfig.exist("ipc-dhat"))
      throwConfigError("Missing required field `ipc-dhat`.");
    if (!jconfig.exist("ipc-kappa"))
      throwConfigError("Missing required field `ipc-kappa`.");
    ipcParams.dhat = jconfig.getDouble("ipc-dhat", 1);
    ipcParams.kappa = jconfig.getDouble("ipc-kappa", 1);
  }
  ipcParams.eps_ee = 0.0;
  ipcParams.slackness = 1.0;

  return ipcParams;
}

Contact::CIPC::SurfaceIPCCore::Parameters makeVolumeIPCParams(const pgo::ConfigFileJSON &jconfig)
{
  const bool ipcHeuristic = jconfig.exist("ipc-heuristic") ? jconfig.getValue<bool>("ipc-heuristic", 1) : false;
  if (ipcHeuristic) {
    throwConfigError(
      "runIPCSim phase1D tet/cubic IPC currently requires explicit `ipc-dhat` and `ipc-kappa`; `ipc-heuristic=true` is shell-only.");
  }
  if (!jconfig.exist("ipc-dhat"))
    throwConfigError("Missing required field `ipc-dhat`.");
  if (!jconfig.exist("ipc-kappa"))
    throwConfigError("Missing required field `ipc-kappa`.");

  Contact::CIPC::SurfaceIPCCore::Parameters ipcParams;
  ipcParams.dhat = jconfig.getDouble("ipc-dhat", 1);
  ipcParams.kappa = jconfig.getDouble("ipc-kappa", 1);
  ipcParams.eps_ee = 0.0;
  ipcParams.slackness = 1.0;
  return ipcParams;
}

void loadSurfaceMeshAndRestPositions(const std::string &surfaceMeshFilename, double scale,
  pgo::Mesh::TriMeshGeo &surfaceMesh, ES::VXd &surfaceRestPositions)
{
  if (!surfaceMesh.load(surfaceMeshFilename))
    throw std::runtime_error("Failed to load surface mesh: " + surfaceMeshFilename);

  for (int vi = 0; vi < surfaceMesh.numVertices(); ++vi)
    surfaceMesh.pos(vi) *= scale;

  surfaceRestPositions.resize(surfaceMesh.numVertices() * 3);
  for (int vi = 0; vi < surfaceMesh.numVertices(); ++vi)
    surfaceRestPositions.segment<3>(vi * 3) = surfaceMesh.pos(vi);
}

void buildPullingConstraints(const pgo::ConfigFileJSON &jconfig, const std::vector<std::string> &fixedVertexFilenames,
  const ES::VXd &simulationRestPosition, const ES::SpMatD &K,
  std::vector<std::shared_ptr<ConstraintPotentialEnergies::MultipleVertexPulling>> &pullingEnergies,
  std::vector<ES::VXd> &pullingTargets, std::vector<ES::VXd> &pullingTargetRests)
{
  const int numSimulationVertices = static_cast<int>(simulationRestPosition.size() / 3);
  int fixedVertexFileIndex = 0;
  for (const auto &fv : jconfig.handle()["fixed-vertices"]) {
    const std::string entryLabel = "fixed-vertices[" + std::to_string(fixedVertexFileIndex) + "]";
    const std::string &filename = fixedVertexFilenames.at(fixedVertexFileIndex++);
    const std::array<double, 3> movement = requireEntryField(fv, "movement", entryLabel).get<std::array<double, 3>>();
    const double attachmentCoeff = requireEntryField(fv, "coeff", entryLabel).get<double>();

    std::vector<int> fixedVertices;
    if (BasicIO::read1DText(filename.c_str(), std::back_inserter(fixedVertices)) != 0) {
      throw std::runtime_error("Failed to read fixed vertex file: " + filename);
    }
    std::sort(fixedVertices.begin(), fixedVertices.end());
    // A vertex listed twice would be attached with twice the stiffness.
    if (const auto duplicates = std::unique(fixedVertices.begin(), fixedVertices.end()); duplicates != fixedVertices.end()) {
      SPDLOG_LOGGER_WARN(Logging::lgr(), "Fixed vertex file {} lists vertex IDs more than once ({} repeated entries); each vertex is attached once.",
        filename, std::distance(duplicates, fixedVertices.end()));
      fixedVertices.erase(duplicates, fixedVertices.end());
    }
    if (!fixedVertices.empty() && (fixedVertices.front() < 0 || fixedVertices.back() >= numSimulationVertices)) {
      throwConfigError("Fixed vertex file " + filename + " has vertex IDs outside [0, " +
        std::to_string(numSimulationVertices) + ").");
    }

    ES::VXd tgtVertexPositions(fixedVertices.size() * 3);
    ES::VXd tgtVertexRests(fixedVertices.size() * 3);
    const ES::V3d movementVec(movement[0], movement[1], movement[2]);
    for (int vi = 0; vi < static_cast<int>(fixedVertices.size()); ++vi) {
      tgtVertexPositions.segment<3>(vi * 3) =
        simulationRestPosition.segment<3>(fixedVertices[vi] * 3) + movementVec;
      tgtVertexRests.segment<3>(vi * 3) =
        simulationRestPosition.segment<3>(fixedVertices[vi] * 3);
    }

    auto pullingEnergy = std::make_shared<ConstraintPotentialEnergies::MultipleVertexPulling>(
      K, simulationRestPosition.data(), static_cast<int>(fixedVertices.size()), fixedVertices.data(), tgtVertexPositions.data(), nullptr, 1);
    pullingEnergy->setCoeff(attachmentCoeff);
    pullingEnergies.push_back(pullingEnergy);
    pullingTargets.push_back(tgtVertexPositions);
    pullingTargetRests.push_back(tgtVertexRests);
  }
}

SolidDeformationModel::DeformationModelElasticMaterial parseVolumeElasticMaterial(const pgo::ConfigFileJSON &jconfig)
{
  const std::string material = jconfig.getString("elastic-material");
  if (material == "stable-neo")
    return SolidDeformationModel::DeformationModelElasticMaterial::STABLE_NEO;
  if (material == "stvk-vol")
    return SolidDeformationModel::DeformationModelElasticMaterial::STVK_VOL;
  if (material == "koiter-stvk") {
    throwConfigError(
      "runIPCSim phase1D tet/cubic only supports `elastic-material = stable-neo` or `stvk-vol`; `koiter-stvk` is shell-only.");
  }

  throwConfigError(
    "runIPCSim phase1D tet/cubic only supports `elastic-material = stable-neo` or `stvk-vol`.");
}

bool parseEnableMaterialMaxStep(const pgo::ConfigFileJSON &jconfig)
{
  return jconfig.exist("enable-material-max-step")
    ? jconfig.getValue<bool>("enable-material-max-step", 1)
    : true;
}

struct ParsedFloorConfig
{
  bool useFloor = false;
  FloorPenaltyParameters params;
};

FloorAxis parseFloorAxis(const std::string &axis)
{
  if (axis == "x")
    return FloorAxis::X;
  if (axis == "y")
    return FloorAxis::Y;
  if (axis == "z")
    return FloorAxis::Z;
  throwConfigError("`floor-axis` must be one of: x, y, z.");
}

const char *floorAxisToString(FloorAxis axis)
{
  switch (axis) {
    case FloorAxis::X:
      return "x";
    case FloorAxis::Y:
      return "y";
    case FloorAxis::Z:
      return "z";
    default:
      return "invalid";
  }
}

ParsedFloorConfig parseFloorConfig(const pgo::ConfigFileJSON &jconfig)
{
  ParsedFloorConfig floorConfig;
  floorConfig.useFloor = jconfig.exist("use-floor")
    ? jconfig.getValue<bool>("use-floor", 1)
    : false;

  if (!floorConfig.useFloor) {
    if (jconfig.exist("floor-axis") || jconfig.exist("floor-height") || jconfig.exist("floor-kappa")) {
      SPDLOG_LOGGER_INFO(Logging::lgr(),
        "runIPCSim floor config ignored because `use-floor=false`.");
    }
    return floorConfig;
  }

  if (!jconfig.exist("floor-axis"))
    throwConfigError("Missing required field `floor-axis` when `use-floor=true`.");
  if (!jconfig.exist("floor-height"))
    throwConfigError("Missing required field `floor-height` when `use-floor=true`.");
  if (!jconfig.exist("floor-kappa"))
    throwConfigError("Missing required field `floor-kappa` when `use-floor=true`.");

  floorConfig.params.floorAxis = parseFloorAxis(jconfig.getString("floor-axis", 1));
  floorConfig.params.floorHeight = jconfig.getDouble("floor-height", 1);
  floorConfig.params.floorKappa = jconfig.getDouble("floor-kappa", 1);
  if (!std::isfinite(floorConfig.params.floorHeight))
    throwConfigError("`floor-height` must be finite.");
  if (!std::isfinite(floorConfig.params.floorKappa))
    throwConfigError("`floor-kappa` must be finite.");

  return floorConfig;
}
}  // namespace

IpcSimulationContext buildShellIpcSimulation(const pgo::ConfigFileJSON &jconfig)
{
  validateZeroInitialDisplacement(jconfig);
  rejectIfPresent(jconfig, "external-objects", "external contact is out of scope for phase1D.");

  if (jconfig.exist("tet-mesh") || jconfig.exist("cubic-mesh")) {
    throwConfigError("runIPCSim phase1D shell setup cannot consume tet/cubic mesh inputs.");
  }
  if (!jconfig.exist("fixed-vertices"))
    throwConfigError("Missing required field `fixed-vertices`.");

  const double scale = parseScale(jconfig);

  const std::string material = jconfig.getString("elastic-material");
  if (material != "koiter-stvk")
    throwConfigError("runIPCSim phase1D shell path only supports `elastic-material = koiter-stvk`.");

  const std::string surfaceMeshFilename = jconfig.getResolvedPath("surface-mesh", 1);

  pgo::Mesh::TriMeshGeo surfaceMesh;
  ES::VXd surfaceRestPositions;
  loadSurfaceMeshAndRestPositions(surfaceMeshFilename, scale, surfaceMesh, surfaceRestPositions);
  const pgo::Mesh::BoundingBox surfaceBox(surfaceMesh.positions());
  const bool ipcHeuristic = jconfig.exist("ipc-heuristic") ? jconfig.getValue<bool>("ipc-heuristic", 1) : false;
  const bool enableMaterialMaxStep = parseEnableMaterialMaxStep(jconfig);
  const Contact::CIPC::SurfaceIPCCore::Parameters ipcParams = makeShellIPCParams(jconfig, surfaceBox);
  const ParsedFloorConfig floorConfig = parseFloorConfig(jconfig);

  std::cout << "runIPCSim phase1D shell IPC parameters: "
            << "ipc-heuristic=" << (ipcHeuristic ? "true" : "false") << ", "
            << "source=" << (ipcHeuristic ? "heuristic" : "config") << ", "
            << "enable-material-max-step=" << (enableMaterialMaxStep ? "true" : "false") << ", "
            << "ipc-dhat=" << ipcParams.dhat << ", "
            << "ipc-kappa=" << ipcParams.kappa << ", "
            << "eps_ee=" << ipcParams.eps_ee << ", "
            << "slackness=" << ipcParams.slackness << ", "
            << "use-floor=" << (floorConfig.useFloor ? "true" : "false");
  if (floorConfig.useFloor) {
    std::cout << ", floor-axis=" << floorAxisToString(floorConfig.params.floorAxis)
              << ", floor-height=" << floorConfig.params.floorHeight
              << ", floor-kappa=" << floorConfig.params.floorKappa;
  }
  std::cout << std::endl;

  SolidDeformationModel::SimulationMeshENuhMaterial matParam(10000, 0.4, 0.001);
  std::shared_ptr<SolidDeformationModel::SimulationMesh> simMesh(
    SolidDeformationModel::loadShellMesh(surfaceMesh, &matParam));
  std::shared_ptr<SolidDeformationModel::DeformationModelManager> dmm =
    std::make_shared<SolidDeformationModel::DeformationModelManager>();

  dmm->setMesh(simMesh.get(), nullptr, nullptr);
  dmm->init(pgo::SolidDeformationModel::DeformationModelPlasticMaterial::SHELL_FF_DOF0,
    pgo::SolidDeformationModel::DeformationModelElasticMaterial::KOITER_STVK);
  dmm->setEnforceSPD(1);

  std::vector<double> elementWeights(simMesh->getNumElements(), 1.0);
  std::shared_ptr<SolidDeformationModel::DeformationModelAssembler> assembler =
    std::make_shared<SolidDeformationModel::DeformationModelAssembler>(dmm, elementWeights.data());

  const int n = simMesh->getNumVertices();
  const int n3 = n * 3;
  const int nele = simMesh->getNumElements();
  constexpr double kShellYoungsModulus = 1000000.0;
  constexpr double kShellThickness = 3e-3;

  ES::VXd elasticParams(5 * nele);
  for (int ei = 0; ei < nele; ++ei) {
    const double E_bend = kShellYoungsModulus;
    const double nu = 0.4;

    elasticParams[ei * 5 + 0] = kShellYoungsModulus;
    elasticParams[ei * 5 + 1] = nu;
    elasticParams[ei * 5 + 2] = E_bend;
    elasticParams[ei * 5 + 3] = nu;
    elasticParams[ei * 5 + 4] = kShellThickness;
  }

  ES::VXd simulationRestPosition(n3);
  for (int vi = 0; vi < n; ++vi) {
    double p[3];
    simMesh->getVertex(vi, p);
    simulationRestPosition.segment<3>(vi * 3) = ES::V3d(p[0], p[1], p[2]);
  }

  std::shared_ptr<SolidDeformationModel::DeformationModelEnergy> elasticEnergy =
    std::make_shared<SolidDeformationModel::DeformationModelEnergy>(assembler, &simulationRestPosition, 0);
  elasticEnergy->setEnableMaterialMaxStep(enableMaterialMaxStep);
  elasticEnergy->setElasticParams(elasticParams);

  ES::VXd zero = ES::VXd::Zero(n3);
  ES::SpMatD K;
  elasticEnergy->createHessian(K);
  elasticEnergy->hessian(zero, K);

  std::vector<std::string> fixedVertexFilenames;
  for (const auto &fv : jconfig.handle()["fixed-vertices"]) {
    const std::string entryLabel = "fixed-vertices[" + std::to_string(fixedVertexFilenames.size()) + "]";
    fixedVertexFilenames.push_back(jconfig.resolvePath(requireEntryField(fv, "filename", entryLabel).get<std::string>()));
  }

  std::vector<std::shared_ptr<ConstraintPotentialEnergies::MultipleVertexPulling>> pullingEnergies;
  std::vector<ES::VXd> pullingTargets;
  std::vector<ES::VXd> pullingTargetRests;
  buildPullingConstraints(jconfig, fixedVertexFilenames, simulationRestPosition, K, pullingEnergies, pullingTargets, pullingTargetRests);

  ES::SpMatD M;
  libiglInterface::computeMassMatrix(surfaceMesh, M, 1, 1);
  M *= 100;

  ES::MXd V;
  ES::MXi F;
  Mesh::triMeshGeoToMatrices(surfaceMesh, V, F);
  const ES::SpMatD W = makeIdentityEmbedding(n3);

  IpcSimulationContext context;
  context.M = std::move(M);
  context.simulationRestPosition = std::move(simulationRestPosition);
  context.surfaceRestPositions = std::move(surfaceRestPositions);
  context.surfaceFromSimulationDispMap = W;
  context.simulationMeshOwner = simMesh;
  context.deformationModelManagerOwner = dmm;
  context.deformationModelAssemblerOwner = assembler;
  context.elasticEnergy = elasticEnergy;
  context.pullingEnergies = std::move(pullingEnergies);
  context.pullingTargets = std::move(pullingTargets);
  context.pullingTargetRests = std::move(pullingTargetRests);
  context.surfaceMesh = std::move(surfaceMesh);
  context.collisionHandler =
    std::make_shared<Contact::CIPC::EmbeddedSurfaceIPCPotentialEnergy>(V, F, context.surfaceFromSimulationDispMap, ipcParams);
  if (floorConfig.useFloor) {
    context.extraGeneralImplicitForceModels.push_back(
      std::make_shared<Contact::CIPC::EmbeddedSurfaceFloorPotentialEnergy>(V, context.surfaceFromSimulationDispMap, floorConfig.params));
  }
  return context;
}

IpcSimulationContext buildVolumeIpcSimulation(const pgo::ConfigFileJSON &jconfig)
{
  validateZeroInitialDisplacement(jconfig);
  rejectIfPresent(jconfig, "external-objects", "external contact is out of scope for phase1D.");

  if (!jconfig.exist("fixed-vertices"))
    throwConfigError("Missing required field `fixed-vertices`.");

  const double scale = parseScale(jconfig);
  const Contact::CIPC::SurfaceIPCCore::Parameters ipcParams = makeVolumeIPCParams(jconfig);
  const SolidDeformationModel::DeformationModelElasticMaterial elasticMat = parseVolumeElasticMaterial(jconfig);
  const bool enableMaterialMaxStep = parseEnableMaterialMaxStep(jconfig);
  const ParsedFloorConfig floorConfig = parseFloorConfig(jconfig);

  std::cout << "runIPCSim phase1D volume IPC parameters: "
            << "ipc-heuristic=false, "
            << "source=config, "
            << "enable-material-max-step=" << (enableMaterialMaxStep ? "true" : "false") << ", "
            << "ipc-dhat=" << ipcParams.dhat << ", "
            << "ipc-kappa=" << ipcParams.kappa << ", "
            << "eps_ee=" << ipcParams.eps_ee << ", "
            << "slackness=" << ipcParams.slackness << ", "
            << "use-floor=" << (floorConfig.useFloor ? "true" : "false");
  if (floorConfig.useFloor) {
    std::cout << ", floor-axis=" << floorAxisToString(floorConfig.params.floorAxis)
              << ", floor-height=" << floorConfig.params.floorHeight
              << ", floor-kappa=" << floorConfig.params.floorKappa;
  }
  std::cout << std::endl;

  const RunSim::ResolvedRunSimPaths resolvedPaths = RunSim::resolveRunSimPaths(jconfig);
  std::unique_ptr<VolumetricMeshes::VolumetricMesh> volumetricMesh =
    RunSim::loadValidatedVolumeMesh(RunSim::parseVolumeMeshInputConfig(jconfig), scale);

  pgo::Mesh::TriMeshGeo surfaceMesh;
  ES::VXd surfaceRestPositions;
  loadSurfaceMeshAndRestPositions(resolvedPaths.surfaceMeshFilename, scale, surfaceMesh, surfaceRestPositions);

  pgo::InterpolationCoordinates::BarycentricCoordinates bc(
    surfaceMesh.numVertices(), surfaceRestPositions.data(), volumetricMesh.get());
  ES::SpMatD W = snapCoincidentEmbedding(bc.generateInterpolationMatrix(), surfaceRestPositions, *volumetricMesh);
  if (W.rows() != surfaceMesh.numVertices() * 3)
    throwConfigError("runIPCSim phase1D volume setup produced an embedding matrix with unexpected row count.");
  if (W.cols() != volumetricMesh->getNumVertices() * 3)
    throwConfigError("runIPCSim phase1D volume setup produced an embedding matrix with unexpected column count.");
  if (W.nonZeros() <= 0)
    throwConfigError("runIPCSim phase1D volume setup produced an empty embedding matrix.");

  ES::SpMatD M;
  VolumetricMeshes::GenerateMassMatrix::computeMassMatrix(volumetricMesh.get(), M, true);

  RunSim::InitializedVolumetricSimulation initialized =
    RunSim::initializeVolumetricSimulation(*volumetricMesh, elasticMat,
      SolidDeformationModel::DeformationModelPlasticMaterial::VOLUMETRIC_DOF6,
      enableMaterialMaxStep);
  if (W.cols() != initialized.restPosition.size())
    throwConfigError("runIPCSim phase1D volume setup produced an embedding matrix incompatible with simulation DOFs.");

  ES::VXd zero = ES::VXd::Zero(initialized.restPosition.size());
  ES::SpMatD K;
  initialized.elasticEnergy->createHessian(K);
  initialized.elasticEnergy->hessian(zero, K);

  std::vector<std::shared_ptr<ConstraintPotentialEnergies::MultipleVertexPulling>> pullingEnergies;
  std::vector<ES::VXd> pullingTargets;
  std::vector<ES::VXd> pullingTargetRests;
  buildPullingConstraints(jconfig, resolvedPaths.fixedVertexFilenames, initialized.restPosition, K,
    pullingEnergies, pullingTargets, pullingTargetRests);

  ES::MXd V;
  ES::MXi F;
  Mesh::triMeshGeoToMatrices(surfaceMesh, V, F);

  IpcSimulationContext context;
  context.M = std::move(M);
  context.simulationRestPosition = std::move(initialized.restPosition);
  context.surfaceRestPositions = std::move(surfaceRestPositions);
  context.surfaceFromSimulationDispMap = std::move(W);
  context.simulationMeshOwner = initialized.simMesh;
  context.deformationModelManagerOwner = initialized.dmm;
  context.deformationModelAssemblerOwner = initialized.assembler;
  context.elasticEnergy = initialized.elasticEnergy;
  context.pullingEnergies = std::move(pullingEnergies);
  context.pullingTargets = std::move(pullingTargets);
  context.pullingTargetRests = std::move(pullingTargetRests);
  context.surfaceMesh = std::move(surfaceMesh);
  context.collisionHandler =
    std::make_shared<Contact::CIPC::EmbeddedSurfaceIPCPotentialEnergy>(V, F, context.surfaceFromSimulationDispMap, ipcParams);
  if (floorConfig.useFloor) {
    context.extraGeneralImplicitForceModels.push_back(
      std::make_shared<Contact::CIPC::EmbeddedSurfaceFloorPotentialEnergy>(V, context.surfaceFromSimulationDispMap, floorConfig.params));
  }
  return context;
}
}  // namespace pgo::RunIPCSim
