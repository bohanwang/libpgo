#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "barycentricCoordinates.h"
#include "configFileJSON.h"
#include "cubicMeshDeformationModel.h"
#include "cubicMesh.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "deformationModelManager.h"
#include "generateMassMatrix.h"
#include "pgoLogging.h"
#include "runSimCliLogging.h"
#include "runSimFEMSetup.h"
#include "runSimStateIO.h"
#include "runSimVolumeMeshIO.h"
#include "simulationMesh.h"
#include "tetMesh.h"
#include "triangleMeshExternalContactHandler.h"
#include "triangleMeshSelfContactHandler.h"
#include "triMeshGeo.h"
#include "volumetricMesh.h"

#include <array>
#include <chrono>
#include <filesystem>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#ifndef _WIN32
#  include <sys/wait.h>
#endif

namespace
{
namespace ES = pgo::EigenSupport;
namespace fs = std::filesystem;
using pgo::RunSim::VolumeMeshInputConfig;
using pgo::RunSim::ResolvedRunSimPaths;
using pgo::VolumetricMeshes::VolumetricMesh;
using pgo::SolidDeformationModel::CubicMeshDeformationModel;
using pgo::SolidDeformationModel::SimulationMeshType;

constexpr const char *kTetBoxVegPath = LIBPGO_TEST_TET_BOX_VEG;
constexpr const char *kTetBoxObjPath = LIBPGO_TEST_TET_BOX_OBJ;
constexpr const char *kCubicBoxVegPath = LIBPGO_TEST_CUBIC_BOX_VEG;
constexpr const char *kCubicBoxObjPath = LIBPGO_TEST_CUBIC_BOX_OBJ;
constexpr const char *kShellJsonPath = LIBPGO_TEST_SHELL_JSON;

std::string quotePath(const fs::path &path)
{
  // Forward slashes are accepted by Windows command-line tools and do not
  // become accidental escape sequences when this helper is used in JSON.
  return "\"" + path.generic_string() + "\"";
}

std::string shellExecutable(const fs::path &path)
{
#ifdef _WIN32
  return "call " + quotePath(path);
#else
  return quotePath(path);
#endif
}

int runCommand(const std::string &command)
{
  return std::system(command.c_str());
}

// Exit code of a runCommand() result, or -1 when the process did not exit
// normally (for example when it was killed by a signal such as SIGSEGV).
int exitCodeOf(int commandStatus)
{
#ifdef _WIN32
  return commandStatus;
#else
  if (commandStatus == -1 || !WIFEXITED(commandStatus))
    return -1;
  return WEXITSTATUS(commandStatus);
#endif
}

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto base = fs::temp_directory_path();
    for (int attempt = 0; attempt < 32; ++attempt) {
      const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
      path_ = base / ("libpgo-runSim-gtest-" + std::to_string(stamp) + "-" + std::to_string(std::rand()) + "-" + std::to_string(attempt));

      std::error_code ec;
      if (fs::create_directories(path_, ec))
        return;
    }

    throw std::runtime_error("Failed to create a unique temporary directory");
  }

  ~ScopedTempDir()
  {
    std::error_code ec;
    fs::remove_all(path_, ec);
  }

  const fs::path &path() const { return path_; }

private:
  fs::path path_;
};

void writeTextFile(const fs::path &path, const std::string &contents)
{
  fs::create_directories(path.parent_path());
  std::ofstream out(path);
  ASSERT_TRUE(out.is_open());
  out << contents;
}

std::string readTextFile(const fs::path &path)
{
  std::ifstream in(path);
  EXPECT_TRUE(in.is_open()) << path;
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

fs::path tetExampleDir()
{
  return fs::path(kTetBoxVegPath).parent_path();
}

fs::path cubicExampleDir()
{
  return fs::path(kCubicBoxVegPath).parent_path();
}

std::string tetConfigPath()
{
  return (tetExampleDir() / "box.json").string();
}

std::string cubicConfigPath()
{
  return (cubicExampleDir() / "box.json").string();
}

fs::path shellExampleDir()
{
  return fs::path(kShellJsonPath).parent_path();
}

fs::path runShellSimBinaryPath()
{
  if (std::string(PGO_TEST_RUN_SHELL_SIM_BIN).empty())
    return {};

  return fs::path(PGO_TEST_RUN_SHELL_SIM_BIN);
}

fs::path runSimBinaryPath()
{
#ifdef PGO_TEST_RUN_SIM_BIN
  return fs::path(PGO_TEST_RUN_SIM_BIN);
#else
  return {};
#endif
}

// A dynamic runSim configuration on the tet box with the example floor as an
// external object; tests adjust the fields under test.
nlohmann::json makeRunSimBoxConfig(const fs::path &outputPath, int numTimesteps, double contactStiffness,
  const fs::path &fixedVertexFile = {}, const std::array<double, 3> &fixedMovement = { 0.0, 0.0, 0.0 })
{
  nlohmann::json config;
  config["tet-mesh"] = fs::path(kTetBoxVegPath).generic_string();
  config["surface-mesh"] = fs::path(kTetBoxObjPath).generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  if (!fixedVertexFile.empty()) {
    config["fixed-vertices"].push_back({ { "filename", fixedVertexFile.generic_string() },
      { "movement", fixedMovement }, { "coeff", 1e5 } });
  }
  config["external-objects"] = nlohmann::json::array({ { { "filename", (tetExampleDir().parent_path() / "bottom.obj").generic_string() },
    { "movement", { 0.0, 0.01, 0.0 } } } });
  config["g"] = { 0.0, -9.81, 0.0 };
  config["init-vel"] = { 0.0, 0.0, 0.0 };
  config["init-disp"] = { 0.0, 0.0, 0.0 };
  config["scale"] = 1.0;
  config["timestep"] = 0.001;
  config["num-timestep"] = numTimesteps;
  config["damping-params"] = { 0.0, 0.0 };
  config["sim-type"] = "dynamic";
  config["contact-stiffness"] = contactStiffness;
  config["contact-sample"] = 2;
  config["contact-friction-coeff"] = 0.0;
  config["contact-vel-eps"] = 1e-5;
  config["solver-eps"] = 1e-4;
  config["solver-max-iter"] = 10;
  config["elastic-material"] = "stable-neo";
  config["dump-interval"] = 1;
  config["output"] = outputPath.generic_string();
  return config;
}

int runSimWithConfig(const fs::path &binary, const fs::path &configPath, const nlohmann::json &config)
{
  writeTextFile(configPath, config.dump(2));
  return exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath)));
}

ES::MXd readState(const fs::path &statePath)
{
  ES::MXd state;
  EXPECT_TRUE(fs::exists(statePath)) << statePath;
  EXPECT_EQ(ES::readMatrix(statePath.string().c_str(), state), 0) << statePath;
  return state;
}

void expectFiniteState(const fs::path &statePath, Eigen::Index rows)
{
  const ES::MXd state = readState(statePath);
  EXPECT_EQ(state.rows(), rows);
  EXPECT_EQ(state.cols(), 3);
  EXPECT_TRUE(state.allFinite()) << statePath;
}

std::string makeShellSimConfig(const fs::path &surfaceMeshPath, const fs::path &fixedVerticesPath,
  const fs::path &outputDir, int numTimesteps, int dumpInterval, double contactStiffness = 0.0)
{
  std::ostringstream json;
  json << "{\n"
       << "  \"surface-mesh\": " << quotePath(surfaceMeshPath) << ",\n"
       << "  \"fixed-vertices\": [\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(fixedVerticesPath) << ",\n"
       << "      \"movement\": [0, 0, 0],\n"
       << "      \"coeff\": 1e5\n"
       << "    }\n"
       << "  ],\n"
       << "  \"g\": [0, -9.81, 0],\n"
       << "  \"init-vel\": [0, 0, 0],\n"
       << "  \"init-disp\": [0, 0, 0],\n"
       << "  \"scale\": 1.0,\n"
       << "  \"timestep\": 0.001,\n"
       << "  \"num-timestep\": " << numTimesteps << ",\n"
       << "  \"damping-params\": [0, 0],\n"
       << "  \"sim-type\": \"dynamic\",\n"
       << "  \"contact-stiffness\": " << contactStiffness << ",\n"
       << "  \"contact-samples\": 1,\n"
       << "  \"contact-friction-coeff\": 0.0,\n"
       << "  \"contact-vel-eps\": 1e-5,\n"
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"koiter-stvk\",\n"
       << "  \"dump-interval\": " << dumpInterval << ",\n"
       << "  \"output\": " << quotePath(outputDir) << "\n"
       << "}";
  return json.str();
}

VolumeMeshInputConfig parseConfig(const char *key, const char *filename, const std::string &configFilename)
{
  pgo::ConfigFileJSON config;
  if (!config.open(configFilename.c_str())) {
    throw std::runtime_error("Failed to open test config: " + configFilename);
  }
  config.handle().erase("tet-mesh");
  config.handle().erase("cubic-mesh");
  config.handle()[key] = filename;
  return pgo::RunSim::parseVolumeMeshInputConfig(config);
}

void expectInvalidArgumentContaining(const std::function<void()> &fn, const std::string &needle)
{
  try {
    fn();
    FAIL() << "Expected std::invalid_argument";
  }
  catch (const std::invalid_argument &err) {
    EXPECT_NE(std::string(err.what()).find(needle), std::string::npos) << err.what();
  }
}

void expectScaledBoundingBox(const VolumetricMesh &referenceMesh, const VolumetricMesh &scaledMesh, double scale)
{
  const auto referenceBB = referenceMesh.getBoundingBox();
  const auto scaledBB = scaledMesh.getBoundingBox();
  for (int axis = 0; axis < 3; axis++) {
    EXPECT_DOUBLE_EQ(scaledBB.bmin()[axis], referenceBB.bmin()[axis] * scale);
    EXPECT_DOUBLE_EQ(scaledBB.bmax()[axis], referenceBB.bmax()[axis] * scale);
  }
}

ResolvedRunSimPaths resolvePaths(const pgo::ConfigFileJSON &config, const std::string &configFilename)
{
  (void)configFilename;
  return pgo::RunSim::resolveRunSimPaths(config);
}

void expectCommonPreprocessingWorks(const std::string &configFilename, const char *meshKey, const char *meshPath,
  const char *surfacePath, VolumetricMesh::elementType expectedType)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configFilename.c_str()));
  config.handle()[meshKey] = meshPath;
  config.handle()["surface-mesh"] = surfacePath;
  config.handle()["output"] = "ret-test";

  const VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);
  const ResolvedRunSimPaths paths = resolvePaths(config, configFilename);
  std::unique_ptr<VolumetricMesh> volumetricMesh = pgo::RunSim::loadValidatedVolumeMesh(meshConfig, 1.0);
  ASSERT_NE(volumetricMesh, nullptr);
  ASSERT_EQ(volumetricMesh->getElementType(), expectedType);

  pgo::Mesh::TriMeshGeo surfaceMesh;
  ASSERT_TRUE(surfaceMesh.load(paths.surfaceMeshFilename));

  ES::VXd surfaceRestPositions(surfaceMesh.numVertices() * 3);
  for (int vi = 0; vi < surfaceMesh.numVertices(); vi++) {
    surfaceRestPositions.segment<3>(vi * 3) = surfaceMesh.pos(vi);
  }

  pgo::InterpolationCoordinates::BarycentricCoordinates bc(
    surfaceMesh.numVertices(), surfaceRestPositions.data(), volumetricMesh.get());
  EXPECT_EQ(bc.getNumLocations(), surfaceMesh.numVertices());
  EXPECT_EQ(bc.getNumElementVertices(), expectedType == VolumetricMesh::TET ? 4 : 8);

  const ES::SpMatD W = bc.generateInterpolationMatrix();
  EXPECT_EQ(W.rows(), surfaceMesh.numVertices() * 3);
  EXPECT_EQ(W.cols(), volumetricMesh->getNumVertices() * 3);
  EXPECT_GT(W.nonZeros(), 0);

  ES::SpMatD M;
  pgo::VolumetricMeshes::GenerateMassMatrix::computeMassMatrix(volumetricMesh.get(), M, true);
  EXPECT_EQ(M.rows(), volumetricMesh->getNumVertices() * 3);
  EXPECT_EQ(M.cols(), volumetricMesh->getNumVertices() * 3);
  EXPECT_GT(M.nonZeros(), 0);
}

void expectAllFinite(const ES::VXd &v)
{
  for (Eigen::Index i = 0; i < v.size(); i++) {
    EXPECT_TRUE(std::isfinite(v[i])) << "Non-finite vector entry at " << i;
  }
}

void expectAllFinite(const ES::SpMatD &m)
{
  for (Eigen::Index i = 0; i < m.nonZeros(); i++) {
    EXPECT_TRUE(std::isfinite(m.valuePtr()[i])) << "Non-finite sparse entry at " << i;
  }
}

struct ContactEmbeddingTestInput
{
  std::unique_ptr<VolumetricMesh> volumetricMesh;
  pgo::Mesh::TriMeshGeo surfaceMesh;
  std::vector<int> embeddingVertexIndices;
  std::vector<double> embeddingWeights;
  ES::SpMatD expectedEmbeddingMatrix;
  int embeddingArity = 0;
  int nDOFs = 0;
};

ContactEmbeddingTestInput makeContactEmbeddingTestInput(
  const std::string &configFilename,
  VolumetricMesh::elementType expectedType)
{
  pgo::Logging::init();

  pgo::ConfigFileJSON config;
  if (!config.open(configFilename.c_str())) {
    throw std::runtime_error("Failed to open test config: " + configFilename);
  }

  const double scale = config.getDouble("scale", 1);
  const VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);

  ContactEmbeddingTestInput input;
  input.volumetricMesh = pgo::RunSim::loadValidatedVolumeMesh(meshConfig, scale);
  if (!input.volumetricMesh) {
    throw std::runtime_error("Failed to load volumetric mesh for contact embedding test.");
  }
  if (input.volumetricMesh->getElementType() != expectedType) {
    throw std::runtime_error("Unexpected volumetric mesh type in contact embedding test.");
  }

  const ResolvedRunSimPaths paths = resolvePaths(config, configFilename);
  if (!input.surfaceMesh.load(paths.surfaceMeshFilename)) {
    throw std::runtime_error("Failed to load surface mesh for contact embedding test.");
  }
  for (int vi = 0; vi < input.surfaceMesh.numVertices(); vi++) {
    input.surfaceMesh.pos(vi) *= scale;
  }

  ES::VXd surfaceRestPositions(input.surfaceMesh.numVertices() * 3);
  for (int vi = 0; vi < input.surfaceMesh.numVertices(); vi++) {
    surfaceRestPositions.segment<3>(vi * 3) = input.surfaceMesh.pos(vi);
  }

  pgo::InterpolationCoordinates::BarycentricCoordinates bc(
    input.surfaceMesh.numVertices(), surfaceRestPositions.data(), input.volumetricMesh.get());

  input.embeddingArity = bc.getNumElementVertices();
  input.embeddingVertexIndices = bc.getEmbeddingVertexIndices();
  input.embeddingWeights = bc.getEmbeddingWeights();
  input.expectedEmbeddingMatrix = bc.generateInterpolationMatrix();
  input.nDOFs = input.volumetricMesh->getNumVertices() * 3;

  return input;
}

void expectSparseMatrixNear(const ES::SpMatD &actual, const ES::SpMatD &expected, double tol = 1e-12)
{
  ASSERT_EQ(actual.rows(), expected.rows());
  ASSERT_EQ(actual.cols(), expected.cols());

  const ES::MXd actualDense(actual);
  const ES::MXd expectedDense(expected);
  const double maxDiff = (actualDense - expectedDense).cwiseAbs().maxCoeff();
  EXPECT_LE(maxDiff, tol);
}
}  // namespace

TEST(RunSimVolumeMeshIOGTest, AcceptsLegacyTetMeshKey)
{
  const VolumeMeshInputConfig config = parseConfig("tet-mesh", "box.veg", tetConfigPath());
  EXPECT_EQ(config.configKey, "tet-mesh");
  EXPECT_EQ(fs::path(config.meshFilename), fs::path(kTetBoxVegPath));
  EXPECT_EQ(config.expectedElementType, VolumetricMesh::TET);

  pgo::VolumetricMeshes::TetMesh referenceMesh(kTetBoxVegPath);
  std::unique_ptr<VolumetricMesh> scaledMesh = pgo::RunSim::loadValidatedVolumeMesh(config, 2.0);
  ASSERT_NE(scaledMesh, nullptr);
  EXPECT_EQ(scaledMesh->getElementType(), VolumetricMesh::TET);
  expectScaledBoundingBox(referenceMesh, *scaledMesh, 2.0);
}

TEST(RunSimVolumeMeshIOGTest, AcceptsCubicMeshKey)
{
  const VolumeMeshInputConfig config = parseConfig("cubic-mesh", "box.veg", cubicConfigPath());
  EXPECT_EQ(config.configKey, "cubic-mesh");
  EXPECT_EQ(fs::path(config.meshFilename), fs::path(kCubicBoxVegPath));
  EXPECT_EQ(config.expectedElementType, VolumetricMesh::CUBIC);

  pgo::VolumetricMeshes::CubicMesh referenceMesh(kCubicBoxVegPath);
  std::unique_ptr<VolumetricMesh> scaledMesh = pgo::RunSim::loadValidatedVolumeMesh(config, 2.0);
  ASSERT_NE(scaledMesh, nullptr);
  EXPECT_EQ(scaledMesh->getElementType(), VolumetricMesh::CUBIC);
  expectScaledBoundingBox(referenceMesh, *scaledMesh, 2.0);
}

TEST(RunSimVolumeMeshIOGTest, RejectsMissingVolumeMeshKey)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));
  config.handle().erase("tet-mesh");
  config.handle().erase("cubic-mesh");
  expectInvalidArgumentContaining(
    [&]() { (void)pgo::RunSim::parseVolumeMeshInputConfig(config); },
    "exactly one");
}

TEST(RunSimVolumeMeshIOGTest, RejectsDuplicateVolumeMeshKeys)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));
  config.handle()["tet-mesh"] = kTetBoxVegPath;
  config.handle()["cubic-mesh"] = kCubicBoxVegPath;

  expectInvalidArgumentContaining(
    [&]() { (void)pgo::RunSim::parseVolumeMeshInputConfig(config); },
    "exactly one");
}

TEST(RunSimVolumeMeshIOGTest, RejectsTetFileBoundToCubicKey)
{
  const VolumeMeshInputConfig config = parseConfig("cubic-mesh", "box.veg", tetConfigPath());
  expectInvalidArgumentContaining(
    [&]() { (void)pgo::RunSim::loadValidatedVolumeMesh(config, 1.0); },
    "expects a cubic volumetric mesh");
}

TEST(RunSimVolumeMeshIOGTest, RejectsAMissingBinaryMeshFile)
{
  // A .vegb that cannot be opened is an error the caller reports, not a
  // silent exit with status 0.
  VolumeMeshInputConfig config = parseConfig("tet-mesh", "box.veg", tetConfigPath());
  config.meshFilename = (fs::temp_directory_path() / "no-such-mesh-for-runSim-gtest.vegb").string();
  expectInvalidArgumentContaining(
    [&]() { (void)pgo::RunSim::loadValidatedVolumeMesh(config, 1.0); },
    "Failed to determine volumetric mesh type");
}

TEST(RunSimVolumeMeshIOGTest, RejectsFixedVertexAndExternalObjectEntriesWithoutAFilename)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));
  config.handle()["fixed-vertices"] = nlohmann::json::array({ { { "movement", { 0.0, 0.0, 0.0 } }, { "coeff", 1.0 } } });
  expectInvalidArgumentContaining([&]() { (void)pgo::RunSim::resolveRunSimPaths(config); }, "fixed-vertices");

  config.handle()["fixed-vertices"] = nlohmann::json::array();
  config.handle()["external-objects"] = nlohmann::json::array({ { { "filename", 3 }, { "movement", { 0.0, 0.0, 0.0 } } } });
  expectInvalidArgumentContaining([&]() { (void)pgo::RunSim::resolveRunSimPaths(config); }, "external-objects");
}

TEST(RunSimVolumeMeshIOGTest, RejectsCubicFileBoundToTetKey)
{
  const VolumeMeshInputConfig config = parseConfig("tet-mesh", "box.veg", cubicConfigPath());
  expectInvalidArgumentContaining(
    [&]() { (void)pgo::RunSim::loadValidatedVolumeMesh(config, 1.0); },
    "expects a tet volumetric mesh");
}

TEST(RunSimVolumeMeshIOGTest, ResolvesCubicExamplePathsAgainstConfigDirectory)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(cubicConfigPath().c_str()));
  config.handle()["cubic-mesh"] = "box.veg";
  config.handle()["surface-mesh"] = "box.obj";
  config.handle()["output"] = "ret-cubic-box";
  config.handle()["fixed-vertices"] = nlohmann::json::array({ { { "filename", "fixed.txt" }, { "movement", { 0.0, 0.0, 0.0 } }, { "coeff", 1.0 } } });
  config.handle()["external-objects"] = nlohmann::json::array({ { { "filename", "../bottom.obj" }, { "movement", { 0.0, 0.0, 0.0 } } } });

  const ResolvedRunSimPaths paths = resolvePaths(config, cubicConfigPath());
  EXPECT_EQ(fs::path(paths.surfaceMeshFilename), fs::path(kCubicBoxObjPath));
  EXPECT_EQ(fs::path(paths.outputPath), cubicExampleDir() / "ret-cubic-box");
  ASSERT_EQ(paths.fixedVertexFilenames.size(), 1u);
  EXPECT_EQ(fs::path(paths.fixedVertexFilenames[0]), cubicExampleDir() / "fixed.txt");
  ASSERT_EQ(paths.externalObjectFilenames.size(), 1u);
  EXPECT_EQ(fs::path(paths.externalObjectFilenames[0]), (cubicExampleDir() / "../bottom.obj").lexically_normal());
}

TEST(RunSimVolumeMeshIOGTest, ResolvesLegacyTetExamplePathsAgainstConfigDirectory)
{
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));
  config.handle()["tet-mesh"] = "box.veg";
  config.handle()["surface-mesh"] = "box.obj";
  config.handle()["output"] = "ret-box";
  config.handle()["external-objects"] = nlohmann::json::array({ { { "filename", "../bottom.obj" }, { "movement", { 0.0, 0.0, 0.0 } } } });

  const ResolvedRunSimPaths paths = resolvePaths(config, tetConfigPath());
  EXPECT_EQ(fs::path(paths.surfaceMeshFilename), fs::path(kTetBoxObjPath));
  EXPECT_EQ(fs::path(paths.outputPath), tetExampleDir() / "ret-box");
  ASSERT_EQ(paths.externalObjectFilenames.size(), 1u);
  EXPECT_EQ(fs::path(paths.externalObjectFilenames[0]), (tetExampleDir() / "../bottom.obj").lexically_normal());
}

TEST(RunSimCliLoggingGTest, DerivesDefaultLogPathFromConfigPath)
{
  const fs::path logPath = pgo::RunSim::deriveDefaultLogPathFromConfig(cubicExampleDir() / "bunny.json");
  EXPECT_EQ(logPath, cubicExampleDir() / "bunny.log");
}

TEST(RunSimCliLoggingGTest, RedirectsStdoutAndStderrToLogFile)
{
  const fs::path tempDir = fs::temp_directory_path() / "libpgo_runSim_cli_logging_gtest";
  fs::remove_all(tempDir);
  fs::create_directories(tempDir);

  const fs::path logPath = tempDir / "runSim.log";
  {
    pgo::RunSim::ScopedRunSimCliLogRedirect redirect(logPath.string());
    std::cout << "stdout redirect check" << std::endl;
    std::cerr << "stderr redirect check" << std::endl;
  }

  std::ifstream in(logPath);
  ASSERT_TRUE(in.is_open());
  const std::string contents((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  EXPECT_NE(contents.find("stdout redirect check"), std::string::npos);
  EXPECT_NE(contents.find("stderr redirect check"), std::string::npos);

  std::cout << "stdout restored check" << std::endl;
  std::cerr << "stderr restored check" << std::endl;

  std::ifstream after(logPath);
  ASSERT_TRUE(after.is_open());
  const std::string afterContents((std::istreambuf_iterator<char>(after)), std::istreambuf_iterator<char>());
  EXPECT_EQ(afterContents.find("stdout restored check"), std::string::npos);
  EXPECT_EQ(afterContents.find("stderr restored check"), std::string::npos);
}

TEST(RunShellSimCliLoggingGTest, LogFlagWritesCliOutputNextToConfig)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-log-test.json";
  const fs::path logPath = tempDir.path() / "shell-log-test.log";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path surfaceMeshPath = shellExampleDir() / "shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";

  writeTextFile(configPath, makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 0, 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  std::ifstream in(logPath);
  ASSERT_TRUE(in.is_open());
  const std::string contents((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  EXPECT_NE(contents.find("restart-from-u=false"), std::string::npos);
}

TEST(RunSimStateIOGTest, SaveStateFileWritesAndReplacesTheTarget)
{
  ScopedTempDir tempDir;
  const fs::path target = tempDir.path() / "deform0000.u";
  const fs::path temporary = tempDir.path() / "deform0000.u.tmp";

  const ES::MXd first = ES::MXd::Random(12, 3);
  pgo::RunSim::saveStateFile(target, first);
  EXPECT_EQ(readState(target), first);
  EXPECT_FALSE(fs::exists(temporary));

  // A temporary file left by a killed run does not get in the way.
  writeTextFile(temporary, "partial");
  const ES::MXd second = ES::MXd::Random(12, 3);
  pgo::RunSim::saveStateFile(target, second);
  EXPECT_EQ(readState(target), second);
  EXPECT_FALSE(fs::exists(temporary));

  EXPECT_THROW(pgo::RunSim::saveStateFile(tempDir.path() / "missing" / "deform0000.u", first), std::runtime_error);
  EXPECT_FALSE(fs::exists(tempDir.path() / "missing"));
}

TEST(RunSimStateIOGTest, InterruptedOrFailedWritesLeaveThePreviousTargetIntact)
{
  ScopedTempDir tempDir;
  const fs::path target = tempDir.path() / "deform0003.u";
  const ES::MXd previous = ES::MXd::Random(9, 3);
  pgo::RunSim::saveStateFile(target, previous);

  // While the new data is being written, the target still holds the complete
  // previous state: a run killed at this point leaves it readable.
  const auto writePartially = [&](const fs::path &temporaryPath) {
    EXPECT_NE(temporaryPath, target);
    EXPECT_EQ(temporaryPath.parent_path(), target.parent_path());
    std::ofstream out(temporaryPath, std::ios::binary);
    out << "trunc";
    out.close();
    EXPECT_EQ(readState(target), previous);
    return false;
  };
  EXPECT_THROW(pgo::RunSim::writeFileAtomically(target, writePartially), std::runtime_error);
  EXPECT_EQ(readState(target), previous);
  EXPECT_FALSE(fs::exists(tempDir.path() / "deform0003.u.tmp"));

  const auto writeAndThrow = [](const fs::path &temporaryPath) -> bool {
    std::ofstream(temporaryPath) << "trunc";
    throw std::logic_error("writer failed");
  };
  EXPECT_THROW(pgo::RunSim::writeFileAtomically(target, writeAndThrow), std::logic_error);
  EXPECT_EQ(readState(target), previous);
  EXPECT_FALSE(fs::exists(tempDir.path() / "deform0003.u.tmp"));
}

TEST(RunSimCliLoggingGTest, ResolveConfiguredLogLevelDefaultsToInfo)
{
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "loglevel-default.json";
  writeTextFile(configPath, "{\n  \"output\": \"ret\"\n}\n");

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  EXPECT_EQ(pgo::RunSim::resolveConfiguredLogLevel(config), spdlog::level::info);
}

TEST(RunSimCliLoggingGTest, ResolveConfiguredLogLevelParsesTraceAndWarn)
{
  ScopedTempDir tempDir;
  const fs::path traceConfigPath = tempDir.path() / "loglevel-trace.json";
  writeTextFile(traceConfigPath, "{\n  \"loglevel\": \"trace\",\n  \"output\": \"ret\"\n}\n");

  pgo::ConfigFileJSON traceConfig;
  ASSERT_TRUE(traceConfig.open(traceConfigPath.string().c_str()));
  EXPECT_EQ(pgo::RunSim::resolveConfiguredLogLevel(traceConfig), spdlog::level::trace);

  const fs::path warnConfigPath = tempDir.path() / "loglevel-warn.json";
  writeTextFile(warnConfigPath, "{\n  \"loglevel\": \"warn\",\n  \"output\": \"ret\"\n}\n");

  pgo::ConfigFileJSON warnConfig;
  ASSERT_TRUE(warnConfig.open(warnConfigPath.string().c_str()));
  EXPECT_EQ(pgo::RunSim::resolveConfiguredLogLevel(warnConfig), spdlog::level::warn);
}

TEST(RunShellSimCliLoggingGTest, DeformStateIsWrittenEveryTimestep)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-deform-every-step.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path surfaceMeshPath = shellExampleDir() / "shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";

  writeTextFile(configPath, makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 2, 10));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(outputDir / "deform0000.u"));
  EXPECT_TRUE(fs::exists(outputDir / "deform0001.u"));
  EXPECT_TRUE(fs::exists(outputDir / "ret0000.obj"));
  EXPECT_FALSE(fs::exists(outputDir / "ret0001.obj"));
}

TEST(RunSimVolumeMeshIOGTest, BuildsCommonPreprocessingForTetAndCubic)
{
  expectCommonPreprocessingWorks(tetConfigPath(), "tet-mesh", "box.veg", "box.obj", VolumetricMesh::TET);
  expectCommonPreprocessingWorks(cubicConfigPath(), "cubic-mesh", "box.veg", "box.obj", VolumetricMesh::CUBIC);
}

TEST(RunSimVolumeMeshIOGTest, InitializesCubicRuntimeMainPath)
{
  pgo::Logging::init();

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(cubicConfigPath().c_str()));

  const VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);
  std::unique_ptr<VolumetricMesh> volumetricMesh = pgo::RunSim::loadValidatedVolumeMesh(meshConfig, config.getDouble("scale", 1));
  ASSERT_NE(volumetricMesh, nullptr);
  ASSERT_EQ(volumetricMesh->getElementType(), VolumetricMesh::CUBIC);

  const auto initialized = pgo::RunSim::initializeVolumetricSimulation(
    *volumetricMesh, pgo::SolidDeformationModel::DeformationModelElasticMaterial::STABLE_NEO);

  ASSERT_NE(initialized.simMesh, nullptr);
  EXPECT_EQ(initialized.simMesh->getElementType(), SimulationMeshType::CUBIC);
  ASSERT_GT(initialized.simMesh->getNumElements(), 0);

  ASSERT_NE(initialized.dmm, nullptr);
  ASSERT_NE(initialized.assembler, nullptr);
  ASSERT_NE(initialized.elasticEnergy, nullptr);

  const auto *cubicFEM = dynamic_cast<const CubicMeshDeformationModel *>(initialized.dmm->getDeformationModel(0));
  ASSERT_NE(cubicFEM, nullptr);
  EXPECT_EQ(cubicFEM->getNumDOFs(), 24);

  EXPECT_EQ(initialized.assembler->getNumDOFs(), initialized.restPosition.size());
  EXPECT_EQ(initialized.plasticity.size(),
    initialized.simMesh->getNumElements() * initialized.dmm->getNumPlasticParameters());

  ES::VXd zero = ES::VXd::Zero(initialized.restPosition.size());
  ES::SpMatD hess;
  initialized.elasticEnergy->createHessian(hess);
  initialized.elasticEnergy->hessian(zero, hess);
  EXPECT_EQ(hess.rows(), initialized.restPosition.size());
  EXPECT_EQ(hess.cols(), initialized.restPosition.size());
  expectAllFinite(hess);

  ES::VXd grad = ES::VXd::Zero(initialized.assembler->getNumDOFs());
  initialized.assembler->computeGradient(initialized.restPosition.data(), initialized.plasticity.data(), nullptr, grad.data());
  EXPECT_EQ(grad.size(), initialized.assembler->getNumDOFs());
  expectAllFinite(grad);
}

TEST(RunSimVolumeMeshIOGTest, InitializeVolumetricSimulationCanDisableMaterialMaxStep)
{
  pgo::Logging::init();

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));

  const VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);
  std::unique_ptr<VolumetricMesh> volumetricMesh = pgo::RunSim::loadValidatedVolumeMesh(meshConfig, config.getDouble("scale", 1));
  ASSERT_NE(volumetricMesh, nullptr);

  const auto initialized = pgo::RunSim::initializeVolumetricSimulation(
    *volumetricMesh,
    pgo::SolidDeformationModel::DeformationModelElasticMaterial::STABLE_NEO,
    pgo::SolidDeformationModel::DeformationModelPlasticMaterial::VOLUMETRIC_DOF6,
    false);

  ASSERT_NE(initialized.elasticEnergy, nullptr);
  EXPECT_FALSE(initialized.elasticEnergy->isMaterialMaxStepEnabled());
}

TEST(RunSimVolumeMeshIOGTest, MaterialMaxStepIsOffUnlessTheConfigTurnsItOn)
{
  pgo::Logging::init();

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetConfigPath().c_str()));
  config.handle().erase("enable-material-max-step");
  EXPECT_FALSE(pgo::RunSim::parseEnableMaterialMaxStep(config));
  config.handle()["enable-material-max-step"] = false;
  EXPECT_FALSE(pgo::RunSim::parseEnableMaterialMaxStep(config));
  config.handle()["enable-material-max-step"] = true;
  EXPECT_TRUE(pgo::RunSim::parseEnableMaterialMaxStep(config));

  const VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);
  std::unique_ptr<VolumetricMesh> volumetricMesh = pgo::RunSim::loadValidatedVolumeMesh(meshConfig, config.getDouble("scale", 1));
  ASSERT_NE(volumetricMesh, nullptr);
  const auto initialized = pgo::RunSim::initializeVolumetricSimulation(
    *volumetricMesh, pgo::SolidDeformationModel::DeformationModelElasticMaterial::STABLE_NEO);
  ASSERT_NE(initialized.elasticEnergy, nullptr);
  EXPECT_FALSE(initialized.elasticEnergy->isMaterialMaxStepEnabled());
}

TEST(RunSimVolumeMeshIOGTest, TetExternalContactEmbeddingMatchesBarycentricInterpolation)
{
  const auto input = makeContactEmbeddingTestInput(tetConfigPath(), VolumetricMesh::TET);
  ASSERT_EQ(input.embeddingArity, 4);

  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;
  pgo::Contact::TriangleMeshExternalContactHandler handler(
    input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
    noExternalSurfaces, 1, &input.embeddingVertexIndices, &input.embeddingWeights);

  expectSparseMatrixNear(handler.getSampleEmbeddingMatrix(), input.expectedEmbeddingMatrix);
}

TEST(RunSimVolumeMeshIOGTest, TetSelfContactEmbeddingMatchesBarycentricInterpolation)
{
  const auto input = makeContactEmbeddingTestInput(tetConfigPath(), VolumetricMesh::TET);
  ASSERT_EQ(input.embeddingArity, 4);

  pgo::Contact::TriangleMeshSelfContactHandler handler(
    input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
    1, &input.embeddingVertexIndices, &input.embeddingWeights);

  expectSparseMatrixNear(handler.getSampleEmbeddingMatrix(), input.expectedEmbeddingMatrix);
}

TEST(RunSimVolumeMeshIOGTest, CubicExternalContactEmbeddingMatchesBarycentricInterpolation)
{
  const auto input = makeContactEmbeddingTestInput(cubicConfigPath(), VolumetricMesh::CUBIC);
  ASSERT_EQ(input.embeddingArity, 8);

  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;
  pgo::Contact::TriangleMeshExternalContactHandler handler(
    input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
    noExternalSurfaces, 1, &input.embeddingVertexIndices, &input.embeddingWeights);

  expectSparseMatrixNear(handler.getSampleEmbeddingMatrix(), input.expectedEmbeddingMatrix);
}

TEST(RunSimVolumeMeshIOGTest, CubicSelfContactEmbeddingMatchesBarycentricInterpolation)
{
  const auto input = makeContactEmbeddingTestInput(cubicConfigPath(), VolumetricMesh::CUBIC);
  ASSERT_EQ(input.embeddingArity, 8);

  pgo::Contact::TriangleMeshSelfContactHandler handler(
    input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
    1, &input.embeddingVertexIndices, &input.embeddingWeights);

  expectSparseMatrixNear(handler.getSampleEmbeddingMatrix(), input.expectedEmbeddingMatrix);
}

TEST(RunSimVolumeMeshIOGTest, ExternalContactRejectsMalformedEmbeddingArrays)
{
  auto input = makeContactEmbeddingTestInput(tetConfigPath(), VolumetricMesh::TET);
  ASSERT_FALSE(input.embeddingWeights.empty());
  input.embeddingWeights.pop_back();

  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;
  expectInvalidArgumentContaining([&]() {
    pgo::Contact::TriangleMeshExternalContactHandler handler(
      input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
      noExternalSurfaces, 1, &input.embeddingVertexIndices, &input.embeddingWeights);
  }, "embedding");
}

TEST(RunSimVolumeMeshIOGTest, SelfContactRejectsMalformedEmbeddingArrays)
{
  auto input = makeContactEmbeddingTestInput(tetConfigPath(), VolumetricMesh::TET);
  ASSERT_FALSE(input.embeddingWeights.empty());
  input.embeddingWeights.pop_back();

  expectInvalidArgumentContaining([&]() {
    pgo::Contact::TriangleMeshSelfContactHandler handler(
      input.surfaceMesh.positions(), input.surfaceMesh.triangles(), input.nDOFs,
      1, &input.embeddingVertexIndices, &input.embeddingWeights);
  }, "embedding");
}

TEST(RunShellSimCliGTest, MissingConfigExitsWithError)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path missingConfig = tempDir.path() / "does-not-exist.json";
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingConfig))), 1);
}

TEST(RunShellSimCliGTest, SingleTimestepRunWritesAFiniteState)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-one-step.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path surfaceMeshPath = shellExampleDir() / "shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";

  // One time step used to interpolate the attachment targets with 0 / 0.
  writeTextFile(configPath, makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 1, 1));
  ASSERT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 0);

  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load(surfaceMeshPath.string()));
  expectFiniteState(outputDir / "deform0000.u", mesh.numVertices() * 3);
  EXPECT_TRUE(fs::exists(outputDir / "ret0000.obj"));
}

TEST(RunShellSimCliGTest, InvalidRestartStateAndConfigEntriesAreRejected)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-invalid.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path surfaceMeshPath = shellExampleDir() / "shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";
  const std::string command = shellExecutable(binary) + " " + quotePath(configPath);

  // With restart-from-u, runShellSim resumes from the latest deformNNNN.u; one
  // with the wrong shape is an error instead of a state to continue from.
  nlohmann::json restartConfig = nlohmann::json::parse(makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 1, 1));
  restartConfig["restart-from-u"] = true;
  writeTextFile(configPath, restartConfig.dump(2));
  fs::create_directories(outputDir);
  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0000.u").string().c_str(), ES::MXd::Zero(2, 2).eval()), 0);
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);
  fs::remove_all(outputDir);

  nlohmann::json config = nlohmann::json::parse(makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 1, 1));
  config["fixed-vertices"][0].erase("coeff");
  writeTextFile(configPath, config.dump(2));
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);

  config = nlohmann::json::parse(makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 1, 0));
  writeTextFile(configPath, config.dump(2));
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);
}

// Like runSim, runShellSim resumes from saved frames only with
// restart-from-u=true; by default a rerun recomputes every frame.
TEST(RunShellSimCliGTest, FollowsRestartFromU)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-restart.json";
  const fs::path logPath = tempDir.path() / "shell-restart.log";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path surfaceMeshPath = shellExampleDir() / "shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";
  const std::string command = shellExecutable(binary) + " --log " + quotePath(configPath);

  nlohmann::json config = nlohmann::json::parse(makeShellSimConfig(surfaceMeshPath, fixedVerticesPath, outputDir, 2, 1));
  writeTextFile(configPath, config.dump(2));
  ASSERT_EQ(exitCodeOf(runCommand(command)), 0);
  const ES::MXd fresh = readState(outputDir / "deform0001.u");
  ASSERT_GT(fresh.rows(), 0);

  // Mark the saved frame 1 with a small rigid shift.
  ES::MXd marked = fresh;
  for (Eigen::Index row = 0; row < marked.rows(); row += 3)
    marked(row, 0) += 1e-3;
  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0001.u").string().c_str(), marked), 0);

  // A rerun of the same config recomputes frame 1 instead of skipping it.
  ASSERT_EQ(exitCodeOf(runCommand(command)), 0);
  EXPECT_LT((readState(outputDir / "deform0001.u") - fresh).cwiseAbs().maxCoeff(), 1e-9);
  EXPECT_EQ(readTextFile(logPath).find("Restarting from frame"), std::string::npos);

  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0001.u").string().c_str(), marked), 0);
  config["num-timestep"] = 3;
  config["restart-from-u"] = true;
  writeTextFile(configPath, config.dump(2));
  ASSERT_EQ(exitCodeOf(runCommand(command)), 0);
  EXPECT_NE(readTextFile(logPath).find("Restarting from frame 1"), std::string::npos);
  EXPECT_EQ(readState(outputDir / "deform0001.u"), marked);
  expectFiniteState(outputDir / "deform0002.u", fresh.rows());

  // restart-from-u only applies to dynamic runs.
  config["sim-type"] = "static";
  config["output"] = (tempDir.path() / "static" / "result.obj").generic_string();
  writeTextFile(configPath, config.dump(2));
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);
}

TEST(RunShellSimCliGTest, SelfIntersectingInitialSurfaceIsRejected)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-intersecting.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path meshPath = tempDir.path() / "folded-shell.obj";
  const fs::path fixedVerticesPath = shellExampleDir() / "shell-fixed.txt";

  // Slide the left half of the flat example sheet (x < 0) over the right half
  // and tilt it, so the halves pass through each other along y = 0.25.
  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((shellExampleDir() / "shell.obj").string()));
  for (int vi = 0; vi < mesh.numVertices(); vi++) {
    pgo::Vec3d &p = mesh.pos(vi);
    if (p[0] < 0.0)
      p += pgo::Vec3d(0.75, 0.0, (p[1] - 0.25) * 0.2);
  }
  ASSERT_TRUE(mesh.save(meshPath.string()));

  writeTextFile(configPath, makeShellSimConfig(meshPath, fixedVerticesPath, outputDir, 1, 1));
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
  EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
}

TEST(RunSimCliGTest, MissingConfigAndMalformedEntriesExitWithError)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path missingConfig = tempDir.path() / "does-not-exist.json";
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingConfig))), 1);

  const fs::path configPath = tempDir.path() / "box.json";
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  writeTextFile(fixedFile, "0\n");

  nlohmann::json missingCoeff = makeRunSimBoxConfig(tempDir.path() / "out", 1, 0.0, fixedFile);
  missingCoeff["fixed-vertices"][0].erase("coeff");
  EXPECT_EQ(runSimWithConfig(binary, configPath, missingCoeff), 1);

  writeTextFile(fixedFile, "0\n100000\n");
  EXPECT_EQ(runSimWithConfig(binary, configPath, makeRunSimBoxConfig(tempDir.path() / "out", 1, 0.0, fixedFile)), 1);

  nlohmann::json zeroDumpInterval = makeRunSimBoxConfig(tempDir.path() / "out", 1, 0.0);
  zeroDumpInterval["dump-interval"] = 0;
  EXPECT_EQ(runSimWithConfig(binary, configPath, zeroDumpInterval), 1);

  // The .veg parser reports a malformed material by throwing an int, which
  // used to terminate runSim instead of exiting with an error.
  const fs::path badMesh = tempDir.path() / "bad-material.veg";
  writeTextFile(badMesh, "*VERTICES\n4 3 0 0\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n*ELEMENTS\nTET\n1 4 0\n1 1 2 3 4\n"
                         "*MATERIAL m\nENU, 1000\n*REGION\nallElements, m\n");
  nlohmann::json badMaterial = makeRunSimBoxConfig(tempDir.path() / "out", 1, 0.0);
  badMaterial["tet-mesh"] = badMesh.generic_string();
  badMaterial["external-objects"] = nlohmann::json::array();
  EXPECT_EQ(runSimWithConfig(binary, configPath, badMaterial), 1);
}

TEST(RunSimCliGTest, NonPositiveTimestepIsRejected)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "out";
  // A zero timestep makes the inertia term 1/h^2 infinite; a negative one
  // runs backwards.
  for (double timestep : { 0.0, -1e-3 }) {
    SCOPED_TRACE(timestep);
    nlohmann::json config = makeRunSimBoxConfig(outputDir, 1, 0.0);
    config["timestep"] = timestep;
    EXPECT_EQ(runSimWithConfig(binary, tempDir.path() / "bad-timestep.json", config), 1);
    EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
  }
}

// A small square sheet starts 5 mm inside a ground box, with its normal facing
// up (along the box's top face normal) or down. The ground must push it up in
// both cases: it is open, so either side can touch the ground.
TEST(RunShellSimCliGTest, GroundPushesASheetOutWhicheverWayItFaces)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path groundPath = tempDir.path() / "ground.obj";
  writeTextFile(groundPath,
    "v -1 -1 -1\nv 1 -1 -1\nv -1 0 -1\nv 1 0 -1\nv -1 -1 1\nv 1 -1 1\nv -1 0 1\nv 1 0 1\n"
    "f 3 7 8\nf 3 8 4\nf 1 2 6\nf 1 6 5\nf 2 4 8\nf 2 8 6\nf 1 5 7\nf 1 7 3\nf 5 6 8\nf 5 8 7\nf 1 3 4\nf 1 4 2\n");

  for (bool faceUp : { true, false }) {
    SCOPED_TRACE(faceUp ? "normal facing up" : "normal facing down");
    const fs::path sheetPath = tempDir.path() / "sheet.obj";
    const fs::path configPath = tempDir.path() / "sheet.json";
    const fs::path outputDir = tempDir.path() / (faceUp ? "up" : "down");
    writeTextFile(sheetPath, std::string("v -0.1 -0.005 -0.1\nv 0.1 -0.005 -0.1\nv 0.1 -0.005 0.1\nv -0.1 -0.005 0.1\n") +
      (faceUp ? "f 1 3 2\nf 1 4 3\n" : "f 1 2 3\nf 1 3 4\n"));

    nlohmann::json config = nlohmann::json::parse(
      makeShellSimConfig(sheetPath, shellExampleDir() / "shell-fixed.txt", outputDir, 1, 1, 1e4));
    config["fixed-vertices"] = nlohmann::json::array();
    config["external-objects"] = { { { "filename", groundPath.generic_string() }, { "movement", { 0, 0, 0 } } } };
    writeTextFile(configPath, config.dump(2));
    ASSERT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 0);

    const ES::MXd state = readState(outputDir / "deform0000.u");
    ASSERT_EQ(state.rows(), 12);
    for (int vi = 0; vi < 4; vi++)
      EXPECT_GT(state(vi * 3 + 1, 0), 0.0) << "vertex " << vi;
  }
}

TEST(RunShellSimCliGTest, NonPositiveArealDensityIsRejected)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-bad-density.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  for (double density : { 0.0, -1.0 }) {
    SCOPED_TRACE(density);
    nlohmann::json config = nlohmann::json::parse(
      makeShellSimConfig(shellExampleDir() / "shell.obj", shellExampleDir() / "shell-fixed.txt", outputDir, 1, 1));
    config["shell-areal-density"] = density;
    writeTextFile(configPath, config.dump(2));
    EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
    EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
  }
}

TEST(RunShellSimCliGTest, NonPositiveTimestepIsRejected)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-bad-timestep.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  for (double timestep : { 0.0, -1e-3 }) {
    SCOPED_TRACE(timestep);
    nlohmann::json config = nlohmann::json::parse(
      makeShellSimConfig(shellExampleDir() / "shell.obj", shellExampleDir() / "shell-fixed.txt", outputDir, 1, 1));
    config["timestep"] = timestep;
    writeTextFile(configPath, config.dump(2));
    EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
    EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
  }
}

TEST(RunSimCliGTest, ExternalObjectsWithZeroContactStiffnessDoNotCrash)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "out";
  // contact-stiffness 0 disables the contact handler while the external object
  // (and its per-frame movement) stays in the config.
  ASSERT_EQ(runSimWithConfig(binary, tempDir.path() / "no-contact.json", makeRunSimBoxConfig(outputDir, 2, 0.0)), 0);

  pgo::VolumetricMeshes::TetMesh tetMesh(kTetBoxVegPath);
  expectFiniteState(outputDir / "deform0001.u", tetMesh.getNumVertices() * 3);
}

TEST(RunSimCliGTest, SingleStepRunAppliesTheFullMovementWithoutNaN)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "out";
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  writeTextFile(fixedFile, "0\n");

  // One time step: attachment interpolation and object movement used to
  // divide by num-timestep - 1 = 0.
  ASSERT_EQ(runSimWithConfig(binary, tempDir.path() / "one-step.json",
              makeRunSimBoxConfig(outputDir, 1, 1e5, fixedFile, { 0.0, -0.02, 0.0 })),
    0);

  pgo::VolumetricMeshes::TetMesh tetMesh(kTetBoxVegPath);
  const fs::path statePath = outputDir / "deform0000.u";
  expectFiniteState(statePath, tetMesh.getNumVertices() * 3);
  // The pulled vertex moved toward its full target within the single step.
  EXPECT_LT(readState(statePath)(1, 0), 0.0);
}

TEST(RunSimCliGTest, DuplicateFixedVertexIDsAreAttachedOnceWithAWarning)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "out";
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  const fs::path configPath = tempDir.path() / "duplicates.json";
  writeTextFile(fixedFile, "0\n5\n0\n");
  writeTextFile(configPath, makeRunSimBoxConfig(outputDir, 1, 0.0, fixedFile, { 0.0, -0.02, 0.0 }).dump(2));
  ASSERT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " --log " + quotePath(configPath))), 0);

  pgo::VolumetricMeshes::TetMesh tetMesh(kTetBoxVegPath);
  expectFiniteState(outputDir / "deform0000.u", tetMesh.getNumVertices() * 3);
  EXPECT_NE(readTextFile(tempDir.path() / "duplicates.log").find("lists vertex IDs more than once"), std::string::npos);
}

// restart-from-u=true resumes from the latest deformNNNN.u in the output
// directory; the default starts at frame 0 and overwrites saved frames.
TEST(RunSimCliGTest, FollowsRestartFromU)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "restart.json";
  const fs::path outputDir = tempDir.path() / "out";
  nlohmann::json config = makeRunSimBoxConfig(outputDir, 2, 0.0);
  ASSERT_EQ(runSimWithConfig(binary, configPath, config), 0);
  const ES::MXd fresh = readState(outputDir / "deform0001.u");
  ASSERT_GT(fresh.rows(), 0);

  // Mark the saved frame 1 with a rigid 1 m shift in x (no contact, so the
  // shift carries over to every later frame that starts from it).
  ES::MXd marked = fresh;
  for (Eigen::Index row = 0; row < marked.rows(); row += 3)
    marked(row, 0) += 1.0;
  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0001.u").string().c_str(), marked), 0);

  config["num-timestep"] = 3;
  config["restart-from-u"] = true;
  ASSERT_EQ(runSimWithConfig(binary, configPath, config), 0);
  EXPECT_GT(readState(outputDir / "deform0002.u")(0, 0), 0.5);
  EXPECT_EQ(readState(outputDir / "deform0001.u"), marked);

  config["restart-from-u"] = false;
  ASSERT_EQ(runSimWithConfig(binary, configPath, config), 0);
  EXPECT_LT(std::abs(readState(outputDir / "deform0002.u")(0, 0)), 0.5);
  EXPECT_LT((readState(outputDir / "deform0001.u") - fresh).cwiseAbs().maxCoeff(), 1e-9);

  // A restart state with the wrong shape is an error.
  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0002.u").string().c_str(), ES::MXd::Zero(2, 2).eval()), 0);
  config["restart-from-u"] = true;
  EXPECT_EQ(runSimWithConfig(binary, configPath, config), 1);

  config["sim-type"] = "static";
  config["output"] = (tempDir.path() / "static" / "result.obj").generic_string();
  EXPECT_EQ(runSimWithConfig(binary, configPath, config), 1);
}

TEST(RunSimCliGTest, StaticSolveCreatesTheResultFolder)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  // Attach every vertex so the static solve is well posed.
  pgo::VolumetricMeshes::TetMesh tetMesh(kTetBoxVegPath);
  std::ostringstream fixedVertices;
  for (int vi = 0; vi < tetMesh.getNumVertices(); vi++)
    fixedVertices << vi << "\n";
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  writeTextFile(fixedFile, fixedVertices.str());

  const fs::path resultPath = tempDir.path() / "static" / "result.obj";
  nlohmann::json config = makeRunSimBoxConfig(resultPath, 1, 0.0, fixedFile);
  config["sim-type"] = "static";
  ASSERT_EQ(runSimWithConfig(binary, tempDir.path() / "static.json", config), 0);
  EXPECT_TRUE(fs::exists(resultPath));
}

TEST(RunSimCliGTest, UnknownSimTypeIsRejected)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "out";
  // a misspelled sim-type used to skip both branches and exit with 0
  for (const char *simType : { "dynamc", "Static", "" }) {
    SCOPED_TRACE(simType);
    nlohmann::json config = makeRunSimBoxConfig(outputDir, 1, 0.0);
    config["sim-type"] = simType;
    EXPECT_EQ(runSimWithConfig(binary, tempDir.path() / "bad-sim-type.json", config), 1);
    EXPECT_FALSE(fs::exists(outputDir));
  }
}

TEST(RunShellSimCliGTest, UnknownSimTypeIsRejected)
{
  const fs::path binary = runShellSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-bad-sim-type.json";
  const fs::path outputDir = tempDir.path() / "shell-output";
  for (const char *simType : { "dynamc", "Static", "" }) {
    SCOPED_TRACE(simType);
    nlohmann::json config = nlohmann::json::parse(
      makeShellSimConfig(shellExampleDir() / "shell.obj", shellExampleDir() / "shell-fixed.txt", outputDir, 1, 1));
    config["sim-type"] = simType;
    writeTextFile(configPath, config.dump(2));
    EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
    EXPECT_FALSE(fs::exists(outputDir));
  }
}

// The surface mesh is scaled by `scale` for the solve; the static result,
// like the dynamic frames, is written back in the input units.
TEST(RunSimCliGTest, StaticResultIsWrittenInTheInputUnits)
{
  const fs::path binary = runSimBinaryPath();
  if (binary.empty())
    GTEST_SKIP() << "PGO_TEST_RUN_SIM_BIN is not defined for this test target.";
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  // every vertex attached in place and no gravity: the solution is the rest pose
  pgo::VolumetricMeshes::TetMesh tetMesh(kTetBoxVegPath);
  std::ostringstream fixedVertices;
  for (int vi = 0; vi < tetMesh.getNumVertices(); vi++)
    fixedVertices << vi << "\n";
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  writeTextFile(fixedFile, fixedVertices.str());

  pgo::Mesh::TriMeshGeo input;
  ASSERT_TRUE(input.load(kTetBoxObjPath));

  for (double scale : { 1.0, 2.0, 0.5 }) {
    SCOPED_TRACE(scale);
    const fs::path resultPath = tempDir.path() / ("static-" + std::to_string(scale)) / "result.obj";
    nlohmann::json config = makeRunSimBoxConfig(resultPath, 1, 0.0, fixedFile);
    config["sim-type"] = "static";
    config["g"] = { 0.0, 0.0, 0.0 };
    config["scale"] = scale;
    ASSERT_EQ(runSimWithConfig(binary, tempDir.path() / "static.json", config), 0);

    pgo::Mesh::TriMeshGeo result;
    ASSERT_TRUE(result.load(resultPath.string()));
    ASSERT_EQ(result.numVertices(), input.numVertices());
    double maxError = 0;
    for (int vi = 0; vi < input.numVertices(); vi++)
      maxError = std::max(maxError, (result.pos(vi) - input.pos(vi)).cwiseAbs().maxCoeff());
    // the result used to be written in scaled units (scale times the input)
    EXPECT_LT(maxError, 1e-6);
  }
}
