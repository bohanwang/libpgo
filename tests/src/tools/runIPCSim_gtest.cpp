#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "barycentricCoordinates.h"
#include "configFileJSON.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "initPredicates.h"
#include "pgoLogging.h"
#include "runIPCSimSetup.h"
#include "runSimCliLogging.h"
#include "runSimVolumeMeshIO.h"
#include "tetMesh.h"
#include "triMeshGeo.h"
#include "volumetricMesh.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef _WIN32
#  include <sys/wait.h>
#endif

namespace
{
namespace ES = pgo::EigenSupport;
namespace fs = std::filesystem;

constexpr const char *kShellExampleDir = LIBPGO_TEST_SHELL_EXAMPLE_DIR;
constexpr const char *kTetIPCExampleDir = LIBPGO_TEST_IPC_TET_EXAMPLE_DIR;
constexpr const char *kCubicIPCExampleDir = LIBPGO_TEST_IPC_CUBIC_EXAMPLE_DIR;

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
      path_ = base / ("libpgo-runIPCSim-gtest-" + std::to_string(stamp) + "-" + std::to_string(std::rand()) + "-" + std::to_string(attempt));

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
  EXPECT_TRUE(in.is_open());
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

std::string replaceTextOnce(std::string text, const std::string &from, const std::string &to)
{
  const std::size_t pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("Failed to find text in test configuration: " + from);

  text.replace(pos, from.size(), to);
  return text;
}

std::string addBoolConfigField(std::string json, const std::string &name, bool value)
{
  const std::string marker = "\n}\n";
  const std::size_t pos = json.rfind(marker);
  if (pos == std::string::npos)
    throw std::runtime_error("Failed to add bool config field to test JSON.");

  json.insert(pos, ",\n  \"" + name + "\": " + (value ? "true" : "false"));
  return json;
}

void writeZeroShellRestartState(const fs::path &outputDir, int frame)
{
  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((fs::path(kShellExampleDir) / "shell.obj").string()));

  fs::create_directories(outputDir);
  ES::MXd restartState = ES::MXd::Zero(mesh.numVertices() * 3, 3);
  std::ostringstream filename;
  filename << "deform" << std::setfill('0') << std::setw(4) << frame << ".u";
  ASSERT_EQ(ES::writeMatrix((outputDir / filename.str()).string().c_str(), restartState), 0);
}

// Displacements of the example shell (a flat sheet in z = 0, x in
// [-0.5, 0.5]) that slide its left half over the right half and tilt it, so
// the two halves pass through each other along the line y = 0.25.
ES::VXd makeSelfIntersectingShellDisplacement(const pgo::Mesh::TriMeshGeo &mesh)
{
  ES::VXd u = ES::VXd::Zero(mesh.numVertices() * 3);
  for (int vi = 0; vi < mesh.numVertices(); ++vi) {
    const pgo::Vec3d &p = mesh.pos(vi);
    if (p[0] < 0.0)
      u.segment<3>(vi * 3) = ES::V3d(0.75, 0.0, (p[1] - 0.25) * 0.2);
  }
  return u;
}

void appendFloorFields(std::ostringstream &json, bool useFloor,
  std::optional<std::string> floorAxis = std::nullopt,
  std::optional<double> floorHeight = std::nullopt,
  std::optional<double> floorKappa = std::nullopt)
{
  if (!useFloor && !floorAxis.has_value() && !floorHeight.has_value() && !floorKappa.has_value())
    return;

  json << ",\n"
       << "  \"use-floor\": " << (useFloor ? "true" : "false");
  if (floorAxis.has_value())
    json << ",\n"
         << "  \"floor-axis\": \"" << *floorAxis << "\"";
  if (floorHeight.has_value())
    json << ",\n"
         << "  \"floor-height\": " << *floorHeight;
  if (floorKappa.has_value())
    json << ",\n"
         << "  \"floor-kappa\": " << *floorKappa;
}

fs::path runIPCSimBinaryPath()
{
  if (std::string(PGO_TEST_RUN_IPC_SIM_BIN).empty())
    return {};

  return fs::path(PGO_TEST_RUN_IPC_SIM_BIN);
}

fs::path tetIPCExampleDir()
{
  return fs::path(kTetIPCExampleDir);
}

fs::path cubicIPCExampleDir()
{
  return fs::path(kCubicIPCExampleDir);
}

fs::path tetIPCConfigPath()
{
  return tetIPCExampleDir() / "box-ipc.json";
}

fs::path cubicIPCConfigPath()
{
  return cubicIPCExampleDir() / "box-ipc.json";
}

void initializeRunIPCSimTestEnvironment()
{
  static const bool initialized = []() {
    pgo::Logging::init();
    pgo::Mesh::initPredicates();
    return true;
  }();
  (void)initialized;
}

std::string makeShellIPCConfig(const fs::path &tempDir, int numTimesteps,
  bool includeIPCFields = true, bool ipcHeuristic = false,
  double ipcDhat = 0.002, double ipcKappa = 3000.0, int dumpInterval = 1,
  const std::string &logLevel = "info",
  bool useFloor = false,
  std::optional<std::string> floorAxis = std::nullopt,
  std::optional<double> floorHeight = std::nullopt,
  std::optional<double> floorKappa = std::nullopt)
{
  const fs::path shellDir = fs::path(kShellExampleDir);
  const fs::path outputDir = tempDir / "shell-output";

  std::ostringstream json;
  json << "{\n"
       << "  \"surface-mesh\": " << quotePath(shellDir / "shell.obj") << ",\n"
       << "  \"fixed-vertices\": [\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(shellDir / "shell-fixed.txt") << ",\n"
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
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"koiter-stvk\",\n"
       << "  \"loglevel\": \"" << logLevel << "\",\n"
       << "  \"dump-interval\": " << dumpInterval << ",\n"
       << "  \"output\": " << quotePath(outputDir);

  appendFloorFields(json, useFloor, floorAxis, floorHeight, floorKappa);

  if (ipcHeuristic) {
    json << ",\n"
         << "  \"ipc-heuristic\": true";
  }

  if (includeIPCFields) {
    json << ",\n"
         << "  \"ipc-dhat\": " << ipcDhat << ",\n"
         << "  \"ipc-kappa\": " << ipcKappa << "\n";
  }
  else {
    json << "\n";
  }

  json << "}\n";
  return json.str();
}

std::string makeShellIPCConfigWithIgnoredLegacyContactFields(const fs::path &tempDir, int numTimesteps)
{
  const fs::path shellDir = fs::path(kShellExampleDir);
  const fs::path outputDir = tempDir / "shell-output";

  std::ostringstream json;
  json << "{\n"
       << "  \"surface-mesh\": " << quotePath(shellDir / "shell.obj") << ",\n"
       << "  \"fixed-vertices\": [\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(shellDir / "shell-fixed.txt") << ",\n"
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
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"koiter-stvk\",\n"
       << "  \"dump-interval\": 1,\n"
       << "  \"output\": " << quotePath(outputDir) << ",\n"
       << "  \"ipc-dhat\": 0.002,\n"
       << "  \"ipc-kappa\": 3000.0,\n"
       << "  \"contact-stiffness\": 123.0,\n"
       << "  \"contact-samples\": 7,\n"
       << "  \"contact-friction-coeff\": 0.4,\n"
       << "  \"contact-vel-eps\": 1e-5\n"
       << "}\n";
  return json.str();
}

std::string makeVolumeIPCConfig(const fs::path &exampleDir, const char *meshKey, const fs::path &outputDir, int numTimesteps,
  double scale = 1.0, bool includeIPCFields = true, bool ipcHeuristic = false, const std::string &material = "stable-neo",
  double ipcDhat = 0.002, double ipcKappa = 3000.0, int dumpInterval = 1,
  bool enableMaterialMaxStep = true, const std::string &logLevel = "info",
  bool useFloor = false,
  std::optional<std::string> floorAxis = std::nullopt,
  std::optional<double> floorHeight = std::nullopt,
  std::optional<double> floorKappa = std::nullopt)
{
  std::ostringstream json;
  json << "{\n"
       << "  \"" << meshKey << "\": " << quotePath(exampleDir / "box.veg") << ",\n"
       << "  \"surface-mesh\": " << quotePath(exampleDir / "box.obj") << ",\n"
       << "  \"fixed-vertices\": [\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(exampleDir / "box-fixed.txt") << ",\n"
       << "      \"movement\": [0, 0, 0],\n"
       << "      \"coeff\": 1e5\n"
       << "    }\n"
       << "  ],\n"
       << "  \"g\": [0, -9.81, 0],\n"
       << "  \"init-vel\": [0, 0, 0],\n"
       << "  \"init-disp\": [0, 0, 0],\n"
       << "  \"scale\": " << scale << ",\n"
       << "  \"timestep\": 0.001,\n"
       << "  \"num-timestep\": " << numTimesteps << ",\n"
       << "  \"damping-params\": [0, 0],\n"
       << "  \"sim-type\": \"dynamic\",\n"
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"" << material << "\",\n"
       << "  \"loglevel\": \"" << logLevel << "\",\n"
       << "  \"dump-interval\": " << dumpInterval << ",\n"
       << "  \"output\": " << quotePath(outputDir) << ",\n"
       << "  \"enable-material-max-step\": " << (enableMaterialMaxStep ? "true" : "false");

  appendFloorFields(json, useFloor, floorAxis, floorHeight, floorKappa);

  if (ipcHeuristic) {
    json << ",\n"
         << "  \"ipc-heuristic\": true";
  }

  if (includeIPCFields) {
    json << ",\n"
         << "  \"ipc-dhat\": " << ipcDhat << ",\n"
         << "  \"ipc-kappa\": " << ipcKappa << "\n";
  }
  else {
    json << "\n";
  }

  json << "}\n";
  return json.str();
}

std::string makeTetIPCConfig(const fs::path &tempDir, int numTimesteps,
  double scale = 1.0, bool includeIPCFields = true, bool ipcHeuristic = false, const std::string &material = "stable-neo",
  int dumpInterval = 1, const std::string &logLevel = "info",
  bool useFloor = false,
  std::optional<std::string> floorAxis = std::nullopt,
  std::optional<double> floorHeight = std::nullopt,
  std::optional<double> floorKappa = std::nullopt)
{
  return makeVolumeIPCConfig(tetIPCExampleDir(), "tet-mesh", tempDir / "tet-output", numTimesteps,
    scale, includeIPCFields, ipcHeuristic, material, 0.002, 3000.0, dumpInterval, true, logLevel, useFloor, floorAxis, floorHeight, floorKappa);
}

std::string makeCubicIPCConfig(const fs::path &tempDir, int numTimesteps,
  double scale = 1.0, bool includeIPCFields = true, bool ipcHeuristic = false, const std::string &material = "stable-neo",
  int dumpInterval = 1, const std::string &logLevel = "info",
  bool useFloor = false,
  std::optional<std::string> floorAxis = std::nullopt,
  std::optional<double> floorHeight = std::nullopt,
  std::optional<double> floorKappa = std::nullopt)
{
  return makeVolumeIPCConfig(cubicIPCExampleDir(), "cubic-mesh", tempDir / "cubic-output", numTimesteps,
    scale, includeIPCFields, ipcHeuristic, material, 0.002, 3000.0, dumpInterval, true, logLevel, useFloor, floorAxis, floorHeight, floorKappa);
}

// Writes the volume vertex IDs of the cubic IPC example box's z-min and
// z-max faces to `zMinPath` and `zMaxPath`.
void writeCubicBoxZFaceVertexFiles(const fs::path &zMinPath, const fs::path &zMaxPath)
{
  initializeRunIPCSimTestEnvironment();

  const fs::path configPath = cubicIPCExampleDir() / "box-ipc.json";
  pgo::ConfigFileJSON config;
  if (!config.open(configPath.string().c_str())) {
    throw std::runtime_error("Failed to open IPC example config: " + configPath.string());
  }
  const std::unique_ptr<pgo::VolumetricMeshes::VolumetricMesh> mesh =
    pgo::RunSim::loadValidatedVolumeMesh(pgo::RunSim::parseVolumeMeshInputConfig(config), 1.0);

  double zMin = std::numeric_limits<double>::infinity();
  double zMax = -std::numeric_limits<double>::infinity();
  for (int vi = 0; vi < mesh->getNumVertices(); vi++) {
    zMin = std::min(zMin, mesh->getVertex(vi)[2]);
    zMax = std::max(zMax, mesh->getVertex(vi)[2]);
  }

  std::ostringstream zMinIDs, zMaxIDs;
  const double tolerance = 1e-9 * (zMax - zMin);
  for (int vi = 0; vi < mesh->getNumVertices(); vi++) {
    if (mesh->getVertex(vi)[2] <= zMin + tolerance)
      zMinIDs << vi << "\n";
    if (mesh->getVertex(vi)[2] >= zMax - tolerance)
      zMaxIDs << vi << "\n";
  }
  writeTextFile(zMinPath, zMinIDs.str());
  writeTextFile(zMaxPath, zMaxIDs.str());
}

// The cubic IPC example box, held at its z-min face and with its z-max face
// pulled far enough that the material max-step limiter shortens steps.
std::string makeCubicSquashIPCConfig(const fs::path &tempDir, int numTimesteps, const std::string &logLevel = "info")
{
  const fs::path exampleDir = cubicIPCExampleDir();
  const fs::path outputDir = tempDir / "cubic-squash-output";
  const fs::path zMinPath = tempDir / "box-zmin-fixed.txt";
  const fs::path zMaxPath = tempDir / "box-zmax-push.txt";
  writeCubicBoxZFaceVertexFiles(zMinPath, zMaxPath);

  std::ostringstream json;
  json << "{\n"
       << "  \"cubic-mesh\": " << quotePath(exampleDir / "box.veg") << ",\n"
       << "  \"surface-mesh\": " << quotePath(exampleDir / "box.obj") << ",\n"
       << "  \"fixed-vertices\": [\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(zMinPath) << ",\n"
       << "      \"movement\": [0, 0, 0],\n"
       << "      \"coeff\": 1e5\n"
       << "    },\n"
       << "    {\n"
       << "      \"filename\": " << quotePath(zMaxPath) << ",\n"
       << "      \"movement\": [0, 0, 500.55],\n"
       << "      \"coeff\": 1e5\n"
       << "    }\n"
       << "  ],\n"
       << "  \"g\": [0, 0, 0],\n"
       << "  \"init-vel\": [0, 0, 0],\n"
       << "  \"init-disp\": [0, 0, 0],\n"
       << "  \"scale\": 1.0,\n"
       << "  \"timestep\": 0.001,\n"
       << "  \"num-timestep\": " << numTimesteps << ",\n"
       << "  \"damping-params\": [0, 0],\n"
       << "  \"sim-type\": \"dynamic\",\n"
       << "  \"solver-eps\": 1e-5,\n"
       << "  \"solver-max-iter\": 20,\n"
       << "  \"elastic-material\": \"stable-neo\",\n"
       << "  \"loglevel\": \"" << logLevel << "\",\n"
       << "  \"dump-interval\": 1,\n"
       << "  \"output\": " << quotePath(outputDir) << ",\n"
       << "  \"ipc-dhat\": 0.002,\n"
       << "  \"ipc-kappa\": 3000.0,\n"
       << "  \"enable-material-max-step\": true\n"
       << "}\n";
  return json.str();
}

ES::SpMatD computeExpectedEmbeddingMatrix(const fs::path &configPath)
{
  initializeRunIPCSimTestEnvironment();

  pgo::ConfigFileJSON config;
  if (!config.open(configPath.string().c_str())) {
    throw std::runtime_error("Failed to open IPC example config: " + configPath.string());
  }

  const double scale = config.getDouble("scale", 1);
  const pgo::RunSim::VolumeMeshInputConfig meshConfig = pgo::RunSim::parseVolumeMeshInputConfig(config);
  std::unique_ptr<pgo::VolumetricMeshes::VolumetricMesh> volumetricMesh =
    pgo::RunSim::loadValidatedVolumeMesh(meshConfig, scale);

  const pgo::RunSim::ResolvedRunSimPaths paths = pgo::RunSim::resolveRunSimPaths(config);
  pgo::Mesh::TriMeshGeo surfaceMesh;
  if (!surfaceMesh.load(paths.surfaceMeshFilename)) {
    throw std::runtime_error("Failed to load surface mesh for IPC example config: " + configPath.string());
  }
  for (int vi = 0; vi < surfaceMesh.numVertices(); ++vi)
    surfaceMesh.pos(vi) *= scale;

  ES::VXd surfaceRestPositions(surfaceMesh.numVertices() * 3);
  for (int vi = 0; vi < surfaceMesh.numVertices(); ++vi)
    surfaceRestPositions.segment<3>(vi * 3) = surfaceMesh.pos(vi);

  pgo::InterpolationCoordinates::BarycentricCoordinates bc(
    surfaceMesh.numVertices(), surfaceRestPositions.data(), volumetricMesh.get());
  return bc.generateInterpolationMatrix();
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

TEST(RunIPCSimCliGTest, VolumeSetupRespectsDisabledMaterialMaxStepFlag)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-disable-material-max-step.json";
  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0, 1.0, true, false, "stable-neo", 1));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["enable-material-max-step"] = false;

  const pgo::RunIPCSim::IpcSimulationContext context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  ASSERT_NE(context.elasticEnergy, nullptr);
  EXPECT_FALSE(context.elasticEnergy->isMaterialMaxStepEnabled());
}

TEST(RunIPCSimCliGTest, VolumeSetupLeavesMaterialMaxStepOffUnlessTheConfigTurnsItOn)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-material-max-step.json";
  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0, 1.0, true, false, "stable-neo", 1));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["enable-material-max-step"] = true;

  const pgo::RunIPCSim::IpcSimulationContext enabled = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  ASSERT_NE(enabled.elasticEnergy, nullptr);
  EXPECT_TRUE(enabled.elasticEnergy->isMaterialMaxStepEnabled());

  config.handle().erase("enable-material-max-step");
  const pgo::RunIPCSim::IpcSimulationContext byDefault = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  ASSERT_NE(byDefault.elasticEnergy, nullptr);
  EXPECT_FALSE(byDefault.elasticEnergy->isMaterialMaxStepEnabled());
}

TEST(RunIPCSimCliGTest, LogFlagWritesCliOutputIntoOutputDirectory)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("ipc-dhat"), std::string::npos);
  EXPECT_NE(contents.find("ipc-kappa"), std::string::npos);
  EXPECT_NE(contents.find("eps_ee"), std::string::npos);
  EXPECT_NE(contents.find("slackness"), std::string::npos);
  EXPECT_NE(contents.find("max-step summary"), std::string::npos);
  EXPECT_NE(contents.find("minFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minLineSearchAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minEffectiveAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("finalAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastMaterialAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastContactAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("runIPCSim profiling summary:"), std::string::npos);
}

TEST(RunIPCSimCliGTest, ProfilingConfigWritesSummaryToOutputLog)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-profile.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, addBoolConfigField(makeShellIPCConfig(tempDir.path(), 1), "profiling", true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("runIPCSim profiling summary:"), std::string::npos);
  EXPECT_NE(contents.find("profile name=contact.surface.pair_build.static"), std::string::npos);
  EXPECT_NE(contents.find("callCount="), std::string::npos);
}

TEST(RunIPCSimCliGTest, DefaultRunOverwritesFramesInPlaceAndDoesNotRestartFromDeformState)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path sentinelPath = outputDir / "old-sentinel.txt";
  const fs::path configPath = tempDir.path() / "shell-ipc-restart-off.json";
  const fs::path logPath = outputDir / "runIPCSim.log";

  writeTextFile(sentinelPath, "old output");
  writeZeroShellRestartState(outputDir, 0);
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  // Files the run does not write are left alone.
  EXPECT_TRUE(fs::exists(sentinelPath));
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("restart-from-u=false; existing output files will be overwritten as frames are written."),
    std::string::npos);
  EXPECT_NE(contents.find("Starting from frame 0."), std::string::npos);
  EXPECT_EQ(contents.find("Restarting from frame"), std::string::npos);
}

TEST(RunIPCSimCliGTest, OutputFolderThatHoldsTheConfigKeepsIt)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-output-here.json";
  std::string config = makeShellIPCConfig(tempDir.path(), 1);
  const std::string defaultOutput = quotePath(tempDir.path() / "shell-output");
  const std::size_t pos = config.find(defaultOutput);
  ASSERT_NE(pos, std::string::npos);
  config.replace(pos, defaultOutput.size(), quotePath(tempDir.path()));
  writeTextFile(configPath, config);

  std::ostringstream command;
  command << shellExecutable(binary) << " " << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(configPath));
  EXPECT_TRUE(fs::exists(tempDir.path() / "deform0000.u"));
}

TEST(RunIPCSimCliGTest, RestartSkipsStateFilesLeftByALongerEarlierRun)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-ipc-restart-stale.json";
  const fs::path logPath = outputDir / "runIPCSim.log";

  // An earlier run reached frame 1; a later run that did not restart
  // rewrote frame 0 and stopped. Frame 1 is then older than frame 0.
  writeZeroShellRestartState(outputDir, 1);
  writeZeroShellRestartState(outputDir, 0);
  const fs::file_time_type frame0Time = fs::last_write_time(outputDir / "deform0000.u");
  fs::last_write_time(outputDir / "deform0001.u", frame0Time - std::chrono::hours(1));

  writeTextFile(configPath, addBoolConfigField(makeShellIPCConfig(tempDir.path(), 3), "restart-from-u", true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("Restart: deform0001.u and 0 later state file(s) are older than a lower frame's"),
    std::string::npos);
  EXPECT_NE(contents.find("Restarting from frame 0"), std::string::npos);
  EXPECT_EQ(contents.find("Restarting from frame 1"), std::string::npos);
}

TEST(RunIPCSimCliGTest, RestartFromUTrueKeepsExistingDeformState)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-ipc-restart-on.json";
  const fs::path logPath = outputDir / "runIPCSim.log";

  writeZeroShellRestartState(outputDir, 0);
  writeTextFile(configPath, addBoolConfigField(makeShellIPCConfig(tempDir.path(), 2), "restart-from-u", true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));
  EXPECT_TRUE(fs::exists(outputDir / "deform0001.u"));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("Restarting from frame 0"), std::string::npos);
  EXPECT_EQ(contents.find("restart-from-u=false; existing output files will be overwritten"), std::string::npos);
}

TEST(RunIPCSimCliGTest, RestartStateThatPassesThroughItselfIsRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-intersecting-restart.json";
  const fs::path logPath = outputDir / "runIPCSim.log";

  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  ES::MXd restartState = ES::MXd::Zero(mesh.numVertices() * 3, 3);
  restartState.col(0) = makeSelfIntersectingShellDisplacement(mesh);
  fs::create_directories(outputDir);
  ASSERT_EQ(ES::writeMatrix((outputDir / "deform0000.u").string().c_str(), restartState), 0);
  writeTextFile(configPath, addBoolConfigField(makeShellIPCConfig(tempDir.path(), 2), "restart-from-u", true));

  // The barrier sees positive distances across the crossing and would carry
  // the intersection through the whole run.
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " --log " + quotePath(configPath))), 1);
  EXPECT_FALSE(fs::exists(outputDir / "deform0001.u"));
  ASSERT_TRUE(fs::exists(logPath));
  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("The restart state of frame 0 is not a valid IPC state"), std::string::npos) << contents;
  EXPECT_NE(contents.find("is not intersection-free"), std::string::npos) << contents;
}

TEST(RunIPCSimCliGTest, SelfIntersectingInitialSurfaceIsRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-intersecting-start.json";
  const fs::path meshPath = tempDir.path() / "folded-shell.obj";

  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  const ES::VXd u = makeSelfIntersectingShellDisplacement(mesh);
  for (int vi = 0; vi < mesh.numVertices(); ++vi)
    mesh.pos(vi) += pgo::Vec3d(u[vi * 3], u[vi * 3 + 1], u[vi * 3 + 2]);
  ASSERT_TRUE(mesh.save(meshPath.string()));
  writeTextFile(configPath, replaceTextOnce(makeShellIPCConfig(tempDir.path(), 1),
                              quotePath(fs::path(kShellExampleDir) / "shell.obj"), quotePath(meshPath)));

  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " --log " + quotePath(configPath))), 1);
  EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
  const std::string contents = readTextFile(outputDir / "runIPCSim.log");
  EXPECT_NE(contents.find("The initial state is not a valid IPC state"), std::string::npos) << contents;
}

TEST(RunIPCSimSetupGTest, ShippedIPCExamplesStartCollisionFree)
{
  initializeRunIPCSimTestEnvironment();
  const fs::path ipcExamples = fs::path(kShellExampleDir).parent_path() / "ipc";
  // The shell is a flat sheet: coplanar neighbouring triangles must not count
  // as intersecting.
  const std::vector<fs::path> configs{
    ipcExamples / "shell" / "shell-ipc.json",
    ipcExamples / "tet" / "box-hang" / "box-ipc.json",
    ipcExamples / "cubic" / "box-hang" / "box-ipc.json",
    ipcExamples / "cubic" / "box-with-sphere" / "box-ipc.json",
  };
  for (const fs::path &configPath : configs) {
    SCOPED_TRACE(configPath.string());
    pgo::ConfigFileJSON config;
    ASSERT_TRUE(config.open(configPath.string().c_str()));
    const bool isVolume = config.exist("tet-mesh") || config.exist("cubic-mesh");
    const auto context = isVolume ? pgo::RunIPCSim::buildVolumeIpcSimulation(config) : pgo::RunIPCSim::buildShellIpcSimulation(config);
    EXPECT_NO_THROW(context.collisionHandler->validateCollisionFreeState(ES::VXd::Zero(context.simulationRestPosition.size())));
  }
}

TEST(RunIPCSimCliGTest, FloorEnabledLogPrintsFloorParameters)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-floor.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1, true, false, 0.002, 3000.0, 1, "info", true, "y", -0.15, 4321.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("use-floor=true"), std::string::npos);
  EXPECT_NE(contents.find("floor-axis=y"), std::string::npos);
  EXPECT_NE(contents.find("floor-height=-0.15"), std::string::npos);
  EXPECT_NE(contents.find("floor-kappa=4321"), std::string::npos);
}

TEST(RunIPCSimCliGTest, DebugLogLevelPrintsFullMaxStepSummary)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-debug.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1, true, false, 0.002, 3000.0, 1, "debug"));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("max-step summary"), std::string::npos);
  EXPECT_NE(contents.find("minMaterialFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minContactFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minLineSearchAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("minEffectiveAlphaThisSolve"), std::string::npos);
  EXPECT_NE(contents.find("rawStepMaxNorm="), std::string::npos);
  EXPECT_NE(contents.find("feasibleAlpha="), std::string::npos);
  EXPECT_NE(contents.find("lineSearchAlpha="), std::string::npos);
  EXPECT_NE(contents.find("effectiveAlpha="), std::string::npos);
  EXPECT_NE(contents.find("acceptedStepMaxNorm="), std::string::npos);
  EXPECT_NE(contents.find("acceptedEnergy="), std::string::npos);
  EXPECT_EQ(contents.find("finalAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastMaterialAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastContactAlpha"), std::string::npos);
}

TEST(RunIPCSimCliGTest, DebugLogLevelPrintsClampedFeasibleAlphaBreakdownForCubicIPC)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-squash-ipc-debug.json";
  const fs::path logPath = tempDir.path() / "cubic-squash-output" / "runIPCSim.log";

  writeTextFile(configPath, makeCubicSquashIPCConfig(tempDir.path(), 3, "debug"));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("feasible alpha clamped: material:"), std::string::npos);
  EXPECT_NE(contents.find("contact:"), std::string::npos);
}

TEST(RunIPCSimCliGTest, WarnLogLevelSuppressesMaxStepSummary)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-warn.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1, true, false, 0.002, 3000.0, 1, "warn"));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_EQ(contents.find("max-step summary"), std::string::npos);
}

TEST(RunIPCSimCliGTest, MissingIPCDhatOrKappaFails)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-missing.json";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0, false));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_NE(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, HeuristicAllowsMissingIPCDhatAndKappa)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-heuristic.json";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0, false, true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, OneTimestepShellSmokeSucceeds)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-step.json";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(tempDir.path() / "shell-output"));
}

TEST(RunIPCSimCliGTest, OneTimestepShellFloorSmokeSucceeds)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-floor-step.json";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1, true, false, 0.002, 3000.0, 1, "info", true, "y", -0.15, 4000.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, DeformStateIsWrittenEveryTimestep)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-deform-every-step.json";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 2, true, false, 0.002, 3000.0, 10));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output" / "deform0001.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output" / "ret0000.obj"));
  EXPECT_FALSE(fs::exists(tempDir.path() / "shell-output" / "ret0001.obj"));
}

TEST(RunIPCSimCliGTest, LegacyContactFieldsAreIgnoredWhenPresent)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-with-legacy-contact.json";

  writeTextFile(configPath, makeShellIPCConfigWithIgnoredLegacyContactFields(tempDir.path(), 0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, HeuristicOverridesExplicitIPCFieldsInLog)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-heuristic-override.json";
  const fs::path logPath = tempDir.path() / "shell-output" / "runIPCSim.log";

  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0, true, true, 9.0, 42.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("ipc-heuristic=true"), std::string::npos);
  EXPECT_NE(contents.find("source=heuristic"), std::string::npos);
  EXPECT_NE(contents.find("ipc-dhat=0.00141421"), std::string::npos);
  EXPECT_NE(contents.find("ipc-kappa=3000"), std::string::npos);
  EXPECT_EQ(contents.find("ipc-dhat=9"), std::string::npos);
  EXPECT_EQ(contents.find("ipc-kappa=42"), std::string::npos);
}

TEST(RunIPCSimCliGTest, TetZeroTimestepSmokeCreatesNoOutputs)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-zero.json";

  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "tet-output"));
  EXPECT_FALSE(fs::exists(tempDir.path() / "tet-output" / "deform0000.u"));
  EXPECT_FALSE(fs::exists(tempDir.path() / "tet-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, TetOneTimestepSmokeWritesDeformAndRet)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-one-step.json";

  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "tet-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "tet-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, CubicOneTimestepSmokeWritesDeformAndRet)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-ipc-one-step.json";

  writeTextFile(configPath, makeCubicIPCConfig(tempDir.path(), 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, CubicOneTimestepFloorSmokeWritesDeformAndRet)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-ipc-floor-one-step.json";

  writeTextFile(configPath, makeCubicIPCConfig(tempDir.path(), 1, 1.0, true, false, "stable-neo", 1, "info", true, "y", -0.15, 4000.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, TetRejectsIPCHeuristic)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-heuristic.json";

  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0, 1.0, true, true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_NE(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, CubicRejectsShellOnlyElasticMaterial)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-ipc-koiter.json";

  writeTextFile(configPath, makeCubicIPCConfig(tempDir.path(), 0, 1.0, true, false, "koiter-stvk"));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_NE(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, TetMissingIPCDhatOrKappaFails)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-missing.json";

  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0, 1.0, false));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_NE(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, TetNonUnitScaleSmokeSucceeds)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-scale-two.json";

  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 1, 2.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "tet-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "tet-output" / "ret0000.obj"));
}

TEST(RunIPCSimCliGTest, CubicNonUnitScaleSmokeSucceeds)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-ipc-scale-two.json";

  writeTextFile(configPath, makeCubicIPCConfig(tempDir.path(), 1, 2.0));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "deform0000.u"));
  EXPECT_TRUE(fs::exists(tempDir.path() / "cubic-output" / "ret0000.obj"));
}

TEST(RunIPCSimSetupGTest, TetEmbeddingMatrixMatchesBarycentricBaseline)
{
  initializeRunIPCSimTestEnvironment();

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(tetIPCConfigPath().string().c_str()));

  const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  const ES::SpMatD expected = computeExpectedEmbeddingMatrix(tetIPCConfigPath());

  expectSparseMatrixNear(context.surfaceFromSimulationDispMap, expected);
}

TEST(RunIPCSimSetupGTest, CubicEmbeddingMatrixMatchesBarycentricBaseline)
{
  initializeRunIPCSimTestEnvironment();

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(cubicIPCConfigPath().string().c_str()));

  const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  const ES::SpMatD expected = computeExpectedEmbeddingMatrix(cubicIPCConfigPath());

  expectSparseMatrixNear(context.surfaceFromSimulationDispMap, expected);
}

TEST(RunIPCSimSetupGTest, UseFloorRequiresExplicitAxisHeightAndKappa)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path missingAxisConfig = tempDir.path() / "shell-floor-missing-axis.json";
  const fs::path missingHeightConfig = tempDir.path() / "shell-floor-missing-height.json";
  const fs::path missingKappaConfig = tempDir.path() / "shell-floor-missing-kappa.json";

  writeTextFile(missingAxisConfig, makeShellIPCConfig(tempDir.path(), 0, true, false, 0.002, 3000.0, 1, "info", true, std::nullopt, -0.1, 4000.0));
  writeTextFile(missingHeightConfig, makeShellIPCConfig(tempDir.path(), 0, true, false, 0.002, 3000.0, 1, "info", true, "y", std::nullopt, 4000.0));
  writeTextFile(missingKappaConfig, makeShellIPCConfig(tempDir.path(), 0, true, false, 0.002, 3000.0, 1, "info", true, "y", -0.1, std::nullopt));

  pgo::ConfigFileJSON missingAxis;
  ASSERT_TRUE(missingAxis.open(missingAxisConfig.string().c_str()));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(missingAxis), std::invalid_argument);

  pgo::ConfigFileJSON missingHeight;
  ASSERT_TRUE(missingHeight.open(missingHeightConfig.string().c_str()));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(missingHeight), std::invalid_argument);

  pgo::ConfigFileJSON missingKappa;
  ASSERT_TRUE(missingKappa.open(missingKappaConfig.string().c_str()));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(missingKappa), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, ShellMassFollowsShellArealDensity)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-density.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  const double defaultMass = pgo::RunIPCSim::buildShellIpcSimulation(config).M.sum();
  ASSERT_GT(defaultMass, 0.0);

  config.handle()["shell-areal-density"] = 0.25;
  EXPECT_NEAR(pgo::RunIPCSim::buildShellIpcSimulation(config).M.sum(), defaultMass * 0.0025, 1e-12 * defaultMass);

  for (double density : { 0.0, -1.0 }) {
    config.handle()["shell-areal-density"] = density;
    EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  }
}

TEST(RunIPCSimSetupGTest, FloorEnabledSetupCreatesExtraGeneralImplicitForceModel)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-floor-setup.json";
  writeTextFile(configPath, makeCubicIPCConfig(tempDir.path(), 0, 1.0, true, false, "stable-neo", 1, "info", true, "y", -0.15, 4000.0));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));

  const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  EXPECT_EQ(context.extraGeneralImplicitForceModels.size(), 1u);
}

TEST(RunIPCSimCliGTest, EarlyConfigErrorsExitCleanly)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;

  // Errors raised before the runner configures logging must exit with
  // status 1, not crash inside the error path.
  const fs::path missingConfig = tempDir.path() / "does-not-exist.json";
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingConfig))), 1);

  const fs::path badSimType = tempDir.path() / "bad-sim-type.json";
  writeTextFile(badSimType, replaceTextOnce(makeShellIPCConfig(tempDir.path(), 1), "\"sim-type\": \"dynamic\"", "\"sim-type\": \"bogus\""));
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(badSimType))), 1);

  const fs::path missingGravity = tempDir.path() / "missing-g.json";
  writeTextFile(missingGravity, "{\n  \"scale\": 1.0\n}\n");
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingGravity))), 1);

  const fs::path zeroDumpInterval = tempDir.path() / "zero-dump-interval.json";
  writeTextFile(zeroDumpInterval, makeShellIPCConfig(tempDir.path(), 1, true, false, 0.002, 3000.0, 0));
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(zeroDumpInterval))), 1);
}

TEST(RunIPCSimCliGTest, NonPositiveTimestepIsRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-bad-timestep.json";

  // A zero timestep makes the inertia term 1/h^2 infinite; a negative one
  // runs backwards.
  for (const char *timestep : { "0", "-0.001" }) {
    SCOPED_TRACE(timestep);
    writeTextFile(configPath, replaceTextOnce(makeShellIPCConfig(tempDir.path(), 1), "\"timestep\": 0.001",
                                std::string("\"timestep\": ") + timestep));
    EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
    EXPECT_FALSE(fs::exists(outputDir / "deform0000.u"));
  }
}

TEST(RunIPCSimCliGTest, InvalidDynamicRestartStatesAreRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-malformed-restart.json";
  fs::create_directories(outputDir);
  writeTextFile(configPath, addBoolConfigField(makeShellIPCConfig(tempDir.path(), 2), "restart-from-u", true));
  const std::string command = shellExecutable(binary) + " " + quotePath(configPath);
  const fs::path restartPath = outputDir / "deform0000.u";

  writeTextFile(restartPath, "not a matrix\n");
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);

  ES::MXd wrongSize = ES::MXd::Zero(2, 2);
  ASSERT_EQ(ES::writeMatrix(restartPath.string().c_str(), wrongSize), 0);
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);

  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  ES::MXd nonFinite = ES::MXd::Zero(mesh.numVertices() * 3, 3);
  nonFinite(0, 0) = std::numeric_limits<double>::quiet_NaN();
  ASSERT_EQ(ES::writeMatrix(restartPath.string().c_str(), nonFinite), 0);
  EXPECT_EQ(exitCodeOf(runCommand(command)), 1);
}

TEST(RunIPCSimSetupGTest, FixedVertexEntriesAreValidated)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-fixed-vertices.json";
  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0));

  {
    pgo::ConfigFileJSON config;
    ASSERT_TRUE(config.open(configPath.string().c_str()));
    config.handle()["fixed-vertices"][0].erase("coeff");
    EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(config), std::invalid_argument);
  }

  {
    pgo::ConfigFileJSON config;
    ASSERT_TRUE(config.open(configPath.string().c_str()));
    config.handle()["fixed-vertices"][0].erase("filename");
    EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(config), std::invalid_argument);
  }

  {
    const fs::path outOfRange = tempDir.path() / "out-of-range-fixed.txt";
    writeTextFile(outOfRange, "0\n1000000\n");
    pgo::ConfigFileJSON config;
    ASSERT_TRUE(config.open(configPath.string().c_str()));
    config.handle()["fixed-vertices"][0]["filename"] = outOfRange.string();
    EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(config), std::invalid_argument);
  }

  {
    // A vertex listed twice is attached once.
    const fs::path duplicates = tempDir.path() / "duplicate-fixed.txt";
    writeTextFile(duplicates, "3\n0\n3\n");
    pgo::ConfigFileJSON config;
    ASSERT_TRUE(config.open(configPath.string().c_str()));
    config.handle()["fixed-vertices"][0]["filename"] = duplicates.string();
    const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
    ASSERT_EQ(context.pullingTargets.size(), 1u);
    EXPECT_EQ(context.pullingTargets[0].size(), 6);
  }
}

TEST(RunIPCSimSetupGTest, SurfaceVerticesAtTetVerticesEmbedAsExactSelectors)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  // Two tets sharing face (1, 2, 3). The surface lists the six boundary
  // triangles at coordinates perturbed like OBJ parsing roundoff, plus an
  // extra triangle on a face whose new vertex lies inside that face.
  const std::vector<pgo::Vec3d> vertices{ { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 1, 1 } };
  const std::vector<pgo::Vec4i> tets{ { 0, 1, 2, 3 }, { 1, 2, 3, 4 } };
  pgo::VolumetricMeshes::TetMesh tetMesh(vertices, tets, 1e5, 0.3, 1000.0);
  tetMesh.orient();
  const fs::path vegPath = tempDir.path() / "two-tets.veg";
  ASSERT_EQ(tetMesh.save(vegPath.string().c_str()), 0);
  std::ostringstream obj;
  obj << std::setprecision(17);
  for (const auto &v : vertices)
    obj << "v " << v[0] * (1 + 3e-16) << " " << v[1] * (1 - 2e-16) << " " << v[2] * (1 + 1e-16) << "\n";
  obj << "v " << 1.0 / 3 << " " << 1.0 / 3 << " " << 0.0 << "\n";
  obj << "f 1 3 2\nf 1 2 4\nf 1 4 3\nf 2 3 5\nf 2 5 4\nf 3 4 5\nf 1 2 6\n";
  const fs::path objPath = tempDir.path() / "two-tets.obj";
  writeTextFile(objPath, obj.str());
  const fs::path configPath = tempDir.path() / "two-tets.json";
  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0));
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["tet-mesh"] = vegPath.string();
  config.handle()["surface-mesh"] = objPath.string();
  config.handle()["fixed-vertices"] = nlohmann::json::array();

  const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);
  const Eigen::SparseMatrix<double, Eigen::RowMajor, int> W = context.surfaceFromSimulationDispMap;
  ASSERT_EQ(W.rows(), 18);
  for (int row = 0; row < 15; ++row) {
    SCOPED_TRACE(row);
    ASSERT_EQ(W.row(row).nonZeros(), 1);
    Eigen::SparseMatrix<double, Eigen::RowMajor, int>::InnerIterator entry(W, row);
    EXPECT_EQ(entry.value(), 1.0);
    EXPECT_EQ(entry.col(), row);
  }
  // The face vertex keeps its barycentric weights.
  for (int row = 15; row < 18; ++row) {
    double sum = 0.0;
    for (Eigen::SparseMatrix<double, Eigen::RowMajor, int>::InnerIterator entry(W, row); entry; ++entry)
      sum += entry.value();
    EXPECT_NEAR(sum, 1.0, 1e-12);
    EXPECT_GT(W.row(row).nonZeros(), 1);
  }
}
