#include <gtest/gtest.h>

#include <fmt/format.h>

#include "EigenSupport.h"
#include "barycentricCoordinates.h"
#include "boundingBox.h"
#include "configFileJSON.h"
#include "deformationModelEnergy.h"
#include "embeddedSurfaceIPCPotentialEnergy.h"
#include "NewtonSolver.h"
#include "initPredicates.h"
#include "pgoLogging.h"
#include "runIPCSimSetup.h"
#include "runIPCExternalObjects.h"
#include "runSimVertexTrajectory.h"
#include "runSimCliLogging.h"
#include "runSimVolumeMeshIO.h"
#include "simulationRunner.h"
#include "triMeshGeo.h"
#include "volumetricMesh.h"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#ifndef _WIN32
#  include <sys/wait.h>
#endif
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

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

void writeExternalPlane(const fs::path &path, double y = 0.0, bool includeIsolatedVertex = false)
{
  std::ostringstream obj;
  obj << "v -1 " << y << " -1\n"
      << "v 1 " << y << " -1\n"
      << "v 1 " << y << " 1\n"
      << "v -1 " << y << " 1\n";
  if (includeIsolatedVertex)
    obj << "v 20 20 20\n";
  obj << "f 1 3 2\n"
      << "f 1 4 3\n";
  writeTextFile(path, obj.str());
}

void addIPCExternalObject(pgo::ConfigFileJSON &config, const fs::path &path,
  const nlohmann::json &movement = nlohmann::json::array({ 0.0, 0.0, 0.0 }),
  const nlohmann::json &scale = 1.0,
  const nlohmann::json &initialTranslation = nlohmann::json::array({ 0.0, 0.0, 0.0 }))
{
  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", path.generic_string() }, { "scale", scale }, { "initial-translation", initialTranslation }, { "movement", movement } } });
}

std::string readTextFile(const fs::path &path)
{
  std::ifstream in(path);
  EXPECT_TRUE(in.is_open());
  return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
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

std::string makeStaticConfig(std::string json)
{
  const std::string dynamicField = "\"sim-type\": \"dynamic\"";
  const std::size_t pos = json.find(dynamicField);
  if (pos == std::string::npos)
    throw std::runtime_error("Failed to find dynamic sim-type in test JSON.");

  json.replace(pos, dynamicField.size(), "\"sim-type\": \"static\"");
  return json;
}

std::string replaceTextOnce(std::string text, const std::string &from, const std::string &to)
{
  const std::size_t pos = text.find(from);
  if (pos == std::string::npos)
    throw std::runtime_error("Failed to find text in test configuration: " + from);

  text.replace(pos, from.size(), to);
  return text;
}

void expectFiniteStaticOutput(const fs::path &outputDir)
{
  const fs::path statePath = outputDir / "deform0000.u";
  const fs::path surfacePath = outputDir / "ret0000.obj";
  ASSERT_TRUE(fs::exists(statePath));
  ASSERT_TRUE(fs::exists(surfacePath));

  ES::MXd state;
  ASSERT_EQ(ES::readMatrix(statePath.string().c_str(), state), 0);
  ASSERT_EQ(state.cols(), 3);
  EXPECT_TRUE(state.allFinite());
  EXPECT_GT(state.col(0).norm(), 1e-12);

  pgo::Mesh::TriMeshGeo surface;
  ASSERT_TRUE(surface.load(surfacePath.string()));
  for (int vi = 0; vi < surface.numVertices(); ++vi)
    EXPECT_TRUE(surface.pos(vi).allFinite());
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
  const std::string &logLevel = "info")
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
       << "  \"contact-model\": \"ipc\",\n"
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"koiter-stvk\",\n"
       << "  \"loglevel\": \"" << logLevel << "\",\n"
       << "  \"dump-interval\": " << dumpInterval << ",\n"
       << "  \"output\": " << quotePath(outputDir);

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

std::string makeShellIPCConfigWithSampledContactFields(const fs::path &tempDir, int numTimesteps)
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
       << "  \"contact-model\": \"ipc\",\n"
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
  bool enableMaterialMaxStep = true, const std::string &logLevel = "info")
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
       << "  \"contact-model\": \"ipc\",\n"
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"" << material << "\",\n"
       << "  \"loglevel\": \"" << logLevel << "\",\n"
       << "  \"dump-interval\": " << dumpInterval << ",\n"
       << "  \"output\": " << quotePath(outputDir) << ",\n"
       << "  \"enable-material-max-step\": " << (enableMaterialMaxStep ? "true" : "false");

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
  int dumpInterval = 1, const std::string &logLevel = "info")
{
  return makeVolumeIPCConfig(tetIPCExampleDir(), "tet-mesh", tempDir / "tet-output", numTimesteps,
    scale, includeIPCFields, ipcHeuristic, material, 0.002, 3000.0, dumpInterval, true, logLevel);
}

std::string makeCubicIPCConfig(const fs::path &tempDir, int numTimesteps,
  double scale = 1.0, bool includeIPCFields = true, bool ipcHeuristic = false, const std::string &material = "stable-neo",
  int dumpInterval = 1, const std::string &logLevel = "info")
{
  return makeVolumeIPCConfig(cubicIPCExampleDir(), "cubic-mesh", tempDir / "cubic-output", numTimesteps,
    scale, includeIPCFields, ipcHeuristic, material, 0.002, 3000.0, dumpInterval, true, logLevel);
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
  EXPECT_EQ(contents.find("max-step summary"), std::string::npos);
  EXPECT_EQ(contents.find("minFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minLineSearchAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minEffectiveAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("finalAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastMaterialAlpha"), std::string::npos);
  EXPECT_EQ(contents.find("lastContactAlpha"), std::string::npos);
}

TEST(RunIPCSimCliGTest, BoundedInvocationOptionsAreValidatedAndCLIStopsCleanly)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "bounded.json";
  auto config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 3));
  config["g"] = { 0, 0, 0 };
  config["linear-solver"] = "eigen";
  writeTextFile(configPath, config.dump(2));
  pgo::SimulationRunner::IPCSimulationRunOptions options;
  for (int limit : { -2, 0 }) {
    options.maxFrames = limit;
    EXPECT_NE(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath, false, options), 0);
  }
  const fs::path timing = tempDir.path() / "timing.csv";
  const std::string command = shellExecutable(runIPCSimBinaryPath()) + " " + quotePath(configPath) +
    " --max-frames 1 --timing-csv " + quotePath(timing) + " > " + quotePath(tempDir.path() / "bounded.log") + " 2>&1";
  ASSERT_EQ(exitCodeOf(runCommand(command)), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "shell-output/deform0000.u"));
  EXPECT_FALSE(fs::exists(tempDir.path() / "shell-output/deform0001.u"));
  std::ifstream stream(timing);
  std::string header, row, extra;
  ASSERT_TRUE(std::getline(stream, header));
  ASSERT_TRUE(std::getline(stream, row));
  EXPECT_NE(header.find("terminal_status,all_solver_status_converged"), std::string::npos);
  EXPECT_EQ(row.substr(0, 2), "0,");
  EXPECT_FALSE(std::getline(stream, extra));
  EXPECT_EQ(nlohmann::json::parse(readTextFile(configPath)).at("num-timestep"), 3);
}

TEST(RunIPCSimCliGTest, DefaultRunPreservesUnrelatedOutputAndOverwritesFrames)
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
  EXPECT_TRUE(fs::exists(sentinelPath));
  ASSERT_TRUE(fs::exists(logPath));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("existing output files will be overwritten as frames are written"), std::string::npos);
  EXPECT_NE(contents.find("Starting from frame 0."), std::string::npos);
  EXPECT_EQ(contents.find("Restarting from frame"), std::string::npos);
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
  std::string config = replaceTextOnce(makeShellIPCConfig(tempDir.path(), 2),
    "\"init-disp\": [0, 0, 0]", "\"init-disp\": [0.1, 0, 0]");
  config = replaceTextOnce(std::move(config),
    "\"init-vel\": [0, 0, 0]", "\"init-vel\": [100, 0, 0]");
  writeTextFile(configPath, addBoolConfigField(std::move(config), "restart-from-u", true));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " --log "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  ASSERT_TRUE(fs::exists(logPath));
  EXPECT_TRUE(fs::exists(outputDir / "deform0001.u"));

  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("Restarting from frame 0"), std::string::npos);
  EXPECT_EQ(contents.find("existing output files will be overwritten as frames are written"), std::string::npos);

  ES::MXd state;
  ASSERT_EQ(ES::readMatrix((outputDir / "deform0001.u").string().c_str(), state), 0);
  ASSERT_EQ(state.cols(), 3);
  double maxAbsX = 0.0;
  for (Eigen::Index vi = 0; vi < state.rows() / 3; ++vi)
    maxAbsX = std::max(maxAbsX, std::abs(state(3 * vi, 0)));
  EXPECT_LT(maxAbsX, 0.05);
}

TEST(RunIPCSimCliGTest, MissingDynamicRestartFallsBackToInitialDisplacement)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;
  const fs::path outputDir = tempDir.path() / "shell-output";
  const fs::path configPath = tempDir.path() / "shell-restart-fallback.json";
  std::string config = replaceTextOnce(makeShellIPCConfig(tempDir.path(), 1),
    "\"init-disp\": [0, 0, 0]", "\"init-disp\": [0.02, 0, 0]");
  writeTextFile(configPath, addBoolConfigField(std::move(config), "restart-from-u", true));

  ASSERT_EQ(runCommand(shellExecutable(binary) + " " + quotePath(configPath)), 0);
  ES::MXd state;
  ASSERT_EQ(ES::readMatrix((outputDir / "deform0000.u").string().c_str(), state), 0);
  double meanX = 0.0;
  for (Eigen::Index vi = 0; vi < state.rows() / 3; ++vi)
    meanX += state(3 * vi, 0);
  meanX /= static_cast<double>(state.rows() / 3);
  EXPECT_GT(meanX, 1e-3);
}

TEST(RunIPCSimCliGTest, RejectsInitiallyIntersectingExternalSurface)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-initial-intersection.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 1));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", (fs::path(kShellExampleDir) / "shell.obj").generic_string() } } });
  writeTextFile(configPath, config.handle().dump(2) + "\n");

  EXPECT_NE(runCommand(shellExecutable(binary) + " " + quotePath(configPath)), 0);
}

TEST(RunIPCSimCliGTest, DebugLogLevelPrintsNewtonStepDiagnosticsWithoutClassification)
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
  EXPECT_EQ(contents.find("max-step summary"), std::string::npos);
  EXPECT_EQ(contents.find("minMaterialFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minContactFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minFeasibleAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minLineSearchAlphaThisSolve"), std::string::npos);
  EXPECT_EQ(contents.find("minEffectiveAlphaThisSolve"), std::string::npos);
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

TEST(RunIPCSimCliGTest, SharedFrictionCoefficientIsAcceptedWithSampledOnlyFields)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-with-legacy-contact.json";

  writeTextFile(configPath, makeShellIPCConfigWithSampledContactFields(tempDir.path(), 1));

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
}

TEST(RunIPCSimCliGTest, FrictionReducesSlidingAndRestartMatchesUninterruptedRun)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path plane = tempDir.path() / "plane.obj";
  const fs::path cloth = tempDir.path() / "cloth.obj";
  writeExternalPlane(plane);
  writeTextFile(cloth,
    "v -.1 .019 -.1\nv .1 .019 -.1\nv .1 .019 .1\nv -.1 .019 .1\nf 1 3 2\nf 1 4 3\n");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 40));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  config["ipc-external-objects"] = nlohmann::json::array({ { { "filename", plane.generic_string() } } });
  config["init-vel"] = { .2, 0, 0 };
  config["timestep"] = .002;
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  config["solver-eps"] = 1e-8;
  config["solver-max-iter"] = 100;
  config["ipc-friction-iterations"] = 2;
  // The restart comparison below asks for agreement to 1e-8; the default
  // parallel assembly alone varies more than that between runs.
  config["deterministic-assembly"] = true;
  const fs::path configPath = tempDir.path() / "sliding.json";
  ES::MXd frictionless, frictional;
  for (double mu : { 0.0, .5 }) {
    const fs::path output = tempDir.path() / (mu == 0 ? "frictionless" : "frictional");
    config["output"] = output.generic_string();
    config["contact-friction-coeff"] = mu;
    writeTextFile(configPath, config.dump(2));
    ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);
    ES::MXd &state = mu == 0 ? frictionless : frictional;
    ASSERT_EQ(ES::readMatrix((output / "deform0039.u").string().c_str(), state), 0);
    ASSERT_TRUE(state.allFinite());
    for (int i = 0; i < 4; ++i)
      EXPECT_GT(.019 + state(3 * i + 1, 0), 0);
  }
  auto mean = [](const ES::MXd &state, int column) {
    double sum = 0;
    for (int i = 0; i < 4; ++i)
      sum += state(3 * i, column);
    return sum / 4;
  };
  // Finite floor triangles also contribute EE barrier forces near their
  // diagonal; allow their small tangential influence in the mu=0 baseline.
  EXPECT_NEAR(mean(frictionless, 1), .2, .002);
  EXPECT_LT(std::abs(mean(frictional, 1)), .2 * std::abs(mean(frictionless, 1)));
  EXPECT_LT(mean(frictional, 0), .7 * mean(frictionless, 0));

  const fs::path restartOutput = tempDir.path() / "restart";
  fs::create_directories(restartOutput);
  fs::copy_file(tempDir.path() / "frictional/deform0019.u", restartOutput / "deform0019.u");
  config["output"] = restartOutput.generic_string();
  config["restart-from-u"] = true;
  writeTextFile(configPath, config.dump(2));
  ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);
  ES::MXd resumed;
  ASSERT_EQ(ES::readMatrix((restartOutput / "deform0039.u").string().c_str(), resumed), 0);
  EXPECT_LT((resumed.col(0) - frictional.col(0)).norm(), 1e-8);
  EXPECT_LT((resumed.col(1) - frictional.col(1)).norm(), 1e-6);
  EXPECT_LT((resumed.col(2) - frictional.col(2)).norm(), 1e-4);
}

TEST(RunIPCSimCliGTest, RisingExternalPlaneLiftsClothWithFrictionAndRestartMatches)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path plane = tempDir.path() / "plane.obj";
  const fs::path cloth = tempDir.path() / "cloth.obj";
  writeExternalPlane(plane);
  writeTextFile(cloth,
    "v -.1 .019 -.1\nv .1 .019 -.1\nv .1 .019 .1\nv -.1 .019 .1\nf 1 3 2\nf 1 4 3\n");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 40));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  // The plane rises by 0.05 over the run: 0.05 * k / 39 at frame k.
  config["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", plane.generic_string() }, { "movement", { 0.0, 0.05, 0.0 } } } });
  config["init-vel"] = { .2, 0, 0 };
  config["timestep"] = .002;
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  config["solver-eps"] = 1e-8;
  config["solver-max-iter"] = 100;
  config["ipc-friction-iterations"] = 2;
  config["deterministic-assembly"] = true;
  const fs::path configPath = tempDir.path() / "rising.json";

  auto mean = [](const ES::MXd &state, int column) {
    double sum = 0;
    for (int i = 0; i < 4; ++i)
      sum += state(3 * i + column, 0);
    return sum / 4;
  };

  ES::MXd frictionless, frictional;
  for (double mu : { 0.0, .5 }) {
    const fs::path output = tempDir.path() / (mu == 0 ? "frictionless" : "frictional");
    config["output"] = output.generic_string();
    config["contact-friction-coeff"] = mu;
    writeTextFile(configPath, config.dump(2));
    ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);
    ES::MXd &state = mu == 0 ? frictionless : frictional;
    ASSERT_EQ(ES::readMatrix((output / "deform0039.u").string().c_str(), state), 0);
    ASSERT_TRUE(state.allFinite());
    // Every cloth vertex ends above the plane's final height of 0.05; the
    // cloth started at 0.019, so it was carried up by the kinematic object.
    for (int i = 0; i < 4; ++i)
      EXPECT_GT(.019 + state(3 * i + 1, 0), 0.05);
    EXPECT_GT(mean(state, 1), 0.031);
  }
  // Friction acts against the moving object: sliding is reduced as on a fixed plane.
  EXPECT_GT(mean(frictionless, 0), 0.0);
  EXPECT_LT(mean(frictional, 0), .7 * mean(frictionless, 0));

  // A restart places the object from the frame index, so the resumed run
  // matches the uninterrupted one.
  const fs::path restartOutput = tempDir.path() / "restart";
  fs::create_directories(restartOutput);
  fs::copy_file(tempDir.path() / "frictional/deform0019.u", restartOutput / "deform0019.u");
  config["output"] = restartOutput.generic_string();
  config["contact-friction-coeff"] = .5;
  config["restart-from-u"] = true;
  writeTextFile(configPath, config.dump(2));
  ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);
  ES::MXd resumed;
  ASSERT_EQ(ES::readMatrix((restartOutput / "deform0039.u").string().c_str(), resumed), 0);
  EXPECT_LT((resumed.col(0) - frictional.col(0)).norm(), 1e-8);
  EXPECT_LT((resumed.col(1) - frictional.col(1)).norm(), 1e-6);
  EXPECT_LT((resumed.col(2) - frictional.col(2)).norm(), 1e-4);
}

TEST(RunIPCSimCliGTest, TrajectoryAttachmentFollowsKeysThenReleases)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path cloth = tempDir.path() / "cloth.obj";
  writeTextFile(cloth,
    "v -.1 0 -.1\nv .1 0 -.1\nv .1 0 .1\nv -.1 0 .1\nf 1 3 2\nf 1 4 3\n");
  // vertex 0 rises by 0.1 over 0.04 s (2.5 m/s), holds, and is released at 0.06 s
  const fs::path trajectoryPath = tempDir.path() / "lift.json";
  writeTextFile(trajectoryPath, R"({
    "format": "pgo-vertex-trajectory", "version": 1, "space": "position",
    "tracks": [ { "name": "lift", "vertices": [0], "release-time": 0.06,
      "keys": [ { "t": 0.0, "p": [[-0.1, 0.0, -0.1]] }, { "t": 0.04, "p": [[-0.1, 0.1, -0.1]] } ] } ] })");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 50));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array({ { { "trajectory", trajectoryPath.generic_string() }, { "coeff", 1e4 } } });
  config["ipc-external-objects"] = nlohmann::json::array();
  config["timestep"] = .002;
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  config["solver-eps"] = 1e-8;
  config["solver-max-iter"] = 100;
  const fs::path output = tempDir.path() / "lift-output";
  config["output"] = output.generic_string();
  const fs::path configPath = tempDir.path() / "lift-config.json";
  writeTextFile(configPath, config.dump(2));
  ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);

  auto vertex0Y = [&](int frame) {
    ES::MXd state;
    EXPECT_EQ(ES::readMatrix((output / fmt::format("deform{:04d}.u", frame)).string().c_str(), state), 0);
    return state(1, 0);
  };
  // frame k is the state at t = k * 0.002: halfway up at frame 10, at the top from frame 20 on
  EXPECT_NEAR(vertex0Y(10), 0.05, 2e-3);
  EXPECT_NEAR(vertex0Y(20), 0.10, 2e-3);
  EXPECT_NEAR(vertex0Y(29), 0.10, 2e-3);
  // released at t = 0.06 (frame 30); by frame 49 it has fallen for 0.038 s, about 7 mm
  EXPECT_LT(vertex0Y(49), 0.095);
}

TEST(RunIPCSimCliGTest, ExternalObjectPlacedInsideTheClothIsRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path wall = tempDir.path() / "wall.obj";
  const fs::path cloth = tempDir.path() / "cloth.obj";
  // a vertical wall in the plane x = 0, larger than the cloth
  writeTextFile(wall, "v 0 -1 -1\nv 0 1 -1\nv 0 1 1\nv 0 -1 1\nf 1 3 2\nf 1 4 3\n");
  writeTextFile(cloth,
    "v -.1 .019 -.1\nv .1 .019 -.1\nv .1 .019 .1\nv -.1 .019 .1\nf 1 3 2\nf 1 4 3\n");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 2));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  config["g"] = { 0, 0, 0 };
  // frame 0: wall at x = -0.5, clear of the cloth; frame 1: wall at x = 0,
  // cutting through the cloth's interior
  config["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", wall.generic_string() }, { "initial-translation", { -0.5, 0.0, 0.0 } }, { "movement", { 0.5, 0.0, 0.0 } } } });
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  const fs::path output = tempDir.path() / "wall-output";
  config["output"] = output.generic_string();
  const fs::path configPath = tempDir.path() / "wall.json";
  writeTextFile(configPath, config.dump(2));

  EXPECT_NE(runCommand(shellExecutable(binary) + " --log " + quotePath(configPath)), 0);
  const fs::path logPath = output / "runIPCSim.log";
  ASSERT_TRUE(fs::exists(logPath));
  const std::string contents = readTextFile(logPath);
  EXPECT_NE(contents.find("not intersection-free"), std::string::npos) << contents;
  // frame 0 was solved and written before the frame-1 placement was rejected
  EXPECT_TRUE(fs::exists(output / "deform0000.u"));
  EXPECT_FALSE(fs::exists(output / "deform0001.u"));
}

TEST(RunIPCSimSetupGTest, LinearSolverConfigIsAppliedAndValidated)
{
  using NS = pgo::NonlinearOptimization::NewtonSolver;
  const NS::LinearSolverDefaults saved = NS::getLinearSolverDefaults();
  struct Restore
  {
    NS::LinearSolverDefaults defaults;
    ~Restore() { NS::setLinearSolverDefaults(defaults); }
  } restore{ saved };

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "solver.json";
  auto apply = [&](const nlohmann::json &fields) {
    writeTextFile(configPath, fields.dump(2));
    pgo::ConfigFileJSON config;
    if (!config.open(configPath.string().c_str()))
      throw std::runtime_error("cannot open config");
    pgo::RunSim::applyLinearSolverConfig(config);
    return NS::getLinearSolverDefaults();
  };

  NS::LinearSolverDefaults d = apply({ { "linear-solver", "eigen" }, { "pardiso-deterministic", false }, { "pardiso-thread-limit", 8 } });
  EXPECT_EQ(d.type, NS::LS_EIGEN_LDLT);
  EXPECT_FALSE(d.pardisoDeterministic);
  EXPECT_EQ(d.pardisoThreadLimit, 8);
  d = apply({ { "linear-solver", "default" } });
  EXPECT_EQ(d.type, NS::LS_DEFAULT);
  EXPECT_FALSE(d.pardisoDeterministic);  // untouched keys keep their previous values
  EXPECT_THROW(apply({ { "linear-solver", "bogus" } }), std::invalid_argument);
  EXPECT_THROW(apply({ { "pardiso-thread-limit", 0 } }), std::invalid_argument);
#if defined(PGO_HAS_ORIG_PARDISO)
  EXPECT_EQ(apply({ { "linear-solver", "pardiso" } }).type, NS::LS_PARDISO);
  EXPECT_THROW(apply({ { "linear-solver", "mkl-pardiso" } }), std::invalid_argument);
#endif
}

#if defined(PGO_HAS_ORIG_PARDISO)
TEST(RunIPCSimCliGTest, DeterministicPardisoReproducesStatesBitwiseAcrossThreadCounts)
{
  // PARDISO's IPARM(34) mode promises the identical solution for any thread
  // count up to the configured limit. With deterministic assembly on top, two
  // runs with different OMP_NUM_THREADS must write identical state files.
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path plane = tempDir.path() / "plane.obj";
  const fs::path cloth = tempDir.path() / "cloth.obj";
  writeExternalPlane(plane);
  writeTextFile(cloth,
    "v -.1 .019 -.1\nv .1 .019 -.1\nv .1 .019 .1\nv -.1 .019 .1\nf 1 3 2\nf 1 4 3\n");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 12));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  config["ipc-external-objects"] = nlohmann::json::array({ { { "filename", plane.generic_string() } } });
  config["init-vel"] = { .2, 0, 0 };
  config["timestep"] = .002;
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  config["solver-eps"] = 1e-8;
  config["solver-max-iter"] = 100;
  config["contact-friction-coeff"] = .5;
  config["ipc-friction-iterations"] = 2;
  config["deterministic-assembly"] = true;
  config["linear-solver"] = "pardiso";
  config["pardiso-deterministic"] = true;
  config["pardiso-thread-limit"] = 64;

  std::vector<std::string> states;
  for (const char *threads : { "4", "32" }) {
    const fs::path output = tempDir.path() / (std::string("threads-") + threads);
    config["output"] = output.generic_string();
    const fs::path configPath = tempDir.path() / (std::string("threads-") + threads + ".json");
    writeTextFile(configPath, config.dump(2));
    ASSERT_EQ(runCommand(std::string("OMP_NUM_THREADS=") + threads + " " + shellExecutable(binary) + " " + quotePath(configPath)), 0);
    std::string concatenated;
    for (int frame = 0; frame < 12; ++frame) {
      const fs::path state = output / fmt::format("deform{:04d}.u", frame);
      ASSERT_TRUE(fs::exists(state));
      concatenated += readTextFile(state);
    }
    states.push_back(std::move(concatenated));
  }
  ASSERT_EQ(states.size(), 2u);
  EXPECT_FALSE(states[0].empty());
  EXPECT_TRUE(states[0] == states[1]);
}
#endif

TEST(RunIPCSimCliGTest, DeterministicAssemblyReproducesStatesBitwiseAcrossRuns)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path plane = tempDir.path() / "plane.obj";
  const fs::path cloth = tempDir.path() / "cloth.obj";
  writeExternalPlane(plane);
  writeTextFile(cloth,
    "v -.1 .019 -.1\nv .1 .019 -.1\nv .1 .019 .1\nv -.1 .019 .1\nf 1 3 2\nf 1 4 3\n");
  nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 12));
  config["surface-mesh"] = cloth.generic_string();
  config["fixed-vertices"] = nlohmann::json::array();
  config["ipc-external-objects"] = nlohmann::json::array({ { { "filename", plane.generic_string() } } });
  config["init-vel"] = { .2, 0, 0 };
  config["timestep"] = .002;
  config["ipc-dhat"] = .02;
  config["ipc-kappa"] = 1.0;
  config["shell-youngs-modulus"] = 1000;
  config["shell-bending-youngs-modulus"] = 1000;
  config["shell-areal-density"] = 1.0;
  config["solver-eps"] = 1e-8;
  config["solver-max-iter"] = 100;
  config["contact-friction-coeff"] = .5;
  config["ipc-friction-iterations"] = 2;
  config["deterministic-assembly"] = true;

  std::vector<std::string> states;
  for (int run = 0; run < 2; ++run) {
    const fs::path output = tempDir.path() / ("deterministic-" + std::to_string(run));
    config["output"] = output.generic_string();
    const fs::path configPath = tempDir.path() / "deterministic.json";
    writeTextFile(configPath, config.dump(2));
    ASSERT_EQ(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0);
    std::string concatenated;
    for (int frame = 0; frame < 12; ++frame) {
      const fs::path state = output / fmt::format("deform{:04d}.u", frame);
      ASSERT_TRUE(fs::exists(state));
      concatenated += readTextFile(state);
    }
    states.push_back(std::move(concatenated));
  }
  ASSERT_EQ(states.size(), 2u);
  EXPECT_FALSE(states[0].empty());
  // Every saved displacement, velocity and acceleration must match to the bit.
  EXPECT_TRUE(states[0] == states[1]);
}

TEST(RunIPCSimCliGTest, RejectsInvalidFrictionConfiguration)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "invalid-friction.json";
  const nlohmann::json valid = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 0));
  for (const auto &[key, value] : std::vector<std::pair<std::string, double>>{
         { "contact-friction-coeff", -.1 }, { "ipc-friction-epsv", 0 },
         { "ipc-friction-iterations", 0 }, { "timestep", 0 } }) {
    auto config = valid;
    config[key] = value;
    writeTextFile(configPath, config.dump(2));
    EXPECT_NE(pgo::SimulationRunner::runIPCSimulationFromConfig(configPath), 0) << key;
  }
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

TEST(RunIPCSimCliGTest, TetStaticIPCSmokeWritesFiniteStateAndSurface)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-ipc-static.json";
  const fs::path fixedVerticesPath = tempDir.path() / "tet-static-fixed.txt";
  writeTextFile(fixedVerticesPath, "0\n4\n20\n");
  std::string config = makeStaticConfig(makeTetIPCConfig(tempDir.path(), 1));
  config = replaceTextOnce(
    std::move(config),
    quotePath(tetIPCExampleDir() / "box-fixed.txt"),
    quotePath(fixedVerticesPath));
  writeTextFile(configPath, config);

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  expectFiniteStaticOutput(tempDir.path() / "tet-output");
}

TEST(RunIPCSimCliGTest, CubicStaticIPCSharedDispatcherWritesFiniteStateAndSurface)
{
  initializeRunIPCSimTestEnvironment();

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "cubic-ipc-static.json";
  const fs::path fixedVerticesPath = tempDir.path() / "cubic-static-fixed.txt";
  writeTextFile(fixedVerticesPath, "0\n4\n20\n");
  std::string config = makeStaticConfig(makeCubicIPCConfig(tempDir.path(), 1));
  config = replaceTextOnce(
    std::move(config),
    quotePath(cubicIPCExampleDir() / "box-fixed.txt"),
    quotePath(fixedVerticesPath));
  writeTextFile(configPath, config);

  ASSERT_EQ(pgo::SimulationRunner::runSimulationFromConfig(configPath), 0);
  expectFiniteStaticOutput(tempDir.path() / "cubic-output");
}

TEST(RunIPCSimCliGTest, ShellStaticIPCSmokeWritesFiniteStateAndSurface)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));

  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-ipc-static.json";
  std::string config = makeStaticConfig(makeShellIPCConfig(tempDir.path(), 1));
  config = replaceTextOnce(std::move(config),
    "\"init-disp\": [0, 0, 0]", "\"init-disp\": [0.01, 0, 0]");
  writeTextFile(configPath, config);

  std::ostringstream command;
  command << shellExecutable(binary)
          << " "
          << quotePath(configPath);

  ASSERT_EQ(runCommand(command.str()), 0);
  expectFiniteStaticOutput(tempDir.path() / "shell-output");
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

TEST(RunIPCSimSetupGTest, RelativeDhatScalesWithSurfaceBoundingBoxDiagonal)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "relative-dhat.json";

  auto diagonalOf = [](const fs::path &objPath, double scale) {
    pgo::Mesh::TriMeshGeo mesh;
    EXPECT_TRUE(mesh.load(objPath.string()));
    for (int vi = 0; vi < mesh.numVertices(); ++vi)
      mesh.pos(vi) *= scale;
    return pgo::Mesh::BoundingBox(mesh.positions()).sides().norm();
  };

  // shell path
  {
    nlohmann::json config = nlohmann::json::parse(makeShellIPCConfig(tempDir.path(), 1, false));
    config["ipc-dhat-relative"] = 0.002;
    config["ipc-kappa"] = 3000.0;
    writeTextFile(configPath, config.dump(2));
    pgo::ConfigFileJSON jconfig;
    ASSERT_TRUE(jconfig.open(configPath.string().c_str()));
    const auto context = pgo::RunIPCSim::buildShellIpcSimulation(jconfig);
    const double diagonal = diagonalOf(fs::path(kShellExampleDir) / "shell.obj", 1.0);
    EXPECT_GT(diagonal, 0.0);
    EXPECT_DOUBLE_EQ(context.collisionHandler->getIPCParameters().dhat, 0.002 * diagonal);
    EXPECT_DOUBLE_EQ(context.collisionHandler->getIPCParameters().kappa, 3000.0);
  }

  // tet path, with a non-unit scene scale applied before the box is measured
  for (double scale : { 1.0, 2.5 }) {
    nlohmann::json config = nlohmann::json::parse(makeTetIPCConfig(tempDir.path(), 1, scale, false));
    config["ipc-dhat-relative"] = 0.01;
    config["ipc-kappa"] = 10.0;
    writeTextFile(configPath, config.dump(2));
    pgo::ConfigFileJSON jconfig;
    ASSERT_TRUE(jconfig.open(configPath.string().c_str()));
    const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(jconfig);
    const double diagonal = diagonalOf(tetIPCExampleDir() / "box.obj", scale);
    EXPECT_GT(diagonal, 0.0);
    EXPECT_DOUBLE_EQ(context.collisionHandler->getIPCParameters().dhat, 0.01 * diagonal) << "scale=" << scale;
  }

  // invalid combinations
  for (const auto &[key, value] : std::vector<std::pair<std::string, double>>{
         { "ipc-dhat-relative", 0.0 }, { "ipc-dhat-relative", -0.002 }, { "ipc-dhat", 0.0 } }) {
    nlohmann::json config = nlohmann::json::parse(makeTetIPCConfig(tempDir.path(), 1, 1.0, false));
    config[key] = value;
    config["ipc-kappa"] = 10.0;
    writeTextFile(configPath, config.dump(2));
    pgo::ConfigFileJSON jconfig;
    ASSERT_TRUE(jconfig.open(configPath.string().c_str()));
    EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(jconfig), std::invalid_argument) << key << "=" << value;
  }
  {
    nlohmann::json config = nlohmann::json::parse(makeTetIPCConfig(tempDir.path(), 1));
    config["ipc-dhat-relative"] = 0.002;  // together with the absolute ipc-dhat already present
    writeTextFile(configPath, config.dump(2));
    pgo::ConfigFileJSON jconfig;
    ASSERT_TRUE(jconfig.open(configPath.string().c_str()));
    EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(jconfig), std::invalid_argument);
  }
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

TEST(RunIPCSimSetupGTest, RemovedAnalyticFloorFieldsAreRejected)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-removed-floor.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["use-floor"] = true;
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, ElasticHessianProjectionChangesShellTetAndCubicTangents)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const auto path = tempDir.path() / "projection.json";
  for (const auto &input : { makeShellIPCConfig(tempDir.path(), 0), makeTetIPCConfig(tempDir.path(), 0),
         makeCubicIPCConfig(tempDir.path(), 0) }) {
    writeTextFile(path, input);
    pgo::ConfigFileJSON config(path.string().c_str());
    const bool shell = !config.exist("tet-mesh") && !config.exist("cubic-mesh");
    auto tangent = [&]() {
      const auto context = shell ? pgo::RunIPCSim::buildShellIpcSimulation(config) : pgo::RunIPCSim::buildVolumeIpcSimulation(config);
      ES::SpMatD H;
      context.elasticEnergy->createHessian(H);
      context.elasticEnergy->hessian(-0.4 * context.simulationRestPosition, H);
      return H;
    };
    const auto defaultH = tangent();
    config.handle()["project-elastic-hessian"] = true;
    EXPECT_TRUE(tangent().isApprox(defaultH));
    config.handle()["project-elastic-hessian"] = false;
    const auto rawH = tangent();
    EXPECT_GT((rawH - defaultH).norm(), 1e-6 * defaultH.norm());
    if (shell) {
      config.handle().erase("project-elastic-hessian");
      config.handle()["project-shell-hessian"] = false;
      EXPECT_TRUE(tangent().isApprox(rawH));
      config.handle()["project-elastic-hessian"] = true;
      EXPECT_THROW(tangent(), std::invalid_argument);
    }
  }
}

TEST(RunIPCSimSetupGTest, ShellArealDensityScalesMassAndRejectsNonPositiveMaterial)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-material.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  const double defaultMass = pgo::RunIPCSim::buildShellIpcSimulation(config).M.sum();

  config.handle()["shell-areal-density"] = 0.25;
  EXPECT_NEAR(pgo::RunIPCSim::buildShellIpcSimulation(config).M.sum(), defaultMass * 0.25 / 100.0, 1e-9 * defaultMass);

  config.handle()["shell-bending-youngs-modulus"] = 0.0;
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, ShellZeroRestCurvatureMakesCurvedRestCarryBendingEnergy)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path meshPath = tempDir.path() / "paraboloid.obj";
  const fs::path configPath = tempDir.path() / "shell-flat-rest.json";

  // 5x5 grid bent into a paraboloid: nonzero rest curvature, curved rest metric.
  {
    std::ostringstream obj;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j) {
        const double x = -0.4 + 0.2 * i, y = -0.4 + 0.2 * j;
        obj << "v " << x << " " << y << " " << 0.5 * (x * x + y * y) << "\n";
      }
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) {
        const int a = i * 5 + j + 1, b = a + 1, c = a + 6, d = a + 5;
        obj << "f " << a << " " << b << " " << c << "\n";
        obj << "f " << a << " " << c << " " << d << "\n";
      }
    writeTextFile(meshPath, obj.str());
  }

  std::ostringstream json;
  json << "{\n"
       << "  \"surface-mesh\": " << quotePath(meshPath) << ",\n"
       << "  \"fixed-vertices\": [],\n"
       << "  \"g\": [0, 0, 0],\n"
       << "  \"init-vel\": [0, 0, 0],\n"
       << "  \"init-disp\": [0, 0, 0],\n"
       << "  \"scale\": 1.0,\n"
       << "  \"timestep\": 0.001,\n"
       << "  \"num-timestep\": 0,\n"
       << "  \"damping-params\": [0, 0],\n"
       << "  \"sim-type\": \"dynamic\",\n"
       << "  \"solver-eps\": 1e-4,\n"
       << "  \"solver-max-iter\": 5,\n"
       << "  \"elastic-material\": \"koiter-stvk\",\n"
       << "  \"dump-interval\": 1,\n"
       << "  \"output\": " << quotePath(tempDir.path() / "shell-flat-rest-output") << ",\n"
       << "  \"ipc-heuristic\": true,\n"
       << "  \"contact-model\": \"ipc\"\n"
       << "}\n";
  writeTextFile(configPath, json.str());

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  const ES::VXd zero = ES::VXd::Zero(context.simulationRestPosition.size());
  const double restEnergyWithCurvature = context.elasticEnergy->func(zero);
  EXPECT_LT(restEnergyWithCurvature, 1e-9);

  config.handle()["shell-zero-rest-curvature"] = true;
  context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  const double restEnergyFlatRest = context.elasticEnergy->func(zero);
  EXPECT_GT(restEnergyFlatRest, 1e-6);
  EXPECT_TRUE(std::isfinite(restEnergyFlatRest));
}

TEST(RunIPCSimSetupGTest, ShellPoissonRatioIsConfigurableAndValidated)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-poisson.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));

  auto elementParams = [&]() {
    testing::internal::CaptureStdout();
    const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
    const std::string log = testing::internal::GetCapturedStdout();
    const std::size_t start = log.find("element-params=[");
    EXPECT_NE(start, std::string::npos) << log;
    return log.substr(start, log.find("]", start) - start + 1);
  };

  // default: 0.4 for both membrane and bending
  EXPECT_NE(elementParams().find(", 0.4, "), std::string::npos);
  config.handle()["shell-poisson-ratio"] = 0.3;
  std::string params = elementParams();
  EXPECT_NE(params.find(", 0.3, "), std::string::npos) << params;
  EXPECT_EQ(params.find(", 0.4, "), std::string::npos) << params;  // bending follows the membrane value
  config.handle()["shell-bending-poisson-ratio"] = 0.1;
  params = elementParams();
  EXPECT_NE(params.find(", 0.3, "), std::string::npos) << params;
  EXPECT_NE(params.find(", 0.1, "), std::string::npos) << params;

  for (double bad : { 0.5, 0.75, -1.0, std::numeric_limits<double>::infinity() }) {
    config.handle()["shell-poisson-ratio"] = bad;
    EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument) << bad;
  }
  config.handle()["shell-poisson-ratio"] = 0.3;
  config.handle()["shell-bending-poisson-ratio"] = 0.5;
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, VertexTrajectoryLoaderParsesSamplesAndValidates)
{
  const std::string valid = R"({
    "format": "pgo-vertex-trajectory", "version": 1, "space": "position", "interpolation": "linear",
    "tracks": [
      { "name": "clamp", "vertices": [7, 3], "release-time": 1.5,
        "keys": [
          { "t": 0.0, "p": [[0, 0, 0], [1, 0, 0]] },
          { "t": 1.0, "p": [[0, 2, 0], [1, 2, 0]] },
          { "t": 2.0, "p": [[0, 2, 4], [1, 2, 4]] } ] },
      { "vertices": [5], "keys": [ { "t": 0.5, "p": [[9, 9, 9]] } ] } ] })";
  const auto trajectory = pgo::RunSim::parseVertexTrajectory(valid, "test");
  ASSERT_EQ(trajectory.tracks.size(), 2u);
  EXPECT_EQ(trajectory.space, pgo::RunSim::VertexTrajectory::Space::Position);
  const auto &clamp = trajectory.tracks[0];
  EXPECT_EQ(clamp.name, "clamp");
  // vertices are stored ascending and the positions follow them
  ASSERT_EQ(clamp.vertices, (std::vector<int>{ 3, 7 }));
  EXPECT_DOUBLE_EQ(clamp.keyPositions[0][0], 1.0);
  EXPECT_DOUBLE_EQ(clamp.keyPositions[0][3], 0.0);
  ASSERT_TRUE(clamp.releaseTime.has_value());
  EXPECT_DOUBLE_EQ(*clamp.releaseTime, 1.5);
  EXPECT_TRUE(clamp.isActiveAt(1.49));
  EXPECT_FALSE(clamp.isActiveAt(1.5));
  // hold before the first key, interpolate between keys, hold after the last
  EXPECT_DOUBLE_EQ(clamp.sampleAt(-1.0)[1], 0.0);
  EXPECT_DOUBLE_EQ(clamp.sampleAt(0.25)[1], 0.5);
  EXPECT_DOUBLE_EQ(clamp.sampleAt(0.25)[4], 0.5);
  EXPECT_DOUBLE_EQ(clamp.sampleAt(1.5)[2], 2.0);
  EXPECT_DOUBLE_EQ(clamp.sampleAt(1.5)[1], 2.0);
  EXPECT_DOUBLE_EQ(clamp.sampleAt(9.0)[2], 4.0);
  EXPECT_DOUBLE_EQ(clamp.peakSpeed(), 4.0);
  EXPECT_DOUBLE_EQ(trajectory.lastKeyTime(), 2.0);
  const auto &single = trajectory.tracks[1];
  EXPECT_EQ(single.name, "tracks[1]");
  EXPECT_FALSE(single.releaseTime.has_value());
  EXPECT_TRUE(single.isActiveAt(1e9));
  EXPECT_DOUBLE_EQ(single.sampleAt(3.0)[0], 9.0);
  EXPECT_DOUBLE_EQ(single.peakSpeed(), 0.0);

  auto rejects = [](const std::string &text) {
    EXPECT_THROW(pgo::RunSim::parseVertexTrajectory(text, "test"), std::invalid_argument) << text;
  };
  rejects("not json");
  rejects(R"({"format": "other", "version": 1, "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 2, "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "space": "world", "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "interpolation": "cubic", "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": []})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [], "keys": [{"t": 0, "p": []}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "keys": []}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0],[1,1,1]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "keys": [{"t": 1, "p": [[0,0,0]]}, {"t": 1, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0, 0], "keys": [{"t": 0, "p": [[0,0,0],[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [-1], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}, {"vertices": [0], "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  rejects(R"({"format": "pgo-vertex-trajectory", "version": 1, "tracks": [{"vertices": [0], "release-time": "soon", "keys": [{"t": 0, "p": [[0,0,0]]}]}]})");
  EXPECT_THROW(pgo::RunSim::loadVertexTrajectory("/nonexistent/trajectory.json"), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, InitialSurfaceMeshSetsPerVertexInitialDisplacement)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-initial.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));

  // an initial mesh with the rest topology, every vertex shifted by (1, 2, 3) * index
  pgo::Mesh::TriMeshGeo rest;
  ASSERT_TRUE(rest.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  pgo::Mesh::TriMeshGeo initial = rest;
  for (int vi = 0; vi < initial.numVertices(); ++vi)
    initial.pos(vi) += ES::V3d(1.0, 2.0, 3.0) * 1e-3 * vi;
  const fs::path initialPath = tempDir.path() / "initial.obj";
  ASSERT_TRUE(initial.save(initialPath.string()));

  config.handle()["initial-surface-mesh"] = initialPath.generic_string();
  config.handle()["init-disp"] = { 0.5, 0.0, 0.0 };
  config.handle()["scale"] = 2.0;
  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  ASSERT_EQ(context.initialDisplacement.size(), 3 * rest.numVertices());
  for (int vi = 0; vi < rest.numVertices(); ++vi) {
    const ES::V3d expected = ES::V3d(0.5, 0.0, 0.0) + 2.0 * ES::V3d(1.0, 2.0, 3.0) * 1e-3 * vi;
    EXPECT_LT((context.initialDisplacement.segment<3>(3 * vi) - expected).norm(), 1e-12) << vi;
  }

  // a mesh with a different vertex count is rejected, and so is the volume path
  pgo::Mesh::TriMeshGeo wrong = rest;
  wrong.addPos(ES::V3d(0, 0, 0));
  const fs::path wrongPath = tempDir.path() / "wrong.obj";
  ASSERT_TRUE(wrong.save(wrongPath.string()));
  config.handle()["initial-surface-mesh"] = wrongPath.generic_string();
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);

  const fs::path tetConfigPath = tempDir.path() / "tet-initial.json";
  writeTextFile(tetConfigPath, makeTetIPCConfig(tempDir.path(), 0));
  pgo::ConfigFileJSON tetConfig;
  ASSERT_TRUE(tetConfig.open(tetConfigPath.string().c_str()));
  tetConfig.handle()["initial-surface-mesh"] = initialPath.generic_string();
  EXPECT_THROW(pgo::RunIPCSim::buildVolumeIpcSimulation(tetConfig), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, TrajectoryFixedVerticesBuildOnePullingPerTrack)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-trajectory.json";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  const fs::path trajectoryPath = tempDir.path() / "trajectory.json";
  writeTextFile(trajectoryPath, R"({
    "format": "pgo-vertex-trajectory", "version": 1, "space": "displacement",
    "tracks": [
      { "name": "a", "vertices": [0, 1], "release-time": 0.2,
        "keys": [ { "t": 0.0, "p": [[0, 0, 0], [0, 0, 0]] }, { "t": 0.1, "p": [[0, 0.1, 0], [0, 0.1, 0]] } ] },
      { "name": "b", "vertices": [2], "keys": [ { "t": 0.0, "p": [[0.01, 0, 0]] } ] } ] })");

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["fixed-vertices"] = nlohmann::json::array({ { { "trajectory", trajectoryPath.generic_string() }, { "coeff", 500.0 } } });
  config.handle()["scale"] = 2.0;
  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  EXPECT_TRUE(context.pullingEnergies.empty());
  ASSERT_EQ(context.trajectoryPullings.size(), 2u);
  const auto &a = context.trajectoryPullings[0];
  EXPECT_EQ(a.track.name, "a");
  EXPECT_DOUBLE_EQ(a.coeff, 500.0);
  EXPECT_EQ(a.space, pgo::RunSim::VertexTrajectory::Space::Displacement);
  // displacement space: target = scaled rest + scale * displacement
  const ES::VXd target = a.targetAt(0.05);
  ASSERT_EQ(target.size(), 6);
  for (int i = 0; i < 2; ++i) {
    const ES::V3d rest = context.simulationRestPosition.segment<3>(3 * a.track.vertices[i]);
    EXPECT_LT((target.segment<3>(3 * i) - (rest + ES::V3d(0.0, 0.1, 0.0))).norm(), 1e-12);
  }
  EXPECT_FALSE(a.track.isActiveAt(0.2));
  EXPECT_TRUE(context.trajectoryPullings[1].track.isActiveAt(1e6));

  // an entry cannot mix the two forms, and out-of-range vertices are rejected
  config.handle()["fixed-vertices"] = nlohmann::json::array({ { { "trajectory", trajectoryPath.generic_string() },
    { "filename", (fs::path(kShellExampleDir) / "shell-fixed.txt").generic_string() }, { "movement", { 0, 0, 0 } }, { "coeff", 1.0 } } });
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  writeTextFile(trajectoryPath, R"({"format": "pgo-vertex-trajectory", "version": 1,
    "tracks": [ { "vertices": [999999], "keys": [ { "t": 0.0, "p": [[0, 0, 0]] } ] } ] })");
  config.handle()["fixed-vertices"] = nlohmann::json::array({ { { "trajectory", trajectoryPath.generic_string() }, { "coeff", 1.0 } } });
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, KinematicExternalObjectIsPlacedPerFrameLikeTheSampledRunner)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-kinematic.json";
  const fs::path externalPath = tempDir.path() / "external-plane.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalPath, -0.2);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  addIPCExternalObject(config, externalPath, nlohmann::json::array({ 0.0, 0.1, 0.0 }));
  const auto specs = pgo::RunIPCSim::parseIPCExternalObjectSpecs(config);
  ASSERT_EQ(specs.size(), 1u);
  EXPECT_DOUBLE_EQ(specs[0].movement[1], 0.1);

  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  ASSERT_EQ(context.kinematicExternalObjects.size(), 1u);
  const auto &object = context.kinematicExternalObjects[0];
  EXPECT_TRUE(object.moves());
  EXPECT_EQ(object.firstSurfaceVertex, context.surfaceMesh.numVertices());
  EXPECT_EQ(object.baseVertices.rows(), 4);
  EXPECT_DOUBLE_EQ(object.baseVertices(0, 1), -0.2);

  auto externalY = [&](int localVertex) {
    return context.collisionHandler->getSurfaceRestPositions()[3 * (object.firstSurfaceVertex + localVertex) + 1];
  };
  auto deformableY = [&]() {
    return context.collisionHandler->getSurfaceRestPositions()[1];
  };
  const double deformableYAtRest = deformableY();

  // frame k of an 11-frame run: base + movement * k / 10
  pgo::RunIPCSim::placeIPCKinematicObjects(*context.collisionHandler, context.kinematicExternalObjects, 5, 11);
  for (int lv = 0; lv < 4; ++lv)
    EXPECT_NEAR(externalY(lv), -0.2 + 0.05, 1e-15);
  pgo::RunIPCSim::placeIPCKinematicObjects(*context.collisionHandler, context.kinematicExternalObjects, 10, 11);
  for (int lv = 0; lv < 4; ++lv)
    EXPECT_NEAR(externalY(lv), -0.1, 1e-15);
  // a one-frame run keeps the base placement, and frame 0 is always the base
  pgo::RunIPCSim::placeIPCKinematicObjects(*context.collisionHandler, context.kinematicExternalObjects, 0, 1);
  for (int lv = 0; lv < 4; ++lv)
    EXPECT_DOUBLE_EQ(externalY(lv), -0.2);
  EXPECT_DOUBLE_EQ(deformableY(), deformableYAtRest);
}

TEST(RunIPCSimSetupGTest, ShellExternalObjectBuildsCombinedCollisionSurfaceOnly)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-external.json";
  const fs::path externalPath = tempDir.path() / "external-plane.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalPath, -0.2, true);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  addIPCExternalObject(config, externalPath);
  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);

  ASSERT_NE(context.collisionHandler, nullptr);
  EXPECT_EQ(context.collisionHandler->getNumSurfaceVertices(), context.surfaceMesh.numVertices() + 4);
  EXPECT_EQ(context.collisionHandler->getNumSurfaceTriangles(), context.surfaceMesh.numTriangles() + 2);
  EXPECT_EQ(context.surfaceRestPositions.size(), context.surfaceMesh.numVertices() * 3);
  EXPECT_EQ(context.surfaceFromSimulationDispMap.rows(), context.surfaceMesh.numVertices() * 3);
  for (int vi = 0; vi < context.surfaceMesh.numVertices(); ++vi)
    EXPECT_TRUE(context.collisionHandler->isSurfaceVertexDeformable(vi));
  for (int vi = context.surfaceMesh.numVertices(); vi < context.collisionHandler->getNumSurfaceVertices(); ++vi)
    EXPECT_FALSE(context.collisionHandler->isSurfaceVertexDeformable(vi));
}

TEST(RunIPCSimSetupGTest, VolumeExternalObjectPreservesDeformableEmbeddingColumns)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "tet-external.json";
  const fs::path externalPath = tempDir.path() / "external-plane.obj";
  writeTextFile(configPath, makeTetIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalPath, -0.2);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  addIPCExternalObject(config, externalPath);
  const auto context = pgo::RunIPCSim::buildVolumeIpcSimulation(config);

  EXPECT_EQ(context.collisionHandler->getNumSurfaceVertices(), context.surfaceMesh.numVertices() + 4);
  EXPECT_EQ(context.collisionHandler->getNumSurfaceTriangles(), context.surfaceMesh.numTriangles() + 2);
  EXPECT_EQ(context.collisionHandler->getNumDOFs(), context.surfaceFromSimulationDispMap.cols());
  EXPECT_EQ(context.surfaceFromSimulationDispMap.rows(), context.surfaceMesh.numVertices() * 3);
}

TEST(RunIPCSimSetupGTest, ShellSupportsMultipleExternalObjects)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-multiple-external.json";
  const fs::path externalA = tempDir.path() / "external-a.obj";
  const fs::path externalB = tempDir.path() / "external-b.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalA, -0.2);
  writeExternalPlane(externalB, -0.4);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", externalA.generic_string() }, { "scale", 1.0 }, { "initial-translation", { 0.0, 0.0, 0.0 } }, { "movement", { 0.0, 0.0, 0.0 } } },
      { { "filename", externalB.generic_string() }, { "scale", 1.0 }, { "initial-translation", { 0.0, 0.0, 0.0 } }, { "movement", { 0.0, 0.0, 0.0 } } } });
  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);
  EXPECT_EQ(context.collisionHandler->getNumSurfaceVertices(), context.surfaceMesh.numVertices() + 8);
  EXPECT_EQ(context.collisionHandler->getNumSurfaceTriangles(), context.surfaceMesh.numTriangles() + 4);
}

TEST(RunIPCSimSetupGTest, ShellSceneAndExternalScalesAreIndependentAndPrecedeInitialDisplacement)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-scaled-external.json";
  const fs::path externalPath = tempDir.path() / "external-plane.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalPath, -0.25);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["scale"] = 2.0;
  config.handle()["init-disp"] = { 0.1, -0.2, 0.3 };
  addIPCExternalObject(config, externalPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), 3.0,
    nlohmann::json::array({ 0.5, 1.0, -0.25 }));
  const auto context = pgo::RunIPCSim::buildShellIpcSimulation(config);

  pgo::Mesh::TriMeshGeo rawSurface;
  ASSERT_TRUE(rawSurface.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  EXPECT_TRUE(context.surfaceMesh.pos(0).isApprox(rawSurface.pos(0) * 2.0, 1e-14));
  EXPECT_TRUE(context.initialDisplacement.segment<3>(0).isApprox(ES::V3d(0.1, -0.2, 0.3), 1e-14));
  EXPECT_TRUE(context.initialDisplacement.tail<3>().isApprox(ES::V3d(0.1, -0.2, 0.3), 1e-14));

  const ES::VXd &combinedRest = context.collisionHandler->getSurfaceRestPositions();
  const int externalOffset = context.surfaceMesh.numVertices() * 3;
  EXPECT_TRUE(combinedRest.segment<3>(externalOffset).isApprox(ES::V3d(-2.5, 0.25, -3.25), 1e-14));
}

TEST(RunIPCSimSetupGTest, ExternalObjectValidationRejectsUnsupportedInputs)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-external-errors.json";
  const fs::path validPath = tempDir.path() / "valid.obj";
  const fs::path emptyPath = tempDir.path() / "empty.obj";
  const fs::path repeatedPath = tempDir.path() / "repeated.obj";
  const fs::path zeroAreaPath = tempDir.path() / "zero-area.obj";
  const fs::path nonFiniteAreaPath = tempDir.path() / "non-finite-area.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(validPath);
  writeTextFile(emptyPath, "v 0 0 0\n");
  writeTextFile(repeatedPath, "v 0 0 0\nv 1 0 0\nf 1 2 2\n");
  writeTextFile(zeroAreaPath, "v 0 0 0\nv 1 0 0\nv 2 0 0\nf 1 2 3\n");
  writeTextFile(nonFiniteAreaPath,
    "v 1e308 0 0\nv 0 1e308 0\nv 0 0 1e308\nf 1 2 3\n");

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));

  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", validPath.generic_string() }, { "movement", { 0.0, 0.0, 0.0 } } } });
  EXPECT_NO_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config));
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), 0.0);
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), "bad");
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), std::numeric_limits<double>::infinity());
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);

  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", validPath.generic_string() }, { "scale", 1.0 }, { "movement", { 0.0, 0.0, 0.0 } } } });
  EXPECT_NO_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config));
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), 1.0,
    nlohmann::json::array({ 0.0, 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), 1.0,
    nlohmann::json::array({ 0.0, "bad", 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0, 0.0 }), 1.0,
    nlohmann::json::array({ 0.0, std::numeric_limits<double>::infinity(), 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);

  // kinematic movement is accepted; malformed movement is not
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.1, 0.0 }));
  EXPECT_NO_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config));
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.1 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, "bad", 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, std::numeric_limits<double>::infinity(), 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, "bad", 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, validPath, nlohmann::json::array({ 0.0, std::numeric_limits<double>::infinity(), 0.0 }));
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, tempDir.path() / "missing.obj");
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, emptyPath);
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, repeatedPath);
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, zeroAreaPath);
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  addIPCExternalObject(config, nonFiniteAreaPath);
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);

  config.handle().erase("ipc-external-objects");
  config.handle()["external-objects"] = nlohmann::json::array();
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  config.handle().erase("external-objects");

  config.handle()["ipc-external-objects"] = "not-an-array";
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
  config.handle()["scale"] = 0.0;
  config.handle()["ipc-external-objects"] = nlohmann::json::array();
  EXPECT_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config), std::invalid_argument);
}

TEST(RunIPCSimSetupGTest, ExternalObjectDefaultsAndTypedMovementArePreserved)
{
  initializeRunIPCSimTestEnvironment();
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-external-defaults.json";
  const fs::path externalPath = tempDir.path() / "external-plane.obj";
  writeTextFile(configPath, makeShellIPCConfig(tempDir.path(), 0));
  writeExternalPlane(externalPath, -0.2);

  pgo::ConfigFileJSON config;
  ASSERT_TRUE(config.open(configPath.string().c_str()));
  config.handle()["ipc-external-objects"] = nlohmann::json::array(
    { { { "filename", externalPath.generic_string() } } });

  const auto specs = pgo::RunIPCSim::parseIPCExternalObjectSpecs(config);
  ASSERT_EQ(specs.size(), 1u);
  EXPECT_EQ(specs[0].path, externalPath);
  EXPECT_DOUBLE_EQ(specs[0].scale, 1.0);
  EXPECT_TRUE(specs[0].initialTranslation.isZero(0.0));
  EXPECT_TRUE(specs[0].movement.isZero(0.0));
  EXPECT_NO_THROW(pgo::RunIPCSim::buildShellIpcSimulation(config));
}

TEST(RunIPCSimCliGTest, StaticRestartRequestIsRejected)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "shell-static-restart.json";
  std::string config = makeStaticConfig(makeShellIPCConfig(tempDir.path(), 1));
  config = addBoolConfigField(std::move(config), "restart-from-u", true);
  writeTextFile(configPath, config);

  // The rejection must be a clean exit code, not a crash inside the error path.
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(configPath))), 1);
}

TEST(RunIPCSimCliGTest, EarlyConfigErrorsExitCleanly)
{
  const fs::path binary = runIPCSimBinaryPath();
  ASSERT_FALSE(binary.empty());
  ASSERT_TRUE(fs::exists(binary));
  ScopedTempDir tempDir;

  // Errors raised before the runner configures logging used to dereference a
  // null logger and crash with SIGSEGV; each must exit with status 1 instead.
  const fs::path missingConfig = tempDir.path() / "does-not-exist.json";
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingConfig))), 1);

  const fs::path badSimType = tempDir.path() / "bad-sim-type.json";
  writeTextFile(badSimType, replaceTextOnce(makeShellIPCConfig(tempDir.path(), 1), "\"sim-type\": \"dynamic\"", "\"sim-type\": \"bogus\""));
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(badSimType))), 1);

  const fs::path missingGravity = tempDir.path() / "missing-g.json";
  writeTextFile(missingGravity, "{\n  \"scale\": 1.0\n}\n");
  EXPECT_EQ(exitCodeOf(runCommand(shellExecutable(binary) + " " + quotePath(missingGravity))), 1);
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
  EXPECT_NE(runCommand(command), 0);

  ES::MXd wrongSize = ES::MXd::Zero(2, 2);
  ASSERT_EQ(ES::writeMatrix(restartPath.string().c_str(), wrongSize), 0);
  EXPECT_NE(runCommand(command), 0);

  pgo::Mesh::TriMeshGeo mesh;
  ASSERT_TRUE(mesh.load((fs::path(kShellExampleDir) / "shell.obj").string()));
  ES::MXd nonFinite = ES::MXd::Zero(mesh.numVertices() * 3, 3);
  nonFinite(0, 0) = std::numeric_limits<double>::quiet_NaN();
  ASSERT_EQ(ES::writeMatrix(restartPath.string().c_str(), nonFinite), 0);
  EXPECT_NE(runCommand(command), 0);
}
