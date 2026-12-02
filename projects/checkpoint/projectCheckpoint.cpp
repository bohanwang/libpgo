#include "projectCheckpoint.h"
#include "configFileJSON.h"

#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace fs = std::filesystem;
namespace pgo::Checkpoint
{
std::string frameName(int step)
{
  std::ostringstream name;
  name << "frame_" << std::setw(6) << std::setfill('0') << step;
  return name.str();
}

static std::string meshFingerprint(const fs::path &obj)
{
  // FNV-1a of the OBJ bytes binds vertex ordering and topology to the state.
  std::ifstream input(obj, std::ios::binary);
  if (!input)
    throw std::runtime_error("Cannot open mesh: " + obj.string());
  std::array<char, 16384> block;
  std::uint64_t hash = 14695981039346656037ULL;
  while (input.read(block.data(), block.size()) || input.gcount()) {
    for (std::streamsize i = 0; i < input.gcount(); ++i)
      hash = (hash ^ static_cast<unsigned char>(block[i])) * 1099511628211ULL;
  }
  if (!input.eof())
    throw std::runtime_error("Cannot read mesh: " + obj.string());
  return std::to_string(hash);
}

nlohmann::json checkpointIdentity(const ConfigFileJSON &config)
{
  auto identity = config.handle();
  identity.erase("output");
  identity.erase("threads");
  identity["surface-mesh"] = meshFingerprint(config.getResolvedPath("surface-mesh", 1));
  return identity;
}

void writeReport(const fs::path &path, const nlohmann::json &report)
{
  const auto temporary = path.string() + ".tmp";
  std::ofstream stream;
  stream.exceptions(std::ios::failbit | std::ios::badbit);
  stream.open(temporary);
  stream << report.dump(2) << '\n';
  stream.close();
  fs::rename(temporary, path);
}

void saveFrame(const fs::path &output, const nlohmann::json &identity, const nlohmann::json &report, const EigenSupport::VXd &u)
{
  const auto frame = output / frameName(report.at("step").get<int>());
  const auto staging = output / (".pending-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  if (!fs::create_directory(staging))
    throw std::runtime_error("Cannot reserve temporary checkpoint directory.");
  try {
    const auto state = staging / "state.u";
    if (EigenSupport::writeMatrix(state.string().c_str(), u) ||
        fs::file_size(state) != 3*sizeof(int) + u.size()*sizeof(double))
      throw std::runtime_error("Cannot write checkpoint displacement.");
    writeReport(staging / "step.json", {{"version", 1}, {"case", identity}, {"report", report}});
    fs::rename(staging, frame);
  }
  catch (...) {
    fs::remove_all(staging);
    throw;
  }
}

void checkOutputHistory(const fs::path &output, const fs::path &resume, int lastStep)
{
  // In-place continuation may only append to its own accepted history.
  for (const auto &entry : fs::directory_iterator(output)) {
    const auto name = entry.path().filename().string();
    if (name.rfind("frame_", 0) != 0)
      continue;
    const int existingStep = std::stoi(name.substr(6));
    if (resume.empty() || !fs::equivalent(fs::canonical(resume).parent_path(), output) || existingStep > lastStep)
      throw std::runtime_error("Output contains an existing checkpoint history. Resume its latest frame or choose a fresh output.");
  }
}

nlohmann::json loadFrame(const fs::path &frame, const nlohmann::json &identity, EigenSupport::VXd &u, NormalizeCase normalize)
{
  std::ifstream input(frame / "step.json");
  const auto saved = nlohmann::json::parse(input);
  const auto &report = saved.at("report");
  auto savedCase = saved.at("case");
  if (normalize)
    normalize(savedCase);
  if (saved.at("version") != 1 || savedCase != identity || report.at("status") != "converged")
    throw std::runtime_error("Checkpoint does not match this case or was not accepted.");
  const auto state = frame / "state.u";
  if (fs::file_size(state) != 3*sizeof(int) + u.size()*sizeof(double) ||
      EigenSupport::readMatrix(state.string().c_str(), u, 0) || !u.allFinite())
    throw std::runtime_error("Invalid checkpoint displacement.");
  return report;
}
}
