#pragma once

#include "EigenSupport.h"
#include <filesystem>
#include <nlohmann/json.hpp>

namespace pgo { class ConfigFileJSON; }

namespace pgo::Checkpoint
{
std::string frameName(int step);
nlohmann::json checkpointIdentity(const ConfigFileJSON &config);
void writeReport(const std::filesystem::path &path, const nlohmann::json &report);
void saveFrame(const std::filesystem::path &output, const nlohmann::json &identity,
  const nlohmann::json &report, const EigenSupport::VXd &u);
void checkOutputHistory(const std::filesystem::path &output, const std::filesystem::path &resume, int lastStep);
using NormalizeCase = void (*)(nlohmann::json &);
nlohmann::json loadFrame(const std::filesystem::path &frame, const nlohmann::json &identity, EigenSupport::VXd &u, NormalizeCase normalize = nullptr);
}
