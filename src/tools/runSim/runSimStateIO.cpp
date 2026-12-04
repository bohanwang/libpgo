#include "runSimStateIO.h"

#include <fmt/format.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <system_error>

namespace pgo::RunSim
{
namespace
{
void removeQuietly(const std::filesystem::path &path)
{
  std::error_code ignored;
  std::filesystem::remove(path, ignored);
}
}  // namespace

void writeFileAtomically(const std::filesystem::path &target,
  const std::function<bool(const std::filesystem::path &temporaryPath)> &write)
{
  // The same directory keeps the rename on one file system, where it replaces
  // the target in a single step.
  std::filesystem::path temporary = target;
  temporary += ".tmp";

  bool written = false;
  try {
    written = write(temporary);
  }
  catch (...) {
    removeQuietly(temporary);
    throw;
  }
  if (!written) {
    removeQuietly(temporary);
    throw std::runtime_error("Failed to write `" + target.string() + "`.");
  }

  std::error_code ec;
  std::filesystem::rename(temporary, target, ec);
#ifdef _WIN32
  // Not every Windows standard library replaces an existing file on rename.
  // Removing it first opens a short window without `target`, but the complete
  // data is in the temporary file throughout.
  if (ec && std::filesystem::is_regular_file(target)) {
    std::error_code removeError;
    std::filesystem::remove(target, removeError);
    ec.clear();
    std::filesystem::rename(temporary, target, ec);
  }
#endif
  if (ec) {
    removeQuietly(temporary);
    throw std::runtime_error("Failed to replace `" + target.string() + "`: " + ec.message());
  }
}

void saveStateFile(const std::filesystem::path &target, const EigenSupport::MXd &state)
{
  writeFileAtomically(target, [&state](const std::filesystem::path &temporaryPath) {
    return EigenSupport::writeMatrix(temporaryPath.string().c_str(), state) == 0;
  });
}

std::vector<int> restartCandidateFrames(const std::filesystem::path &output, int numSteps, std::vector<int> *staleFrames)
{
  namespace fs = std::filesystem;
  std::vector<int> candidates;
  bool haveNewest = false;
  fs::file_time_type newestTime{};
  for (int frame = 0; frame < numSteps; ++frame) {
    std::error_code ec;
    const fs::file_time_type time = fs::last_write_time(output / fmt::format("deform{:04d}.u", frame), ec);
    if (ec)
      continue;
    if (haveNewest && time < newestTime) {
      if (staleFrames)
        staleFrames->push_back(frame);
      continue;
    }
    haveNewest = true;
    newestTime = time;
    candidates.push_back(frame);
  }
  std::reverse(candidates.begin(), candidates.end());
  return candidates;
}
}  // namespace pgo::RunSim
