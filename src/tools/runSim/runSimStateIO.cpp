#include "runSimStateIO.h"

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
}  // namespace pgo::RunSim
