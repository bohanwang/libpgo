#pragma once

#include "EigenSupport.h"

#include <filesystem>
#include <functional>

namespace pgo::RunSim
{
// Writes `target` by calling write() on a temporary file in the same
// directory, then renaming that file over `target`. A run killed mid-write
// leaves the previous `target` (or none) and at worst a stray temporary file,
// never a truncated `target`. write() returns false on failure. Throws
// std::runtime_error if writing or the replacement fails; `target` is then
// unchanged and the temporary file removed.
void writeFileAtomically(const std::filesystem::path &target,
  const std::function<bool(const std::filesystem::path &temporaryPath)> &write);

// Saves a simulation state matrix (deformNNNN.u) with writeFileAtomically().
void saveStateFile(const std::filesystem::path &target, const EigenSupport::MXd &state);
}  // namespace pgo::RunSim
