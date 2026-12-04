#pragma once

#include "EigenSupport.h"

#include <filesystem>
#include <functional>
#include <vector>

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

// The frames below `numSteps` with a deformNNNN.u in `output` that a restart
// may continue from, highest first. A run that does not restart overwrites
// the frames of an earlier run in place, so a longer earlier run leaves its
// later frames behind: a frame whose state file is older than a lower frame's
// is one of those, and is left out (`staleFrames` gets it). Gaps are allowed.
std::vector<int> restartCandidateFrames(const std::filesystem::path &output, int numSteps,
  std::vector<int> *staleFrames = nullptr);
}  // namespace pgo::RunSim
