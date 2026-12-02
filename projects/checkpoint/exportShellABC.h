#pragma once
#include "projectCheckpoint.h"

namespace pgo::Checkpoint
{
using MakeIdentity = nlohmann::json (*)(const ConfigFileJSON &);
int exportShellABC(int argc, char **argv, const std::string &filename,
  MakeIdentity makeIdentity = checkpointIdentity, NormalizeCase normalize = nullptr);
}
