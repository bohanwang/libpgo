#pragma once
#include "projectCheckpoint.h"

namespace pgo::Compression
{
nlohmann::json checkpointIdentity(const ConfigFileJSON &config);
void normalizeSavedCase(nlohmann::json &savedCase);
}
