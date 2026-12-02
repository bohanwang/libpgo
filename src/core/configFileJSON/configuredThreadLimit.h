#pragma once

#include <tbb/global_control.h>

namespace pgo
{
class ConfigFileJSON;

int defaultTbbThreads();
int configuredTbbThreads(const ConfigFileJSON &config);
[[nodiscard]] tbb::global_control limitTbbThreads(int threads);
}
