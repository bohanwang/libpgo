#include "configuredThreadLimit.h"
#include "configFileJSON.h"

#include <tbb/info.h>
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace pgo
{
int defaultTbbThreads()
{
  return std::clamp(tbb::info::default_concurrency(), 1, 64);
}

int configuredTbbThreads(const ConfigFileJSON &config)
{
  const auto &json = config.handle();
  const auto it = json.find("threads");
  if (it == json.end())
    return defaultTbbThreads();
  if (!it->is_number_integer() || *it < 1 || *it > std::numeric_limits<int>::max())
    throw std::invalid_argument("threads must be a positive integer within int range.");
  return it->get<int>();
}

tbb::global_control limitTbbThreads(int threads)
{
  if (threads <= 0)
    throw std::invalid_argument("threads must be a positive integer.");
  return tbb::global_control(tbb::global_control::max_allowed_parallelism, threads);
}
}
