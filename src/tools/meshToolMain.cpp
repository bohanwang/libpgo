#include "configuredThreadLimit.h"
#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string_view>

int runMeshTool(int argc, char **argv);

int main(int argc, char **argv)
{
  try {
    int threads = pgo::defaultTbbThreads();
    if (argc > 1 && std::string_view(argv[1]) == "--threads") {
      const std::string_view value = argc > 2 ? argv[2] : "";
      const auto [end, error] = std::from_chars(value.data(), value.data() + value.size(), threads);
      if (error != std::errc{} || end != value.data() + value.size() || threads <= 0)
        throw std::invalid_argument("--threads requires a positive integer.");
      // Keep argv[0] and the terminating nullptr for the tool's own parser.
      argv[2] = argv[0];
      argv += 2;
      argc -= 2;
    }
    const auto limit = pgo::limitTbbThreads(threads);
    return runMeshTool(argc, argv);
  }
  catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
