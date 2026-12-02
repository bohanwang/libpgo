#include "exportShellABC.h"

int main(int argc, char **argv)
{
  return pgo::Checkpoint::exportShellABC(argc, argv, "load.abc");
}
