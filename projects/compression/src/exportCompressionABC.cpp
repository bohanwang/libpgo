#include "compressionCheckpoint.h"
#include "exportShellABC.h"

int main(int argc, char **argv)
{
  return pgo::Checkpoint::exportShellABC(argc, argv, "compression.abc",
    pgo::Compression::checkpointIdentity, pgo::Compression::normalizeSavedCase);
}
