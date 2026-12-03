#pragma once

#include <vector>
#include <array>

namespace pgo
{
namespace AnimationIO
{
// Writes an animated polygon mesh: frame i has positions + displacements[i].
// Faces use the OBJ (counter-clockwise) convention and are stored clockwise,
// as Alembic expects. uv, if given, holds one (u, v) pair per face corner in
// the order of "triangles".
void dumpABC(const char *filename, const char *name,
  const std::vector<float> &positions,
  const std::vector<std::vector<float>> &displacements,
  const std::vector<std::vector<int>> &triangles,
  const std::vector<float> *uv = nullptr);
}
}  // namespace pgo