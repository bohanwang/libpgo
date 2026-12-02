#pragma once

#include "EigenDef.h"

#include <vector>

namespace pgo::Load
{
struct FaceLoadDofs
{
  std::vector<int> fixed;
  std::vector<int> loaded;
};

FaceLoadDofs selectFaceLoadDofs(const EigenSupport::VXd &rest, int axis);
}  // namespace pgo::Load
