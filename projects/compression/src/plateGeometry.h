#pragma once

#include "EigenDef.h"

#include <vector>

namespace pgo::Compression
{
struct PlateGeometry
{
  double bottom, top;
  std::vector<int> fixed;
};

PlateGeometry plateGeometryAtRest(const EigenSupport::VXd &rest, int axis);
}  // namespace pgo::Compression
