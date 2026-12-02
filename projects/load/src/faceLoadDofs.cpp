#include "faceLoadDofs.h"

#include <stdexcept>

namespace pgo::Load
{
namespace ES = EigenSupport;

FaceLoadDofs selectFaceLoadDofs(const ES::VXd &rest, int axis)
{
  if (rest.size() == 0 || !rest.allFinite())
    throw std::invalid_argument("Expected finite shell rest positions.");
  const Eigen::Map<const Eigen::Matrix<double, 3, Eigen::Dynamic>> points(rest.data(), 3, rest.size() / 3);
  const auto heights = points.row(axis);
  const double low = heights.minCoeff(), high = heights.maxCoeff();
  constexpr double tolerance = 1e-8;
  if (high - low <= 2 * tolerance)
    throw std::invalid_argument("Fixed and loaded face bands overlap.");

  FaceLoadDofs dofs;
  for (int v = 0; v < heights.size(); ++v) {
    if (heights[v] <= low + tolerance)
      dofs.fixed.insert(dofs.fixed.end(), { 3 * v, 3 * v + 1, 3 * v + 2 });
    else if (heights[v] >= high - tolerance)
      dofs.loaded.push_back(3 * v + axis);
  }
  return dofs;
}
}  // namespace pgo::Load
