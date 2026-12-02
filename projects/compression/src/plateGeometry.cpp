#include "plateGeometry.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace pgo::Compression
{
namespace ES = EigenSupport;

PlateGeometry plateGeometryAtRest(const ES::VXd &rest, int axis)
{
  const ES::MXd X = Eigen::Map<const Eigen::Matrix<double, 3, Eigen::Dynamic>>(rest.data(), 3, rest.size()/3).transpose();
  const ES::V3d low = X.colwise().minCoeff(), high = X.colwise().maxCoeff(), span = high - low;
  if (!span.allFinite() || span.minCoeff() <= 0)
    throw std::invalid_argument("Specimen must span all three axes.");

  // Remove lateral rigid motion while keeping the axial DOFs free.
  const int first = axis == 0 ? 1 : 0, second = axis == 2 ? 1 : 2;
  std::vector<int> bottom;
  for (int i = 0; i < X.rows(); ++i)
    if (X(i, axis) - low[axis] < 1e-6 * span[axis])
      bottom.push_back(i);
  const int anchor = *std::min_element(bottom.begin(), bottom.end(), [&](int a, int b) {
    return (X.row(a).transpose() - low).squaredNorm() < (X.row(b).transpose() - low).squaredNorm();
  });
  auto leverArm = [&](int i) { return std::abs(X(i, first) - X(anchor, first)); };
  const int lever = *std::max_element(bottom.begin(), bottom.end(), [&](int a, int b) { return leverArm(a) < leverArm(b); });
  if (leverArm(lever) <= 1e-6 * span[first])
    throw std::invalid_argument("No usable lower-face lever for the lateral gauge.");
  std::vector<int> fixed = { 3*anchor + first, 3*anchor + second, 3*lever + second };
  std::sort(fixed.begin(), fixed.end());
  return { low[axis], high[axis], std::move(fixed) };
}
}  // namespace pgo::Compression
