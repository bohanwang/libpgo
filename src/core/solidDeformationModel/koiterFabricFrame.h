#pragma once

#include <Eigen/Cholesky>
#include <Eigen/Core>

#include <cmath>
#include <stdexcept>

namespace pgo::SolidDeformationModel
{
// koiter-fabric on triangle shells (ElasticModel2DFundamentalFormsFabric):
// a face's yarns in its native triangle-local coordinates, the multiples of
// x1 - x0 and x2 - x0 in which its fundamental forms are measured.

// A direction in space as one in a face with edges e1 = x1 - x0, e2 = x2 - x0:
// the components of its projection onto the face.
inline Eigen::Vector2d koiterFabricDirection(const Eigen::Vector3d &direction, const Eigen::Vector3d &e1,
  const Eigen::Vector3d &e2)
{
  Eigen::Matrix2d metric;
  metric << e1.dot(e1), e1.dot(e2), e1.dot(e2), e2.dot(e2);
  const Eigen::Vector2d d = metric.ldlt().solve(Eigen::Vector2d(e1.dot(direction), e2.dot(direction)));
  // Less than a millionth of the direction in the face's plane: it has none.
  const double inPlane = std::sqrt(std::max(0.0, d.dot(metric * d)));
  if (!(inPlane > 1e-6 * direction.norm()) || !d.allFinite())
    throw std::invalid_argument("A koiter-fabric warp direction is normal to its face.");
  return d;
}

// The yarn frame: columns warp and weft, of unit length and orthogonal in the
// rest metric abar (F^T abar F = I), the weft perpendicular to the warp.
inline Eigen::Matrix2d koiterFabricFrame(const Eigen::Vector2d &warp, const Eigen::Matrix2d &abar)
{
  const Eigen::LLT<Eigen::Matrix2d> cholesky(abar);
  const double length = std::sqrt(warp.dot(abar * warp));
  if (cholesky.info() != Eigen::Success || !(length > 0) || !std::isfinite(length))
    throw std::invalid_argument("koiter-fabric needs a positive definite rest metric and a warp direction of positive length in it.");
  const Eigen::Matrix2d L = cholesky.matrixL();  // abar = L L^T
  const Eigen::Vector2d y = L.transpose() * warp / length;  // the warp in an orthonormal frame
  Eigen::Matrix2d F;
  F.col(0) = warp / length;
  F.col(1) = L.transpose().triangularView<Eigen::Upper>().solve(Eigen::Vector2d(-y[1], y[0]));
  return F;
}
}  // namespace pgo::SolidDeformationModel
