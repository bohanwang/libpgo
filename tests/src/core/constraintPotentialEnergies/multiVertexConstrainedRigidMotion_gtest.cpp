#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "multiVertexConstrainedRigidMotion.h"

#include <cmath>
#include <limits>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::ConstraintPotentialEnergies::MultipleVertexConstrainedRigidMotion;

ES::VXd restPositions()
{
  ES::VXd rest(15);
  rest << 0, 0, 0,
    1, 0, 0,
    0, 1, 0,
    0, 0, 1,
    1, 1, 1;
  return rest;
}

// x: vertex displacements, then the rigid translation t and rotation Rbar
// (column-major) of the flexible rigid motion.
ES::VXd flexibleState()
{
  ES::VXd x = ES::VXd::Random(15 + 12) * 0.1;
  x.segment<3>(15) += ES::V3d(0.4, 0.4, 0.4);
  ES::M3d Rbar = ES::M3d::Identity() + ES::M3d::Random() * 0.1;
  x.tail<9>() = ES::Mp<const ES::V9d>(Rbar.data());
  return x;
}

ES::VXd computeGradient(const MultipleVertexConstrainedRigidMotion &energy, const ES::VXd &x)
{
  // Garbage in the output must not survive.
  ES::VXd grad = ES::VXd::Constant(x.size(), std::numeric_limits<double>::quiet_NaN());
  energy.gradient(x, grad);
  return grad;
}

void expectGradientMatchesFiniteDifferences(const MultipleVertexConstrainedRigidMotion &energy, const ES::VXd &x)
{
  const ES::VXd grad = computeGradient(energy, x);
  ASSERT_TRUE(grad.allFinite()) << grad.transpose();
  constexpr double h = 1e-6;
  for (Eigen::Index i = 0; i < x.size(); ++i) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    const double fd = (energy.func(xp) - energy.func(xm)) / (2 * h);
    EXPECT_NEAR(grad[i], fd, 1e-7 * (1 + std::abs(fd))) << "dof " << i;
  }
}
}  // namespace

TEST(MultipleVertexConstrainedRigidMotionGTest, FlexibleGradientWithoutRotationTermIsComplete)
{
  const ES::VXd rest = restPositions();
  const std::vector<int> vertices = { 0, 2, 3, 4 };
  const double weights[] = { 1.0, 2.0, 0.5, 1.5 };
  MultipleVertexConstrainedRigidMotion energy(rest, vertices, weights, 0.0, 3.0, true, true);
  ASSERT_EQ(energy.getNumDOFs(), 27);

  const ES::VXd x = flexibleState();
  const ES::VXd grad = computeGradient(energy, x);
  // Without the rotation term the energy does not depend on Rbar.
  EXPECT_EQ(ES::V9d(grad.tail<9>()), ES::V9d::Zero());
  ASSERT_GT(grad.head(18).norm(), 0);
  expectGradientMatchesFiniteDifferences(energy, x);
}

TEST(MultipleVertexConstrainedRigidMotionGTest, GradientMatchesFiniteDifferences)
{
  const ES::VXd rest = restPositions();
  const std::vector<int> vertices = { 0, 2, 3, 4 };
  const double weights[] = { 1.0, 2.0, 0.5, 1.5 };
  for (bool flexible : { false, true }) {
    for (double coeffR : { 0.0, 2.0 }) {
      SCOPED_TRACE(testing::Message() << "flexible=" << flexible << " coeffR=" << coeffR);
      MultipleVertexConstrainedRigidMotion energy(rest, vertices, weights, coeffR, 3.0, flexible, true);
      ES::VXd x = flexibleState();
      if (!flexible) {
        x.conservativeResize(15);
        const double t[3] = { 0.1, -0.2, 0.3 };
        energy.setCenter(t);
      }
      expectGradientMatchesFiniteDifferences(energy, x);
    }
  }
}
