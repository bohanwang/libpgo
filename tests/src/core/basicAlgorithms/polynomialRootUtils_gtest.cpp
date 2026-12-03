#include <gtest/gtest.h>

#include "polynomialRootUtils.h"

#include <cmath>

namespace
{
using pgo::BasicAlgorithms::CubicPolynomial;
using pgo::BasicAlgorithms::findCriticalPointsInUnitInterval;
using pgo::BasicAlgorithms::findFirstBoundaryRootByBisection;
}

TEST(PolynomialRootUtilsGTest, DegreeZeroPolynomialHasNoCriticalPoints)
{
  const CubicPolynomial poly{ 3.0, 0.0, 0.0, 0.0 };
  EXPECT_TRUE(findCriticalPointsInUnitInterval(poly).empty());
  EXPECT_DOUBLE_EQ(poly.eval(0.25), 3.0);
}

TEST(PolynomialRootUtilsGTest, DegreeOnePolynomialHasNoCriticalPointsAndBisectsRoot)
{
  const CubicPolynomial poly{ 1.0, -2.0, 0.0, 0.0 };
  EXPECT_TRUE(findCriticalPointsInUnitInterval(poly).empty());
  EXPECT_NEAR(findFirstBoundaryRootByBisection(poly, 0.0, 1.0), 0.5, 1e-12);
}

TEST(PolynomialRootUtilsGTest, DegreeTwoPolynomialReturnsSingleCriticalPointInUnitInterval)
{
  const CubicPolynomial poly{ 0.0, -1.0, 1.0, 0.0 };
  const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
  ASSERT_EQ(roots.size(), 1u);
  EXPECT_NEAR(roots[0], 0.5, 1e-12);
}

TEST(PolynomialRootUtilsGTest, DegreeThreePolynomialReturnsTwoCriticalPoints)
{
  const CubicPolynomial poly{ 1.0, 0.5, -1.5, 1.0 };
  const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
  ASSERT_EQ(roots.size(), 2u);
  EXPECT_NEAR(roots[0], 0.2113248654051871, 1e-12);
  EXPECT_NEAR(roots[1], 0.7886751345948129, 1e-12);
}

TEST(PolynomialRootUtilsGTest, EndpointRootReturnsRightEndpointWithoutIterationDrift)
{
  const CubicPolynomial poly{ 1.0, -1.0, 0.0, 0.0 };
  EXPECT_DOUBLE_EQ(findFirstBoundaryRootByBisection(poly, 0.0, 1.0), 1.0);
}

TEST(PolynomialRootUtilsGTest, RoundoffCubicTermKeepsTheQuadraticCriticalPoint)
{
  // (1 - 2x)^2 with a rounding-level cubic term, as a determinant of a rank-2
  // update produces it. The textbook formula divides a cancelled difference by
  // 2 * qa ~ 1e-15 and loses the minimum at 0.5.
  for (double c3 : { 2e-16, -2e-16, 7e-17, 1e-13 }) {
    const CubicPolynomial poly{ 1.0, -4.0, 4.0, c3 };
    const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
    ASSERT_EQ(roots.size(), 1u) << "c3 = " << c3;
    EXPECT_NEAR(roots[0], 0.5, 1e-12) << "c3 = " << c3;
  }
}

TEST(PolynomialRootUtilsGTest, SmallRootIsAccurateWhenTheOtherRootIsLarge)
{
  // derivative 1e-10 x^2 - x + 0.5: roots ~0.5 and ~1e10
  const CubicPolynomial poly{ 0.0, 0.5, -0.5, 1e-10 / 3.0 };
  const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
  ASSERT_EQ(roots.size(), 1u);
  EXPECT_NEAR(roots[0], 1.0 / (1.0 + std::sqrt(1.0 - 2e-10)), 1e-15);
}

TEST(PolynomialRootUtilsGTest, CriticalPointsDoNotDependOnCoefficientScale)
{
  // the two critical points of the degree-three test above, scaled so that
  // squaring the coefficients would underflow or overflow
  for (double scale : { 1e-170, 1e170 }) {
    const CubicPolynomial poly{ scale * 1.0, scale * 0.5, scale * -1.5, scale * 1.0 };
    const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
    ASSERT_EQ(roots.size(), 2u) << "scale = " << scale;
    EXPECT_NEAR(roots[0], 0.2113248654051871, 1e-12);
    EXPECT_NEAR(roots[1], 0.7886751345948129, 1e-12);
  }
}

TEST(PolynomialRootUtilsGTest, DoubleCriticalPointSurvivesNegativeRoundedDiscriminant)
{
  // derivative 3 (x - r)^2; for these r the textbook discriminant rounds to a
  // negative value. The double root may come back as one or two (nearly
  // equal) roots, but must not be lost.
  for (double r : { 0.17, 0.29, 0.35, 0.68 }) {
    const CubicPolynomial poly{ 0.0, 3.0 * r * r, -3.0 * r, 1.0 };
    const std::vector<double> roots = findCriticalPointsInUnitInterval(poly);
    ASSERT_GE(roots.size(), 1u) << "r = " << r;
    ASSERT_LE(roots.size(), 2u) << "r = " << r;
    for (double root : roots) {
      EXPECT_NEAR(root, r, 1e-7) << "r = " << r;
    }
  }

  // a genuinely negative discriminant still has no critical point
  const CubicPolynomial noCritical{ 0.0, 1.0, -1.0, 1.0 };
  EXPECT_TRUE(findCriticalPointsInUnitInterval(noCritical).empty());
}

TEST(PolynomialRootUtilsGTest, SymmetricAndZeroRootsAreHandled)
{
  // derivative 3 (x^2 - 0.25): roots +-0.5
  const CubicPolynomial symmetric{ 0.0, -0.75, 0.0, 1.0 };
  const std::vector<double> roots = findCriticalPointsInUnitInterval(symmetric);
  ASSERT_EQ(roots.size(), 1u);
  EXPECT_NEAR(roots[0], 0.5, 1e-15);

  // derivative 3 x^2: double root at 0, outside the open interval
  const CubicPolynomial cube{ 0.0, 0.0, 0.0, 1.0 };
  EXPECT_TRUE(findCriticalPointsInUnitInterval(cube).empty());

  const CubicPolynomial nonFinite{ 0.0, 1.0, std::nan(""), 1.0 };
  EXPECT_TRUE(findCriticalPointsInUnitInterval(nonFinite).empty());
}
