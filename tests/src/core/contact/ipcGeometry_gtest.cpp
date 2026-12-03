#include <gtest/gtest.h>

#include "ipc/geometry/ipcBarrier.h"
#include "ipc/geometry/ipcCCD.h"
#include "ipc/geometry/ipcDistancePrimitives.h"
#include "ipc/geometry/ipcHessianProjection.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>

namespace
{
namespace ES = pgo::EigenSupport;
namespace barrier = pgo::Contact::CIPC::barrier;
namespace ccd = pgo::Contact::CIPC::ccd;
namespace distance = pgo::Contact::CIPC::distance;
using pgo::Contact::CIPC::projectToPSD;
}  // namespace

TEST(IPCGeometryGTest, BarrierMatchesFiniteDifferenceDerivatives)
{
  constexpr double shat = 0.04;
  constexpr double s = 0.01;
  constexpr double h = 1e-6;

  const double fd1 = (barrier::b(s + h, shat) - barrier::b(s - h, shat)) / (2.0 * h);
  const double fd2 = (barrier::dbds(s + h, shat) - barrier::dbds(s - h, shat)) / (2.0 * h);

  EXPECT_GT(barrier::b(s, shat), 0.0);
  EXPECT_NEAR(barrier::dbds(s, shat), fd1, 1e-6);
  EXPECT_NEAR(barrier::d2bds2(s, shat), fd2, 1e-3);
  EXPECT_DOUBLE_EQ(barrier::b(shat, shat), 0.0);
}

TEST(IPCGeometryGTest, PointTriangleDistanceUsesFaceDistanceForInteriorProjection)
{
  const ES::V3d p(0.25, 0.25, 0.1);
  const ES::V3d t0(0.0, 0.0, 0.0);
  const ES::V3d t1(1.0, 0.0, 0.0);
  const ES::V3d t2(0.0, 1.0, 0.0);

  EXPECT_NEAR(distance::computePTSqDist(p, t0, t1, t2), 0.01, 1e-14);
  EXPECT_EQ(distance::classifyPT(p, t0, t1, t2), pgo::Contact::CIPC::PTDistType::PT);
}

TEST(IPCGeometryGTest, PointTriangleCCDDetectsCrossing)
{
  const ES::V3d p(0.25, 0.25, 0.1);
  const ES::V3d t0(0.0, 0.0, 0.0);
  const ES::V3d t1(1.0, 0.0, 0.0);
  const ES::V3d t2(0.0, 1.0, 0.0);
  const ES::V3d dp(0.0, 0.0, -0.2);
  const ES::V3d dz = ES::V3d::Zero();

  const double toi = ccd::pointTriangleCCD(p, t0, t1, t2, dp, dz, dz, dz);

  EXPECT_GT(toi, 0.0);
  EXPECT_LT(toi, 1.0);
}

TEST(IPCGeometryGTest, HessianProjectionClampsNegativeEigenvalues)
{
  ES::M12d H = ES::M12d::Identity();
  H(0, 0) = -2.0;

  const ES::M12d projected = projectToPSD(H);
  const Eigen::SelfAdjointEigenSolver<ES::M12d> eig(projected);

  ASSERT_EQ(eig.info(), Eigen::Success);
  EXPECT_GE(eig.eigenvalues().minCoeff(), -1e-12);
}

TEST(IPCGeometryGTest, EdgeCCDRejectsCoplanarInteriorCrossingAndParallelOverlap)
{
  const ES::V3d a0(-1, 0, 0), a1(1, 0, 0), zero = ES::V3d::Zero();
  for (const auto &edge : { std::array<ES::V3d, 2>{ ES::V3d(0, -1, 0), ES::V3d(0, 1, 0) },
         std::array<ES::V3d, 2>{ ES::V3d(-0.5, 0, 0), ES::V3d(0.5, 0, 0) } }) {
    for (const auto &a : { a0, a1 })
      for (const auto &b : edge)
        ASSERT_GT((a - b).norm(), 0.0);
    EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(a0, a1, edge[0], edge[1], zero, zero, zero, zero), 0.0);
    // Even a separating direction cannot certify an initially invalid state.
    const ES::V3d away(0, 0, 1);
    EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(a0, a1, edge[0], edge[1], zero, zero, away, away), 0.0);
  }
}

TEST(IPCGeometryGTest, CCDDetectsInteriorCrossingsAtSmallScales)
{
  const ES::V3d zero = ES::V3d::Zero();
  for (double scale : { 1.0, 1e-12, 1e-32 }) {
    const ES::V3d a0(-scale, 0, 0), a1(scale, 0, 0);
    const ES::V3d b0(0, -scale, 0.25 * scale), b1(0, scale, 0.25 * scale);
    const ES::V3d motion(0, 0, -0.5 * scale);
    const double edgeStep = ccd::edgeEdgeCCD(a0, a1, b0, b1, zero, zero, motion, motion);
    EXPECT_GT(edgeStep, 0.0);
    EXPECT_LT(edgeStep, 0.5);

    const ES::V3d p(0.25 * scale, 0.25 * scale, 0.25 * scale);
    const double pointStep = ccd::pointTriangleCCD(p, zero, ES::V3d(scale, 0, 0), ES::V3d(0, scale, 0),
      motion, zero, zero, zero);
    EXPECT_GT(pointStep, 0.0);
    EXPECT_LT(pointStep, 0.5);
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, zero, ES::V3d(scale, 0, 0), ES::V3d(0, scale, 0),
      -motion, zero, zero, zero), 1.0);
  }
}

TEST(IPCGeometryGTest, CCDHandlesCollapsedAndCollapsingPrimitives)
{
  const ES::V3d zero = ES::V3d::Zero(), motion(0, 0, -0.2);
  // A collapsed edge is a point; its distance to an edge interior still matters.
  const double edgeStep = ccd::edgeEdgeCCD(zero, zero, ES::V3d(-1, 0, 0.1), ES::V3d(1, 0, 0.1),
    zero, zero, motion, motion);
  EXPECT_GT(edgeStep, 0.0);
  EXPECT_LT(edgeStep, 0.5);
  const ES::V3d p(0.5, 0, 0.1), a(0, 0, 0), c(2, 0, 0);
  for (const ES::V3d &b : { ES::V3d(1, 0, 0), ES::V3d(1, 1, 0) }) {
    const ES::V3d db(0, -2 * b[1], 0);
    // The second triangle collapses exactly when the point reaches its line.
    const double pointStep = ccd::pointTriangleCCD(p, a, b, c, motion, zero, db, zero);
    EXPECT_GT(pointStep, 0.0);
    EXPECT_LT(pointStep, 0.5);
  }
}

TEST(IPCGeometryGTest, CCDRejectsNonfiniteAndOverflowingInputs)
{
  const ES::V3d zero = ES::V3d::Zero(), x(1, 0, 0), y(0, 1, 0), p(0.25, 0.25, 0.1);
  for (double invalid : { std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity() }) {
    ES::V3d bad = zero;
    bad[0] = invalid;
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(bad, zero, x, y, zero, zero, zero, zero), 0.0);
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, zero, x, y, bad, zero, zero, zero), 0.0);
    EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(zero, x, y, p, zero, zero, bad, zero), 0.0);
  }
  const ES::V3d huge(1e308, 0, 0);
  EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, zero, x, y, huge, zero, zero, zero), 0.0);
  EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(zero, x, y, p, huge, zero, zero, zero), 0.0);
}

TEST(IPCGeometryGTest, CCDFailsClosedAtWorldPoseRoundingScale)
{
  const ES::V3d zero = ES::V3d::Zero();
  for (double origin : { 1.0, 1e8 }) {
    const double adjacent = std::nextafter(origin, std::numeric_limits<double>::infinity());
    const ES::V3d a(origin, origin, origin), b = a + ES::V3d(1, 0, 0), c = a + ES::V3d(0, 1, 0);
    const ES::V3d p(origin + 0.25, origin + 0.25, adjacent);
    const ES::V3d inward(0, 0, -2 * (adjacent - origin));
    // Distinct doubles alone do not prove a positive gap after pose
    // reconstruction. Repeated suffix advancement must stop at uncertainty.
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, a, b, c, inward, zero, zero, zero), 0.0);
    const ES::V3d e0(origin, origin + 0.5, adjacent), e1(origin + 1, origin + 0.5, adjacent);
    const ES::V3d f0(origin + 0.5, origin, origin), f1(origin + 0.5, origin + 1, origin);
    EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(e0, e1, f0, f1, inward, inward, zero, zero), 0.0);

    const ES::V3d clear = p + ES::V3d(0, 0, 0.125), motion(0, 0, -0.25);
    const double bound = ccd::pointTriangleCCD(clear, a, b, c, motion, zero, zero, zero);
    EXPECT_GT(bound, 0.0);
    EXPECT_LT(bound, 0.501);
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(clear, a, b, c, -motion, zero, zero, zero), 1.0);
  }
}

TEST(IPCGeometryGTest, CCDRepeatedSuffixAdvancementCannotStepAcrossGrazingContact)
{
  const ES::V3d zero = ES::V3d::Zero();
  for (double scale : { 1.0, 1e-12, 1e-32 }) {
    const ES::V3d p(0.25 * scale, 0.25 * scale, 1e-8 * scale);
    const ES::V3d a = zero, b(scale, 0, 0), c(0, scale, 0), motion(1e-7 * scale, 0, -2e-8 * scale);
    double progress = 0;
    bool falselyCertified = false;
    for (int i = 0; i < 128; ++i) {
      const ES::V3d at = p + progress * motion;
      const ES::V3d remaining = p + motion - at;
      const double alpha = ccd::pointTriangleCCD(at, a, b, c, remaining, zero, zero, zero);
      if (alpha == 1) {
        falselyCertified = true;
        break;
      }
      const double next = std::nextafter(std::fma(alpha, 1 - progress, progress), progress);
      if (!(next > progress))
        break;
      progress = next;
    }
    EXPECT_FALSE(falselyCertified);
    EXPECT_LT(progress, 0.5);
  }
}

TEST(IPCGeometryGTest, CCDRepeatedSuffixPreservesInteriorCrossing)
{
  // A recorded point-triangle candidate whose moving triangle is crossed
  // twice; checking only the two endpoints or rounded closest-feature
  // distances incorrectly certified it. The first root is interior at
  // t=.1162743857.
  ES::V12d initial, motion;
  initial << -1.267687175222354, -0.27383300068135347, 0.15184045565443113,
    -1.272781006433854, -0.27206091024380585, 0.1576676778371424,
    -1.2550081601772165, -0.2813765309687974, 0.15556259714647316,
    -1.2675543945013559, -0.2719720561437912, 0.14050790887572215;
  motion << 0.0002529060242464354, -0.002683482965247508, -0.0013030811841920065,
    -0.0009267287516814271, -0.0018603615414542474, -0.0015532419446279144,
    -0.0014158529183845303, -0.0020562010885734616, -0.0017674687776073061,
    -0.0010244743031080361, -0.0017888450058192173, -0.0016116669923125215;
  double progress = 0;
  for (int i = 0; i < 128; ++i) {
    const ES::V12d at = initial + progress * motion;
    const ES::V12d remaining = initial + motion - at;
    const double alpha = ccd::pointTriangleCCD(at.segment<3>(0), at.segment<3>(3), at.segment<3>(6), at.segment<3>(9),
      remaining.segment<3>(0), remaining.segment<3>(3), remaining.segment<3>(6), remaining.segment<3>(9));
    ASSERT_LT(alpha, 1.0);
    const double next = std::nextafter(std::fma(alpha, 1 - progress, progress), progress);
    if (!(next > progress))
      break;
    progress = next;
  }
  EXPECT_GT(progress, 0.0);
  EXPECT_LT(progress, 0.11627438567556836);
}

TEST(IPCGeometryGTest, CCDFullChordCertifiesLongTangentialNearMiss)
{
  const ES::V3d zero = ES::V3d::Zero();
  const ES::V3d a(0, 0, 0), b(1, 0, 0), c(0, 1, 0);
  const ES::V3d p(-2, 0.25, 1e-8), motion(4, 0, 0);
  // Speed-only advancement would require hundreds of millions of tiny
  // steps; a fixed separating plane certifies the complete linear path.
  EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, a, b, c, motion, zero, zero, zero), 1.0);
  EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(ES::V3d(-2, -1, 1e-8), ES::V3d(-2, 1, 1e-8),
    ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), motion, motion, zero, zero), 1.0);
}

TEST(IPCGeometryGTest, CCDPartialBoundRetainsFiniteInitialGapReserve)
{
  const ES::V3d zero = ES::V3d::Zero();
  for (double scale : { 1.0, 1e-12, 1e-32 }) {
    const ES::V3d p(0.25 * scale, 0.25 * scale, 0.1 * scale), motion(0, 0, -0.2 * scale);
    const double thickness = 0.01 * scale;
    const double pointStep = ccd::pointTriangleCCD(p, zero, ES::V3d(scale, 0, 0), ES::V3d(0, scale, 0),
      motion, zero, zero, zero, thickness);
    EXPECT_GT(pointStep, 0.3);
    EXPECT_LT(pointStep, 0.45);
    const double remainingPointGap = p[2] + pointStep * motion[2] - thickness;
    EXPECT_GE(remainingPointGap, 0.1 * (p[2] - thickness));

    const ES::V3d a(-scale, 0, 0), b(scale, 0, 0);
    const ES::V3d c(0, -scale, p[2]), d(0, scale, p[2]);
    const double edgeStep = ccd::edgeEdgeCCD(a, b, c, d, zero, zero, motion, motion, thickness);
    EXPECT_GT(edgeStep, 0.3);
    EXPECT_LT(edgeStep, 0.45);
    EXPECT_GE(c[2] + edgeStep * motion[2] - thickness, 0.1 * (c[2] - thickness));

    // The reserve is only a fallback for an incomplete proof. A complete
    // original chord remains certifiable, including a shorter requested time.
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(p, zero, ES::V3d(scale, 0, 0), ES::V3d(0, scale, 0),
      motion, zero, zero, zero, thickness, 0.25), 0.25);
  }
}

namespace
{
double ccdStep(bool pointTriangle, const ES::V12d &x, const ES::V12d &dx)
{
  return pointTriangle ?
    ccd::pointTriangleCCD(x.segment<3>(0), x.segment<3>(3), x.segment<3>(6), x.segment<3>(9),
      dx.segment<3>(0), dx.segment<3>(3), dx.segment<3>(6), dx.segment<3>(9)) :
    ccd::edgeEdgeCCD(x.segment<3>(0), x.segment<3>(3), x.segment<3>(6), x.segment<3>(9),
      dx.segment<3>(0), dx.segment<3>(3), dx.segment<3>(6), dx.segment<3>(9));
}

// Smallest sampled squared distance along the chord x + t dx, t in [0, step].
double sampledSqDistance(bool pointTriangle, const ES::V12d &x, const ES::V12d &dx, double step, int samples)
{
  double smallest = std::numeric_limits<double>::infinity();
  for (int i = 0; i <= samples; ++i) {
    const ES::V12d at = x + (step * i / samples) * dx;
    smallest = std::min(smallest, pointTriangle ?
        distance::computePTSqDist(at.segment<3>(0), at.segment<3>(3), at.segment<3>(6), at.segment<3>(9)) :
        distance::computeEESqDist(at.segment<3>(0), at.segment<3>(3), at.segment<3>(6), at.segment<3>(9)));
  }
  return smallest;
}
}  // namespace

TEST(IPCGeometryGTest, CCDCertifiesSlidingContactAtTinyGapsInFewSteps)
{
  // Primitives sliding past each other at a gap far below their motion.
  // Speed-bound advancement gains about gap/motion per step, so these queries
  // used to take up to a million steps, over a second each, and stop near
  // 1e-6.
  const ES::V3d origin(0.3, 0.7, 1.1);
  const auto start = std::chrono::steady_clock::now();
  for (double gap : { 1e-12, 3e-12, 1e-9 }) {
    for (double motion : { 1e-3, 1.0 }) {
      for (bool pointTriangle : { true, false }) {
        ES::V12d x;
        if (pointTriangle)
          x << origin + ES::V3d(-motion / 2, 0.1, gap), origin + ES::V3d(-4, -4, 0), origin + ES::V3d(4, -4, 0),
            origin + ES::V3d(0, 4, 0);
        else
          x << origin + ES::V3d(-1, 0, gap), origin + ES::V3d(1, 0, gap), origin + ES::V3d(0, -1, 0),
            origin + ES::V3d(0, 1, 0);
        const int moving = pointTriangle ? 1 : 2;
        const ES::V3d slide(0.2 * motion, motion, 0);
        SCOPED_TRACE(testing::Message() << (pointTriangle ? "point-triangle" : "edge-edge") << " gap " << gap
                                        << " motion " << motion);

        // Sliding that closes the gap at t = 0.5: the step keeps a tenth of it.
        ES::V12d closing = ES::V12d::Zero();
        for (int i = 0; i < moving; ++i)
          closing.segment<3>(3 * i) = slide + ES::V3d(0, 0, -2 * gap);
        const double step = ccdStep(pointTriangle, x, closing);
        EXPECT_GT(step, 0.4);
        EXPECT_LT(step, 0.4501);
        EXPECT_GT(sampledSqDistance(pointTriangle, x, closing, step, 1000), 0.0);

        // Rotating rigidly while sliding, or translating far while sliding,
        // never closes the gap.
        const Eigen::Matrix3d rotation = Eigen::AngleAxisd(motion / 4, ES::V3d::UnitX()).toRotationMatrix();
        ES::V12d rotating, translating;
        for (int i = 0; i < 4; ++i) {
          rotating.segment<3>(3 * i) = (rotation - Eigen::Matrix3d::Identity()) * (x.segment<3>(3 * i) - origin) +
            (i < moving ? ES::V3d(rotation * slide) : ES::V3d::Zero());
          translating.segment<3>(3 * i) = 5 * motion * ES::V3d(0.3, -0.5, 0.8) + (i < moving ? slide : ES::V3d::Zero());
        }
        EXPECT_DOUBLE_EQ(ccdStep(pointTriangle, x, rotating), 1.0);
        EXPECT_DOUBLE_EQ(ccdStep(pointTriangle, x, translating), 1.0);
      }
    }
  }
  // All 36 queries together now take milliseconds.
  EXPECT_LT(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(), 2.0);
}

TEST(IPCGeometryGTest, CCDCertifiesCloseNearMissesInFull)
{
  // A vertex or edge passing just outside a feature turns the closest
  // direction quickly. The initial gap's reserve ran out next to the feature,
  // which stopped the step at 0.45 although the whole motion is clear.
  const ES::V3d zero = ES::V3d::Zero();
  const ES::V3d t0(0, 0, 0), t1(1, 0, 0), t2(0.5, 1, 0);
  const ES::V3d pointMotion(0.2, 0, 1.2), edgeMotion(0, 0.1, 1.2);
  for (double delta : { 1e-3, 1e-6, 1e-9 }) {
    EXPECT_DOUBLE_EQ(ccd::pointTriangleCCD(ES::V3d(0.4, -delta, -0.6), t0, t1, t2, pointMotion, zero, zero, zero), 1.0);
    EXPECT_DOUBLE_EQ(ccd::edgeEdgeCCD(ES::V3d(-delta, -0.5, -0.6), ES::V3d(-delta, 0.5, -0.6), t0, t1,
      edgeMotion, edgeMotion, zero, zero), 1.0);
    // Passing just inside instead hits the feature at t = 0.5.
    const double pointStep = ccd::pointTriangleCCD(ES::V3d(0.4, delta, -0.6), t0, t1, t2, pointMotion, zero, zero, zero);
    EXPECT_GT(pointStep, 0.4);
    EXPECT_LT(pointStep, 0.5);
    const double edgeStep = ccd::edgeEdgeCCD(ES::V3d(delta, -0.5, -0.6), ES::V3d(delta, 0.5, -0.6), t0, t1,
      edgeMotion, edgeMotion, zero, zero);
    EXPECT_GT(edgeStep, 0.4);
    EXPECT_LT(edgeStep, 0.5);
  }
}

TEST(IPCGeometryGTest, CCDCertifiesTinyGapPointLeavingTriangleVertex)
{
  // A point 2.7e-12 from a triangle vertex leaves across an edge while
  // dropping below the triangle plane. The closest-edge residual separates
  // it, but computed from the far endpoint it kept enough rounding along the
  // edge to tilt past that endpoint.
  ES::V12d x, dx;
  x << -0.09512316079822386, -0.88728349637228432, 0.20846734332380173,
    -0.0044986548791277952, 0.015287159462249806, 0.13827160737636796,
    -0.095123160795569095, -0.88728349637251036, 0.20846734332432257,
    -0.16171124844500145, -0.41466392922934459, 0.75297887327259994;
  dx << 0.0040041528546719473, 0.1300542776505226, -0.038077346857615803, 0, 0, 0,
    -0.015502332022937049, 0.0012521473421833894, -0.0058834376717388824,
    -0.0034004344449866612, -0.0016509995862169064, -0.0020394491995887358;
  EXPECT_DOUBLE_EQ(ccdStep(true, x, dx), 1.0);
}

TEST(IPCGeometryGTest, CCDRandomSlidingStepsKeepPrimitivesApart)
{
  // Randomly oriented sliding pairs at small gaps, approaching or receding,
  // some rotating together: no sampled configuration up to the step touches.
  std::mt19937_64 random(7);
  auto uniform = [&](double a, double b) {
    return std::uniform_real_distribution<double>(a, b)(random);
  };
  for (int query = 0; query < 200; ++query) {
    const bool pointTriangle = query % 2 == 0;
    const double gap = std::pow(10.0, uniform(-10, -4)), motion = std::pow(10.0, uniform(-3, 0));
    ES::V12d local;
    if (pointTriangle)
      local << uniform(0.1, 0.4), uniform(0.1, 0.4), gap, 0, 0, 0, 1, 0, 0, 0, 1, 0;
    else
      local << -1, uniform(-0.5, 0.5), gap, 1, uniform(-0.5, 0.5), gap, uniform(-0.5, 0.5), -1, 0, uniform(-0.5, 0.5), 1, 0;
    const ES::V3d slide = motion * ES::V3d(uniform(-1, 1), uniform(-1, 1), 0) + ES::V3d(0, 0, gap * uniform(-3, 1));
    const Eigen::Matrix3d turn = Eigen::AngleAxisd(query % 3 == 0 ? motion / 4 : 0, ES::V3d(uniform(-1, 1), uniform(-1, 1), 1).normalized())
                                   .toRotationMatrix();
    const Eigen::Matrix3d frame = Eigen::Quaterniond(uniform(-1, 1), uniform(-1, 1), uniform(-1, 1), uniform(-1, 1))
                                    .normalized()
                                    .toRotationMatrix();
    const ES::V3d offset(uniform(-2, 2), uniform(-2, 2), uniform(-2, 2));
    ES::V12d x, dx;
    for (int i = 0; i < 4; ++i) {
      const ES::V3d from = local.segment<3>(3 * i);
      const ES::V3d to = turn * (from + (i < (pointTriangle ? 1 : 2) ? slide : ES::V3d::Zero()));
      x.segment<3>(3 * i) = offset + frame * from;
      dx.segment<3>(3 * i) = frame * (to - from);
    }
    const double step = ccdStep(pointTriangle, x, dx);
    EXPECT_GT(step, 0.0) << "query " << query;
    EXPECT_GT(sampledSqDistance(pointTriangle, x, dx, step, 1000), 0.0) << "query " << query;
  }
}

namespace
{
// relative comparison for values that should agree up to rounding
void expectRelativelyNear(double got, double expected, double tolerance, const char *what, double scale)
{
  EXPECT_LE(std::abs(got - expected), tolerance * std::abs(expected) + std::numeric_limits<double>::min())
    << what << " at scale " << scale << ": got " << got << ", expected " << expected;
}

template<class Derived1, class Derived2>
void expectRelativelyNear(const Eigen::MatrixBase<Derived1> &got, const Eigen::MatrixBase<Derived2> &expected, double tolerance,
  const char *what, double scale)
{
  EXPECT_LE((got - expected).norm(), tolerance * expected.norm() + std::numeric_limits<double>::min())
    << what << " at scale " << scale << ":\n"
    << got.transpose() << "\nexpected\n"
    << expected.transpose();
}
}  // namespace

TEST(IPCGeometryGTest, DistancesAreScaleInvariant)
{
  using pgo::Contact::CIPC::EEDistType;
  using pgo::Contact::CIPC::PTDistType;

  // point over the face, over an edge, beyond a vertex, and below the face
  const ES::V3d t0(0.0, 0.0, 0.0), t1(1.0, 0.0, 0.0), t2(0.0, 1.0, 0.0);
  const ES::V3d points[] = { ES::V3d(0.25, 0.25, 0.1), ES::V3d(0.5, -0.3, 0.2), ES::V3d(-0.4, -0.2, 0.3), ES::V3d(0.3, 0.6, -0.05) };
  const PTDistType pointTypes[] = { PTDistType::PT, PTDistType::PE_PT0T1, PTDistType::PP_PT0, PTDistType::PT };

  // crossing edges, an endpoint closest to the other edge, and two endpoints closest
  const std::array<ES::V3d, 4> edges[] = {
    { ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), ES::V3d(0.5, -0.5, 0.2), ES::V3d(0.4, 0.5, 0.25) },
    { ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), ES::V3d(0.5, 0.3, 0.2), ES::V3d(0.6, 1.5, 0.1) },
    { ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), ES::V3d(1.3, 0.2, 0.1), ES::V3d(2.0, 0.5, 0.1) },
  };
  const EEDistType edgeTypes[] = { EEDistType::EE, EEDistType::PE_Eb0_Ea, EEDistType::PP_Ea1Eb0 };

  for (size_t i = 0; i < std::size(points); i++)
    ASSERT_EQ(distance::classifyPT(points[i], t0, t1, t2), pointTypes[i]) << "point " << i;
  for (size_t i = 0; i < std::size(edges); i++)
    ASSERT_EQ(distance::classifyEE(edges[i][0], edges[i][1], edges[i][2], edges[i][3]), edgeTypes[i]) << "edge pair " << i;

  constexpr double tol = 1e-10;
  for (double s : { 1e3, 1e-3, 1e-6, 1e-9, 1e-12 }) {
    const ES::V3d st0 = s * t0, st1 = s * t1, st2 = s * t2;
    for (size_t i = 0; i < std::size(points); i++) {
      const ES::V3d &p = points[i];
      const ES::V3d sp = s * p;
      EXPECT_EQ(distance::classifyPT(sp, st0, st1, st2), pointTypes[i]) << "point " << i << " at scale " << s;
      expectRelativelyNear(distance::computePTSqDist(sp, st0, st1, st2), s * s * distance::computePTSqDist(p, t0, t1, t2), tol, "PT distance", s);
      expectRelativelyNear(distance::computePTSqDistGrad(sp, st0, st1, st2), s * distance::computePTSqDistGrad(p, t0, t1, t2), tol, "PT gradient", s);
      expectRelativelyNear(distance::computePTSqDistHess(sp, st0, st1, st2), distance::computePTSqDistHess(p, t0, t1, t2), tol, "PT Hessian", s);

      // the per-feature primitives on their own
      expectRelativelyNear(distance::ptSqDist(sp, st0, st1, st2), s * s * distance::ptSqDist(p, t0, t1, t2), tol, "point-plane distance", s);
      expectRelativelyNear(distance::peSqDist(sp, st0, st1), s * s * distance::peSqDist(p, t0, t1), tol, "point-line distance", s);
      expectRelativelyNear(distance::peSqDistGrad(sp, st0, st1), s * distance::peSqDistGrad(p, t0, t1), tol, "point-line gradient", s);
    }
    for (size_t i = 0; i < std::size(edges); i++) {
      const auto &e = edges[i];
      const ES::V3d a0 = s * e[0], a1 = s * e[1], b0 = s * e[2], b1 = s * e[3];
      EXPECT_EQ(distance::classifyEE(a0, a1, b0, b1), edgeTypes[i]) << "edge pair " << i << " at scale " << s;
      expectRelativelyNear(distance::computeEESqDist(a0, a1, b0, b1), s * s * distance::computeEESqDist(e[0], e[1], e[2], e[3]), tol, "EE distance", s);
      expectRelativelyNear(distance::computeEESqDistGrad(a0, a1, b0, b1), s * distance::computeEESqDistGrad(e[0], e[1], e[2], e[3]), tol, "EE gradient", s);
      expectRelativelyNear(distance::eeSqDist(a0, a1, b0, b1), s * s * distance::eeSqDist(e[0], e[1], e[2], e[3]), tol, "line-line distance", s);
    }
  }

  // the face distance at the micron scale: 0.1 um above a 1 um triangle
  const double um = 1e-6;
  EXPECT_NEAR(distance::computePTSqDist(points[0] * um, t0 * um, t1 * um, t2 * um), 0.01 * um * um, 1e-12 * um * um);
}

TEST(IPCGeometryGTest, DegeneratePrimitivesFallBackToLowerDimensionalDistances)
{
  for (double s : { 1.0, 1e-9 }) {
    // a zero-length edge acts as a point, a collinear triangle as its closest vertex
    const ES::V3d p(0.3 * s, 0.4 * s, 1.2 * s), e(0.1 * s, 0.1 * s, 0.1 * s);
    expectRelativelyNear(distance::peSqDist(p, e, e), (p - e).squaredNorm(), 1e-14, "point to collapsed edge", s);
    expectRelativelyNear(distance::peSqDistGrad(p, e, e).head<3>(), 2.0 * (p - e), 1e-14, "point to collapsed edge gradient", s);
    EXPECT_TRUE(std::isfinite(distance::ptSqDist(p, e, e, e)));
    const ES::V3d c0(0, 0, 0), c1(s, 0, 0), c2(2 * s, 0, 0);
    const auto type = distance::classifyPT(ES::V3d(2.2 * s, 0.1 * s, 0), c0, c1, c2);
    EXPECT_EQ(type, pgo::Contact::CIPC::PTDistType::PP_PT2) << "scale " << s;
    // parallel edges have no interior closest pair
    const double d2 = distance::eeSqDist(ES::V3d(0, 0, 0), ES::V3d(s, 0, 0), ES::V3d(0, s, 0), ES::V3d(s, s, 0));
    expectRelativelyNear(d2, s * s, 1e-14, "parallel edges", s);
  }
}
