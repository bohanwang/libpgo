/*
copyright to Bohan Wang
*/

#include "ipcCCD.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pgo {
namespace Contact {
namespace CIPC {
// =========================================================================
//  CCD — Additive Continuous Collision Detection (ACCD)
//
//  Based on Codim-IPC [Li et al. 2021]. Uses conservative advancement:
//  iteratively steps forward by a safe amount based on current distance
//  and maximum displacement magnitude. Much more robust than cubic-solver
//  CCD in floating point. Separating axes that persist over a time interval
//  certify longer steps where the gap is tiny relative to the motion, e.g.
//  for sliding contact.
// =========================================================================
namespace ccd {

using EigenSupport::V3d;
using EigenSupport::V12d;

static constexpr long ACCD_MAX_ITER = 1000000;
static constexpr double ACCD_CONSERVATIVE_RESCALING = 0.1;
// Slow steps spent trying to certify the rest of the chord once the gap has
// nearly used up its reserve, so that the certified prefix can barely grow.
static constexpr int ACCD_NEAR_MISS_BUDGET = 16;
// Steps shorter than 2^-24 of the elapsed time extend it by at most 6% over
// ACCD_MAX_ITER steps, e.g. at a contact hidden by pose rounding. After this
// many of them, the search stops.
static constexpr long ACCD_STALL_LIMIT = 4096;

// Closest-feature residuals only propose separating axes. The lower bound
// comes from convex support projections, so a misclassified or rounded
// closest feature can never replace the distance by an upper bound.
using WideVector = Eigen::Matrix<long double, 3, 1>;
using WideState = Eigen::Matrix<long double, 12, 1>;
static constexpr long double wideEpsilon = std::numeric_limits<long double>::epsilon();
static constexpr long double poseEpsilon = std::numeric_limits<double>::epsilon();

// Vertex positions at one time, with per-coordinate radii that cover their
// reconstruction from the original pose.
struct Pose
{
  WideState positions, errors;
};

static WideVector pointSegmentResidual(const WideVector &p, const WideVector &a, const WideVector &b)
{
  // Measure from the nearer endpoint, and remove the rounding left along the
  // edge: for a gap much shorter than the edge, it would tilt the axis enough
  // to misplace the far endpoint.
  const bool fromB = (p - b).squaredNorm() < (p - a).squaredNorm();
  const WideVector edge = fromB ? WideVector(a - b) : WideVector(b - a);
  const WideVector relative = p - (fromB ? b : a);
  const long double length2 = edge.squaredNorm();
  const long double parameter = length2 > 0 ? std::clamp(relative.dot(edge) / length2, 0.0L, 1.0L) : 0;
  WideVector residual = relative - parameter * edge;
  if (parameter > 0 && parameter < 1)
    residual -= (residual.dot(edge) / length2) * edge;
  return residual;
}

static constexpr int binomial[4][4] = { { 1 }, { 1, 1 }, { 1, 2, 1 }, { 1, 3, 3, 1 } };

// Lower bound of the distance between the two primitives along one candidate
// axis. Without an end pose, the axis control[0] separates the single pose
// `start`. With an end pose, vertices move linearly from `start` to `end` and
// the axis is the Bernstein polynomial of the given degree (at most 2) with
// the control vectors, in the normalized time s of the interval. Each
// vertex-pair projection is then a polynomial of degree + 1 in s that lies
// above its smallest Bernstein coefficient, and the axis norm never exceeds
// the largest control-vector norm, so the bound holds throughout the
// interval. A fixed axis (degree 0) needs only same-time vertex pairs: their
// projected difference is affine in time. Non-positive results certify
// nothing; they only measure the shortfall of the axis.
static long double axisLowerBound(const Pose &start, const Pose *end,
  const WideVector *control, int degree, bool pointTriangle)
{
  long double scale = 0;
  for (int k = 0; k <= degree; ++k)
    scale = std::max(scale, control[k].cwiseAbs().maxCoeff());
  if (!(scale > 0) || !std::isfinite(scale))
    return 0;
  // Axis construction need not be exact: every represented nonzero direction
  // is a valid support axis. Scaling keeps the subsequent norm well conditioned.
  WideVector axis[3], axisMagnitude[3];
  long double norm = 0;
  for (int k = 0; k <= degree; ++k) {
    axis[k] = control[k] / scale;
    axisMagnitude[k] = axis[k].cwiseAbs();
    norm = std::max(norm, axis[k].norm());
  }
  const long double normUpper = std::nextafter(norm * (1 + 8 * wideEpsilon),
    std::numeric_limits<long double>::infinity());
  const int poses = end ? 2 : 1, order = degree + poses - 1;
  // Eight long-double operations cover coordinate subtraction, three products
  // and their sum. A moving axis adds Bernstein weights and a second term.
  const long double rounding = (degree == 0 ? 16 : 32) * wideEpsilon;
  long double positive = std::numeric_limits<long double>::infinity();
  long double negative = positive;
  const int firstEnd = pointTriangle ? 1 : 2;
  for (int a = 0; a < firstEnd; ++a) {
    for (int b = firstEnd; b < 4; ++b) {
      WideVector difference[2], radius[2];
      for (int l = 0; l < poses; ++l) {
        const Pose &pose = l ? *end : start;
        const WideVector pa = pose.positions.segment<3>(3 * a), pb = pose.positions.segment<3>(3 * b);
        difference[l] = pa - pb;
        // Pose radii also cover double interpolation during
        // original-coordinate reconstruction. They are affine in time,
        // like the positions, so their Bernstein coefficients bound them.
        radius[l] = rounding * (pa.cwiseAbs() + pb.cwiseAbs()) +
          pose.errors.segment<3>(3 * a) + pose.errors.segment<3>(3 * b);
      }
      for (int q = 0; q <= order; ++q) {
        long double projection = 0;
        long double uncertainty = std::numeric_limits<long double>::denorm_min();
        for (int l = std::max(0, q - degree); l <= std::min(poses - 1, q); ++l) {
          const long double weight = static_cast<long double>(binomial[poses - 1][l] * binomial[degree][q - l]) /
            binomial[order][q];
          projection += weight * difference[l].dot(axis[q - l]);
          uncertainty += weight * radius[l].dot(axisMagnitude[q - l]);
        }
        if (!std::isfinite(projection) || !std::isfinite(uncertainty))
          return 0;
        positive = std::min(positive, std::nextafter(projection - uncertainty,
          -std::numeric_limits<long double>::infinity()));
        negative = std::min(negative, std::nextafter(-projection - uncertainty,
          -std::numeric_limits<long double>::infinity()));
      }
    }
  }
  const long double gap = std::max(positive, negative);
  if (!(gap > 0))
    return gap / norm;
  return std::max(0.0L, std::nextafter(gap / normUpper, 0.0L));
}

static long double distanceLowerBound(const Pose &pose, bool pointTriangle)
{
  const WideState &x = pose.positions;
  const WideVector a = x.segment<3>(0), b = x.segment<3>(3);
  const WideVector c = x.segment<3>(6), d = x.segment<3>(9);
  WideVector axes[5];
  int count;
  if (pointTriangle) {
    axes[0] = (c - b).cross(d - b);
    axes[1] = pointSegmentResidual(a, b, c);
    axes[2] = pointSegmentResidual(a, c, d);
    axes[3] = pointSegmentResidual(a, d, b);
    count = 4;
  }
  else {
    axes[0] = (b - a).cross(d - c);
    axes[1] = pointSegmentResidual(a, c, d);
    axes[2] = pointSegmentResidual(b, c, d);
    axes[3] = pointSegmentResidual(c, a, b);
    axes[4] = pointSegmentResidual(d, a, b);
    count = 5;
  }
  long double bound = 0;
  for (int i = 0; i < count; ++i)
    bound = std::max(bound, axisLowerBound(pose, nullptr, &axes[i], 0, pointTriangle));
  return bound;
}

// Lower bound of the distance throughout linear motion from `start` to
// `end`; it stops early once the bound exceeds `target`. Besides the fixed
// axes of the start pose, the axes move with the primitives: the exact
// quadratic triangle normal or edge cross product, and closest-feature
// residuals interpolated between both poses. Moving axes follow rotation and
// deformation, so sliding contact at a tiny but steady gap is certified in
// a few long intervals instead of gap-sized steps.
static long double intervalLowerBound(const Pose &start, const Pose &end, bool pointTriangle, long double target)
{
  const WideState &x0 = start.positions, &x1 = end.positions;
  auto vertex = [](const WideState &x, int i) -> WideVector {
    return x.segment<3>(3 * i);
  };
  long double bound = -std::numeric_limits<long double>::infinity();
  auto test = [&](const WideVector *control, int degree) {
    if (!(bound > target))
      bound = std::max(bound, axisLowerBound(start, &end, control, degree, pointTriangle));
  };
  // Bernstein control vectors of the quadratic ((1-s) u0 + s u1) x ((1-s) w0 + s w1)
  // with u = x[i] - x[k] and w = x[j] - x[l].
  auto crossProduct = [&](int i, int k, int j, int l) {
    const WideVector u0 = vertex(x0, i) - vertex(x0, k), w0 = vertex(x0, j) - vertex(x0, l);
    const WideVector u1 = vertex(x1, i) - vertex(x1, k), w1 = vertex(x1, j) - vertex(x1, l);
    const WideVector control[3] = { u0.cross(w0), (u0.cross(w1) + u1.cross(w0)) / 2, u1.cross(w1) };
    test(control, 2);
    test(control, 0);
  };
  auto residual = [&](int p, int a, int b) {
    const WideVector control[2] = { pointSegmentResidual(vertex(x0, p), vertex(x0, a), vertex(x0, b)),
      pointSegmentResidual(vertex(x1, p), vertex(x1, a), vertex(x1, b)) };
    test(control, 1);
    test(control, 0);
    // A feature passed closely turns its residual quickly, but the fixed
    // residual at the closest approach separates the whole pass.
    const WideVector change = control[1] - control[0];
    const long double length2 = change.squaredNorm();
    const long double s = length2 > 0 ? -control[0].dot(change) / length2 : 0;
    if (s > 0 && s < 1) {
      const WideState x = (1 - s) * x0 + s * x1;
      const WideVector axis = pointSegmentResidual(vertex(x, p), vertex(x, a), vertex(x, b));
      test(&axis, 0);
    }
  };
  if (pointTriangle) {
    crossProduct(2, 1, 3, 1);
    residual(0, 1, 2);
    residual(0, 2, 3);
    residual(0, 3, 1);
  }
  else {
    crossProduct(1, 0, 3, 2);
    residual(0, 2, 3);
    residual(1, 2, 3);
    residual(2, 0, 1);
    residual(3, 0, 1);
  }
  return bound;
}

// Returns a step in [0, tmax] over which the primitives provably stay farther
// apart than minDistance. tmax means the whole chord is clear; a smaller value
// is a conservative prefix that keeps part of the initial gap. Invalid input,
// or an initial state that cannot be certified clear, yields 0.
static double additiveCCD(const V12d &original, const V12d &motion,
  bool pointTriangle, double minDistance, double tmax)
{
  if (!original.allFinite() || !motion.allFinite() ||
    !std::isfinite(minDistance) || minDistance < 0 || !std::isfinite(tmax) || tmax < 0)
    return 0;
  const WideState initial = original.cast<long double>();
  const WideState displacement = motion.cast<long double>();
  // The maximum relative endpoint speed bounds every convex-combination
  // relative speed, and removes common translation without modifying poses.
  long double speed = 0;
  const int firstEnd = pointTriangle ? 1 : 2;
  for (int a = 0; a < firstEnd; ++a)
    for (int b = firstEnd; b < 4; ++b) {
      const WideVector relative = displacement.segment<3>(3 * a) - displacement.segment<3>(3 * b);
      const long double magnitude2 = relative.squaredNorm();
      if (!std::isfinite(static_cast<double>(magnitude2)))
        return 0;
      speed = std::max(speed, std::sqrt(magnitude2));
    }
  speed = std::nextafter(speed * (1 + 16 * wideEpsilon), std::numeric_limits<long double>::infinity());
  auto pose = [&](double time) -> Pose {
    // Reconstruct from the original pose. Incremental x += dt*dx can drift
    // across contact during repeated conservative advancement.
    return { initial + static_cast<long double>(time) * displacement,
      8 * poseEpsilon * (initial.cwiseAbs() + static_cast<long double>(time) * displacement.cwiseAbs()) };
  };
  auto separation = [&](double time) {
    return distanceLowerBound(pose(time), pointTriangle);
  };
  long double distance = separation(0);
  if (!(distance > minDistance))
    return 0;
  if (speed <= std::numeric_limits<long double>::denorm_min())
    return tmax;
  const long double eta = ACCD_CONSERVATIVE_RESCALING;
  const long double initialGapUpper = std::nextafter(distance - minDistance,
    std::numeric_limits<long double>::infinity());
  const long double reserve = std::nextafter(eta * initialGapUpper,
    std::numeric_limits<long double>::infinity());
  // An interval whose bound exceeds this keeps the reserve throughout, so
  // its end is a valid partial step.
  const long double floor = std::nextafter(minDistance + reserve, std::numeric_limits<long double>::infinity());
  double time = 0, safePrefix = 0;
  // Length of the next interval to certify at once; the first is the whole
  // chord, which suffices for most pairs.
  double trial = tmax;
  // Bound of the last interval from the current time that fell short.
  long double shortfall = -std::numeric_limits<long double>::infinity();
  long speedSteps = 0, stalls = 0;
  int nearMissBudget = ACCD_NEAR_MISS_BUDGET;
  for (long iteration = 0; iteration < ACCD_MAX_ITER; ++iteration) {
    const long double clearance = std::nextafter(distance - minDistance, 0.0L);
    // Record the certified speed-bound step whose endpoint retains the
    // reserve. The reserve is relative to this query's initial certified
    // clear gap.
    const long double available = std::nextafter(clearance - reserve, 0.0L);
    if (available > 0) {
      const long double scaled = std::nextafter((1 - eta) * available, 0.0L);
      const long double advance = std::nextafter(scaled / speed, 0.0L);
      const long double sum = std::nextafter(static_cast<long double>(time) + advance, 0.0L);
      const double candidate = std::nextafter(static_cast<double>(sum), time);
      if (candidate > safePrefix && candidate < tmax)
        safePrefix = candidate;
    }
    const long double lower = std::nextafter((1 - eta) * clearance / speed, 0.0L);
    if (!(lower > 0) || !std::isfinite(lower))
      return safePrefix;
    if (lower > static_cast<long double>(tmax) - time)
      return tmax;
    // Once the gap has nearly used up its reserve, the certified step can
    // barely grow. Advancing further can still prove a near miss, but a
    // contact would absorb any number of ever shorter steps, so the steps
    // that advance by less than a fixed fraction of the elapsed time are
    // limited. Longer steps grow geometrically and cannot accumulate.
    const bool proving = !(available > reserve / 16) && safePrefix > 0;
    if ((proving && nearMissBudget <= 0) || stalls >= ACCD_STALL_LIMIT)
      return safePrefix;
    auto recordAdvance = [&](double advance) {
      if (proving && advance < time / 16)
        --nearMissBudget;
      if (advance < std::ldexp(time, -24))
        ++stalls;
    };
    double end = time + trial;
    if (trial > lower && end > time) {
      if (!(end < tmax))
        end = tmax;
      // Before the reserve is used up, every accepted interval keeps it.
      const long double target = end == tmax || proving ? static_cast<long double>(minDistance) : floor;
      const long double bound = intervalLowerBound(pose(time), pose(end), pointTriangle, target);
      if (bound > target) {
        if (end == tmax)
          return tmax;
        if (bound > floor)
          safePrefix = std::max(safePrefix, end);
        recordAdvance(end - time);
        time = end;
        distance = std::max(bound, separation(end));
        trial *= 2;
        shortfall = -std::numeric_limits<long double>::infinity();
        continue;
      }
      // Shrink as if the bound decayed linearly with the interval length;
      // faster decay, e.g. from rotation, only makes this conservative. A
      // bound that a shorter interval did not raise comes from an axis that
      // fails at the current pose already, so the estimate does not apply.
      const long double ratio = (1 - eta) * (distance - target) / (distance - bound);
      trial *= bound > shortfall && ratio > 1.0L / 64 ? static_cast<double>(std::min(ratio, 1.0L / 2)) : 1.0 / 64;
      shortfall = bound;
      // Near a contact the intervals shrink towards it. Stop once doubling
      // them with the remaining budget could not reach tmax anymore.
      if (proving && std::ldexp(trial, --nearMissBudget) < tmax - time)
        return safePrefix;
      if (trial > lower)
        continue;
    }
    // Speed-bound advancement, which needs no axis to persist. Retry long
    // intervals after 1, 2, 4, ... such steps.
    recordAdvance(static_cast<double>(lower));
    const double next = std::nextafter(static_cast<double>(static_cast<long double>(time) + lower), time);
    if (!(next > time))
      return safePrefix;
    distance = separation(next);
    if (!(distance > minDistance))
      return safePrefix;
    time = next;
    shortfall = -std::numeric_limits<long double>::infinity();
    ++speedSteps;
    if ((speedSteps & (speedSteps - 1)) == 0)
      trial = tmax - time;
  }
  return safePrefix;
}

double pointTriangleCCD(const V3d &p, const V3d &t0,
  const V3d &t1, const V3d &t2,
  const V3d &dp, const V3d &dt0,
  const V3d &dt1, const V3d &dt2,
  double thickness, double tMax)
{
  V12d positions, displacements;
  positions << p, t0, t1, t2;
  displacements << dp, dt0, dt1, dt2;
  return additiveCCD(positions, displacements, true, thickness, tMax);
}

double edgeEdgeCCD(const V3d &ea0, const V3d &ea1,
  const V3d &eb0, const V3d &eb1,
  const V3d &dea0, const V3d &dea1,
  const V3d &deb0, const V3d &deb1,
  double thickness, double tMax)
{
  V12d positions, displacements;
  positions << ea0, ea1, eb0, eb1;
  displacements << dea0, dea1, deb0, deb1;
  return additiveCCD(positions, displacements, false, thickness, tMax);
}

}  // namespace ccd

}  // namespace CIPC
}  // namespace Contact
}  // namespace pgo
