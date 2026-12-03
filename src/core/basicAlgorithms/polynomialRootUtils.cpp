#include "polynomialRootUtils.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pgo::BasicAlgorithms
{
namespace
{
constexpr double kBoundaryEvalTol = 1e-12;
constexpr int kBoundaryBisectionIterations = 64;

// A negative discriminant no larger than the rounding error of
// b^2 - 4ac is treated as zero (a double root).
constexpr double kDiscriminantRoundoffFactor = 8.0 * std::numeric_limits<double>::epsilon();

void insertCriticalPointIfInUnitInterval(std::vector<double> &roots, double value)
{
  if (value > 0.0 && value < 1.0) {
    roots.push_back(value);
  }
}
}

double CubicPolynomial::eval(double alpha) const
{
  return ((c3 * alpha + c2) * alpha + c1) * alpha + c0;
}

std::vector<double> findCriticalPointsInUnitInterval(const CubicPolynomial &poly)
{
  // roots of the derivative qa x^2 + qb x + qc
  double qa = 3.0 * poly.c3;
  double qb = 2.0 * poly.c2;
  double qc = poly.c1;

  std::vector<double> roots;

  // Normalize so that the products below can neither overflow nor underflow.
  const double scale = std::max({ std::abs(qa), std::abs(qb), std::abs(qc) });
  if (!(scale > 0.0) || !std::isfinite(scale)) {
    // constant derivative (no critical point), or non-finite coefficients
    return roots;
  }
  qa /= scale;
  qb /= scale;
  qc /= scale;

  if (qa == 0.0) {
    if (qb != 0.0) {
      insertCriticalPointIfInUnitInterval(roots, -qc / qb);
    }
    return roots;
  }

  double disc = qb * qb - 4.0 * qa * qc;
  if (disc < 0.0) {
    if (disc < -kDiscriminantRoundoffFactor * (qb * qb + 4.0 * std::abs(qa * qc))) {
      return roots;
    }
    disc = 0.0;
  }

  // Numerically stable quadratic formula. The textbook form
  // (-qb +- sqrt(disc)) / (2 qa) cancels catastrophically for one root when
  // 4 |qa qc| << qb^2, and returns garbage when qa is only rounding noise
  // (a cubic that is really a quadratic). q never cancels, and the root
  // qc / q stays accurate however small qa is.
  const double q = -0.5 * (qb + std::copysign(std::sqrt(disc), qb));
  if (q == 0.0) {
    // qb == 0 and disc == 0, so qc == 0: a double root at 0
    return roots;
  }

  insertCriticalPointIfInUnitInterval(roots, q / qa);
  insertCriticalPointIfInUnitInterval(roots, qc / q);

  std::sort(roots.begin(), roots.end());
  roots.erase(std::unique(roots.begin(), roots.end(), [](double lhs, double rhs) {
    return std::abs(lhs - rhs) <= kBoundaryEvalTol;
  }), roots.end());
  return roots;
}

double findFirstBoundaryRootByBisection(const CubicPolynomial &poly, double left, double right)
{
  double feasible = left;
  double infeasible = right;

  if (std::abs(poly.eval(infeasible)) <= kBoundaryEvalTol) {
    return infeasible;
  }

  for (int iter = 0; iter < kBoundaryBisectionIterations; iter++) {
    const double mid = 0.5 * (feasible + infeasible);
    const double gmid = poly.eval(mid);
    if (gmid > 0.0) {
      feasible = mid;
    }
    else {
      infeasible = mid;
    }
  }

  return feasible;
}
}
