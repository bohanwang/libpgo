#include "elasticModel2DFundamentalFormsFabric.h"

#include <limits>

namespace pgo
{
namespace ES = pgo::EigenSupport;

namespace SolidDeformationModel
{
namespace
{
inline ES::V2d normalizeWithMetric(const ES::V2d &v, const ES::M2d &A0)
{
  const double n = std::sqrt(v.dot(A0 * v));

  if (!(n > 0.0))
    throw std::runtime_error("Direction has nonpositive metric length.");

  return v / n;
}

inline ES::V3d symToMandel(const ES::M2d &S)
{
  ES::V3d v;

  v << S(0, 0), S(1, 1), std::sqrt(2.0) * S(0, 1);

  return v;
}

inline ES::M2d mandelToSym(const ES::V3d &v)
{
  ES::M2d S;

  S(0, 0) = v(0);
  S(1, 1) = v(1);
  S(0, 1) = S(1, 0) = v(2) / std::sqrt(2.0);

  return S;
}

// The 4 x 4 Hessian (full 2 x 2 convention) of a function of a symmetric
// matrix from its 3 x 3 Mandel Hessian.
inline ES::M4d pack_Mandel3To4(const ES::M3d &M3)
{
  Eigen::Matrix<double, 3, 4> S;
  S << 1.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 1.0,
    0.0, 1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0.0;

  return S.transpose() * M3 * S;
}

inline ES::M2d symmetrize(const ES::M2d &M)
{
  return 0.5 * (M + M.transpose());
}

// ===================== Smooth ramp (C1) =====================

inline double smoothRamp(double x, double eps)
{
  const double e = std::max(eps, 1e-16);  // guard
  const double srt = std::sqrt(x * x + e * e);
  return 0.5 * (x + srt);
}

inline double smoothRampGrad(double x, double eps)
{
  const double e = std::max(eps, 1e-16);  // guard
  const double srt = std::sqrt(x * x + e * e);
  return 0.5 * (1.0 + x / srt);
}

inline double smoothRampHess(double x, double eps)
{
  const double e = std::max(eps, 1e-16);  // guard
  const double srt = std::sqrt(x * x + e * e);
  return 0.5 * (e * e) / (srt * srt * srt);
}

// Parameters: [mu0, k1 warp, k2 warp, k1 weft, k2 weft, ks, alpha,
// kappa11, kappa22, kappa12, I8_0, thickness].
struct Parameters
{
  explicit Parameters(const double *p):
    mu0(p[0]), k1_4(p[1]), k2_4(p[2]), k1_6(p[3]), k2_6(p[4]), ks(p[5]), alpha(p[6]),
    kappa11(p[7]), kappa22(p[8]), kappa12(p[9]), I8_0(p[10]), h(p[11]) {}
  double mu0, k1_4, k2_4, k1_6, k2_6, ks, alpha, kappa11, kappa22, kappa12, I8_0, h;
};

// Exponential fiber law (k1 / 2 k2)(exp(k2 r^2) - 1) of r = ramp(I - 1): its
// value and first and second derivatives with respect to I.
struct Fiber
{
  Fiber(double I, double k1, double k2, double eps)
  {
    const double x = I - 1.0, r = smoothRamp(x, eps), dr = smoothRampGrad(x, eps), d2r = smoothRampHess(x, eps);
    const double E = std::exp(k2 * r * r);
    psi = (k1 / (2.0 * k2)) * std::expm1(k2 * r * r);
    d1 = k1 * r * E * dr;
    d2 = k1 * ((dr * dr) * E * (1.0 + 2.0 * k2 * r * r) + r * E * d2r);
  }
  double psi, d1, d2;
};

// The fiber frame: warp and weft directions of unit length in the rest metric.
struct Frame
{
  Frame(const ES::V2d &warp, const ES::V2d &weft, const ES::M2d &abar):
    e1(normalizeWithMetric(warp, abar)), e2(normalizeWithMetric(weft, abar)),
    E11(e1 * e1.transpose()), E22(e2 * e2.transpose()), E12(symmetrize(e1 * e2.transpose())) {}
  ES::V2d e1, e2;
  ES::M2d E11, E22, E12;  // gradients of e1.(X e1), e2.(X e2) and e1.(X e2) in a symmetric X
};

// det(abar) / det(a), the inverse squared area stretch, with its Mandel
// gradient and Hessian in a.
inline double inverseAreaRatio(const ES::M2d &a, const ES::M2d &abar, ES::V3d *gradient, ES::M3d *hessian)
{
  const double det = a(0, 0) * a(1, 1) - a(0, 1) * a(0, 1), c = abar.determinant();
  if (!(det > 0)) {  // a degenerate face: infinite energy, no derivatives
    if (gradient)
      gradient->setConstant(std::numeric_limits<double>::quiet_NaN());
    if (hessian)
      hessian->setConstant(std::numeric_limits<double>::quiet_NaN());
    return std::numeric_limits<double>::infinity();
  }
  const ES::V3d ddet(a(1, 1), a(0, 0), -std::sqrt(2.0) * a(0, 1));
  if (gradient)
    *gradient = -c / (det * det) * ddet;
  if (hessian) {
    ES::M3d d2det = ES::M3d::Zero();
    d2det(0, 1) = d2det(1, 0) = 1;
    d2det(2, 2) = -1;
    *hessian = c * (2.0 / (det * det * det) * ddet * ddet.transpose() - d2det / (det * det));
  }
  return c / det;
}
}  // namespace

// The invariants are those of the right Cauchy-Green tensor C = abar^-1 a:
// I1 = tr C, I4 = e1.(a e1), I6 = e2.(a e2) and I8 = e1.(a e2), with e1, e2
// the fiber directions of unit length in abar (so I4 = 1 at rest in any
// parametrization), and det C = det a / det abar.
double ElasticModel2DFundamentalFormsFabric::compute_psi_a(const double *param, const double a_[4], const double abar_[4]) const
{
  const Parameters p(param);
  const ES::M2d a = symmetrize(ES::Mp<const ES::M2d>(a_));
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const Frame f(warpDir, weftDir, abar);

  // Isotropic matrix: the incompressible neo-Hookean membrane
  // (mu0 / 2)(I1 + 1 / det C - 3), stress free at rest.
  double psi = 0;
  if (p.mu0 > 0)
    psi += 0.5 * p.mu0 * ((abar.inverse() * a).trace() + inverseAreaRatio(a, abar, nullptr, nullptr) - 3.0);

  // Warp (I4) and weft (I6) exponential fibers, which resist tension only.
  psi += Fiber(f.e1.dot(a * f.e1), p.k1_4, p.k2_4, eps4).psi + Fiber(f.e2.dot(a * f.e2), p.k1_6, p.k2_6, eps6).psi;

  // Shear trellising (I8) with saturation: (ks/2) * d8^2 / (1 + alpha d8^2)
  const double d8 = f.e1.dot(a * f.e2) - p.I8_0;
  psi += 0.5 * p.ks * (d8 * d8) / (1.0 + p.alpha * d8 * d8);

  return p.h * psi;
}

double ElasticModel2DFundamentalFormsFabric::compute_psi_b(const double *param, const double b_[4], const double abar_[4], const double bbar_[4]) const
{
  const Parameters p(param);
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const ES::M2d delta = symmetrize(ES::Mp<const ES::M2d>(b_) - ES::Mp<const ES::M2d>(bbar_));
  const Frame f(warpDir, weftDir, abar);

  // Orthotropic bending in the fiber frame, bij = ei.((b - bbar) ej):
  // psi_b = 0.5 * (k11 b11^2 + k22 b22^2 + 2 k12 b12^2)
  const double b11 = f.e1.dot(delta * f.e1), b22 = f.e2.dot(delta * f.e2), b12 = f.e1.dot(delta * f.e2);
  const double psi_bend = 0.5 * (p.kappa11 * b11 * b11 + p.kappa22 * b22 * b22 + 2.0 * p.kappa12 * b12 * b12);

  return p.h * p.h * p.h / 12 * psi_bend;
}

void ElasticModel2DFundamentalFormsFabric::compute_dpsi_da(const double *param, const double a_[4], const double abar_[4], double da_[4]) const
{
  const Parameters p(param);
  const ES::M2d a = symmetrize(ES::Mp<const ES::M2d>(a_));
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const Frame f(warpDir, weftDir, abar);

  ES::M2d grad = ES::M2d::Zero();
  if (p.mu0 > 0) {
    ES::V3d dq;
    inverseAreaRatio(a, abar, &dq, nullptr);
    grad += 0.5 * p.mu0 * (abar.inverse() + mandelToSym(dq));
  }
  grad += Fiber(f.e1.dot(a * f.e1), p.k1_4, p.k2_4, eps4).d1 * f.E11;
  grad += Fiber(f.e2.dot(a * f.e2), p.k1_6, p.k2_6, eps6).d1 * f.E22;
  const double d8 = f.e1.dot(a * f.e2) - p.I8_0, denom = 1.0 + p.alpha * d8 * d8;
  grad += p.ks * d8 / (denom * denom) * f.E12;

  (ES::Mp<ES::M2d>(da_)) = grad * p.h;
}

void ElasticModel2DFundamentalFormsFabric::compute_dpsi_db(const double *param, const double b_[4], const double abar_[4], const double bbar_[4], double db_[4]) const
{
  const Parameters p(param);
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const ES::M2d delta = symmetrize(ES::Mp<const ES::M2d>(b_) - ES::Mp<const ES::M2d>(bbar_));
  const Frame f(warpDir, weftDir, abar);

  const double b11 = f.e1.dot(delta * f.e1), b22 = f.e2.dot(delta * f.e2), b12 = f.e1.dot(delta * f.e2);
  const ES::M2d grad = p.kappa11 * b11 * f.E11 + p.kappa22 * b22 * f.E22 + 2.0 * p.kappa12 * b12 * f.E12;

  (ES::Mp<ES::M2d>(db_)) = grad * (p.h * p.h * p.h / 12);
}

void ElasticModel2DFundamentalFormsFabric::compute_d2psi_da2(const double *param, const double a_[4], const double abar_[4], double da2_[16]) const
{
  const Parameters p(param);
  const ES::M2d a = symmetrize(ES::Mp<const ES::M2d>(a_));
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const Frame f(warpDir, weftDir, abar);

  // Every invariant but det C is linear in a; Hessians are in Mandel form.
  ES::M3d Haa = ES::M3d::Zero();
  if (p.mu0 > 0) {
    ES::M3d Hq;
    inverseAreaRatio(a, abar, nullptr, &Hq);
    Haa += 0.5 * p.mu0 * Hq;
  }
  const ES::V3d m11 = symToMandel(f.E11), m22 = symToMandel(f.E22), m12 = symToMandel(f.E12);
  Haa.noalias() += Fiber(f.e1.dot(a * f.e1), p.k1_4, p.k2_4, eps4).d2 * (m11 * m11.transpose());
  Haa.noalias() += Fiber(f.e2.dot(a * f.e2), p.k1_6, p.k2_6, eps6).d2 * (m22 * m22.transpose());
  const double d8 = f.e1.dot(a * f.e2) - p.I8_0, denom = 1.0 + p.alpha * d8 * d8;
  Haa.noalias() += p.ks * (1.0 - 3.0 * p.alpha * d8 * d8) / (denom * denom * denom) * (m12 * m12.transpose());

  (ES::Mp<ES::M4d>(da2_)) = pack_Mandel3To4(Haa) * p.h;
}

void ElasticModel2DFundamentalFormsFabric::compute_d2psi_db2(const double *param, const double b_[4], const double abar_[4], const double bbar_[4], double db2_[16]) const
{
  const Parameters p(param);
  const ES::M2d abar = ES::Mp<const ES::M2d>(abar_);
  const Frame f(warpDir, weftDir, abar);

  const ES::V3d m11 = symToMandel(f.E11), m22 = symToMandel(f.E22), m12 = symToMandel(f.E12);
  const ES::M3d Hbb = p.kappa11 * m11 * m11.transpose() + p.kappa22 * m22 * m22.transpose() +
    2.0 * p.kappa12 * m12 * m12.transpose();

  (ES::Mp<ES::M4d>(db2_)) = pack_Mandel3To4(Hbb) * (p.h * p.h * p.h / 12);
}

}  // namespace SolidDeformationModel
}  // namespace pgo
