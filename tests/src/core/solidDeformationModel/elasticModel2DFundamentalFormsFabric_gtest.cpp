#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "elasticModel2DFundamentalFormsFabric.h"

#include <array>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::ElasticModel2DFundamentalFormsFabric;

// mu0, k1_4, k2_4, k1_6, k2_6, ks, alpha, kappa11, kappa22, kappa12, I8_0, h
const double kParams[12] = { 3.0, 50.0, 2.0, 40.0, 1.5, 30.0, 0.3, 5.0, 6.0, 2.0, 0.05, 0.5 };

// The fundamental forms are symmetric, so their derivatives are tested along
// symmetric perturbations, as the shell element applies them (da/dx has
// equal rows for a01 and a10).
const std::array<ES::M2d, 3> &symmetricDirections()
{
  static const std::array<ES::M2d, 3> directions = [] {
    std::array<ES::M2d, 3> d;
    d[0] << 1, 0, 0, 0;
    d[1] << 0, 1, 1, 0;
    d[2] << 0, 0, 0, 1;
    return d;
  }();
  return directions;
}

double contract(const ES::M2d &grad, const ES::M2d &direction)
{
  return grad.cwiseProduct(direction).sum();
}

ES::M2d applyHessian(const ES::M4d &hess, const ES::M2d &direction)
{
  return ES::Mp<const ES::M2d>(ES::V4d(hess * ES::Mp<const ES::V4d>(direction.data())).data());
}

struct Forms
{
  ES::M2d a, abar, b, bbar;
};

void expectMembraneDerivativesMatchFiniteDifferences(const ElasticModel2DFundamentalFormsFabric &m, const Forms &f)
{
  ES::M2d grad;
  ES::M4d hess;
  m.compute_dpsi_da(kParams, f.a.data(), f.abar.data(), grad.data());
  m.compute_d2psi_da2(kParams, f.a.data(), f.abar.data(), hess.data());

  constexpr double h = 1e-6;
  for (const ES::M2d &d : symmetricDirections()) {
    const ES::M2d ap = f.a + h * d, am = f.a - h * d;
    const double fd = (m.compute_psi_a(kParams, ap.data(), f.abar.data()) - m.compute_psi_a(kParams, am.data(), f.abar.data())) / (2 * h);
    EXPECT_NEAR(contract(grad, d), fd, 1e-6 * (1 + std::abs(fd))) << "direction\n"
                                                                  << d;

    ES::M2d gp, gm;
    m.compute_dpsi_da(kParams, ap.data(), f.abar.data(), gp.data());
    m.compute_dpsi_da(kParams, am.data(), f.abar.data(), gm.data());
    const ES::M2d hessFD = (gp - gm) / (2 * h);
    for (const ES::M2d &e : symmetricDirections())
      EXPECT_NEAR(contract(applyHessian(hess, d), e), contract(hessFD, e), 1e-5 * (1 + std::abs(contract(hessFD, e))));
  }
}

void expectBendingDerivativesMatchFiniteDifferences(const ElasticModel2DFundamentalFormsFabric &m, const Forms &f)
{
  ES::M2d grad;
  ES::M4d hess;
  m.compute_dpsi_db(kParams, f.b.data(), f.abar.data(), f.bbar.data(), grad.data());
  m.compute_d2psi_db2(kParams, f.b.data(), f.abar.data(), f.bbar.data(), hess.data());

  constexpr double h = 1e-6;
  for (const ES::M2d &d : symmetricDirections()) {
    const ES::M2d bp = f.b + h * d, bm = f.b - h * d;
    const double fd = (m.compute_psi_b(kParams, bp.data(), f.abar.data(), f.bbar.data()) -
                        m.compute_psi_b(kParams, bm.data(), f.abar.data(), f.bbar.data())) /
      (2 * h);
    EXPECT_NEAR(contract(grad, d), fd, 1e-8 * (1 + std::abs(fd))) << "direction\n"
                                                                  << d;

    ES::M2d gp, gm;
    m.compute_dpsi_db(kParams, bp.data(), f.abar.data(), f.bbar.data(), gp.data());
    m.compute_dpsi_db(kParams, bm.data(), f.abar.data(), f.bbar.data(), gm.data());
    const ES::M2d hessFD = (gp - gm) / (2 * h);
    for (const ES::M2d &e : symmetricDirections())
      EXPECT_NEAR(contract(applyHessian(hess, d), e), contract(hessFD, e), 1e-8 * (1 + std::abs(contract(hessFD, e))));
  }
}

Forms generalForms()
{
  Forms f;
  f.abar << 1.3, 0.4, 0.4, 0.9;
  f.a << 1.9, 0.55, 0.55, 1.4;  // both fibers stretched
  f.bbar << 0.1, 0.02, 0.02, -0.05;
  f.b << 0.3, 0.1, 0.1, 0.2;
  return f;
}
}  // namespace

TEST(ElasticModel2DFundamentalFormsFabricGTest, DerivativesMatchFiniteDifferencesForIdentityRestMetric)
{
  const ElasticModel2DFundamentalFormsFabric m(ES::V2d(1, 0), ES::V2d(0, 1));
  Forms f = generalForms();
  f.abar.setIdentity();
  f.a << 1.5, 0.2, 0.2, 1.3;
  expectMembraneDerivativesMatchFiniteDifferences(m, f);
  expectBendingDerivativesMatchFiniteDifferences(m, f);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, MembraneDerivativesMatchFiniteDifferencesForGeneralRestMetric)
{
  // The shear invariant I8 = e1 . abar^-1 a e2 is not symmetric in e1 and e2
  // when abar is not the identity.
  for (const auto &dirs : { std::array<ES::V2d, 2>{ ES::V2d(1, 0), ES::V2d(0, 1) }, std::array<ES::V2d, 2>{ ES::V2d(1, 0.3), ES::V2d(-0.2, 1) } }) {
    const ElasticModel2DFundamentalFormsFabric m(dirs[0], dirs[1]);
    expectMembraneDerivativesMatchFiniteDifferences(m, generalForms());
  }
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, BendingDerivativesMatchFiniteDifferencesForGeneralRestMetric)
{
  // The bending energy measures abar^-1 (b - bbar), so its derivatives carry
  // abar^-1.
  const ElasticModel2DFundamentalFormsFabric m(ES::V2d(1, 0), ES::V2d(0, 1));
  expectBendingDerivativesMatchFiniteDifferences(m, generalForms());
}
