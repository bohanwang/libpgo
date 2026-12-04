#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "deformationModel.h"
#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "deformationModelManager.h"
#include "elasticModel2DFundamentalFormsFabric.h"
#include "koiterFabricFrame.h"
#include "pgoLogging.h"
#include "simulationMesh.h"
#include "triMeshGeo.h"

#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>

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

namespace
{
namespace SDM = pgo::SolidDeformationModel;
using M2 = ES::M2d;
using V2 = ES::V2d;
using V3 = ES::V3d;
using V4 = ES::V4d;
using M4 = ES::M4d;

// [mu0, k1 warp, k2 warp, k1 weft, k2 weft, ks, alpha, kappa11, kappa22, kappa12, I8_0, h]
const double kFabric[12] = { 300, 2000, 3, 1500, 5, 400, 0.3, 900, 700, 500, 0.02, 0.08 };
// Without the shear prestress I8_0 (yarns at right angles at rest).
const double kStressFree[12] = { 300, 2000, 3, 1500, 5, 400, 0.3, 900, 700, 500, 0, 0.08 };

V4 vec(const M2 &m) { return ES::Mp<const V4>(m.data()); }

double fiberEnergy(double I, double k1, double k2)
{
  const double x = I - 1, ramp = 0.5 * (x + std::sqrt(x * x + 1e-12));
  return k1 / (2 * k2) * std::expm1(k2 * ramp * ramp);
}

// The membrane density of yarns stretched by s (warp) and t (weft) and sheared
// by the angle g: I4 = s^2, I6 = t^2, I8 = s t sin g, det C = (s t cos g)^2.
double membraneDensity(const double *p, double s, double t, double g)
{
  const double I4 = s * s, I6 = t * t, I8 = s * t * std::sin(g), detC = std::pow(s * t * std::cos(g), 2);
  const double d = I8 - p[10];
  return p[11] * (0.5 * p[0] * (I4 + I6 + 1 / detC - 3) + fiberEnergy(I4, p[1], p[2]) + fiberEnergy(I6, p[3], p[4]) +
                   0.5 * p[5] * d * d / (1 + p[6] * d * d));
}

// A rest metric that is not the identity (a triangle's native one) and the yarn frame of a warp in it.
struct Rest
{
  M2 abar;
  M2 frame;  // columns: warp, weft (koiterFabricFrame)
};

Rest rest()
{
  Rest r;
  r.abar << 1.21, 0.37, 0.37, 0.83;
  r.frame = SDM::koiterFabricFrame(V2(0.6, -0.9), r.abar);
  return r;
}

ElasticModel2DFundamentalFormsFabric material(const Rest &r)
{
  return ElasticModel2DFundamentalFormsFabric(r.frame.col(0), r.frame.col(1));
}

// The metric a = G^T abar G of a deformation with yarn-frame stretches s, t and shear angle g.
M2 deformed(const Rest &r, double s, double t, double g)
{
  M2 C;
  C << s * s, s * t * std::sin(g), s * t * std::sin(g), t * t;
  const M2 Finv = r.frame.inverse();
  return Finv.transpose() * C * Finv;
}

// A rotation from an axis-angle vector.
ES::M3d rotation(const V3 &w)
{
  return Eigen::AngleAxisd(w.norm(), w.normalized()).toRotationMatrix();
}

struct Shell
{
  std::shared_ptr<SDM::SimulationMesh> mesh;
  std::shared_ptr<SDM::DeformationModelManager> manager;
};

Shell fabricShell(const std::vector<double> &vertices, const std::vector<int> &triangles, const std::vector<double> *fiberDirections)
{
  pgo::Logging::init();
  pgo::Mesh::TriMeshGeo surface((int)vertices.size() / 3, vertices.data(), (int)triangles.size() / 3, triangles.data());
  SDM::SimulationMeshENuhMaterial placeholder(10000, 0.4, 0.001);
  Shell shell;
  shell.mesh.reset(SDM::loadShellMesh(surface, &placeholder));
  shell.manager = std::make_shared<SDM::DeformationModelManager>();
  shell.manager->setMesh(shell.mesh.get(), fiberDirections ? fiberDirections->data() : nullptr);
  shell.manager->init(SDM::DeformationModelPlasticMaterial::SHELL_FF_DOF0, SDM::DeformationModelElasticMaterial::KOITER_FABRIC);
  shell.manager->setEnforceSPD(0);
  return shell;
}

// The energy of one face of a mesh without neighbors at the deformed positions x (3 vertices).
double faceEnergy(const Shell &shell, const std::vector<double> &x, const double *params)
{
  const SDM::DeformationModel *model = shell.manager->getDeformationModel(0);
  std::vector<double> local(18, 0.0);
  std::copy(x.begin(), x.end(), local.begin());
  SDM::DeformationModelCacheData *cache = model->allocateCacheData();
  model->prepareData(local.data(), nullptr, params, cache);
  const double energy = model->computeEnergy(cache);
  model->freeCacheData(cache);
  return energy;
}
}  // namespace

TEST(ElasticModel2DFundamentalFormsFabricGTest, FrameIsOrthonormalInTheRestMetric)
{
  const Rest r = rest();
  EXPECT_LT((r.frame.transpose() * r.abar * r.frame - M2::Identity()).norm(), 1e-14);
  EXPECT_LT(std::abs(r.frame(0, 0) * -0.9 - r.frame(1, 0) * 0.6), 1e-14);  // the warp keeps its direction
  // A direction in space comes back as the components of its projection.
  const V3 e1(1, 0.2, 0), e2(0.3, 1.1, 0.1), w = 0.7 * e1 - 0.4 * e2;
  EXPECT_LT((SDM::koiterFabricDirection(w + 0.5 * e1.cross(e2), e1, e2) - V2(0.7, -0.4)).norm(), 1e-12);
  EXPECT_THROW(SDM::koiterFabricDirection(e1.cross(e2), e1, e2), std::invalid_argument);
  EXPECT_THROW(SDM::koiterFabricFrame(V2::Zero(), r.abar), std::invalid_argument);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, RestIsStressFreeWithTheIsotropicMatrix)
{
  // A matrix term mu0/2 (I1 - 2) would pull every rest face inward with
  // mu0 h abar^-1 / 2, and invariants of abar^-1 a would miss the rest in
  // parametrizations whose abar is not the identity.
  const Rest r = rest();
  const auto m = material(r);
  V4 g;
  m.compute_dpsi_da(kStressFree, r.abar.data(), r.abar.data(), g.data());
  // What remains is the fibers' C1 ramp at zero strain, k1 eps / 4 per unit thickness.
  EXPECT_LT(g.norm(), 1e-6 * kStressFree[1] * kStressFree[11]);
  EXPECT_LT(std::abs(m.compute_psi_a(kStressFree, r.abar.data(), r.abar.data())), 1e-9);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, CompressionCostsEnergyOnlyThroughTheMatrix)
{
  // The yarns resist tension only; the matrix resists area loss without
  // bound, so a collapsing face is never rewarded.
  const Rest r = rest();
  const auto m = material(r);
  double previous = 0;
  for (const double c : { 0.81, 0.25, 0.04, 0.01 }) {
    const M2 a = c * r.abar;
    const double psi = m.compute_psi_a(kStressFree, a.data(), r.abar.data());
    EXPECT_GT(psi, previous) << "area ratio " << c;
    previous = psi;
    EXPECT_NEAR(psi, kStressFree[11] * 0.5 * kStressFree[0] * (2 * c + 1 / (c * c) - 3), 1e-9 * psi);
  }
  // Without the matrix, compressed yarns carry (almost) nothing.
  double yarnsOnly[12];
  std::copy(kStressFree, kStressFree + 12, yarnsOnly);
  yarnsOnly[0] = 0;
  const M2 a = 0.81 * r.abar;
  V4 g;
  m.compute_dpsi_da(yarnsOnly, a.data(), r.abar.data(), g.data());
  EXPECT_LT(m.compute_psi_a(yarnsOnly, a.data(), r.abar.data()), 1e-12);
  EXPECT_LT(g.norm(), 1e-9 * yarnsOnly[1] * yarnsOnly[11]);
  // Stretching costs more than the same compression.
  EXPECT_GT(m.compute_psi_a(kStressFree, M2(1.21 * r.abar).data(), r.abar.data()),
    m.compute_psi_a(kStressFree, M2(0.81 * r.abar).data(), r.abar.data()));
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, EnergyMatchesTheLawInTheYarnFrame)
{
  const Rest r = rest();
  const auto m = material(r);
  const double s = 1.07, t = 0.96, g = 0.11, h = kFabric[11];
  const M2 a = deformed(r, s, t, g);
  const double expected = membraneDensity(kFabric, s, t, g);
  EXPECT_NEAR(m.compute_psi_a(kFabric, a.data(), r.abar.data()), expected, 1e-12 * expected);
  // Bending: yarn-frame curvatures.
  M2 bFrame;
  bFrame << 0.3, -0.2, -0.2, 0.5;
  const M2 Finv = r.frame.inverse(), b = Finv.transpose() * bFrame * Finv, bbar = M2::Zero();
  const double bending = h * h * h / 12 * 0.5 * (kFabric[7] * 0.09 + kFabric[8] * 0.25 + 2 * kFabric[9] * 0.04);
  EXPECT_NEAR(m.compute_psi_b(kFabric, b.data(), r.abar.data(), bbar.data()), bending, 1e-12 * bending);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, EnergyDoesNotDependOnTheParametrization)
{
  // The same rest face, deformation and yarns in another parametrization
  // (abar' = P^T abar P, a' = P^T a P, b' = P^T b P, directions P^-1 d).
  const Rest r = rest();
  M2 P;
  P << 0.8, -0.35, 0.25, 1.3;
  Rest r2;
  r2.abar = P.transpose() * r.abar * P;
  r2.frame = SDM::koiterFabricFrame(P.inverse() * r.frame.col(0), r2.abar);
  EXPECT_LT((r2.frame - P.inverse() * r.frame).norm(), 1e-12);
  const M2 a = deformed(r, 1.04, 0.93, -0.2), a2 = P.transpose() * a * P;
  M2 b, bbar;
  b << 0.4, 0.1, 0.1, -0.3;
  bbar << 0.05, -0.02, -0.02, 0.01;
  const M2 b2 = P.transpose() * b * P, bbar2 = P.transpose() * bbar * P;
  const auto m = material(r), m2 = material(r2);
  const double psi = m.compute_psi_a(kFabric, a.data(), r.abar.data());
  EXPECT_NEAR(m2.compute_psi_a(kFabric, a2.data(), r2.abar.data()), psi, 1e-12 * psi);
  const double psiB = m.compute_psi_b(kFabric, b.data(), r.abar.data(), bbar.data());
  EXPECT_NEAR(m2.compute_psi_b(kFabric, b2.data(), r2.abar.data(), bbar2.data()), psiB, 1e-12 * psiB);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, DerivativesMatchFiniteDifferencesInTensionAndCompression)
{
  const Rest r = rest();
  const auto m = material(r);
  M2 bbar;
  bbar << 0.05, -0.02, -0.02, 0.01;
  // Yarns in tension and compression, saturating shear.
  for (const auto &state : { std::array<double, 3>{ 1.08, 0.95, 0.4 }, std::array<double, 3>{ 0.97, 1.12, -1.1 } }) {
    const M2 a = deformed(r, state[0], state[1], state[2]);
    M2 b;
    b << 0.4 * state[0], 0.1, 0.1, -0.3 * state[1];
    V4 ga, gb;
    M4 Ha, Hb;
    m.compute_dpsi_da(kFabric, a.data(), r.abar.data(), ga.data());
    m.compute_dpsi_db(kFabric, b.data(), r.abar.data(), bbar.data(), gb.data());
    m.compute_d2psi_da2(kFabric, a.data(), r.abar.data(), Ha.data());
    m.compute_d2psi_db2(kFabric, b.data(), r.abar.data(), bbar.data(), Hb.data());
    const double eps = 1e-6;
    for (const M2 &d : symmetricDirections()) {
      const M2 ap = a + eps * d, am = a - eps * d, bp = b + eps * d, bm = b - eps * d;
      const double fdA = (m.compute_psi_a(kFabric, ap.data(), r.abar.data()) - m.compute_psi_a(kFabric, am.data(), r.abar.data())) / (2 * eps);
      EXPECT_NEAR(ga.dot(vec(d)), fdA, 1e-7 * std::max(1.0, std::abs(fdA)));
      const double fdB = (m.compute_psi_b(kFabric, bp.data(), r.abar.data(), bbar.data()) -
                           m.compute_psi_b(kFabric, bm.data(), r.abar.data(), bbar.data())) /
        (2 * eps);
      EXPECT_NEAR(gb.dot(vec(d)), fdB, 1e-7 * std::max(1e-3, std::abs(fdB)));
      V4 gap, gam, gbp, gbm;
      m.compute_dpsi_da(kFabric, ap.data(), r.abar.data(), gap.data());
      m.compute_dpsi_da(kFabric, am.data(), r.abar.data(), gam.data());
      m.compute_dpsi_db(kFabric, bp.data(), r.abar.data(), bbar.data(), gbp.data());
      m.compute_dpsi_db(kFabric, bm.data(), r.abar.data(), bbar.data(), gbm.data());
      EXPECT_LT((Ha * vec(d) - (gap - gam) / (2 * eps)).norm(), 1e-6 * std::max(1.0, Ha.norm()));
      EXPECT_LT((Hb * vec(d) - (gbp - gbm) / (2 * eps)).norm(), 1e-7 * std::max(1e-3, Hb.norm()));
    }
    EXPECT_LT((Ha - Ha.transpose()).norm(), 1e-12 * Ha.norm());
  }
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, TriangleYarnsFollowTheFiberDirectionInAnyOrientation)
{
  // A triangle in any orientation and shape, its yarns along any direction in
  // its plane (given with a normal component, which is projected away): the
  // invariants are 1, 1, 0 at rest, and the energy of a stretch s along the
  // warp, t across it and a shear angle g is the yarn-frame law's.
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> uniform(-1, 1);
  for (int trial = 0; trial < 20; ++trial) {
    const ES::M3d Q = rotation(V3(uniform(rng), uniform(rng), uniform(rng)) * 3);
    const double scale = std::pow(10.0, 2 * uniform(rng) - 1);  // 1 mm to 10 cm faces
    V2 p[3] = { V2(0, 0), V2(1 + 0.3 * uniform(rng), 0.2 * uniform(rng)), V2(0.4 * uniform(rng), 0.8 + 0.3 * uniform(rng)) };
    for (V2 &q : p)
      q *= scale * 0.1;
    const double phi = 3.2 * uniform(rng);
    const V2 u(std::cos(phi), std::sin(phi)), v(-u[1], u[0]);
    const V3 normal = Q.col(2);
    std::vector<double> rest(9), fiber(3);
    for (int k = 0; k < 3; ++k)
      ES::Mp<V3>(rest.data() + 3 * k) = Q * V3(p[k][0], p[k][1], 0) + V3(0.3, -0.2, 0.1);
    ES::Mp<V3>(fiber.data()) = Q * V3(u[0], u[1], 0) + 0.4 * normal;
    const Shell shell = fabricShell(rest, { 0, 1, 2 }, &fiber);

    const double area = 0.5 * std::abs((p[1] - p[0])[0] * (p[2] - p[0])[1] - (p[1] - p[0])[1] * (p[2] - p[0])[0]);
    EXPECT_LT(std::abs(faceEnergy(shell, rest, kStressFree)), 1e-9 * kStressFree[1] * kStressFree[11] * area) << trial;

    const double s = 1.06, t = 0.97, g = 0.15;
    // In the (u, v) frame: columns are the images of u and v, so C = F^T F has I4 = s^2, I6 = t^2, I8 = s t sin g.
    Eigen::Matrix2d F;
    F << s, t * std::sin(g), 0, t * std::cos(g);
    Eigen::Matrix2d U;
    U.col(0) = u;
    U.col(1) = v;
    const Eigen::Matrix2d A = U * F * U.transpose();
    const ES::M3d R = rotation(V3(uniform(rng), uniform(rng), uniform(rng)));
    std::vector<double> x(9);
    for (int k = 0; k < 3; ++k) {
      const V2 q = A * p[k];
      ES::Mp<V3>(x.data() + 3 * k) = R * Q * V3(q[0], q[1], 0) + V3(-0.1, 0.5, 0.2);
    }
    double params[12];
    std::copy(kFabric, kFabric + 12, params);
    params[7] = params[8] = params[9] = 0;  // a lone face has no curvature to measure
    const double expected = membraneDensity(params, s, t, g) * area;
    EXPECT_NEAR(faceEnergy(shell, x, params), expected, 1e-9 * expected) << trial;
  }
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, CentimeterFacesStayFiniteWithoutFiberDirections)
{
  // On a 1 cm face abar is about 1e-4 I; invariants of abar^-1 a with
  // directions of unit length in abar were about 1e4 at rest, and the
  // exponential fibers overflowed. Without fiber directions the warp lies
  // along the first edge.
  const std::vector<double> rest = { 0, 0, 0, 0.01, 0, 0, 0.003, 0.008, 0 };
  const Shell shell = fabricShell(rest, { 0, 1, 2 }, nullptr);
  const double area = 0.5 * 0.01 * 0.008;
  const double restEnergy = faceEnergy(shell, rest, kStressFree);
  EXPECT_TRUE(std::isfinite(restEnergy));
  EXPECT_LT(std::abs(restEnergy), 1e-9 * kStressFree[1] * kStressFree[11] * area);
  // Stretch 1.3 along the first edge (x), none across it.
  std::vector<double> x = rest;
  for (int k = 0; k < 3; ++k)
    x[3 * k] *= 1.3;
  double params[12];
  std::copy(kStressFree, kStressFree + 12, params);
  params[7] = params[8] = params[9] = 0;
  const double expected = membraneDensity(params, 1.3, 1.0, 0.0) * area;
  EXPECT_NEAR(faceEnergy(shell, x, params), expected, 1e-9 * expected);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, TriangleShellElementsMatchFiniteDifferences)
{
  const std::vector<double> vertices = { 0, 0, 0, 1.1, 0.1, 0, 0.2, 0.9, 0.03, 0.5, -0.7, 0.2, 1.1, 1.1, -0.15, -0.6, 0.4, 0.3 };
  const std::vector<int> triangles = { 0, 1, 2, 1, 0, 3, 2, 1, 4, 0, 2, 5 };
  // One direction in space for every face.
  std::vector<double> fibers;
  for (int e = 0; e < 4; ++e)
    fibers.insert(fibers.end(), { 1, 0.4, 0.1 });
  const Shell shell = fabricShell(vertices, triangles, &fibers);
  auto assembler = std::make_shared<SDM::DeformationModelAssembler>(shell.manager);
  const ES::VXd restPositions = ES::Mp<const ES::VXd>(vertices.data(), vertices.size());
  SDM::DeformationModelEnergy energy(assembler, &restPositions);
  ES::VXd parameters(12 * shell.mesh->getNumElements());
  for (int e = 0; e < shell.mesh->getNumElements(); ++e)
    parameters.segment<12>(12 * e) = ES::Mp<const Eigen::Matrix<double, 12, 1>>(kStressFree);
  energy.setElasticParams(parameters);
  const int n = static_cast<int>(vertices.size());
  ES::VXd zero = ES::VXd::Zero(n), g(n), restGradient(n);
  EXPECT_LT(std::abs(energy.func(zero)), 1e-9);
  energy.gradient(zero, restGradient);
  ES::VXd u(n), v(n);
  for (int i = 0; i < n; ++i) {
    u[i] = 0.08 * std::sin(0.57 * i + 0.13);
    v[i] = std::cos(0.31 * i + 0.4);
  }
  energy.gradient(u, g);
  // At rest only the fibers' C1 ramp remains (k1 eps / 4 against k1 times the strain).
  EXPECT_LT(restGradient.norm(), 1e-5 * g.norm());
  ES::SpMatD H;
  energy.createHessian(H);
  energy.hessian(u, H);
  const double eps = 1e-6;
  ES::VXd gp(n), gm(n);
  energy.gradient(u + eps * v, gp);
  energy.gradient(u - eps * v, gm);
  const double fd = (energy.func(u + eps * v) - energy.func(u - eps * v)) / (2 * eps);
  EXPECT_NEAR(g.dot(v), fd, 1e-6 * std::abs(fd));
  EXPECT_LT((H * v - (gp - gm) / (2 * eps)).norm(), 1e-5 * (H * v).norm());
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, FiberDirectionNormalToAFaceIsRejected)
{
  const std::vector<double> rest = { 0, 0, 0, 1, 0, 0, 0, 1, 0 };
  const std::vector<double> fiber = { 0, 0, 1 };
  EXPECT_THROW(fabricShell(rest, { 0, 1, 2 }, &fiber), std::invalid_argument);
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, RestFormAndParameterDerivativesMatchFiniteDifferences)
{
  // Columns are the changes of dpsi/da and dpsi/db as one entry of abar or
  // bbar (column-major), or one parameter, changes.
  const Rest r = rest();
  const auto m = material(r);
  M2 bbar, b;
  bbar << 0.05, -0.02, -0.02, 0.01;
  b << 0.4, 0.1, 0.1, -0.3;
  const M2 a = deformed(r, 1.08, 0.95, 0.4);
  auto gradA = [&](const double *p, const M2 &abar) { M2 g; m.compute_dpsi_da(p, a.data(), abar.data(), g.data()); return vec(g); };
  auto gradB = [&](const double *p, const M2 &abar, const M2 &bb) { M2 g; m.compute_dpsi_db(p, b.data(), abar.data(), bb.data(), g.data()); return vec(g); };
  const double eps = 1e-6;

  M4 dadabar, dbdabar, dbdbbar;
  m.compute_d2psi_dadabar(kFabric, a.data(), r.abar.data(), dadabar.data());
  m.compute_d2psi_db_dabar(kFabric, b.data(), r.abar.data(), bbar.data(), dbdabar.data());
  m.compute_d2psi_db_dbbar(kFabric, b.data(), r.abar.data(), bbar.data(), dbdbbar.data());
  for (int i = 0; i < 4; ++i) {
    M2 D = M2::Zero();
    D.data()[i] = 1;
    const V4 fdA = (gradA(kFabric, r.abar + eps * D) - gradA(kFabric, r.abar - eps * D)) / (2 * eps);
    EXPECT_LT((dadabar.col(i) - fdA).norm(), 1e-6 * std::max(1.0, fdA.norm())) << "d2psi/da dabar " << i;
    const V4 fdB = (gradB(kFabric, r.abar + eps * D, bbar) - gradB(kFabric, r.abar - eps * D, bbar)) / (2 * eps);
    EXPECT_LT((dbdabar.col(i) - fdB).norm(), 1e-7 * std::max(1e-3, fdB.norm())) << "d2psi/db dabar " << i;
    const V4 fdBbar = (gradB(kFabric, r.abar, bbar + eps * D) - gradB(kFabric, r.abar, bbar - eps * D)) / (2 * eps);
    EXPECT_LT((dbdbbar.col(i) - fdBbar).norm(), 1e-7 * std::max(1e-3, fdBbar.norm())) << "d2psi/db dbbar " << i;
  }

  Eigen::Matrix<double, 4, 12> dA, dB;
  m.compute_d2psi_da_dparam(kFabric, a.data(), r.abar.data(), dA.data());
  m.compute_d2psi_db_dparam(kFabric, b.data(), r.abar.data(), bbar.data(), dB.data());
  for (int j = 0; j < 12; ++j) {
    double pp[12], pm[12];
    std::copy(kFabric, kFabric + 12, pp);
    std::copy(kFabric, kFabric + 12, pm);
    const double step = 1e-6 * std::max(1e-2, std::abs(kFabric[j]));
    pp[j] += step;
    pm[j] -= step;
    const V4 fdA = (gradA(pp, r.abar) - gradA(pm, r.abar)) / (2 * step);
    EXPECT_LT((dA.col(j) - fdA).norm(), 1e-6 * std::max(1e-3, fdA.norm())) << "d2psi/da dparam " << j;
    const V4 fdB = (gradB(pp, r.abar, bbar) - gradB(pm, r.abar, bbar)) / (2 * step);
    EXPECT_LT((dB.col(j) - fdB).norm(), 1e-6 * std::max(1e-6, fdB.norm())) << "d2psi/db dparam " << j;
  }
}

TEST(ElasticModel2DFundamentalFormsFabricGTest, AssembledParameterDerivativesMatchFiniteDifferences)
{
  // df/da (a uniform rest stretch per face) and df/db (the 12 fabric
  // parameters per face) of a small shell, against differences of its forces.
  const std::vector<double> vertices = { 0, 0, 0, 1.1, 0.1, 0, 0.2, 0.9, 0.03, 0.5, -0.7, 0.2, 1.1, 1.1, -0.15, -0.6, 0.4, 0.3 };
  const std::vector<int> triangles = { 0, 1, 2, 1, 0, 3, 2, 1, 4, 0, 2, 5 };
  std::vector<double> fibers;
  for (int e = 0; e < 4; ++e)
    fibers.insert(fibers.end(), { 1, 0.4, 0.1 });
  pgo::Logging::init();
  pgo::Mesh::TriMeshGeo surface(6, vertices.data(), 4, triangles.data());
  SDM::SimulationMeshENuhMaterial placeholder(10000, 0.4, 0.001);
  std::shared_ptr<SDM::SimulationMesh> mesh(SDM::loadShellMesh(surface, &placeholder));
  auto manager = std::make_shared<SDM::DeformationModelManager>();
  manager->setMesh(mesh.get(), fibers.data());
  manager->init(SDM::DeformationModelPlasticMaterial::SHELL_FF_DOF1, SDM::DeformationModelElasticMaterial::KOITER_FABRIC);
  SDM::DeformationModelAssembler assembler(manager, nullptr);

  const int n = static_cast<int>(vertices.size()), nele = mesh->getNumElements();
  ES::VXd x(n);
  for (int i = 0; i < n; ++i)
    x[i] = vertices[i] + 0.08 * std::sin(0.57 * i + 0.13);
  ES::VXd plastic(nele), elastic(12 * nele);
  for (int e = 0; e < nele; ++e) {
    plastic[e] = 1.0 + 0.05 * e;
    elastic.segment<12>(12 * e) = ES::Mp<const Eigen::Matrix<double, 12, 1>>(kFabric);
  }
  auto force = [&](const ES::VXd &pl, const ES::VXd &el) {
    ES::VXd g = ES::VXd::Zero(n);
    assembler.computeGradient(x.data(), pl.data(), el.data(), g.data());
    return g;
  };

  ES::SpMatD dfda = assembler.get_dfda_Template(), dfdb = assembler.get_dfdb_Template();
  assembler.compute_df_da(x.data(), plastic.data(), elastic.data(), dfda);
  assembler.compute_df_db(x.data(), plastic.data(), elastic.data(), dfdb);
  const ES::MXd A = dfda, B = dfdb;
  for (int j = 0; j < nele; ++j) {
    ES::VXd pp = plastic, pm = plastic;
    pp[j] += 1e-6;
    pm[j] -= 1e-6;
    const ES::VXd fd = (force(pp, elastic) - force(pm, elastic)) / 2e-6;
    EXPECT_LT((A.col(j) - fd).norm(), 1e-6 * std::max(1.0, fd.norm())) << "plastic " << j;
  }
  for (int j = 0; j < 12 * nele; ++j) {
    ES::VXd ep = elastic, em = elastic;
    // A larger relative step: some parameters (alpha) change the forces little.
    const double step = 1e-4 * std::max(1e-2, std::abs(elastic[j]));
    ep[j] += step;
    em[j] -= step;
    const ES::VXd fd = (force(plastic, ep) - force(plastic, em)) / (2 * step);
    EXPECT_LT((B.col(j) - fd).norm(), 1e-6 * std::max(1e-3, fd.norm())) << "elastic " << j;
  }
}
