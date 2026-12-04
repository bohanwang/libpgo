#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "deformationModel.h"
#include "deformationModelManager.h"
#include "elasticModel2DFundamentalFormsSTVK.h"
#include "pgoLogging.h"
#include "simulationMesh.h"
#include "triMeshGeo.h"

#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::ElasticModel2DFundamentalFormsSTVK;
using M2 = ES::M2d;
using V2 = ES::V2d;
using V4 = ES::V4d;
using M4 = ES::M4d;

// [E, nu, E_b, nu_b, h]
using Parameters = std::array<double, 5>;

V4 vec(const M2 &m) { return ES::Mp<const V4>(m.data()); }

// A rest metric that is not the identity, as a triangle's edge vectors give it.
M2 restMetric()
{
  M2 abar;
  abar << 1.21, 0.37, 0.37, 0.83;
  return abar;
}

// Columns t, s: unit length and orthogonal in abar (F^T abar F = I).
M2 orthonormalFrame(const M2 &abar, const V2 &direction)
{
  const V2 t = direction / std::sqrt(direction.dot(abar * direction));
  V2 s(-(abar * t)[1], (abar * t)[0]);  // abar-orthogonal to t
  s /= std::sqrt(s.dot(abar * s));
  M2 F;
  F.col(0) = t;
  F.col(1) = s;
  return F;
}

// A symmetric tensor given by its components C in the abar-orthonormal frame F,
// in the parametric coordinates of abar (so that abar^-1 X has the eigenvalues of C).
M2 fromFrame(const M2 &F, const M2 &C)
{
  const M2 Finv = F.inverse();
  return Finv.transpose() * C * Finv;
}

const std::array<M2, 3> &symmetricDirections()
{
  static const std::array<M2, 3> directions = [] {
    std::array<M2, 3> d;
    d[0] << 1, 0, 0, 0;
    d[1] << 0, 1, 1, 0;
    d[2] << 0, 0, 0, 1;
    return d;
  }();
  return directions;
}

// psi_a and psi_b of the earlier law: the solid's Lame constants and h (not h / 4) on the membrane.
double earlierEnergy(const Parameters &p, const M2 &a, const M2 &abar, const M2 &b, const M2 &bbar)
{
  auto density = [](double E, double nu, const M2 &M) {
    const double lambda = E * nu / ((1 + nu) * (1 - 2 * nu)), mu = E / (2 * (1 + nu));
    return 0.5 * lambda * M.trace() * M.trace() + mu * (M * M).trace();
  };
  const M2 abarInv = abar.inverse();
  return density(p[0], p[1], abarInv * a - M2::Identity()) * p[4] +
    density(p[2], p[3], abarInv * (b - bbar)) * p[4] * p[4] * p[4] / 12;
}
}  // namespace

TEST(ElasticModel2DFundamentalFormsSTVKGTest, MembraneUnderUniaxialStrainHasThePlaneStressModulus)
{
  // Stretch lambda along t, none across it: the Green strain is e = (lambda^2 - 1) / 2
  // along t, and plane stress gives h E e^2 / (2 (1 - nu^2)) per unit rest area.
  const ElasticModel2DFundamentalFormsSTVK model;
  const M2 abar = restMetric();
  for (const double nu : { -0.3, 0.0, 0.3, 0.45, 0.5, 0.7 }) {
    const Parameters p = { 2.5e5, nu, 1e5, 0.2, 2e-3 };
    const M2 F = orthonormalFrame(abar, V2(0.6, -0.9));
    const double stretch = 1.08, e = 0.5 * (stretch * stretch - 1);
    const M2 a = fromFrame(F, (M2() << stretch * stretch, 0, 0, 1).finished());
    const double expected = p[4] * p[0] * e * e / (2 * (1 - nu * nu));
    EXPECT_NEAR(model.compute_psi_a(p.data(), a.data(), abar.data()), expected, 1e-12 * expected) << "nu = " << nu;
  }
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, MembraneUnderUniaxialStressHasYoungsModulusAndPoissonContraction)
{
  // With the sides free, the stress across t vanishes at a lateral Green strain
  // of -nu e, and the energy is h E e^2 / 2.
  const ElasticModel2DFundamentalFormsSTVK model;
  const M2 abar = restMetric();
  for (const double nu : { -0.3, 0.0, 0.3, 0.5 }) {
    const Parameters p = { 2.5e5, nu, 1e5, 0.2, 2e-3 };
    const M2 F = orthonormalFrame(abar, V2(1.0, 0.4));
    const double e = 0.05;
    const M2 a = fromFrame(F, (M2() << 1 + 2 * e, 0, 0, 1 - 2 * nu * e).finished());
    const double expected = p[4] * p[0] * e * e / 2;
    EXPECT_NEAR(model.compute_psi_a(p.data(), a.data(), abar.data()), expected, 1e-12 * expected) << "nu = " << nu;
    // The energy is stationary in the lateral strain.
    M2 gradient;
    model.compute_dpsi_da(p.data(), a.data(), abar.data(), gradient.data());
    const M2 lateral = fromFrame(F, (M2() << 0, 0, 0, 1).finished());
    EXPECT_NEAR(gradient.cwiseProduct(lateral).sum(), 0, 1e-12 * p[0] * p[4] * e);
  }
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, BendingHasThePlateRigidity)
{
  // Cylindrical bending to curvature kappa costs D kappa^2 / 2 per unit area,
  // D = E h^3 / (12 (1 - nu^2)); with the sides free (anticlastic curvature
  // -nu kappa) it costs E h^3 kappa^2 / 24.
  const ElasticModel2DFundamentalFormsSTVK model;
  const M2 abar = restMetric();
  M2 bbar;
  bbar << 0.05, -0.02, -0.02, 0.01;
  for (const double nu : { -0.3, 0.0, 0.3, 0.5 }) {
    const Parameters p = { 2.5e5, 0.3, 1e5, nu, 2e-3 };
    const M2 F = orthonormalFrame(abar, V2(0.2, 1.0));
    const double kappa = 3.0, D = p[2] * std::pow(p[4], 3) / (12 * (1 - nu * nu));
    const M2 cylinder = bbar + fromFrame(F, (M2() << kappa, 0, 0, 0).finished());
    const double expected = 0.5 * D * kappa * kappa;
    EXPECT_NEAR(model.compute_psi_b(p.data(), cylinder.data(), abar.data(), bbar.data()), expected, 1e-12 * expected) << "nu = " << nu;
    const M2 anticlastic = bbar + fromFrame(F, (M2() << kappa, 0, 0, -nu * kappa).finished());
    const double free = p[2] * std::pow(p[4], 3) * kappa * kappa / 24;
    EXPECT_NEAR(model.compute_psi_b(p.data(), anticlastic.data(), abar.data(), bbar.data()), free, 1e-12 * free) << "nu = " << nu;
  }
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, ConvertedParametersReproduceTheEarlierLaw)
{
  // E = 4 E' / (1 - nu'^2), nu = nu' / (1 - nu'), E_b = E_b' / (1 - nu_b'^2),
  // nu_b = nu_b' / (1 - nu_b') give what [E', nu', E_b', nu_b'] gave before.
  const ElasticModel2DFundamentalFormsSTVK model;
  const M2 abar = restMetric();
  M2 a, b, bbar;
  a << 1.4, 0.2, 0.2, 0.9;
  b << 0.3, 0.1, 0.1, -0.2;
  bbar << 0.05, -0.02, -0.02, 0.01;
  const Parameters earlier = { 1e6, 0.4, 3e5, 0.25, 3e-3 };
  const Parameters converted = { 4 * earlier[0] / (1 - earlier[1] * earlier[1]), earlier[1] / (1 - earlier[1]),
    earlier[2] / (1 - earlier[3] * earlier[3]), earlier[3] / (1 - earlier[3]), earlier[4] };
  const double expected = earlierEnergy(earlier, a, abar, b, bbar);
  const double energy = model.compute_psi_a(converted.data(), a.data(), abar.data()) +
    model.compute_psi_b(converted.data(), b.data(), abar.data(), bbar.data());
  EXPECT_NEAR(energy, expected, 1e-12 * expected);
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, PoissonRatioOneHalfIsFinite)
{
  // The solid's lambda divides by 1 - 2 nu; the plane-stress one does not.
  const ElasticModel2DFundamentalFormsSTVK model;
  const M2 abar = restMetric();
  M2 a;
  a << 1.4, 0.2, 0.2, 0.9;
  const Parameters p = { 1e5, 0.5, 1e5, 0.5, 1e-3 };
  const double psi = model.compute_psi_a(p.data(), a.data(), abar.data());
  EXPECT_TRUE(std::isfinite(psi));
  EXPECT_GT(psi, 0);
  M4 H;
  model.compute_d2psi_da2(p.data(), a.data(), abar.data(), H.data());
  EXPECT_TRUE(H.allFinite());
  const Parameters nearlyHalf = { 1e5, 0.5 - 1e-9, 1e5, 0.5 - 1e-9, 1e-3 };
  EXPECT_NEAR(model.compute_psi_a(nearlyHalf.data(), a.data(), abar.data()), psi, 1e-6 * psi);
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, DerivativesMatchFiniteDifferences)
{
  const ElasticModel2DFundamentalFormsSTVK model;
  const Parameters p = { 2.5e5, 0.35, 1.2e5, 0.2, 2e-3 };
  const M2 abar = restMetric();
  M2 a, b, bbar;
  a << 1.4, 0.2, 0.2, 0.9;
  b << 0.3, 0.1, 0.1, -0.2;
  bbar << 0.05, -0.02, -0.02, 0.01;

  using Scalar = std::function<double(const M2 &)>;
  using Gradient = std::function<M2(const M2 &)>;
  auto psiA = [&](const M2 &x) { return model.compute_psi_a(p.data(), x.data(), abar.data()); };
  auto psiB = [&](const M2 &x) { return model.compute_psi_b(p.data(), x.data(), abar.data(), bbar.data()); };
  auto gradA = [&](const M2 &x) { M2 g; model.compute_dpsi_da(p.data(), x.data(), abar.data(), g.data()); return g; };
  auto gradB = [&](const M2 &x) { M2 g; model.compute_dpsi_db(p.data(), x.data(), abar.data(), bbar.data(), g.data()); return g; };
  auto gradAOfAbar = [&](const M2 &x) { M2 g; model.compute_dpsi_da(p.data(), a.data(), x.data(), g.data()); return g; };
  auto gradBOfAbar = [&](const M2 &x) { M2 g; model.compute_dpsi_db(p.data(), b.data(), x.data(), bbar.data(), g.data()); return g; };
  auto gradBOfBbar = [&](const M2 &x) { M2 g; model.compute_dpsi_db(p.data(), b.data(), abar.data(), x.data(), g.data()); return g; };

  const double eps = 1e-6;
  auto expectGradient = [&](const Scalar &f, const Gradient &g, const M2 &x, const char *what) {
    const M2 gx = g(x);
    for (const M2 &d : symmetricDirections()) {
      const double fd = (f(x + eps * d) - f(x - eps * d)) / (2 * eps);
      EXPECT_NEAR(gx.cwiseProduct(d).sum(), fd, 1e-7 * std::max(1e-3, std::abs(fd))) << what;
    }
  };
  // H maps a symmetric perturbation of the variable to the change of a gradient.
  auto expectJacobian = [&](const Gradient &g, const M4 &H, const M2 &x, const char *what) {
    for (const M2 &d : symmetricDirections()) {
      const V4 fd = vec((g(x + eps * d) - g(x - eps * d)) / (2 * eps));
      EXPECT_LT((H * vec(d) - fd).norm(), 1e-6 * std::max(1e-3, fd.norm())) << what << "\n" << d;
    }
  };

  expectGradient(psiA, gradA, a, "dpsi/da");
  expectGradient(psiB, gradB, b, "dpsi/db");

  M4 H;
  model.compute_d2psi_da2(p.data(), a.data(), abar.data(), H.data());
  expectJacobian(gradA, H, a, "d2psi/da2");
  model.compute_d2psi_db2(p.data(), b.data(), abar.data(), bbar.data(), H.data());
  expectJacobian(gradB, H, b, "d2psi/db2");
  model.compute_d2psi_dadabar(p.data(), a.data(), abar.data(), H.data());
  expectJacobian(gradAOfAbar, H, abar, "d2psi/da dabar");
  model.compute_d2psi_db_dabar(p.data(), b.data(), abar.data(), bbar.data(), H.data());
  expectJacobian(gradBOfAbar, H, abar, "d2psi/db dabar");
  model.compute_d2psi_db_dbbar(p.data(), b.data(), abar.data(), bbar.data(), H.data());
  expectJacobian(gradBOfBbar, H, bbar, "d2psi/db dbbar");

  // Parameter derivatives of the gradients: [E, nu, E_b, nu_b, h].
  Eigen::Matrix<double, 4, 5> dA, dB;
  model.compute_d2psi_da_dparam(p.data(), a.data(), abar.data(), dA.data());
  model.compute_d2psi_db_dparam(p.data(), b.data(), abar.data(), bbar.data(), dB.data());
  for (int i = 0; i < 5; ++i) {
    const double step = 1e-6 * std::max(1e-3, std::abs(p[i]));
    Parameters pp = p, pm = p;
    pp[i] += step;
    pm[i] -= step;
    M2 gp, gm;
    model.compute_dpsi_da(pp.data(), a.data(), abar.data(), gp.data());
    model.compute_dpsi_da(pm.data(), a.data(), abar.data(), gm.data());
    V4 fd = vec((gp - gm) / (2 * step));
    EXPECT_LT((dA.col(i) - fd).norm(), 1e-6 * std::max(1e-6, fd.norm())) << "d2psi/da dparam " << i;
    model.compute_dpsi_db(pp.data(), b.data(), abar.data(), bbar.data(), gp.data());
    model.compute_dpsi_db(pm.data(), b.data(), abar.data(), bbar.data(), gm.data());
    fd = vec((gp - gm) / (2 * step));
    EXPECT_LT((dB.col(i) - fd).norm(), 1e-6 * std::max(1e-9, fd.norm())) << "d2psi/db dparam " << i;
  }
}

TEST(ElasticModel2DFundamentalFormsSTVKGTest, TriangleShellBentIntoACylinderHasThePlateRigidity)
{
  // A flat regular grid rolled isometrically onto a cylinder of radius R: the
  // mid-edge curvature of every interior face is 1 / R across the axis, so its
  // bending energy per unit area is D / (2 R^2) with D = E h^3 / (12 (1 - nu^2)).
  namespace SDM = pgo::SolidDeformationModel;
  pgo::Logging::init();
  const int n = 24;
  const double length = 0.4, R = 0.5;
  std::vector<double> flat, rolled;
  for (int j = 0; j <= n; ++j) {
    for (int i = 0; i <= n; ++i) {
      // A sheared grid, so that the faces are not right triangles aligned with the axis.
      const double u = length * (i + 0.3 * j) / n, v = length * j / n;
      flat.insert(flat.end(), { u, v, 0 });
      rolled.insert(rolled.end(), { R * std::sin(u / R), v, R * (1 - std::cos(u / R)) });
    }
  }
  std::vector<int> triangles;
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const int v00 = j * (n + 1) + i, v10 = v00 + 1, v01 = v00 + n + 1, v11 = v01 + 1;
      triangles.insert(triangles.end(), { v00, v10, v11, v00, v11, v01 });
    }
  }
  pgo::Mesh::TriMeshGeo surface((int)flat.size() / 3, flat.data(), (int)triangles.size() / 3, triangles.data());
  SDM::SimulationMeshENuhMaterial placeholder(1e5, 0.3, 1e-3);
  std::shared_ptr<SDM::SimulationMesh> mesh(SDM::loadShellMesh(surface, &placeholder));
  auto manager = std::make_shared<SDM::DeformationModelManager>();
  manager->setMesh(mesh.get());
  manager->init(SDM::DeformationModelPlasticMaterial::SHELL_FF_DOF0, SDM::DeformationModelElasticMaterial::KOITER_STVK);

  for (const double nu : { 0.0, 0.3, 0.5 }) {
    // No membrane stiffness: the chords of the rolled grid are slightly shorter than its edges.
    const Parameters p = { 0.0, 0.3, 2e5, nu, 4e-3 };
    const double D = p[2] * std::pow(p[4], 3) / (12 * (1 - nu * nu));
    double energy = 0, area = 0;
    for (int e = 0; e < mesh->getNumElements(); ++e) {
      bool interior = true;
      for (int k = 3; k < 6; ++k)
        interior = interior && mesh->getVertexIndex(e, k) >= 0;
      if (!interior)
        continue;
      const SDM::DeformationModel *model = manager->getDeformationModel(e);
      std::vector<double> x(18);
      for (int k = 0; k < 6; ++k)
        for (int c = 0; c < 3; ++c)
          x[3 * k + c] = rolled[3 * mesh->getVertexIndex(e, k) + c];
      SDM::DeformationModelCacheData *cache = model->allocateCacheData();
      model->prepareData(x.data(), nullptr, p.data(), cache);
      energy += model->computeEnergy(cache);
      model->freeCacheData(cache);
      ES::V3d X[3];
      for (int k = 0; k < 3; ++k)
        mesh->getVertex(mesh->getVertexIndex(e, k), X[k].data());
      area += 0.5 * (X[1] - X[0]).cross(X[2] - X[0]).norm();
    }
    const double expected = 0.5 * D / (R * R) * area;
    EXPECT_NEAR(energy, expected, 0.01 * expected) << "nu = " << nu;
  }
}
