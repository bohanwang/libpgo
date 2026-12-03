#include <gtest/gtest.h>

#include "createTriMesh.h"
#include "initPredicates.h"
#include "pgoLogging.h"
#include "pointPenetrationEnergy.h"
#include "pointTrianglePairCouplingEnergyWithCollision.h"
#include "triangleMeshSelfContactHandler.h"

#include <random>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::NonlinearOptimization::PotentialEnergy;

void initializeLogging()
{
  static const bool initialized = []() {
    pgo::Logging::init();
    pgo::Mesh::initPredicates();
    return true;
  }();
  (void)initialized;
}

// Central differences of func and gradient at x. beginIteration(x) freezes the
// friction normal force first, as NewtonSolver does at every iterate.
void expectConsistentDerivatives(const PotentialEnergy &e, const ES::VXd &x, double gradTol, double hessTol)
{
  const int n = static_cast<int>(x.size());
  e.beginIteration(x);

  ES::VXd g(n), gfd(n);
  e.gradient(x, g);
  const double h = 1e-8;
  for (int i = 0; i < n; i++) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    gfd[i] = (e.func(xp) - e.func(xm)) / (2 * h);
  }
  ASSERT_GT(gfd.norm(), 0.0);
  EXPECT_LT((g - gfd).norm() / gfd.norm(), gradTol);

  ES::SpMatD H;
  e.createHessian(H);
  e.func(x);
  e.hessian(x, H);
  ES::MXd Hfd(n, n);
  for (int i = 0; i < n; i++) {
    ES::VXd xp = x, xm = x, gp(n), gm(n);
    xp[i] += h;
    xm[i] -= h;
    e.gradient(xp, gp);
    e.gradient(xm, gm);
    Hfd.col(i) = (gp - gm) / (2 * h);
  }
  ASSERT_GT(Hfd.norm(), 0.0);
  EXPECT_LT((ES::MXd(H) - Hfd).norm() / Hfd.norm(), hessTol);
}
}  // namespace

// Friction is mu * f_n * E_f(x); with f_n frozen per iteration the gradient and
// hessian must be the exact derivatives of func, including at x == xlast,
// where the hessian of E_f is 2 / (eps h) I rather than zero.
TEST(ContactFrictionGTest, ExternalContactFrictionDerivativesMatchEnergy)
{
  initializeLogging();
  const int nv = 8, np = 6;
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> U(-1, 1);
  std::vector<double> coeffs(np), targets(np * 3, 0.0), normals(np * 3);
  std::vector<std::vector<int>> bIdx(np);
  std::vector<std::vector<double>> bW(np);
  for (int i = 0; i < np; i++) {
    coeffs[i] = 0.5 + 0.5 * std::abs(U(rng));
    ES::V3d n(0.2 * U(rng), 0.2 * U(rng), 1.0);
    n.normalize();
    for (int k = 0; k < 3; k++)
      normals[i * 3 + k] = n[k];
    const double w0 = 0.2 + 0.3 * std::abs(U(rng)), w1 = 0.2 + 0.3 * std::abs(U(rng));
    bIdx[i] = { i % nv, (i + 1) % nv, (i + 3) % nv };
    bW[i] = { w0, w1, 1.0 - w0 - w1 };
  }

  ES::VXd rest = ES::VXd::Zero(nv * 3), ulast(nv * 3), u(nv * 3);
  for (int i = 0; i < nv * 3; i++) {
    ulast[i] = 1e-3 * U(rng) + ((i % 3 == 2) ? -2e-3 : 0.0);
    u[i] = ulast[i] + 1e-3 * U(rng) + ((i % 3 == 2) ? -1e-3 : 0.0);
  }

  pgo::Contact::PointPenetrationEnergy e(np, nv * 3, coeffs.data(), targets.data(), normals.data(), bIdx, bW, 1.0, 1, 1);
  auto *buf = e.allocateBuffer();
  e.setBuffer(buf);
  e.setComputePosFunction([&](const ES::V3d &x, ES::V3d &p, int off) { p = x + rest.segment<3>(off); });
  e.setComputeLastPosFunction([&](const ES::V3d &, ES::V3d &p, int off) { p = ulast.segment<3>(off) + rest.segment<3>(off); });
  e.setCoeff(1000.0);
  e.setFrictionCoeff(0.5);
  e.setTimestep(1e-3);
  e.setVelEps(1e-2);

  expectConsistentDerivatives(e, u, 1e-6, 1e-6);
  // At r = 0 the central difference of the gradient is off by about h / (2 eps h_t).
  expectConsistentDerivatives(e, ulast, 1e-6, 2e-3);

  e.freeBuffer(buf);
}

TEST(ContactFrictionGTest, SelfContactFrictionDerivativesMatchEnergy)
{
  initializeLogging();
  pgo::Mesh::TriMeshGeo m = pgo::Mesh::createCubeMesh(ES::V3d(0, 0, 0), 1.0);
  m.addMesh(pgo::Mesh::createCubeMesh(ES::V3d(0.9, 0.13, 0.07), 1.0));
  const int n3 = m.numVertices() * 3;
  ES::VXd rest(n3);
  for (int i = 0; i < m.numVertices(); i++)
    rest.segment<3>(i * 3) = m.pos(i);

  pgo::Contact::TriangleMeshSelfContactHandler handler(m.positions(), m.triangles(), n3, 1);
  const ES::VXd u0 = ES::VXd::Zero(n3);
  handler.execute(u0.data());
  ASSERT_GT(handler.getCollidingTrianglePair().size(), 0u);
  handler.handleContactDCD(0, 100);

  auto e = handler.buildContactEnergy();
  e->setToPosFunction([&](const ES::V3d &x, ES::V3d &p, int off) { p = x + rest.segment<3>(off); });
  e->setToLastPosFunction([&](const ES::V3d &, ES::V3d &p, int off) { p = rest.segment<3>(off) + u0.segment<3>(off); });
  auto *buf = e->allocateBuffer();
  e->setBuffer(buf);
  e->setCoeff(1000);
  e->computeClosestPosition(u0.data());
  e->setFrictionCoeff(0.5);
  e->setTimestep(0.01);
  e->setVelEps(1e-2);

  std::mt19937 rng(1);
  std::uniform_real_distribution<double> U(-1e-3, 1e-3);
  ES::VXd u(n3);
  for (int i = 0; i < n3; i++)
    u[i] = U(rng);

  expectConsistentDerivatives(*e, u, 1e-6, 1e-6);
  expectConsistentDerivatives(*e, u0, 1e-6, 2e-3);

  e->freeBuffer(buf);
}
