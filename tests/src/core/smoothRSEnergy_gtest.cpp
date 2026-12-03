#include <gtest/gtest.h>

#include "smoothRSEnergy.h"
#include "generateTetMeshMatrix.h"
#include "potentialEnergies.h"
#include "pgoLogging.h"
#include "tetMeshGeo.h"

#include <mkl.h>

#include <algorithm>
#include <memory>
#include <random>
#include <vector>

#if defined(__GLIBC__)
#  include <malloc.h>
#  if __GLIBC_PREREQ(2, 33)
#    define LIBPGO_TEST_HAS_MALLINFO2 1
#  endif
#endif

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::PredefinedPotentialEnergies::SmoothRSEnergy;

// N x N x N cubes, each split into six tets around its main diagonal
pgo::Mesh::TetMeshGeo makeTetGrid(int N)
{
  std::vector<pgo::Vec3d> V;
  auto id = [&](int i, int j, int k) { return (i * (N + 1) + j) * (N + 1) + k; };
  for (int i = 0; i <= N; i++)
    for (int j = 0; j <= N; j++)
      for (int k = 0; k <= N; k++)
        V.emplace_back(i * 0.5, j * 0.5 + 0.1 * i, k * 0.5);

  std::vector<pgo::Vec4i> T;
  const int perms[6][2] = { { 1, 3 }, { 1, 5 }, { 2, 3 }, { 2, 6 }, { 4, 5 }, { 4, 6 } };
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      for (int k = 0; k < N; k++) {
        int c[8];
        for (int b = 0; b < 8; b++)
          c[b] = id(i + (b & 1), j + ((b >> 1) & 1), k + ((b >> 2) & 1));
        for (const auto &p : perms) {
          pgo::Vec4i t(c[0], c[p[0]], c[p[1]], c[7]);
          const pgo::Vec3d &a = V[t[0]], &b = V[t[1]], &cc = V[t[2]], &d = V[t[3]];
          if ((b - a).cross(cc - a).dot(d - a) < 0)
            std::swap(t[1], t[2]);
          T.push_back(t);
        }
      }
  return pgo::Mesh::TetMeshGeo(V, T);
}

struct SmoothRSSetup
{
  explicit SmoothRSSetup(int N = 2):
    mesh(makeTetGrid(N))
  {
    pgo::SolidDeformationModel::TetMeshMatrix::generateGradientMatrix(mesh, G);
    pgo::SolidDeformationModel::TetMeshMatrix::generateBasicElementLaplacianMatrix(mesh, L, 0, 0);
  }

  // rest positions plus a deterministic perturbation
  ES::VXd perturbedPositions(double amplitude = 0.05) const
  {
    std::mt19937 rng(3);
    std::normal_distribution<double> nd(0, 1);
    ES::VXd x(mesh.numVertices() * 3);
    for (int i = 0; i < mesh.numVertices(); i++)
      x.segment<3>(i * 3) = mesh.pos(i);
    for (ES::IDX i = 0; i < x.size(); i++)
      x[i] += amplitude * nd(rng);
    return x;
  }

  pgo::Mesh::TetMeshGeo mesh;
  ES::SpMatD G, L;
};

ES::MXd denseHessian(const SmoothRSEnergy &energy, const ES::VXd &x)
{
  ES::SpMatD H;
  energy.createHessian(H);
  std::fill(H.valuePtr(), H.valuePtr() + H.nonZeros(), 0.0);
  energy.hessian(x, H);
  return ES::MXd(H);
}

ES::MXd finiteDifferenceHessian(const SmoothRSEnergy &energy, const ES::VXd &x, double h = 1e-6)
{
  const ES::IDX n = x.size();
  ES::MXd Hfd(n, n);
  ES::VXd xp = x, gp(n), gm(n);
  for (ES::IDX i = 0; i < n; i++) {
    xp[i] = x[i] + h;
    energy.gradient(xp, gp);
    xp[i] = x[i] - h;
    energy.gradient(xp, gm);
    xp[i] = x[i];
    Hfd.col(i) = (gp - gm) / (2 * h);
  }
  return Hfd;
}
}  // namespace

TEST(SmoothRSEnergyGTest, HessianMatchesFiniteDifferencesForAnyCoefficients)
{
  pgo::Logging::init();
  SmoothRSSetup setup;
  const ES::VXd x = setup.perturbedPositions();

  // coeffs = { coeffR, coeffS }
  const double coeffs[][2] = { { 1, 1 }, { 0.3, 0.7 }, { 1, 0.7 }, { 1, 2 }, { 2, 1 }, { 0, 1 }, { 1, 0 } };
  for (const auto &c : coeffs) {
    SCOPED_TRACE(::testing::Message() << "coeffR=" << c[0] << " coeffS=" << c[1]);
    SmoothRSEnergy energy(setup.mesh, setup.G, setup.L, c);

    const ES::MXd H = denseHessian(energy, x);
    const ES::MXd Hfd = finiteDifferenceHessian(energy, x);
    ASSERT_GT(Hfd.norm(), 0.0);
    EXPECT_LT((H - Hfd).norm() / Hfd.norm(), 1e-5);
    EXPECT_LT((H - H.transpose()).norm() / H.norm(), 1e-12);
  }
}

TEST(SmoothRSEnergyGTest, EvaluatesItsOwnDOFsWhenPlacedAtAnOffset)
{
  pgo::Logging::init();
  SmoothRSSetup setup;
  const ES::VXd x = setup.perturbedPositions();
  const ES::IDX n3 = x.size();
  const double coeffs[2] = { 1.0, 0.7 };
  const int offset = 6;

  auto reference = std::make_shared<SmoothRSEnergy>(setup.mesh, setup.G, setup.L, coeffs);
  auto shifted = std::make_shared<SmoothRSEnergy>(setup.mesh, setup.G, setup.L, coeffs, 1, offset);

  std::vector<int> dofs;
  shifted->getDOFs(dofs);
  ASSERT_EQ((ES::IDX)dofs.size(), n3);
  EXPECT_EQ(dofs.front(), offset);
  EXPECT_EQ(dofs.back(), offset + n3 - 1);

  // func, gradient and hessian take the energy's own DOFs, like every
  // PotentialEnergy; the offset only places them in an aggregate
  const double f = reference->func(x);
  EXPECT_DOUBLE_EQ(shifted->func(x), f);

  ES::VXd gRef(n3), gShifted(n3);
  reference->gradient(x, gRef);
  shifted->gradient(x, gShifted);
  EXPECT_EQ((gShifted - gRef).norm(), 0.0);

  pgo::NonlinearOptimization::PotentialEnergies all((int)n3 + offset);
  all.addPotentialEnergy(shifted);
  all.init();

  ES::VXd xAll = ES::VXd::Zero(n3 + offset);
  xAll.segment(offset, n3) = x;
  xAll.head(offset).setConstant(123.0);
  EXPECT_NEAR(all.func(xAll), f, 1e-12 * std::max(1.0, std::abs(f)));

  ES::VXd gAll(n3 + offset);
  all.gradient(xAll, gAll);
  EXPECT_EQ(gAll.head(offset).norm(), 0.0);
  EXPECT_LT((gAll.segment(offset, n3) - gRef).norm(), 1e-12 * std::max(1.0, gRef.norm()));
}

TEST(SmoothRSEnergyGTest, DestroyingTheEnergyReleasesItsMemory)
{
  pgo::Logging::init();
  SmoothRSSetup setup(3);
  const double coeffs[2] = { 1.0, 1.0 };

  auto createAndDestroy = [&]() {
    SmoothRSEnergy energy(setup.mesh, setup.G, setup.L, coeffs);
    EXPECT_EQ(energy.getNumDOFs(), setup.mesh.numVertices() * 3);
  };

#if defined(LIBPGO_TEST_HAS_MALLINFO2)
  auto heapInUse = []() {
    struct mallinfo2 info = mallinfo2();
    return (long long)info.uordblks + (long long)info.hblkhd;
  };
#endif

  createAndDestroy();
  int mklBuffersBefore = 0;
  const long long mklBytesBefore = mkl_mem_stat(&mklBuffersBefore);
#if defined(LIBPGO_TEST_HAS_MALLINFO2)
  const long long heapBefore = heapInUse();
#endif
  const int numIterations = 5;
  for (int i = 0; i < numIterations; i++)
    createAndDestroy();

  // the four symbolic-multiplication buffers and the
  // MKL handles used to stay allocated after the energy was destroyed
  int mklBuffersAfter = 0;
  const long long mklBytesAfter = mkl_mem_stat(&mklBuffersAfter);
  EXPECT_LE(mklBuffersAfter - mklBuffersBefore, 5);
  EXPECT_LT(mklBytesAfter - mklBytesBefore, 100000ll);
#if defined(LIBPGO_TEST_HAS_MALLINFO2)
  EXPECT_LT(heapInUse() - heapBefore, 1000000ll);
#endif
}
