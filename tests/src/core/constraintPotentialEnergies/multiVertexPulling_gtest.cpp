#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "multiVertexPullingSoftConstraints.h"

#include <tbb/global_control.h>

#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::ConstraintPotentialEnergies::MultipleVertexPulling;

// A Hessian pattern with every 3x3 vertex block on the diagonal.
ES::SpMatD makeBlockDiagonalPattern(int numVertices)
{
  std::vector<ES::TripletD> entries;
  for (int v = 0; v < numVertices; ++v)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        entries.emplace_back(v * 3 + i, v * 3 + j, 0.0);
  ES::SpMatD K(numVertices * 3, numVertices * 3);
  K.setFromTriplets(entries.begin(), entries.end());
  return K;
}

struct PullingSetup
{
  ES::SpMatD K;
  ES::VXd rest;
  std::vector<int> vertices;
  ES::VXd targets;
  ES::VXd coeffs;
  std::shared_ptr<MultipleVertexPulling> energy;
};

PullingSetup makePulling(int numVertices, std::vector<int> vertices)
{
  PullingSetup s;
  s.K = makeBlockDiagonalPattern(numVertices);
  s.rest = ES::VXd::Random(numVertices * 3);
  s.vertices = std::move(vertices);
  s.targets = ES::VXd::Random(s.vertices.size() * 3);
  s.coeffs = ES::VXd::Random(s.vertices.size()).cwiseAbs() + ES::VXd::Constant(s.vertices.size(), 0.5);
  s.energy = std::make_shared<MultipleVertexPulling>(s.K, s.rest.data(), static_cast<int>(s.vertices.size()),
    s.vertices.data(), s.targets.data(), s.coeffs.data(), 1);
  s.energy->setCoeff(2.0);
  return s;
}

ES::VXd computeGradient(const MultipleVertexPulling &energy, const ES::VXd &u)
{
  ES::VXd grad(u.size());
  energy.gradient(u, grad);
  return grad;
}

ES::MXd computeHessian(const MultipleVertexPulling &energy, const ES::VXd &u)
{
  ES::SpMatD H;
  energy.createHessian(H);
  energy.hessian(u, H);
  return ES::MXd(H);
}

// The energy is quadratic, so central differences are exact up to rounding.
void expectConsistentWithFiniteDifferences(const MultipleVertexPulling &energy, const ES::VXd &u)
{
  constexpr double h = 1e-4;
  const ES::VXd grad = computeGradient(energy, u);
  const ES::MXd hess = computeHessian(energy, u);
  for (Eigen::Index i = 0; i < u.size(); ++i) {
    ES::VXd up = u, um = u;
    up[i] += h;
    um[i] -= h;
    EXPECT_NEAR(grad[i], (energy.func(up) - energy.func(um)) / (2 * h), 1e-6 * (1 + std::abs(grad[i]))) << "dof " << i;
    const ES::VXd hessColumn = (computeGradient(energy, up) - computeGradient(energy, um)) / (2 * h);
    EXPECT_LT((hess.col(i) - hessColumn).cwiseAbs().maxCoeff(), 1e-6) << "dof " << i;
  }
}
}  // namespace

TEST(MultipleVertexPullingGTest, DuplicateVertexIDsKeepEnergyGradientAndHessianConsistent)
{
  // Vertex 2 is pulled by two entries toward different targets.
  const PullingSetup s = makePulling(4, { 0, 2, 3, 2 });
  const ES::VXd u = ES::VXd::Random(12);
  expectConsistentWithFiniteDifferences(*s.energy, u);
}

TEST(MultipleVertexPullingGTest, ManyDuplicatesAccumulateDeterministicallyAcrossThreads)
{
  // Every entry pulls one of two vertices, so a parallel loop over entries
  // would write the same gradient and Hessian entries concurrently.
  std::vector<int> vertices;
  for (int i = 0; i < 4000; ++i)
    vertices.push_back(i % 2 ? 1 : 3);
  const PullingSetup s = makePulling(5, vertices);
  const ES::VXd u = ES::VXd::Random(15);

  ES::VXd serialGrad;
  ES::MXd serialHess;
  {
    tbb::global_control serial(tbb::global_control::max_allowed_parallelism, 1);
    serialGrad = computeGradient(*s.energy, u);
    serialHess = computeHessian(*s.energy, u);
  }

  // The gradient of vertex 1 sums all of its entries.
  ES::V3d expected = ES::V3d::Zero();
  for (std::size_t i = 1; i < vertices.size(); i += 2)
    expected += (u.segment<3>(3) + s.rest.segment<3>(3) - s.targets.segment<3>(i * 3)) * s.coeffs[i] * 2.0;
  EXPECT_LT((serialGrad.segment<3>(3) - expected).cwiseAbs().maxCoeff(), 1e-9 * expected.cwiseAbs().maxCoeff());

  for (int run = 0; run < 20; ++run) {
    EXPECT_EQ(computeGradient(*s.energy, u), serialGrad);
    EXPECT_EQ(computeHessian(*s.energy, u), serialHess);
  }
}

TEST(MultipleVertexPullingGTest, DistinctVertexIDsAreUnchanged)
{
  const PullingSetup s = makePulling(5, { 4, 0, 2 });
  const ES::VXd u = ES::VXd::Random(15);
  expectConsistentWithFiniteDifferences(*s.energy, u);

  const ES::VXd grad = computeGradient(*s.energy, u);
  const ES::MXd hess = computeHessian(*s.energy, u);
  for (std::size_t i = 0; i < s.vertices.size(); ++i) {
    const int v = s.vertices[i];
    const ES::V3d diff = u.segment<3>(v * 3) + s.rest.segment<3>(v * 3) - s.targets.segment<3>(i * 3);
    EXPECT_EQ(grad.segment<3>(v * 3), ES::V3d(diff * s.coeffs[i] * 2.0));
    for (int d = 0; d < 3; ++d)
      EXPECT_EQ(hess(v * 3 + d, v * 3 + d), s.coeffs[i] * 2.0);
  }
  EXPECT_EQ(grad.segment<3>(3), ES::V3d::Zero());
}
