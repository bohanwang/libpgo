#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "multiVertexPullingSoftConstraintsPOrder.h"

#include <tbb/global_control.h>

#include <cmath>
#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::ConstraintPotentialEnergies::MultipleVertexPullingSoftConstraintsPOrder;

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

struct POrderSetup
{
  ES::SpMatD K;
  ES::VXd rest;
  std::vector<int> vertices;
  ES::VXd targets, normals, coeffs;
  std::shared_ptr<MultipleVertexPullingSoftConstraintsPOrder> energy;
};

std::unique_ptr<POrderSetup> makePOrder(int numVertices, std::vector<int> vertices, int useNormal, int isDisp, double p)
{
  auto s = std::make_unique<POrderSetup>();
  s->K = makeBlockDiagonalPattern(numVertices);
  s->rest = ES::VXd::Random(numVertices * 3);
  s->vertices = std::move(vertices);
  const int n = (int)s->vertices.size();
  s->targets = ES::VXd::Random(n * 3);
  // normals of different lengths
  s->normals = ES::VXd::Random(n * 3);
  s->coeffs = ES::VXd::Random(n).cwiseAbs() + ES::VXd::Constant(n, 0.5);
  s->energy = std::make_shared<MultipleVertexPullingSoftConstraintsPOrder>(s->K, s->rest, n, s->coeffs.data(),
    s->targets.data(), s->normals.data(), s->vertices.data(), 2.0, useNormal, isDisp, p);
  return s;
}

ES::VXd computeGradient(const MultipleVertexPullingSoftConstraintsPOrder &energy, const ES::VXd &u)
{
  ES::VXd grad(u.size());
  energy.gradient(u, grad);
  return grad;
}

ES::MXd computeHessian(const MultipleVertexPullingSoftConstraintsPOrder &energy, const ES::VXd &u)
{
  ES::SpMatD H;
  energy.createHessian(H);
  energy.hessian(u, H);
  return ES::MXd(H);
}

void expectConsistentWithFiniteDifferences(const MultipleVertexPullingSoftConstraintsPOrder &energy, const ES::VXd &u)
{
  constexpr double h = 1e-6;
  const ES::VXd grad = computeGradient(energy, u);
  const ES::MXd hess = computeHessian(energy, u);
  ASSERT_TRUE(std::isfinite(energy.func(u)));
  ASSERT_GT(grad.norm(), 0);
  ASSERT_GT(hess.norm(), 0);
  for (Eigen::Index i = 0; i < u.size(); ++i) {
    ES::VXd up = u, um = u;
    up[i] += h;
    um[i] -= h;
    const double fd = (energy.func(up) - energy.func(um)) / (2 * h);
    EXPECT_NEAR(grad[i], fd, 1e-6 * (1 + std::abs(fd))) << "dof " << i;
    const ES::VXd hessColumn = (computeGradient(energy, up) - computeGradient(energy, um)) / (2 * h);
    EXPECT_LT((hess.col(i) - hessColumn).cwiseAbs().maxCoeff(), 1e-5 * (1 + hessColumn.cwiseAbs().maxCoeff())) << "dof " << i;
  }
}
}  // namespace

TEST(MultipleVertexPullingPOrderGTest, DerivativesMatchFiniteDifferencesForEveryOrder)
{
  for (double p : { 2.0, 3.0, 4.0, 1.5 }) {
    for (int useNormal : { 0, 1 }) {
      for (int isDisp : { 0, 1 }) {
        SCOPED_TRACE(testing::Message() << "p=" << p << " useNormal=" << useNormal << " isDisp=" << isDisp);
        const auto s = makePOrder(5, { 4, 0, 2 }, useNormal, isDisp, p);
        // random positions put the vertices on both sides of their planes
        expectConsistentWithFiniteDifferences(*s->energy, ES::VXd::Random(15));
      }
    }
  }
}

TEST(MultipleVertexPullingPOrderGTest, NormalEnergyIsTheOrderPOfTheDistanceToThePlane)
{
  // E = coeffAll * 0.5 * c * |(x - target) . n|^p, on both sides of the plane.
  ES::SpMatD K = makeBlockDiagonalPattern(1);
  const ES::VXd rest = ES::VXd::Zero(3);
  const double coeff = 0.8, target[3] = { 0, 0, 0 }, normal[3] = { 0, 0, 2 };
  const int vertex = 0;
  for (double p : { 3.0, 1.5 }) {
    MultipleVertexPullingSoftConstraintsPOrder energy(K, rest, 1, &coeff, target, normal, &vertex, 2.0, 1, 0, p);
    for (double z : { 0.3, -0.3 }) {
      const ES::VXd x = (ES::VXd(3) << 0.1, -0.2, z).finished();
      EXPECT_NEAR(energy.func(x), 2.0 * 0.5 * coeff * std::pow(0.6, p), 1e-14) << "p=" << p << " z=" << z;
    }
  }
}

TEST(MultipleVertexPullingPOrderGTest, SmallCoefficientsAreSkippedConsistently)
{
  // Coefficients of 5e-10 and 8e-10 enter the energy and the gradient, so
  // they must enter the Hessian too; a zero coefficient enters none of them.
  for (double p : { 2.0, 3.0 }) {
    const auto s = makePOrder(3, { 0, 1, 2 }, 0, 0, p);
    s->coeffs << 0, 5e-10, 8e-10;
    s->energy->setCoeff(s->coeffs.data());
    s->energy->setCoeff(1e9);
    expectConsistentWithFiniteDifferences(*s->energy, ES::VXd::Random(9));
  }
}

TEST(MultipleVertexPullingPOrderGTest, DuplicateVertexIDsAreSummedAndDeterministic)
{
  const auto small = makePOrder(4, { 0, 2, 3, 2 }, 1, 1, 3.0);
  expectConsistentWithFiniteDifferences(*small->energy, ES::VXd::Random(12));

  // Every entry pulls one of two vertices.
  std::vector<int> vertices;
  for (int i = 0; i < 4000; ++i)
    vertices.push_back(i % 2 ? 1 : 3);
  const auto s = makePOrder(5, vertices, 0, 1, 3.0);
  const ES::VXd u = ES::VXd::Random(15);

  ES::VXd serialGrad;
  ES::MXd serialHess;
  {
    tbb::global_control serial(tbb::global_control::max_allowed_parallelism, 1);
    serialGrad = computeGradient(*s->energy, u);
    serialHess = computeHessian(*s->energy, u);
  }
  for (int run = 0; run < 20; ++run) {
    EXPECT_EQ(computeGradient(*s->energy, u), serialGrad);
    EXPECT_EQ(computeHessian(*s->energy, u), serialHess);
  }
}
