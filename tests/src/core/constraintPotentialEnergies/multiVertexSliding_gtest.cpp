#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "multiVertexSlidingSoftConstraints.h"

#include <tbb/global_control.h>

#include <cmath>
#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::ConstraintPotentialEnergies::MultipleVertexSliding;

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

struct SlidingSetup
{
  ES::SpMatD K;
  ES::VXd rest;
  std::vector<int> vertices;
  ES::VXd targets, normals, coeffs;
  std::shared_ptr<MultipleVertexSliding> energy;
};

std::unique_ptr<SlidingSetup> makeSliding(int numVertices, std::vector<int> vertices, int useNormal, int checkPenetration, int isDisp)
{
  auto s = std::make_unique<SlidingSetup>();
  s->K = makeBlockDiagonalPattern(numVertices);
  s->rest = ES::VXd::Random(numVertices * 3);
  s->vertices = std::move(vertices);
  const int n = (int)s->vertices.size();
  s->targets = ES::VXd::Random(n * 3);
  s->normals = ES::VXd::Random(n * 3);
  s->coeffs = ES::VXd::Random(n).cwiseAbs() + ES::VXd::Constant(n, 0.5);
  s->energy = std::make_shared<MultipleVertexSliding>(s->K, s->rest, n, s->coeffs.data(), s->targets.data(),
    s->normals.data(), s->vertices.data(), 2.0, useNormal, checkPenetration, isDisp);
  return s;
}

ES::VXd computeGradient(const MultipleVertexSliding &energy, const ES::VXd &u)
{
  ES::VXd grad(u.size());
  energy.gradient(u, grad);
  return grad;
}

ES::MXd computeHessian(const MultipleVertexSliding &energy, const ES::VXd &u)
{
  ES::SpMatD H;
  energy.createHessian(H);
  energy.hessian(u, H);
  return ES::MXd(H);
}

// The energy is piecewise quadratic, so away from the contact planes central
// differences are exact up to rounding.
void expectConsistentWithFiniteDifferences(const MultipleVertexSliding &energy, const ES::VXd &u)
{
  constexpr double h = 1e-6;
  const ES::VXd grad = computeGradient(energy, u);
  const ES::MXd hess = computeHessian(energy, u);
  for (Eigen::Index i = 0; i < u.size(); ++i) {
    ES::VXd up = u, um = u;
    up[i] += h;
    um[i] -= h;
    const double fd = (energy.func(up) - energy.func(um)) / (2 * h);
    EXPECT_NEAR(grad[i], fd, 1e-6 * (1 + std::abs(fd))) << "dof " << i;
    const ES::VXd hessColumn = (computeGradient(energy, up) - computeGradient(energy, um)) / (2 * h);
    EXPECT_LT((hess.col(i) - hessColumn).cwiseAbs().maxCoeff(), 1e-6 * (1 + hessColumn.cwiseAbs().maxCoeff())) << "dof " << i;
  }
}

// Positions that put entries on both sides of their planes.
ES::VXd positionsOnBothSides(const SlidingSetup &s, int numVertices)
{
  for (int attempt = 0;; ++attempt) {
    const ES::VXd u = ES::VXd::Random(numVertices * 3);
    int behind = 0;
    for (int ci = 0; ci < (int)s.vertices.size(); ++ci) {
      const ES::V3d p = u.segment<3>(s.vertices[ci] * 3);
      behind += (p - s.targets.segment<3>(ci * 3)).dot(s.normals.segment<3>(ci * 3)) < 0;
    }
    if ((behind > 0 && behind < (int)s.vertices.size()) || attempt > 100)
      return u;
  }
}
}  // namespace

TEST(MultipleVertexSlidingGTest, HessianMatchesTheGradientForEveryMode)
{
  for (int useNormal : { 0, 1 }) {
    for (int checkPenetration : { 0, 1 }) {
      SCOPED_TRACE(testing::Message() << "useNormal=" << useNormal << " checkPenetration=" << checkPenetration);
      const auto s = makeSliding(6, { 4, 0, 2, 5, 1, 3 }, useNormal, checkPenetration, 0);
      const ES::VXd u = positionsOnBothSides(*s, 6);
      ASSERT_GT(computeGradient(*s->energy, u).norm(), 0);
      expectConsistentWithFiniteDifferences(*s->energy, u);
    }
  }
}

TEST(MultipleVertexSlidingGTest, HessianFollowsTheSetters)
{
  for (int useNormal : { 0, 1 }) {
    SCOPED_TRACE(testing::Message() << "useNormal=" << useNormal);
    const auto s = makeSliding(4, { 0, 1, 2, 3 }, useNormal, 0, 1);
    const ES::VXd u = ES::VXd::Random(12);

    const ES::VXd newCoeffs = (ES::VXd(4) << 3.0, 0.0, 0.2, 7.0).finished();
    s->energy->setCoeff(newCoeffs.data());
    expectConsistentWithFiniteDifferences(*s->energy, u);

    const ES::VXd newNormals = ES::VXd::Random(12);
    s->energy->setNormals(newNormals.data());
    expectConsistentWithFiniteDifferences(*s->energy, u);
  }

  // Constructed with contact checks, then switched to plain sliding.
  const auto s = makeSliding(4, { 0, 1, 2, 3 }, 1, 1, 1);
  s->energy->setCheckContact(0);
  const ES::VXd u = ES::VXd::Random(12);
  ASSERT_GT(computeGradient(*s->energy, u).norm(), 0);
  expectConsistentWithFiniteDifferences(*s->energy, u);
}

TEST(MultipleVertexSlidingGTest, NegligibleCoefficientsAreOffEverywhere)
{
  // A coefficient below 1e-10 is skipped by the energy and the gradient, so
  // the Hessian must skip it too.
  const auto s = makeSliding(2, { 0, 1 }, 0, 0, 0);
  s->coeffs << 5e-11, 1.0;
  s->energy->setCoeff(s->coeffs.data());
  s->energy->setCoeff(1e10);
  const ES::VXd u = ES::VXd::Random(6);
  EXPECT_EQ(computeGradient(*s->energy, u).head<3>(), ES::V3d::Zero());
  EXPECT_EQ(ES::M3d(computeHessian(*s->energy, u).topLeftCorner(3, 3)), ES::M3d::Zero());
}

TEST(MultipleVertexSlidingGTest, DuplicateVertexIDsAreSummedAndDeterministic)
{
  for (int checkPenetration : { 0, 1 }) {
    const auto small = makeSliding(4, { 0, 2, 3, 2, 2 }, 1, checkPenetration, 1);
    expectConsistentWithFiniteDifferences(*small->energy, ES::VXd::Random(12) * 3);
  }

  // Every entry pulls one of two vertices.
  std::vector<int> vertices;
  for (int i = 0; i < 4000; ++i)
    vertices.push_back(i % 2 ? 1 : 3);
  for (int useNormal : { 0, 1 }) {
    const auto s = makeSliding(5, vertices, useNormal, 0, 1);
    const ES::VXd u = ES::VXd::Random(15);

    ES::VXd serialGrad;
    ES::MXd serialHess;
    {
      tbb::global_control serial(tbb::global_control::max_allowed_parallelism, 1);
      serialGrad = computeGradient(*s->energy, u);
      serialHess = computeHessian(*s->energy, u);
    }
    for (int run = 0; run < 20; ++run) {
      EXPECT_EQ(computeGradient(*s->energy, u), serialGrad) << "useNormal=" << useNormal;
      EXPECT_EQ(computeHessian(*s->energy, u), serialHess) << "useNormal=" << useNormal;
    }
  }
}
