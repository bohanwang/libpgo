#include <gtest/gtest.h>

#include "ipc/core/surfaceIPCMaxStep.h"
#include "ipc/topology/surfaceIPCTopology.h"
#include "ipc/core/surfaceIPCCore.h"

#include "testCIPCHelpers.h"

#include <limits>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::Contact::CIPC::SurfaceIPCCore;
using pgo::Contact::CIPC::SurfaceIPCMaxStep;
using pgo::Contact::CIPC::SurfaceIPCTopology;
using pgo::Contact::CIPCTest::flattenPositions;
using pgo::Contact::CIPCTest::makeTwoTriangleMesh;
}  // namespace

TEST(SurfaceIPCMaxStepGTest, HelperMatchesSurfaceIPCCoreMaxStep)
{
  const auto [V, F] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);
  ES::VXd dx = ES::VXd::Zero(x.size());
  for (int vi = 3; vi < 6; ++vi)
    dx[3 * vi + 2] = -0.1;

  SurfaceIPCTopology topology;
  topology.setMesh(V, F);

  SurfaceIPCCore core;
  SurfaceIPCCore::Parameters params;
  params.dhat = 0.1;
  params.kappa = 1.0;
  params.eps_ee = 0.0;
  params.slackness = 0.9;
  core.setParameters(params);
  core.setMesh(V, F);

  const double helperAlpha = SurfaceIPCMaxStep().compute(topology, x, dx, params.dhat, params.slackness);
  const double coreAlpha = core.computeMaxStepSize(x, dx);

  EXPECT_GT(helperAlpha, 0.0);
  EXPECT_LT(helperAlpha, 1.0);
  EXPECT_NEAR(helperAlpha, coreAlpha, 1e-12);
}

TEST(SurfaceIPCMaxStepGTest, InvalidSweptGeometryCannotReturnAnUnrestrictedStep)
{
  const auto [vertices, triangles] = makeTwoTriangleMesh();
  SurfaceIPCTopology topology;
  topology.setMesh(vertices, triangles);
  const ES::VXd x = flattenPositions(vertices);
  const ES::VXd zero = ES::VXd::Zero(x.size());
  ES::VXd invalid = x;
  invalid[0] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_DOUBLE_EQ(SurfaceIPCMaxStep().compute(topology, invalid, zero, 0.1, 0.9), 0.0);
  invalid = zero;
  invalid[0] = std::numeric_limits<double>::infinity();
  EXPECT_DOUBLE_EQ(SurfaceIPCMaxStep().compute(topology, x, invalid, 0.1, 0.9), 0.0);
  const ES::VXd huge = ES::VXd::Constant(x.size(), 1e308);
  EXPECT_DOUBLE_EQ(SurfaceIPCMaxStep().compute(topology, huge, huge, 0.1, 0.9), 0.0);
}

TEST(SurfaceIPCMaxStepGTest, SurfaceCorePreservesAZeroCCDBound)
{
  const auto [vertices, triangles] = makeTwoTriangleMesh();
  SurfaceIPCCore core;
  SurfaceIPCCore::Parameters parameters;
  parameters.dhat = 0.1;
  core.setParameters(parameters);
  core.setMesh(vertices, triangles);
  ES::VXd x = flattenPositions(vertices);
  // Superpose the second triangle on the first. Topologically disjoint
  // coincident primitives require an exact zero bound, including zero motion.
  x.tail<9>() = x.head<9>();
  EXPECT_DOUBLE_EQ(core.computeMaxStepSize(x, ES::VXd::Zero(x.size())), 0.0);
  EXPECT_EQ(core.getContactClampCount(), 1);
  EXPECT_DOUBLE_EQ(core.getMinContactFeasibleAlphaThisSolve(), 0.0);
}
