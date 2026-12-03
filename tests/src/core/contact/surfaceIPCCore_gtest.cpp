#include <gtest/gtest.h>

#include "pgoLogging.h"
#include "ipc/core/surfaceIPCCore.h"

#include "testCIPCHelpers.h"

#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::Contact::CIPC::SurfaceIPCCore;
using pgo::Contact::CIPCTest::computeFloorEnergy;
using pgo::Contact::CIPCTest::computeFloorGradient;
using pgo::Contact::CIPCTest::computeFloorHessian;
using pgo::Contact::CIPCTest::finiteDifferenceGradient;
using pgo::Contact::CIPCTest::finiteDifferenceHessian;
using pgo::Contact::CIPCTest::flattenPositions;
using pgo::Contact::CIPCTest::makeTwoTriangleMesh;
using pgo::Contact::CIPCTest::relativeError;
using pgo::Contact::CIPCTest::sparseToDense;

constexpr double kFDStep = 1e-5;
constexpr double kGradTol = 1e-4;
constexpr double kProjectedHessFdTol = 1e-1;
constexpr double kProjectedHessMinEigenTol = 1e-8;

SurfaceIPCCore makeConfiguredCore()
{
  SurfaceIPCCore core;
  SurfaceIPCCore::Parameters params;
  params.dhat = 0.1;
  params.kappa = 1.0;
  params.eps_ee = 0.0;
  params.slackness = 0.9;
  core.setParameters(params);

  auto [V, F] = makeTwoTriangleMesh();
  core.setMesh(V, F);
  return core;
}

void initializeLogging()
{
  static const bool initialized = []() {
    pgo::Logging::init();
    return true;
  }();
  (void)initialized;
}
}  // namespace

TEST(SurfaceIPCCoreGTest, EnergyGradientMatchesFiniteDifference)
{
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  ES::VXd analyticGrad(x.size());
  core.computeGradient(x, analyticGrad);

  const ES::VXd fdGrad = finiteDifferenceGradient(
    [&core](const ES::VXd &state) { return core.computeEnergy(state); },
    x,
    kFDStep);

  EXPECT_LT(relativeError(analyticGrad, fdGrad), kGradTol);
}

TEST(SurfaceIPCCoreGTest, RejectsInvalidParameters)
{
  SurfaceIPCCore::Parameters params;
  SurfaceIPCCore core;

  params.dhat = 0.0;
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.dhat = std::numeric_limits<double>::infinity();
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.dhat = 0.1;

  params.kappa = -1.0;
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.kappa = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.kappa = 1.0;

  params.eps_ee = -1.0;
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.eps_ee = std::numeric_limits<double>::infinity();
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.eps_ee = 0.0;

  params.slackness = 0.0;
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.slackness = 1.1;
  EXPECT_THROW(core.setParameters(params), std::invalid_argument);
  params.slackness = 1.0;

  EXPECT_NO_THROW(core.setParameters(params));
  params.dhat = -1.0;
  EXPECT_THROW(SurfaceIPCCore{ params }, std::invalid_argument);
}

TEST(SurfaceIPCCoreGTest, RejectsMalformedMeshAndStateInputs)
{
  const auto [V, F] = makeTwoTriangleMesh();
  SurfaceIPCCore core;
  // Without a mesh there are no surface DOFs, so any non-empty state is malformed.
  EXPECT_THROW(core.computeEnergy(ES::VXd::Zero(3)), std::invalid_argument);

  ES::MXd wrongVertexShape(V.rows(), 2);
  wrongVertexShape.setZero();
  EXPECT_THROW(core.setMesh(wrongVertexShape, F), std::invalid_argument);

  ES::MXd nonFiniteVertices = V;
  nonFiniteVertices(0, 0) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(core.setMesh(nonFiniteVertices, F), std::invalid_argument);

  ES::MXi wrongTriangleShape(F.rows(), 2);
  wrongTriangleShape.setZero();
  EXPECT_THROW(core.setMesh(V, wrongTriangleShape), std::invalid_argument);

  ES::MXi outOfRangeTriangles = F;
  outOfRangeTriangles(0, 0) = V.rows();
  EXPECT_THROW(core.setMesh(V, outOfRangeTriangles), std::invalid_argument);
  outOfRangeTriangles(0, 0) = -1;
  EXPECT_THROW(core.setMesh(V, outOfRangeTriangles), std::invalid_argument);

  ES::MXi repeatedVertexTriangle = F;
  repeatedVertexTriangle(0, 2) = repeatedVertexTriangle(0, 0);
  EXPECT_THROW(core.setMesh(V, repeatedVertexTriangle), std::invalid_argument);

  core.setMesh(V, F);
  const ES::VXd x = flattenPositions(V);
  EXPECT_THROW(core.computeEnergy(x.head(x.size() - 1)), std::invalid_argument);
  ES::VXd nonFiniteState = x;
  nonFiniteState[0] = std::numeric_limits<double>::infinity();
  EXPECT_THROW(core.computeEnergy(nonFiniteState), std::invalid_argument);
  EXPECT_THROW(core.prepareForSurfacePositions(nonFiniteState), std::invalid_argument);

  ES::VXd wrongGradient = ES::VXd::Zero(x.size() - 1);
  EXPECT_THROW(core.computeGradient(x, wrongGradient), std::invalid_argument);
  ES::VXd nonFiniteDisplacement = ES::VXd::Zero(x.size());
  nonFiniteDisplacement[0] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(core.computeMaxStepSize(x, nonFiniteDisplacement), std::invalid_argument);
  EXPECT_THROW(core.computeMaxStepSize(x, ES::VXd::Zero(x.size() + 3)), std::invalid_argument);
  EXPECT_THROW(core.computeMaxStepSize(nonFiniteState, ES::VXd::Zero(x.size())), std::invalid_argument);
}

TEST(SurfaceIPCCoreGTest, ProjectedHessianRemainsSymmetricPSDAndTracksFiniteDifference)
{
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  ES::SpMatD H;
  core.computeHessian(x, H);
  const ES::MXd analyticH = sparseToDense(H);

  const ES::MXd fdH = finiteDifferenceHessian(
    [&core](const ES::VXd &state) {
      ES::VXd grad(state.size());
      core.computeGradient(state, grad);
      return grad;
    },
    x,
    kFDStep);

  const ES::MXd symAnalyticH = 0.5 * (analyticH + analyticH.transpose());
  const ES::MXd symFdH = 0.5 * (fdH + fdH.transpose());
  const Eigen::SelfAdjointEigenSolver<ES::MXd> eig(symAnalyticH);

  // The returned Hessian is blockwise PSD-projected by design, so exact
  // equality to the raw finite-difference Jacobian of gradient is not
  // expected. We still require it to remain symmetric, PSD, and close in
  // overall scale to the unprojected finite-difference reference.
  EXPECT_LT(relativeError(analyticH, analyticH.transpose()), 1e-12);
  ASSERT_EQ(eig.info(), Eigen::Success);
  EXPECT_GE(eig.eigenvalues().minCoeff(), -kProjectedHessMinEigenTol);
  EXPECT_LT(relativeError(symAnalyticH, symFdH), kProjectedHessFdTol);
}

TEST(SurfaceIPCCoreGTest, ComputeMaxStepSizeDetectsImpendingCollision)
{
  initializeLogging();
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  ES::VXd dx = ES::VXd::Zero(x.size());
  for (int vi = 3; vi < 6; ++vi)
    dx[3 * vi + 2] = -0.1;

  const double alpha = core.computeMaxStepSize(x, dx);
  EXPECT_GT(alpha, 0.0);
  EXPECT_LT(alpha, 1.0);
}

TEST(SurfaceIPCCoreGTest, ComputeMaxStepSizeTracksClampCountAndSolveMinimumAlpha)
{
  initializeLogging();
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  ES::VXd dx = ES::VXd::Zero(x.size());
  for (int vi = 3; vi < 6; ++vi)
    dx[3 * vi + 2] = -0.1;

  const double alpha = core.computeMaxStepSize(x, dx);
  EXPECT_GT(alpha, 0.0);
  EXPECT_LT(alpha, 1.0);
  EXPECT_EQ(core.getContactClampCount(), 1);
  EXPECT_DOUBLE_EQ(core.getMinContactFeasibleAlphaThisSolve(), alpha);
}

TEST(SurfaceIPCCoreGTest, SmallContactAlphaWarnsAndResetClearsStats)
{
  initializeLogging();
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  ES::VXd dx = ES::VXd::Zero(x.size());
  for (int vi = 3; vi < 6; ++vi)
    dx[3 * vi + 2] = -10.0;

  testing::internal::CaptureStdout();
  const double alpha = core.computeMaxStepSize(x, dx);
  const std::string logOutput = testing::internal::GetCapturedStdout();

  EXPECT_GT(alpha, 0.0);
  EXPECT_LT(alpha, 0.01);
  EXPECT_EQ(core.getContactClampCount(), 1);
  EXPECT_DOUBLE_EQ(core.getMinContactFeasibleAlphaThisSolve(), alpha);
  EXPECT_NE(logOutput.find("contactFeasibleAlpha"), std::string::npos);

  core.resetContactMaxStepStats();
  EXPECT_EQ(core.getContactClampCount(), 0);
  EXPECT_DOUBLE_EQ(core.getMinContactFeasibleAlphaThisSolve(), 1.0);
}

TEST(SurfaceIPCCoreGTest, PairAccessorsRemainReadableAcrossComputes)
{
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  const double energy = core.computeEnergy(x);
  EXPECT_GT(energy, 0.0);
  ASSERT_FALSE(core.getPTPairs().empty());

  const std::size_t ptCount = core.getPTPairs().size();
  const std::size_t eeCount = core.getEEPairs().size();

  ES::VXd grad(x.size());
  core.computeGradient(x, grad);
  EXPECT_EQ(core.getPTPairs().size(), ptCount);
  EXPECT_EQ(core.getEEPairs().size(), eeCount);

  ES::SpMatD H;
  core.computeHessian(x, H);
  EXPECT_EQ(core.getPTPairs().size(), ptCount);
  EXPECT_EQ(core.getEEPairs().size(), eeCount);
}

TEST(SurfaceIPCCoreGTest, PreparedPairsMatchDirectEnergyGradientHessian)
{
  SurfaceIPCCore core = makeConfiguredCore();
  const auto [V, _] = makeTwoTriangleMesh();
  const ES::VXd x = flattenPositions(V);

  const double directEnergy = core.computeEnergy(x);
  ES::VXd directGradient = ES::VXd::Zero(x.size());
  core.computeGradient(x, directGradient);
  ES::SpMatD directHessian;
  core.computeHessian(x, directHessian);

  core.prepareForSurfacePositions(x);
  EXPECT_TRUE(core.isPreparedFor(x));

  const double preparedEnergy = core.computeEnergyWithPreparedPairs();
  ES::VXd preparedGradient = ES::VXd::Zero(x.size());
  core.computeGradientWithPreparedPairs(preparedGradient);
  ES::SpMatD preparedHessian;
  core.computeHessianWithPreparedPairs(preparedHessian);

  EXPECT_NEAR(preparedEnergy, directEnergy, 1e-12);
  EXPECT_LT(relativeError(preparedGradient, directGradient), 1e-12);
  EXPECT_LT(relativeError(sparseToDense(preparedHessian), sparseToDense(directHessian)), 1e-12);
}

TEST(SurfaceIPCCoreGTest, PreparedPairConsumersRequirePreparedState)
{
  SurfaceIPCCore core = makeConfiguredCore();
  EXPECT_THROW(core.computeEnergyWithPreparedPairs(), std::logic_error);
}

namespace
{
SurfaceIPCCore makeCoreForMesh(const ES::MXd &V, const ES::MXi &F, double dhat = 1e-3)
{
  SurfaceIPCCore core;
  SurfaceIPCCore::Parameters params;
  params.dhat = dhat;
  params.kappa = 1.0;
  core.setParameters(params);
  core.setMesh(V, F);
  return core;
}

// A flat n x n grid of unit-spaced squares, each split into two triangles
// along alternating diagonals: coplanar neighbours share edges and vertices.
std::tuple<ES::MXd, ES::MXi> makeFlatGrid(int n)
{
  ES::MXd V((n + 1) * (n + 1), 3);
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i)
      V.row(j * (n + 1) + i) << i, j, 0.0;

  ES::MXi F(2 * n * n, 3);
  int f = 0;
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const int v00 = j * (n + 1) + i, v10 = v00 + 1, v01 = v00 + n + 1, v11 = v01 + 1;
      if ((i + j) % 2 == 0) {
        F.row(f++) << v00, v10, v11;
        F.row(f++) << v00, v11, v01;
      }
      else {
        F.row(f++) << v00, v10, v01;
        F.row(f++) << v10, v11, v01;
      }
    }
  }
  return { V, F };
}

void expectInvalidState(const SurfaceIPCCore &core, const ES::VXd &x, const std::string &needle)
{
  try {
    core.validateCollisionFreeSurfacePositions(x);
    FAIL() << "Expected the state to be rejected.";
  }
  catch (const std::invalid_argument &err) {
    EXPECT_NE(std::string(err.what()).find(needle), std::string::npos) << err.what();
  }
}
}  // namespace

TEST(SurfaceIPCCoreGTest, CollisionFreeCheckAcceptsSeparatedAndAdjacentTriangles)
{
  {
    SurfaceIPCCore core = makeConfiguredCore();
    const auto [V, _] = makeTwoTriangleMesh();
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(flattenPositions(V)));
  }

  {
    // Coplanar neighbours meet along shared edges, and around each interior
    // vertex the fan of triangles meets only at that vertex.
    const auto [V, F] = makeFlatGrid(6);
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(flattenPositions(V)));
  }

  {
    // A closed octahedron: every face meets its neighbours at an angle.
    ES::MXd V(6, 3);
    V << 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1;
    ES::MXi F(8, 3);
    F << 0, 2, 4, 2, 1, 4, 1, 3, 4, 3, 0, 4, 2, 0, 5, 1, 2, 5, 3, 1, 5, 0, 3, 5;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(flattenPositions(V)));
  }
}

TEST(SurfaceIPCCoreGTest, CollisionFreeCheckRejectsTrianglesPassingThroughEachOther)
{
  // An edge of the second triangle pierces the interior of the first. Every
  // point-triangle and edge-edge distance is still larger than dhat, so the
  // barrier sees nothing.
  ES::MXd V(6, 3);
  V << 0, 0, 0, 1, 0, 0, 0, 1, 0,
    0.2, 0.2, -0.5, 0.3, 0.25, 0.5, 5, 5, 0.3;
  ES::MXi F(2, 3);
  F << 0, 1, 2, 3, 4, 5;
  SurfaceIPCCore core = makeCoreForMesh(V, F);
  const ES::VXd x = flattenPositions(V);
  EXPECT_EQ(core.computeEnergy(x), 0.0);
  expectInvalidState(core, x, "triangle 0 intersects triangle 1");
}

TEST(SurfaceIPCCoreGTest, CollisionFreeCheckRejectsTouchingPairs)
{
  {
    // A vertex lying exactly on another triangle.
    ES::MXd V(6, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0,
      0.25, 0.25, 0, 0.5, 0.5, 1, 0, 0.5, 1;
    ES::MXi F(2, 3);
    F << 0, 1, 2, 3, 4, 5;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    expectInvalidState(core, flattenPositions(V), "intersects");
  }

  {
    // A surface vertex outside every triangle that touches a triangle: only
    // the zero point-triangle distance shows it.
    ES::MXd V(4, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0, 0.25, 0.25, 0;
    ES::MXi F(1, 3);
    F << 0, 1, 2;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    expectInvalidState(core, flattenPositions(V), "vertex 3 touches triangle (0, 1, 2)");

    ES::VXd separated = flattenPositions(V);
    separated[11] = 1e-2;
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(separated));
  }
}

TEST(SurfaceIPCCoreGTest, CollisionFreeCheckRejectsNeighboursOverlappingAwayFromTheirSharedBoundary)
{
  {
    // Coplanar triangles sharing edge (0, 1) whose opposite vertices lie on
    // the same side of it: one folds back over the other.
    ES::MXd V(4, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0, 0.3, 0.3, 0;
    ES::MXi F(2, 3);
    F << 0, 1, 2, 1, 0, 3;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    expectInvalidState(core, flattenPositions(V), "triangle 0 intersects triangle 1");

    // Unfolded, they only share the edge.
    ES::VXd unfolded = flattenPositions(V);
    unfolded.segment<3>(9) = ES::V3d(0.5, -0.5, 0);
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(unfolded));
  }

  {
    // Triangles sharing vertex 0 whose other parts cross.
    ES::MXd V(5, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0, 0.6, 0.1, -0.5, 0.1, 0.6, 0.5;
    ES::MXi F(2, 3);
    F << 0, 1, 2, 0, 3, 4;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    expectInvalidState(core, flattenPositions(V), "triangle 0 intersects triangle 1");

    // Lifted entirely above the first triangle, they meet only at vertex 0.
    ES::VXd lifted = flattenPositions(V);
    lifted[11] = 0.5;
    EXPECT_NO_THROW(core.validateCollisionFreeSurfacePositions(lifted));
  }

  {
    // Duplicate faces.
    ES::MXd V(3, 3);
    V << 0, 0, 0, 1, 0, 0, 0, 1, 0;
    ES::MXi F(2, 3);
    F << 0, 1, 2, 0, 2, 1;
    SurfaceIPCCore core = makeCoreForMesh(V, F);
    expectInvalidState(core, flattenPositions(V), "intersects");
  }
}

TEST(SurfaceIPCCoreGTest, CollisionFreeCheckRejectsMalformedStates)
{
  SurfaceIPCCore core = makeConfiguredCore();
  EXPECT_THROW(core.validateCollisionFreeSurfacePositions(ES::VXd::Zero(3)), std::invalid_argument);
  const auto [V, _] = makeTwoTriangleMesh();
  ES::VXd x = flattenPositions(V);
  x[0] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(core.validateCollisionFreeSurfacePositions(x), std::invalid_argument);
}
