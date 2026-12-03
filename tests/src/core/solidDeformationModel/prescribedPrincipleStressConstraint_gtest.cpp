#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "deformationModelManager.h"
#include "pgoLogging.h"
#include "prescribedPrincipleStressConstraintFunctions.h"
#include "simulationMesh.h"

#include <cmath>
#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::DeformationModelElasticMaterial;
using pgo::SolidDeformationModel::DeformationModelManager;
using pgo::SolidDeformationModel::DeformationModelPlasticMaterial;
using pgo::SolidDeformationModel::PrescribedPrincipleStressConstraintFunctions;
using pgo::SolidDeformationModel::SimulationMesh;
using pgo::SolidDeformationModel::SimulationMeshENuMaterial;
using pgo::SolidDeformationModel::SimulationMeshMaterial;
using pgo::SolidDeformationModel::SimulationMeshType;

const double kRestPositions[] = {
  0, 0, 0,
  1, 0, 0,
  0, 1, 0,
  0, 0, 1,
  1, 1, 1,
};

// Two tets sharing the face (1, 2, 3).
std::shared_ptr<SimulationMesh> makeTwoTetMesh()
{
  const int elements[] = { 0, 1, 2, 3, 1, 2, 3, 4 };
  const int materialIndices[] = { 0, 0 };
  SimulationMeshENuMaterial material(1000.0, 0.4);
  const SimulationMeshMaterial *materials[] = { &material };
  return std::make_shared<SimulationMesh>(5, kRestPositions, 2, 4, elements, materialIndices, 1, materials, SimulationMeshType::TET);
}

std::shared_ptr<DeformationModelManager> makeManager(const SimulationMesh &mesh, DeformationModelPlasticMaterial plastic,
  DeformationModelElasticMaterial elastic = DeformationModelElasticMaterial::STABLE_NEO)
{
  auto dmm = std::make_shared<DeformationModelManager>();
  dmm->setMesh(&mesh);
  dmm->init(plastic, elastic);
  return dmm;
}

// A deformed state of the two tets.
ES::VXd deformedPositions()
{
  ES::VXd x = Eigen::Map<const ES::VXd>(kRestPositions, 15);
  const double offsets[] = { 0.02, -0.01, 0.03, 0.15, 0.04, -0.02, -0.03, 0.1, 0.05, 0.01, -0.06, -0.08, 0.07, 0.02, 0.12 };
  for (int i = 0; i < 15; i++)
    x[i] += offsets[i];
  return x;
}

// x with every vertex moved by the linear map A
ES::VXd transformed(const ES::VXd &x, const ES::M3d &A)
{
  ES::VXd y = x;
  for (int v = 0; v < x.size() / 3; v++)
    y.segment<3>(3 * v) = A * x.segment<3>(3 * v);
  return y;
}

ES::M3d rotation(const ES::V3d &axis, double angle)
{
  return Eigen::AngleAxisd(angle, axis.normalized()).toRotationMatrix();
}

struct Evaluation
{
  ES::VXd g;
  ES::MXd J, H;
};

// Evaluates the constraint of the given elements on x placed at dofStart of a
// vector of nAll = dofStart + 15 + 2 entries.
Evaluation evaluate(const DeformationModelManager &dmm, const std::vector<int> &elements, int dofStart, const ES::VXd &x)
{
  const int nAll = dofStart + 15 + 2;
  PrescribedPrincipleStressConstraintFunctions c(nAll, dofStart, (int)elements.size(), elements.data(), &dmm);
  c.setXToPosFunc([](const ES::V3d &xi, int, ES::V3d &p) { p = xi; });
  ES::VXd target(elements.size() * 3);
  for (int i = 0; i < target.size(); i++)
    target[i] = 10.0 * (i + 1);
  c.setTargetPHat(target.data());

  ES::VXd xAll = ES::VXd::Constant(nAll, 7.0);
  xAll.segment(dofStart, 15) = x;

  Evaluation e;
  e.g.resize(elements.size() * 3);
  c.func(xAll, e.g);

  ES::SpMatD J;
  c.createJacobian(J);
  c.jacobian(xAll, J);
  e.J = ES::MXd(J);

  ES::SpMatD H;
  c.createHessian(H);
  const ES::VXd lambda = ES::VXd::LinSpaced(elements.size() * 3, 1.0, 2.0);
  c.hessian(xAll, lambda, H);
  e.H = ES::MXd(H);
  return e;
}
}  // namespace

TEST(PrescribedPrincipleStressConstraintGTest, DofOffsetShiftsJacobianAndHessianColumns)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const ES::VXd x = deformedPositions();

  const Evaluation unshifted = evaluate(*dmm, { 0, 1 }, 0, x);
  ASSERT_GT(unshifted.J.norm(), 0);
  ASSERT_GT(unshifted.H.norm(), 0);

  for (int dofStart : { 1, 3, 4 }) {
    SCOPED_TRACE(dofStart);
    const Evaluation shifted = evaluate(*dmm, { 0, 1 }, dofStart, x);
    EXPECT_LT((shifted.g - unshifted.g).norm(), 1e-12 * unshifted.g.norm());

    // the mesh DOFs sit at dofStart, and nothing touches the other entries
    EXPECT_LT((shifted.J.middleCols(dofStart, 15) - unshifted.J.leftCols(15)).norm(), 1e-12 * unshifted.J.norm());
    EXPECT_EQ(shifted.J.leftCols(dofStart).norm(), 0);
    EXPECT_EQ(shifted.J.rightCols(2).norm(), 0);

    EXPECT_LT((shifted.H.block(dofStart, dofStart, 15, 15) - unshifted.H.topLeftCorner(15, 15)).norm(), 1e-12 * unshifted.H.norm());
    EXPECT_NEAR(shifted.H.norm(), unshifted.H.norm(), 1e-12 * unshifted.H.norm());
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, JacobianMatchesFiniteDifferencesWithDofOffset)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const ES::VXd x = deformedPositions();
  constexpr int dofStart = 4;

  const Evaluation e = evaluate(*dmm, { 0, 1 }, dofStart, x);
  constexpr double h = 1e-6;
  for (int i = 0; i < 15; i++) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    const ES::VXd fd = (evaluate(*dmm, { 0, 1 }, dofStart, xp).g - evaluate(*dmm, { 0, 1 }, dofStart, xm).g) / (2 * h);
    EXPECT_LT((e.J.col(dofStart + i) - fd).norm(), 1e-6 * (1 + fd.norm())) << "dof " << i;
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, PlasticModelsAreEvaluatedAtTheirRestState)
{
  pgo::Logging::init();
  // At the rest plastic state every volumetric plastic model is Fp = I, so
  // the constraint must not depend on the plastic model type.
  const auto mesh = makeTwoTetMesh();
  const ES::VXd x = deformedPositions();
  const auto reference = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const Evaluation expected = evaluate(*reference, { 0, 1 }, 2, x);
  ASSERT_GT(expected.g.norm(), 0);

  PrescribedPrincipleStressConstraintFunctions referenceConstraint(15, 0, 2, std::vector<int>{ 0, 1 }.data(), reference.get());
  referenceConstraint.setXToPosFunc([](const ES::V3d &xi, int, ES::V3d &p) { p = xi; });
  const ES::V3d n = ES::V3d(1, 2, 2) / 3.0;
  const double traction = referenceConstraint.computeSurfaceNormalTractionFromElement(x, n, 1);
  ASSERT_NE(traction, 0);

  for (auto plastic : { DeformationModelPlasticMaterial::VOLUMETRIC_DOF3, DeformationModelPlasticMaterial::VOLUMETRIC_DOF6 }) {
    SCOPED_TRACE(static_cast<int>(plastic));
    const auto dmm = makeManager(*mesh, plastic);
    const Evaluation e = evaluate(*dmm, { 0, 1 }, 2, x);
    EXPECT_LT((e.g - expected.g).norm(), 1e-10 * expected.g.norm());
    EXPECT_LT((e.J - expected.J).norm(), 1e-10 * expected.J.norm());
    EXPECT_LT((e.H - expected.H).norm(), 1e-10 * expected.H.norm());

    PrescribedPrincipleStressConstraintFunctions c(15, 0, 2, std::vector<int>{ 0, 1 }.data(), dmm.get());
    c.setXToPosFunc([](const ES::V3d &xi, int, ES::V3d &p) { p = xi; });
    EXPECT_NEAR(c.computeSurfaceNormalTractionFromElement(x, n, 1), traction, 1e-10 * std::abs(traction));
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, ForceFromTargetSumsTheElementsOfSharedVertices)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh();
  const ES::VXd x = deformedPositions();

  for (auto plastic : { DeformationModelPlasticMaterial::VOLUMETRIC_DOF0, DeformationModelPlasticMaterial::VOLUMETRIC_DOF6 }) {
    SCOPED_TRACE(static_cast<int>(plastic));
    const auto dmm = makeManager(*mesh, plastic);
    const double targets[] = { 30, 20, 10, 25, 15, 5 };
    auto force = [&](const std::vector<int> &elements, const double *target) {
      PrescribedPrincipleStressConstraintFunctions c(15, 0, (int)elements.size(), elements.data(), dmm.get());
      c.setXToPosFunc([](const ES::V3d &xi, int, ES::V3d &p) { p = xi; });
      c.setTargetPHat(target);
      ES::VXd f(15);
      c.computeForceFromTargetPHat(x, f);
      return f;
    };

    const ES::VXd both = force({ 0, 1 }, targets);
    const ES::VXd sum = force({ 0 }, targets) + force({ 1 }, targets + 3);
    ASSERT_GT(sum.segment<9>(3).norm(), 0);
    EXPECT_LT((both - sum).norm(), 1e-12 * sum.norm()) << both.transpose() << '\n'
                                                       << sum.transpose();
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, HessianOverwritesItsOutput)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const ES::VXd x = deformedPositions();
  const std::vector<int> elements = { 0, 1 };
  PrescribedPrincipleStressConstraintFunctions c(15, 0, 2, elements.data(), dmm.get());
  c.setXToPosFunc([](const ES::V3d &xi, int, ES::V3d &p) { p = xi; });
  const ES::VXd lambda = ES::VXd::LinSpaced(6, 1.0, 2.0);

  ES::SpMatD zeroed;
  c.createHessian(zeroed);
  zeroed.coeffs().setZero();
  c.hessian(x, lambda, zeroed);
  ASSERT_GT(zeroed.norm(), 0);

  // The template from createHessian() and earlier results must not leak into
  // the Hessian, like for every other constraint.
  ES::SpMatD H;
  c.createHessian(H);
  for (int call = 0; call < 3; call++) {
    c.hessian(x, lambda, H);
    EXPECT_LT((ES::MXd(H) - ES::MXd(zeroed)).norm(), 1e-12 * zeroed.norm()) << "call " << call;
  }
}

namespace
{
// the principal stresses g + target that evaluate() reports
ES::VXd principalStresses(const DeformationModelManager &dmm, const ES::VXd &x)
{
  const Evaluation e = evaluate(dmm, { 0, 1 }, 0, x);
  return e.g + ES::VXd::LinSpaced(6, 10.0, 60.0);
}
}  // namespace

TEST(PrescribedPrincipleStressConstraintGTest, PrincipalStressesDoNotDependOnTheOrientationOfTheDeformedMesh)
{
  pgo::Logging::init();
  // Turning the deformed mesh rigidly turns P into R P and leaves its principal
  // stresses alone. The Jacobi SVD returns them in an order and with signs that
  // follow the coordinate axes, so the rows of g swapped places and flipped
  // signs as the mesh turned.
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const ES::VXd x = deformedPositions();
  const ES::VXd expected = principalStresses(*dmm, x);
  ASSERT_GT(expected.norm(), 0);
  for (int e = 0; e < 2; e++)
    EXPECT_TRUE(expected[3 * e] >= expected[3 * e + 1] && expected[3 * e + 1] >= expected[3 * e + 2]) << expected.transpose();

  for (const ES::V3d &axis : { ES::V3d(0, 0, 1), ES::V3d(1, 0, 0), ES::V3d(1, 2, 3) }) {
    for (int step = 1; step < 12; step++) {
      SCOPED_TRACE(::testing::Message() << "axis " << axis.transpose() << ", " << 30 * step << " degrees");
      const ES::VXd S = principalStresses(*dmm, transformed(x, rotation(axis, step * M_PI / 6)));
      EXPECT_LT((S - expected).norm(), 1e-9 * expected.norm()) << S.transpose() << "\n"
                                                                << expected.transpose();
    }
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, CompressionGivesNegativePrincipalStressesInAnyOrientation)
{
  pgo::Logging::init();
  // Compressed along every axis, both tets are in compression: P is diagonal
  // with three distinct negative entries, which keep their signs when the
  // mesh is also turned (P = R diag(p)).
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0);
  const ES::VXd rest = Eigen::Map<const ES::VXd>(kRestPositions, 15);
  const ES::VXd compressed = transformed(rest, ES::V3d(0.9, 0.85, 0.95).asDiagonal());
  const ES::VXd expected = principalStresses(*dmm, compressed);
  for (int i = 0; i < 6; i++)
    ASSERT_LT(expected[i], 0) << expected.transpose();

  for (const ES::M3d &R : { rotation(ES::V3d(0, 0, 1), M_PI), rotation(ES::V3d(1, 0, 0), M_PI / 2), rotation(ES::V3d(1, 2, 3), 2.0) }) {
    const ES::VXd S = principalStresses(*dmm, transformed(compressed, R));
    EXPECT_LT((S - expected).norm(), 1e-9 * expected.norm()) << S.transpose() << "\n"
                                                              << expected.transpose();
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, SymmetricStressIsContinuousAndMatchesItsJacobian)
{
  pgo::Logging::init();
  // The linear material gives a symmetric P, for which the Jacobi SVD flipped
  // the signs of two singular values depending on rounding: here g jumped by
  // hundreds between x - h and x + h.
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0, DeformationModelElasticMaterial::LINEAR);
  const ES::VXd x = deformedPositions();
  const Evaluation e = evaluate(*dmm, { 0, 1 }, 0, x);
  constexpr double h = 1e-6;
  for (int i = 0; i < 15; i++) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    const ES::VXd fd = (evaluate(*dmm, { 0, 1 }, 0, xp).g - evaluate(*dmm, { 0, 1 }, 0, xm).g) / (2 * h);
    EXPECT_LT((e.J.col(i) - fd).norm(), 1e-6 * (1 + fd.norm())) << "dof " << i;
  }
}

TEST(PrescribedPrincipleStressConstraintGTest, HessianMatchesFiniteDifferencesForALinearMaterial)
{
  pgo::Logging::init();
  // P is linear in x for the linear material, so the term the Hessian leaves
  // out, dS/dP d2P/dx2, vanishes and the Hessian must match the Jacobian's
  // finite differences.
  const auto mesh = makeTwoTetMesh();
  const auto dmm = makeManager(*mesh, DeformationModelPlasticMaterial::VOLUMETRIC_DOF0, DeformationModelElasticMaterial::LINEAR);
  const ES::VXd x = deformedPositions();
  constexpr int dofStart = 2;

  const Evaluation e = evaluate(*dmm, { 0, 1 }, dofStart, x);
  const ES::VXd lambda = ES::VXd::LinSpaced(6, 1.0, 2.0);  // the multipliers evaluate() uses
  constexpr double h = 1e-6;
  ES::MXd fd(15, 15);
  for (int i = 0; i < 15; i++) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    const ES::MXd dJ = (evaluate(*dmm, { 0, 1 }, dofStart, xp).J - evaluate(*dmm, { 0, 1 }, dofStart, xm).J) / (2 * h);
    fd.col(i) = (dJ.transpose() * lambda).segment(dofStart, 15);
  }
  const ES::MXd H = e.H.block(dofStart, dofStart, 15, 15);
  ASSERT_GT(fd.norm(), 0);
  EXPECT_LT((H - fd).norm(), 1e-6 * fd.norm()) << "H:\n"
                                               << H << "\nfinite differences:\n"
                                               << fd;
}
