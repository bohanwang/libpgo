#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "simulationMesh.h"
#include "tetVolumeConstraintFunctions.h"

#include <cstring>
#include <memory>
#include <new>
#include <stdexcept>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::SimulationMesh;
using pgo::SolidDeformationModel::SimulationMeshENuMaterial;
using pgo::SolidDeformationModel::SimulationMeshMaterial;
using pgo::SolidDeformationModel::SimulationMeshType;
using pgo::SolidDeformationModel::TetVolumeConstraintFunctions;

const double kRestPositions[] = {
  0, 0, 0,
  1, 0, 0,
  0, 1, 0,
  0, 0, 1,
  1, 1, 1,
};

// Two tets sharing the face (1, 2, 3), both of volume ratio 1 at rest.
std::shared_ptr<SimulationMesh> makeTwoTetMesh()
{
  const int elements[] = { 0, 1, 2, 3, 1, 3, 2, 4 };
  const int materialIndices[] = { 0, 0 };
  SimulationMeshENuMaterial material(1000.0, 0.4);
  const SimulationMeshMaterial *materials[] = { &material };
  return std::make_shared<SimulationMesh>(5, kRestPositions, 2, 4, elements, materialIndices, 1, materials, SimulationMeshType::TET);
}

ES::VXd restPositions()
{
  return Eigen::Map<const ES::VXd>(kRestPositions, 15);
}

ES::VXd displacement()
{
  ES::VXd u(15);
  u << 0.02, -0.01, 0.03, 0.15, 0.04, -0.02, -0.03, 0.1, 0.05, 0.01, -0.06, -0.08, 0.07, 0.02, 0.12;
  return u;
}

ES::VXd evalFunc(const TetVolumeConstraintFunctions &c, const ES::VXd &x)
{
  ES::VXd g(2);
  c.func(x, g);
  return g;
}

ES::MXd evalJacobian(const TetVolumeConstraintFunctions &c, const ES::VXd &x)
{
  ES::SpMatD J;
  c.createJacobian(J);
  c.jacobian(x, J);
  return ES::MXd(J);
}

ES::MXd evalHessian(const TetVolumeConstraintFunctions &c, const ES::VXd &x, const ES::VXd &lambda)
{
  ES::SpMatD H;
  c.createHessian(H);
  c.hessian(x, lambda, H);
  return ES::MXd(H);
}

// det(F) is cubic in x, so central differences are exact up to rounding.
void expectDerivativesMatchFiniteDifferences(const TetVolumeConstraintFunctions &c, const ES::VXd &x)
{
  const ES::VXd lambda = (ES::VXd(2) << 0.7, -1.3).finished();
  const ES::MXd J = evalJacobian(c, x);
  const ES::MXd H = evalHessian(c, x, lambda);
  ASSERT_GT(J.norm(), 0);
  ASSERT_GT(H.norm(), 0);
  constexpr double h = 1e-5;
  for (int i = 0; i < 15; i++) {
    ES::VXd xp = x, xm = x;
    xp[i] += h;
    xm[i] -= h;
    EXPECT_LT((J.col(i) - (evalFunc(c, xp) - evalFunc(c, xm)) / (2 * h)).norm(), 1e-8) << "dof " << i;
    const ES::VXd lambdaJ = ((evalJacobian(c, xp) - evalJacobian(c, xm)).transpose() * lambda) / (2 * h);
    EXPECT_LT((H.col(i) - lambdaJ).norm(), 1e-8) << "dof " << i;
  }
}
}  // namespace

TEST(TetVolumeConstraintGTest, WithoutRestPositionsTheInputIsThePosition)
{
  const auto mesh = makeTwoTetMesh();
  // Construct over garbage so that an uninitialized member cannot pass as null.
  alignas(TetVolumeConstraintFunctions) unsigned char storage[sizeof(TetVolumeConstraintFunctions)];
  std::memset(storage, 0xAB, sizeof(storage));
  auto *c = new (storage) TetVolumeConstraintFunctions(mesh.get(), 15);

  const ES::VXd x = restPositions() + displacement();
  ES::VXd expected(2);
  const int tets[2][4] = { { 0, 1, 2, 3 }, { 1, 3, 2, 4 } };
  for (int e = 0; e < 2; e++) {
    ES::M3d Dm, Ds;
    for (int j = 0; j < 3; j++) {
      Dm.col(j) = restPositions().segment<3>(tets[e][j + 1] * 3) - restPositions().segment<3>(tets[e][0] * 3);
      Ds.col(j) = x.segment<3>(tets[e][j + 1] * 3) - x.segment<3>(tets[e][0] * 3);
    }
    expected[e] = Ds.determinant() / Dm.determinant();
  }
  EXPECT_LT((evalFunc(*c, restPositions()) - ES::VXd::Ones(2)).norm(), 1e-12);
  EXPECT_LT((evalFunc(*c, x) - expected).norm(), 1e-12);
  expectDerivativesMatchFiniteDifferences(*c, x);

  c->~TetVolumeConstraintFunctions();
}

TEST(TetVolumeConstraintGTest, RestPositionsMakeTheInputADisplacement)
{
  const auto mesh = makeTwoTetMesh();
  const ES::VXd rest = restPositions();
  const TetVolumeConstraintFunctions positions(mesh.get(), 15);
  const TetVolumeConstraintFunctions displacements(mesh.get(), 15, &rest);

  const ES::VXd u = displacement();
  EXPECT_LT((evalFunc(displacements, ES::VXd::Zero(15)) - ES::VXd::Ones(2)).norm(), 1e-12);
  EXPECT_LT((evalFunc(displacements, u) - evalFunc(positions, rest + u)).norm(), 1e-12);
  expectDerivativesMatchFiniteDifferences(displacements, u);
}

TEST(TetVolumeConstraintGTest, GivenDmInvDefinesTheDeformationGradient)
{
  const auto mesh = makeTwoTetMesh();
  const TetVolumeConstraintFunctions fromMesh(mesh.get(), 15);

  // The mesh's own DmInv reproduces the default constraint.
  ES::M3Xd DmInv(3, 6);
  const int tets[2][4] = { { 0, 1, 2, 3 }, { 1, 3, 2, 4 } };
  for (int e = 0; e < 2; e++) {
    ES::M3d Dm;
    for (int j = 0; j < 3; j++)
      Dm.col(j) = restPositions().segment<3>(tets[e][j + 1] * 3) - restPositions().segment<3>(tets[e][0] * 3);
    DmInv.block<3, 3>(0, e * 3) = Dm.inverse();
  }
  const TetVolumeConstraintFunctions given(mesh.get(), 15, nullptr, &DmInv);

  const ES::VXd x = restPositions() + displacement();
  const ES::VXd lambda = (ES::VXd(2) << 0.7, -1.3).finished();
  EXPECT_LT((evalFunc(given, x) - evalFunc(fromMesh, x)).norm(), 1e-12);
  EXPECT_LT((evalJacobian(given, x) - evalJacobian(fromMesh, x)).norm(), 1e-12);
  EXPECT_LT((evalHessian(given, x, lambda) - evalHessian(fromMesh, x, lambda)).norm(), 1e-12);

  // A scaled rest shape scales det(F) and all of its derivatives.
  TetVolumeConstraintFunctions scaled(mesh.get(), 15);
  scaled.setDmInv(DmInv * 0.5);
  EXPECT_LT((evalFunc(scaled, x) - evalFunc(fromMesh, x) / 8).norm(), 1e-12);
  EXPECT_LT((evalJacobian(scaled, x) - evalJacobian(fromMesh, x) / 8).norm(), 1e-12);
  EXPECT_LT((evalHessian(scaled, x, lambda) - evalHessian(fromMesh, x, lambda) / 8).norm(), 1e-12);
  expectDerivativesMatchFiniteDifferences(given, x);

  EXPECT_THROW(scaled.setDmInv(ES::M3Xd::Identity(3, 3)), std::invalid_argument);
}
