#include <gtest/gtest.h>

#include "deformationModelAssembler.h"
#include "deformationModelManager.h"
#include "pgoLogging.h"
#include "simulationMesh.h"
#include "triMeshGeo.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace
{
namespace ES = pgo::EigenSupport;
namespace SDM = pgo::SolidDeformationModel;

// An asymmetric fan: every face has two interior edges and one true boundary.
// Relabeling the faces must not remove whichever stencils reference face zero.
constexpr std::array<double, 15> kRest = {
  0.0, 0.0, 0.0, 1.7, 0.0, 0.0, 1.4, 1.1, 0.0,
  -0.2, 0.9, 0.0, 0.4, 0.45, 0.0
};
constexpr int kFaces[4][3] = { { 0, 1, 4 }, { 1, 2, 4 }, { 2, 3, 4 }, { 3, 0, 4 } };
constexpr int kOpposite[4][3] = { { -1, 2, 3 }, { -1, 3, 0 }, { -1, 0, 1 }, { -1, 1, 2 } };
using FaceOrder = std::array<int, 4>;

std::shared_ptr<SDM::SimulationMesh> makeFan(const FaceOrder &order, bool perFaceMaterial)
{
  std::array<int, 12> faces;
  for (int i = 0; i < 4; ++i)
    std::copy_n(kFaces[order[i]], 3, faces.data() + 3 * i);
  pgo::Mesh::TriMeshGeo surface(5, kRest.data(), 4, faces.data());
  SDM::SimulationMeshENuhMaterial uniformMaterial(1000.0, 0.3, 0.02);
  if (!perFaceMaterial)
    return std::shared_ptr<SDM::SimulationMesh>(SDM::loadShellMesh(surface, &uniformMaterial));

  SDM::SimulationMeshENuhMaterial materials[] = {
    { 1000.0, 0.3, 0.02 }, { 1200.0, 0.3, 0.02 },
    { 1400.0, 0.3, 0.02 }, { 1600.0, 0.3, 0.02 }
  };
  const SDM::SimulationMeshMaterial *materialPointers[] = {
    &materials[0], &materials[1], &materials[2], &materials[3]
  };
  return std::shared_ptr<SDM::SimulationMesh>(SDM::loadShellMesh(surface, order.data(), materialPointers));
}

struct BendingEvaluation
{
  double energy;
  ES::VXd gradient;
  ES::MXd hessian;
};

BendingEvaluation evaluateBending(const FaceOrder &order, bool perFaceMaterial)
{
  auto mesh = makeFan(order, perFaceMaterial);
  auto manager = std::make_shared<SDM::DeformationModelManager>();
  manager->setMesh(mesh.get());
  manager->init(SDM::DeformationModelPlasticMaterial::SHELL_FF_DOF0,
    SDM::DeformationModelElasticMaterial::KOITER_STVK);
  SDM::DeformationModelAssembler assembler(manager, nullptr);

  ES::VXd x = ES::Mp<const ES::VXd>(kRest.data(), kRest.size());
  x[2] = -0.06;
  x[5] = 0.11;
  x[8] = 0.04;
  x[11] = -0.13;
  x[14] = 0.23;
  ES::VXd elasticParams(4 * 5);
  for (int i = 0; i < 4; ++i) {
    // Disable membrane energy so its larger scale cannot hide a missing hinge.
    const double bendingModulus = 1000.0 + (perFaceMaterial ? 200.0 * order[i] : 0.0);
    elasticParams.segment<5>(i * 5) << 0.0, 0.3, bendingModulus, 0.3, 0.02;
  }
  BendingEvaluation result;
  result.energy = assembler.computeEnergy(x.data(), nullptr, elasticParams.data());
  result.gradient = ES::VXd::Zero(x.size());
  assembler.computeGradient(x.data(), nullptr, elasticParams.data(), result.gradient.data());
  ES::SpMatD hessian = assembler.getHessianTemplate();
  assembler.computeHessian(x.data(), nullptr, elasticParams.data(), hessian);
  result.hessian = hessian;
  return result;
}

class ShellMeshTopologyGTest : public ::testing::TestWithParam<bool>
{};
}

TEST_P(ShellMeshTopologyGTest, ReciprocalInteriorStencilsSurviveFacePermutation)
{
  FaceOrder order = { 0, 1, 2, 3 };
  do {
    SCOPED_TRACE(::testing::PrintToString(order));
    auto mesh = makeFan(order, GetParam());
    ASSERT_EQ(mesh->getNumElements(), 4);
    ASSERT_EQ(mesh->getNumElementVertices(), 6);
    int interiorStencils = 0;
    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 3; ++j) {
        EXPECT_EQ(mesh->getVertexIndex(i, j), kFaces[order[i]][j]);
        EXPECT_EQ(mesh->getVertexIndex(i, j + 3), kOpposite[order[i]][j]);
        interiorStencils += mesh->getVertexIndex(i, j + 3) >= 0;
      }
      const auto *material = dynamic_cast<const SDM::SimulationMeshENuhMaterial *>(mesh->getElementMaterial(i, 0));
      ASSERT_NE(material, nullptr);
      EXPECT_DOUBLE_EQ(material->getE(), 1000.0 + (GetParam() ? 200.0 * order[i] : 0.0));
    }
    EXPECT_EQ(interiorStencils, 8);  // Four interior edges, represented from both sides.
  } while (std::next_permutation(order.begin(), order.end()));
}

TEST_P(ShellMeshTopologyGTest, BendingEnergyGradientAndHessianIgnoreFaceOrder)
{
  static const bool loggingInitialized = []() {
    pgo::Logging::init();
    return true;
  }();
  (void)loggingInitialized;
  FaceOrder order = { 0, 1, 2, 3 };
  const auto reference = evaluateBending(order, GetParam());
  ASSERT_TRUE(std::isfinite(reference.energy));
  ASSERT_GT(reference.energy, 1e-7);
  ASSERT_GT(reference.gradient.norm(), 1e-7);
  ASSERT_GT(reference.hessian.norm(), 1e-7);
  while (std::next_permutation(order.begin(), order.end())) {
    SCOPED_TRACE(::testing::PrintToString(order));
    const auto actual = evaluateBending(order, GetParam());
    EXPECT_NEAR(actual.energy, reference.energy, 1e-11 * reference.energy);
    EXPECT_LT((actual.gradient - reference.gradient).norm(), 1e-11 * reference.gradient.norm());
    EXPECT_LT((actual.hessian - reference.hessian).norm(), 1e-11 * reference.hessian.norm());
  }
}

INSTANTIATE_TEST_SUITE_P(LoaderOverloads, ShellMeshTopologyGTest, ::testing::Bool(),
  [](const ::testing::TestParamInfo<bool> &info) { return info.param ? "PerFaceMaterial" : "UniformMaterial"; });

// A panel of two triangles on the edge (0, 1) with a third triangle attached
// to that edge and hanging below it (a non-manifold seam). Each panel triangle
// keeps the other as its neighbor (the flattest continuation); the attached
// one takes the panel triangle on the far side of the hinge it folds about.
TEST(ShellMeshSeamGTest, EdgeSharedByThreeTrianglesPairsTheFlattestContinuations)
{
  const std::array<double, 15> rest = { 0, 0, 0, 1, 0, 0, 0.5, 0.8, 0, 0.5, -0.8, 0.05, 0.5, 0.3, -0.7 };
  const int faces[] = { 0, 1, 2, 1, 0, 3, 0, 1, 4 };
  pgo::Mesh::TriMeshGeo surface(5, rest.data(), 3, faces);
  SDM::SimulationMeshENuhMaterial material(1000.0, 0.3, 0.02);
  std::unique_ptr<SDM::SimulationMesh> mesh;
  ASSERT_NO_THROW(mesh.reset(SDM::loadShellMesh(surface, &material)));
  // Edge (0, 1) is the first edge of faces 0 and 2 and the first of face 1 (as 1, 0).
  EXPECT_EQ(mesh->getVertexIndex(0, 3), 3);  // panel: the other panel triangle
  EXPECT_EQ(mesh->getVertexIndex(1, 3), 2);
  EXPECT_EQ(mesh->getVertexIndex(2, 3), 3);  // attached triangle (opposite 4 hangs toward y > 0): continues past 3
  for (int e = 0; e < 3; ++e)
    for (int j = 4; j < 6; ++j)
      EXPECT_EQ(mesh->getVertexIndex(e, j), -1);
}

// Two triangles that disagree on orientation still share their edge.
TEST(ShellMeshSeamGTest, InconsistentOrientationKeepsTheNeighbor)
{
  const std::array<double, 12> rest = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0 };
  const int consistent[] = { 0, 1, 2, 1, 3, 2 };
  const int flipped[] = { 0, 1, 2, 2, 3, 1 };
  SDM::SimulationMeshENuhMaterial material(1000.0, 0.3, 0.02);
  pgo::Mesh::TriMeshGeo a(4, rest.data(), 2, consistent), b(4, rest.data(), 2, flipped);
  std::unique_ptr<SDM::SimulationMesh> meshA(SDM::loadShellMesh(a, &material)), meshB;
  ASSERT_NO_THROW(meshB.reset(SDM::loadShellMesh(b, &material)));
  EXPECT_EQ(meshA->getVertexIndex(0, 4), 3);  // edge (1, 2) of face 0
  EXPECT_EQ(meshB->getVertexIndex(0, 4), 3);
  EXPECT_EQ(meshA->getVertexIndex(1, 5), 0);  // edge (2, 1) of face 1
  EXPECT_EQ(meshB->getVertexIndex(1, 5), 0);  // edge (1, 2) of the flipped face
}

TEST(ShellMeshSeamGTest, RepeatedTriangleVertexIsRejected)
{
  const std::array<double, 9> rest = { 0, 0, 0, 1, 0, 0, 0, 1, 0 };
  const int faces[] = { 0, 1, 1 };
  pgo::Mesh::TriMeshGeo surface(3, rest.data(), 1, faces);
  SDM::SimulationMeshENuhMaterial material(1000.0, 0.3, 0.02);
  EXPECT_THROW(delete SDM::loadShellMesh(surface, &material), std::invalid_argument);
}

// The per-face overload takes one material index per face into the material
// array; the array holds as many materials as the indices reference, which
// need not be the number of faces.
TEST(ShellMeshMaterialGTest, PerFaceMaterialArrayIsSizedByTheIndicesNotTheFaces)
{
  const std::array<double, 15> rest = { 0, 0, 0, 1.7, 0, 0, 1.4, 1.1, 0, -0.2, 0.9, 0, 0.4, 0.45, 0 };
  const int faces[] = { 0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4 };
  SDM::SimulationMeshENuhMaterial soft(1000.0, 0.3, 0.02), hard(2000.0, 0.3, 0.02), stiff(3000.0, 0.3, 0.02);
  auto youngsModulus = [](const SDM::SimulationMesh &mesh, int element) {
    const auto *material = dynamic_cast<const SDM::SimulationMeshENuhMaterial *>(mesh.getElementMaterial(element, 0));
    return material ? material->getE() : -1.0;
  };

  // four faces, two materials: only materials[0] and [1] may be read (the
  // null entries stand for memory past the caller's array)
  {
    pgo::Mesh::TriMeshGeo surface(5, rest.data(), 4, faces);
    const SDM::SimulationMeshMaterial *materials[] = { &soft, &hard, nullptr, nullptr };
    const int faceMaterials[] = { 0, 1, 1, 0 };
    std::unique_ptr<SDM::SimulationMesh> mesh(SDM::loadShellMesh(surface, faceMaterials, materials));
    ASSERT_EQ(mesh->getNumElements(), 4);
    for (int e = 0; e < 4; ++e)
      EXPECT_DOUBLE_EQ(youngsModulus(*mesh, e), faceMaterials[e] == 0 ? 1000.0 : 2000.0) << e;
  }

  // two faces using material 2: all three materials must be copied
  {
    pgo::Mesh::TriMeshGeo surface(5, rest.data(), 2, faces);
    const SDM::SimulationMeshMaterial *materials[] = { &soft, &hard, &stiff };
    const int faceMaterials[] = { 0, 2 };
    std::unique_ptr<SDM::SimulationMesh> mesh(SDM::loadShellMesh(surface, faceMaterials, materials));
    ASSERT_EQ(mesh->getNumElements(), 2);
    EXPECT_DOUBLE_EQ(youngsModulus(*mesh, 0), 1000.0);
    EXPECT_DOUBLE_EQ(youngsModulus(*mesh, 1), 3000.0);
  }

  // a negative index refers to no material
  {
    pgo::Mesh::TriMeshGeo surface(5, rest.data(), 2, faces);
    const SDM::SimulationMeshMaterial *materials[] = { &soft };
    const int faceMaterials[] = { 0, -1 };
    EXPECT_THROW(delete SDM::loadShellMesh(surface, faceMaterials, materials), std::invalid_argument);
  }
}
