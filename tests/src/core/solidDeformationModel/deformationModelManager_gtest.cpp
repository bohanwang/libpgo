#include <gtest/gtest.h>

#include "EigenSupport.h"
#include "deformationModelManager.h"
#include "pgoLogging.h"
#include "simulationMesh.h"
#include "triMeshGeo.h"

#include <cmath>
#include <memory>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::DeformationModelElasticMaterial;
using pgo::SolidDeformationModel::DeformationModelManager;
using pgo::SolidDeformationModel::DeformationModelPlasticMaterial;
using pgo::SolidDeformationModel::SimulationMesh;
using pgo::SolidDeformationModel::SimulationMeshENuMaterial;
using pgo::SolidDeformationModel::SimulationMeshMaterial;
using pgo::SolidDeformationModel::SimulationMeshType;

// Two tets sharing the face (1, 2, 3). With six vertices, vertex 5 is used
// by no element.
std::shared_ptr<SimulationMesh> makeTwoTetMesh(int numVertices = 5)
{
  const double vertices[] = {
    0, 0, 0,
    1, 0, 0,
    0, 1, 0,
    0, 0, 1,
    1, 1, 1,
    3, 3, 3,
  };
  const int elements[] = { 0, 1, 2, 3, 1, 2, 3, 4 };
  const int materialIndices[] = { 0, 0 };
  SimulationMeshENuMaterial material(1000.0, 0.4);
  const SimulationMeshMaterial *materials[] = { &material };
  return std::make_shared<SimulationMesh>(numVertices, vertices, 2, 4, elements, materialIndices, 1, materials, SimulationMeshType::TET);
}

ES::M3d elementAligned(const DeformationModelManager &dmm, int ele)
{
  ES::M3d R;
  dmm.getElementAlignedMatrix(ele, R.data());
  return R;
}

ES::M3d vertexAligned(const DeformationModelManager &dmm, int vtx)
{
  ES::M3d R;
  dmm.getVertexAlignedMatrix(vtx, R.data());
  return R;
}

// A fiber frame is a rotation whose first row is the fiber direction.
void expectFiberFrame(const ES::M3d &R, const ES::V3d &fiber, const char *what, int id)
{
  EXPECT_TRUE(R.allFinite()) << what << ' ' << id << '\n'
                             << R;
  EXPECT_LT((R * R.transpose() - ES::M3d::Identity()).norm(), 1e-12) << what << ' ' << id << '\n'
                                                                   << R;
  EXPECT_NEAR(R.determinant(), 1.0, 1e-12) << what << ' ' << id;
  EXPECT_LT((ES::V3d(R.row(0).transpose()) - fiber.normalized()).norm(), 1e-12) << what << ' ' << id << '\n'
                                                                                 << R;
}

std::vector<double> repeat(const ES::V3d &v, int n)
{
  std::vector<double> out;
  for (int i = 0; i < n; i++)
    out.insert(out.end(), v.data(), v.data() + 3);
  return out;
}
}  // namespace

TEST(DeformationModelManagerGTest, FibersAlongTheGuideDirectionGetFramesWithoutHanging)
{
  pgo::Logging::init();
  // Every element fiber is parallel to the internal guide vector (0, 0, 1),
  // so no element can seed the frame propagation from its neighbors.
  const auto mesh = makeTwoTetMesh();
  const ES::V3d fiber(0, 0, 2);
  const std::vector<double> elementFibers = repeat(fiber, 2), vertexFibers = repeat(fiber, 5);

  DeformationModelManager dmm;
  dmm.setMesh(mesh.get(), elementFibers.data(), vertexFibers.data());
  dmm.init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF3, DeformationModelElasticMaterial::STABLE_NEO);

  for (int ele = 0; ele < 2; ele++)
    expectFiberFrame(elementAligned(dmm, ele), fiber, "element", ele);
  for (int vtx = 0; vtx < 5; vtx++)
    expectFiberFrame(vertexAligned(dmm, vtx), fiber, "vertex", vtx);
}

TEST(DeformationModelManagerGTest, VertexFramesFollowTheirElementFrames)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh();
  auto frames = [&](const ES::V3d &fiber, std::vector<ES::M3d> &elementFrames, std::vector<ES::M3d> &vertexFrames) {
    const std::vector<double> elementFibers = repeat(fiber, 2), vertexFibers = repeat(fiber, 5);
    DeformationModelManager dmm;
    dmm.setMesh(mesh.get(), elementFibers.data(), vertexFibers.data());
    dmm.init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF3, DeformationModelElasticMaterial::STABLE_NEO);
    elementFrames = { elementAligned(dmm, 0), elementAligned(dmm, 1) };
    vertexFrames.clear();
    for (int vtx = 0; vtx < 5; vtx++)
      vertexFrames.push_back(vertexAligned(dmm, vtx));
  };

  // For the first direction the second column of the element frame is minus
  // the fiber, so that column, unlike the element's Y axis, cannot orient the
  // vertex frames.
  for (const ES::V3d &fiber : { ES::V3d(0.5, -0.5, std::sqrt(0.5)), ES::V3d(1, 2, 3), ES::V3d(-1, 0, 0) }) {
    std::vector<ES::M3d> elementFrames, vertexFrames;
    frames(fiber, elementFrames, vertexFrames);
    for (int vtx = 0; vtx < 5; vtx++) {
      expectFiberFrame(vertexFrames[vtx], fiber, "vertex", vtx);
      // a vertex whose fiber is its first element's gets that element's frame
      EXPECT_LT((vertexFrames[vtx] - elementFrames[vtx == 4 ? 1 : 0]).norm(), 1e-12) << "vertex " << vtx;
    }

    // and the frames change continuously with the fiber direction
    std::vector<ES::M3d> elementFrames2, vertexFrames2;
    frames(fiber + ES::V3d(1e-12, 2e-12, 0), elementFrames2, vertexFrames2);
    for (int vtx = 0; vtx < 5; vtx++)
      EXPECT_LT((vertexFrames2[vtx] - vertexFrames[vtx]).norm(), 1e-9) << "vertex " << vtx;
  }
}

TEST(DeformationModelManagerGTest, VertexWithoutElementsGetsAFrame)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh(6);
  const ES::V3d fiber(1, 2, 3);
  const std::vector<double> elementFibers = repeat(fiber, 2), vertexFibers = repeat(fiber, 6);

  DeformationModelManager dmm;
  dmm.setMesh(mesh.get(), elementFibers.data(), vertexFibers.data());
  dmm.init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF6, DeformationModelElasticMaterial::STABLE_NEO);
  for (int vtx = 0; vtx < 6; vtx++)
    expectFiberFrame(vertexAligned(dmm, vtx), fiber, "vertex", vtx);
}

TEST(DeformationModelManagerGTest, ElementOrVertexFibersAloneAreEnough)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh(6);
  const ES::V3d fiber(1, 1, 0);
  const std::vector<double> elementFibers = repeat(fiber, 2), vertexFibers = repeat(fiber, 6);

  // Only element fibers: vertices have no preferred direction.
  {
    DeformationModelManager dmm;
    dmm.setMesh(mesh.get(), elementFibers.data(), nullptr);
    dmm.init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF3, DeformationModelElasticMaterial::STABLE_NEO);
    for (int ele = 0; ele < 2; ele++)
      expectFiberFrame(elementAligned(dmm, ele), fiber, "element", ele);
    for (int vtx = 0; vtx < 6; vtx++)
      EXPECT_EQ(vertexAligned(dmm, vtx), ES::M3d::Identity()) << "vertex " << vtx;
  }

  // Only vertex fibers: elements keep the default x axis.
  {
    DeformationModelManager dmm;
    dmm.setMesh(mesh.get(), nullptr, vertexFibers.data());
    dmm.init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF3, DeformationModelElasticMaterial::STABLE_NEO);
    for (int ele = 0; ele < 2; ele++)
      EXPECT_EQ(elementAligned(dmm, ele), ES::M3d::Identity()) << "element " << ele;
    for (int vtx = 0; vtx < 6; vtx++)
      expectFiberFrame(vertexAligned(dmm, vtx), fiber, "vertex", vtx);
  }
}

TEST(DeformationModelManagerGTest, AlignedMatrixAccessorsWorkWithoutFibersForEveryPlasticModel)
{
  pgo::Logging::init();
  const auto mesh = makeTwoTetMesh(6);
  // A rotation about z by 90 degrees.
  ES::M3d rotation;
  rotation << 0, -1, 0,
    1, 0, 0,
    0, 0, 1;

  for (auto plastic : { DeformationModelPlasticMaterial::VOLUMETRIC_DOF0, DeformationModelPlasticMaterial::VOLUMETRIC_DOF3,
         DeformationModelPlasticMaterial::VOLUMETRIC_DOF6 }) {
    SCOPED_TRACE(static_cast<int>(plastic));
    DeformationModelManager dmm;
    dmm.setMesh(mesh.get());
    dmm.init(plastic, DeformationModelElasticMaterial::STABLE_NEO);

    // Without fibers every element and vertex uses the world axes.
    for (int ele = 0; ele < 2; ele++)
      EXPECT_EQ(elementAligned(dmm, ele), ES::M3d::Identity());
    for (int vtx = 0; vtx < 6; vtx++)
      EXPECT_EQ(vertexAligned(dmm, vtx), ES::M3d::Identity());

    dmm.updateMeshRigidTransformation(rotation.data());
    const bool fiberAligned = plastic == DeformationModelPlasticMaterial::VOLUMETRIC_DOF3;
    EXPECT_EQ(elementAligned(dmm, 1), fiberAligned ? ES::M3d(rotation.transpose()) : ES::M3d::Identity());
    EXPECT_EQ(vertexAligned(dmm, 5), ES::M3d(rotation.transpose()));

    ES::M3d custom;
    custom << 0, 0, 1,
      0, 1, 0,
      -1, 0, 0;
    dmm.setElementAlignedMatrix(0, custom.data());
    EXPECT_EQ(elementAligned(dmm, 0), fiberAligned ? ES::M3d(custom * rotation.transpose()) : ES::M3d::Identity());
  }
}

TEST(DeformationModelManagerGTest, ShellFibersWithBoundaryEdgesGetFrames)
{
  // A shell element lists its three opposite vertices; at a boundary edge that
  // index is -1, which must not be looked up as a vertex.
  pgo::Logging::init();
  const std::vector<double> vertices = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0 };
  const std::vector<int> triangles = { 0, 1, 2, 1, 3, 2 };
  pgo::Mesh::TriMeshGeo surface(4, vertices.data(), 2, triangles.data());
  pgo::SolidDeformationModel::SimulationMeshENuhMaterial material(1000.0, 0.3, 1e-3);
  std::shared_ptr<SimulationMesh> mesh(pgo::SolidDeformationModel::loadShellMesh(surface, &material));
  // Each triangle has one neighbor across the shared edge (1, 2) and two boundary edges.
  int missing = 0;
  for (int k = 3; k < 6; k++)
    missing += mesh->getVertexIndex(0, k) < 0;
  ASSERT_EQ(missing, 2);

  const ES::V3d fiber(0, 0, 1);  // parallel to the guide vector, so frames propagate between neighbors
  const std::vector<double> elementFibers = repeat(fiber, 2), vertexFibers = repeat(fiber, 4);
  DeformationModelManager dmm;
  dmm.setMesh(mesh.get(), elementFibers.data(), vertexFibers.data());
  dmm.init(DeformationModelPlasticMaterial::SHELL_FF_DOF0, DeformationModelElasticMaterial::KOITER_STVK);
  for (int ele = 0; ele < 2; ele++)
    expectFiberFrame(elementAligned(dmm, ele), fiber, "element", ele);
  for (int vtx = 0; vtx < 4; vtx++)
    expectFiberFrame(vertexAligned(dmm, vtx), fiber, "vertex", vtx);
}
