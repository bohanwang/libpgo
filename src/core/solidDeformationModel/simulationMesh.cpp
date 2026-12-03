/*
author: Bohan Wang
copyright to USC,MIT,NUS
*/

#include "simulationMesh.h"

#include "tetMesh.h"
#include "cubicMesh.h"
#include "triMeshGeo.h"
#include "volumetricMeshENuMaterial.h"
#include "pgoLogging.h"
#include "EigenSupport.h"
#include "triMeshNeighbor.h"

#include <vector>
#include <cstring>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace pgo
{
namespace ES = EigenSupport;

namespace SolidDeformationModel
{
class SimulationMeshImpl
{
public:
  SimulationMeshImpl(int numVertices, const double *vertexPositions,
    int numElements, int numElementVertices, const int *elementVertexIndices,
    const int *elementMaterialIndices, int numMaterials, const SimulationMeshMaterial *const *materials,
    SimulationMeshType meshType);

  std::vector<ES::V3d> vertices;
  std::vector<std::vector<int>> elements;
  std::vector<std::vector<ES::V2d>> elementUVs;
  std::vector<std::vector<int>> elementMaterialID;
  std::vector<SimulationMeshMaterial *> materials;

  SimulationMeshType meshType;
};

namespace
{
// Shell element stencils: each triangle's three vertices, then for each edge
// (j, j + 1) the vertex opposite it in the neighboring triangle, or -1 on a
// boundary. Triangles are matched by undirected edges, so inconsistently
// oriented faces are accepted. When more than two triangles share an edge,
// each triangle takes the neighbor that continues it most flatly in the rest
// shape. Manifold, consistently oriented meshes get the same stencils as
// Mesh::TriMeshNeighbor.
std::vector<int> shellStencils(const Mesh::TriMeshGeo &mesh)
{
  const int numTriangles = mesh.numTriangles();
  auto key = [](int a, int b) {
    return (static_cast<unsigned long long>(std::min(a, b)) << 32) | static_cast<unsigned int>(std::max(a, b));
  };
  std::unordered_map<unsigned long long, std::vector<int>> edgeTriangles;
  edgeTriangles.reserve(static_cast<std::size_t>(3 * numTriangles));
  for (int t = 0; t < numTriangles; t++) {
    const Vec3i tri = mesh.tri(t);
    if (tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0])
      throw std::invalid_argument("Shell triangle " + std::to_string(t) + " repeats a vertex.");
    for (int j = 0; j < 3; j++)
      edgeTriangles[key(tri[j], tri[(j + 1) % 3])].push_back(t);
  }

  std::vector<int> stencils;
  stencils.reserve(static_cast<std::size_t>(6 * numTriangles));
  for (int t = 0; t < numTriangles; t++) {
    const Vec3i tri = mesh.tri(t);
    for (int j = 0; j < 3; j++)
      stencils.push_back(tri[j]);

    for (int j = 0; j < 3; j++) {
      const int e0 = tri[j], e1 = tri[(j + 1) % 3];
      const std::vector<int> &shared = edgeTriangles[key(e0, e1)];
      // Pick the candidate whose direction away from the edge is closest to
      // the reverse of this triangle's (the flattest dihedral).
      const ES::V3d a = mesh.pos(e0), b = mesh.pos(e1), axis = (b - a).normalized();
      auto away = [&](int vertex) {
        const ES::V3d d = mesh.pos(vertex) - a;
        const ES::V3d perpendicular = d - d.dot(axis) * axis;
        const double length = perpendicular.norm();
        return length > 0 ? ES::V3d(perpendicular / length) : ES::V3d(0, 0, 0);
      };
      const ES::V3d own = away(tri[(j + 2) % 3]);
      int best = -1;
      double bestCosine = 2.0;
      for (int other : shared) {
        if (other == t)
          continue;
        const int opposite = Mesh::getTriangleVertexOppositeEdge(mesh.tri(other), e0, e1);
        const double cosine = own.dot(away(opposite));
        if (best < 0 || cosine < bestCosine) {
          best = opposite;
          bestCosine = cosine;
        }
      }
      stencils.push_back(best);
    }
  }
  return stencils;
}
}  // namespace

}  // namespace SolidDeformationModel
}  // namespace pgo

using namespace pgo::SolidDeformationModel;

SimulationMesh::SimulationMesh(int numVertices, const double *vertexPositions,
  int numElements, int numElementVertices, const int *elementVertexIndices,
  const int *elementMaterialIndices, int numMaterials, const SimulationMeshMaterial *const *materials,
  SimulationMeshType meshType)
{
  impl = new SimulationMeshImpl(numVertices, vertexPositions, numElements, numElementVertices, elementVertexIndices,
    elementMaterialIndices, numMaterials, materials, meshType);
}

SimulationMesh::~SimulationMesh()
{
  delete impl;
}

int SimulationMesh::getNumElements() const
{
  return (int)impl->elements.size();
}

int SimulationMesh::getNumElementVertices() const
{
  return (int)impl->elements[0].size();
}

int SimulationMesh::getNumVertices() const
{
  return (int)impl->vertices.size();
}

int SimulationMesh::getVertexIndex(int ele, int j) const
{
  return impl->elements[ele][j];
}

const int *SimulationMesh::getVertexIndices(int ele) const
{
  return impl->elements[ele].data();
}

void SimulationMesh::getVertex(int ele, int j, double pos[3]) const
{
  (ES::Mp<ES::V3d>(pos)) = impl->vertices[impl->elements[ele][j]];
}

void SimulationMesh::getVertex(int vi, double pos[3]) const
{
  (ES::Mp<ES::V3d>(pos)) = impl->vertices[vi];
}

SimulationMeshType SimulationMesh::getElementType() const
{
  return impl->meshType;
}

const SimulationMeshMaterial *SimulationMesh::getElementMaterial(int ele, int j) const
{
  PGO_ALOG(j >= 0 && j < getElementNumMaterials(ele));
  return impl->materials[impl->elementMaterialID[ele][j]];
}

SimulationMeshMaterial *SimulationMesh::getElementMaterial(int ele, int j)
{
  PGO_ALOG(j >= 0 && j < getElementNumMaterials(ele));
  return impl->materials[impl->elementMaterialID[ele][j]];
}

int SimulationMesh::getElementNumMaterials(int ele) const
{
  return (int)impl->elementMaterialID[ele].size();
}

void SimulationMesh::assignElementUVs(const double *uvs)
{
  impl->elementUVs.assign(impl->elements.size(), std::vector<Vec2d>(getNumElementVertices()));
  for (size_t ei = 0; ei < impl->elements.size(); ei++) {
    for (int j = 0; j < getNumElementVertices(); j++) {
      const double *uv = uvs + ei * getNumElementVertices() * 2 + j * 2;
      impl->elementUVs[ei][j] = Vec2d(uv[0], uv[1]);
    }
  }
}

bool SimulationMesh::hasElementUV() const
{
  return impl->elementUVs.size() != 0;
}

void SimulationMesh::getElementUV(int ele, int j, double uv[2]) const
{
  uv[0] = impl->elementUVs[ele][j][0];
  uv[1] = impl->elementUVs[ele][j][1];
}

void SimulationMesh::setMaterial(int matID, const SimulationMeshMaterial *mat)
{
  if (matID >= 0 && matID < (int)impl->materials.size()) {
    delete impl->materials[matID];
    impl->materials[matID] = mat->clone();
  }
  else {
    for (int mi = 0; mi < (int)impl->materials.size(); mi++) {
      delete impl->materials[mi];
      impl->materials[mi] = mat->clone();
    }
  }
}

void SimulationMesh::appendMaterialToAllElements(const SimulationMeshMaterial *mat)
{
  const int newMaterialID = (int)impl->materials.size();
  impl->materials.push_back(mat->clone());
  for (auto &elementMaterialIDs : impl->elementMaterialID) {
    elementMaterialIDs.push_back(newMaterialID);
  }
}

SimulationMeshImpl::SimulationMeshImpl(int numVertices, const double *vertexPositions,
  int numElements, int numElementVertices, const int *elementVertexIndices,
  const int *elementMaterialIndices, int numMaterials, const SimulationMeshMaterial *const *mats,
  SimulationMeshType mt)
{
  vertices.assign(numVertices, ES::V3d::Zero());
  for (int vi = 0; vi < numVertices; vi++) {
    vertices[vi] = asVec3d(vertexPositions + vi * 3);
  }

  elements.assign(numElements, std::vector<int>(numElementVertices, 0));
  for (int ei = 0; ei < numElements; ei++) {
    memcpy(elements[ei].data(), elementVertexIndices + ei * numElementVertices, sizeof(int) * numElementVertices);
  }

  elementMaterialID.assign(numElements, std::vector<int>(1, 0));
  for (int ei = 0; ei < numElements; ei++) {
    elementMaterialID[ei][0] = elementMaterialIndices[ei];
  }

  materials.assign(numMaterials, nullptr);
  for (int mi = 0; mi < numMaterials; mi++) {
    materials[mi] = mats[mi]->clone();
  }

  meshType = mt;
}

SimulationMesh *pgo::SolidDeformationModel::loadTetMesh(const VolumetricMeshes::TetMesh *tetMesh)
{
  std::vector<double> vtx;
  for (int vi = 0; vi < tetMesh->getNumVertices(); vi++) {
    Vec3d p = tetMesh->getVertex(vi);
    vtx.push_back(p[0]);
    vtx.push_back(p[1]);
    vtx.push_back(p[2]);
  }

  std::vector<int> elementVertices;
  std::vector<SimulationMeshMaterial *> materials;
  std::vector<int> elementMaterialIndices;

  for (int ei = 0; ei < tetMesh->getNumElements(); ei++) {
    elementVertices.push_back(tetMesh->getVertexIndex(ei, 0));
    elementVertices.push_back(tetMesh->getVertexIndex(ei, 1));
    elementVertices.push_back(tetMesh->getVertexIndex(ei, 2));
    elementVertices.push_back(tetMesh->getVertexIndex(ei, 3));

    const VolumetricMeshes::VolumetricMesh::ENuMaterial *mat = downcastENuMaterial(tetMesh->getElementMaterial(ei));
    SimulationMeshENuMaterial *mat1 = new SimulationMeshENuMaterial(mat->getE(), mat->getNu());

    materials.push_back(mat1);
    elementMaterialIndices.push_back(ei);
  }

  SimulationMesh *mesh = new SimulationMesh(tetMesh->getNumVertices(), vtx.data(),
    tetMesh->getNumElements(), 4, elementVertices.data(),
    elementMaterialIndices.data(), tetMesh->getNumElements(), materials.data(), SimulationMeshType::TET);

  for (auto ptr : materials)
    delete ptr;

  return mesh;
}

SimulationMesh *pgo::SolidDeformationModel::loadCubicMesh(const VolumetricMeshes::CubicMesh *cubicMesh)
{
  std::vector<double> vtx;
  for (int vi = 0; vi < cubicMesh->getNumVertices(); vi++) {
    Vec3d p = cubicMesh->getVertex(vi);
    vtx.push_back(p[0]);
    vtx.push_back(p[1]);
    vtx.push_back(p[2]);
  }

  std::vector<int> elementVertices;
  std::vector<SimulationMeshMaterial *> materials;
  std::vector<int> elementMaterialIndices;

  for (int ei = 0; ei < cubicMesh->getNumElements(); ei++) {
    for (int j = 0; j < 8; j++) {
      elementVertices.push_back(cubicMesh->getVertexIndex(ei, j));
    }

    const VolumetricMeshes::VolumetricMesh::ENuMaterial *mat = downcastENuMaterial(cubicMesh->getElementMaterial(ei));
    SimulationMeshENuMaterial *mat1 = new SimulationMeshENuMaterial(mat->getE(), mat->getNu());

    materials.push_back(mat1);
    elementMaterialIndices.push_back(ei);
  }

  SimulationMesh *mesh = new SimulationMesh(cubicMesh->getNumVertices(), vtx.data(),
    cubicMesh->getNumElements(), 8, elementVertices.data(),
    elementMaterialIndices.data(), cubicMesh->getNumElements(), materials.data(), SimulationMeshType::CUBIC);

  for (auto ptr : materials)
    delete ptr;

  return mesh;
}

SimulationMesh *pgo::SolidDeformationModel::loadShellMesh(const Mesh::TriMeshGeo &triMeshGeo, const SimulationMeshMaterial *mat)
{
  std::vector<double> vertices;
  for (int i = 0; i < triMeshGeo.numVertices(); i++) {
    vertices.push_back(triMeshGeo.pos(i)[0]);
    vertices.push_back(triMeshGeo.pos(i)[1]);
    vertices.push_back(triMeshGeo.pos(i)[2]);
  }

  std::vector<int> elementVertexIndices = shellStencils(triMeshGeo);

  int numElements = (int)elementVertexIndices.size() / 6;
  std::vector<int> elementMaterialIndices(numElements, 0);

  SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
    numElements, 6, elementVertexIndices.data(),
    elementMaterialIndices.data(), 1, &mat, SimulationMeshType::SHELL);

  return mesh;
}

SimulationMesh *pgo::SolidDeformationModel::loadShellMesh(const Mesh::TriMeshGeo &triMeshGeo, const int *elementMaterialIndices_, const SimulationMeshMaterial *const *mat)
{
  std::vector<double> vertices;
  for (int i = 0; i < triMeshGeo.numVertices(); i++) {
    vertices.push_back(triMeshGeo.pos(i)[0]);
    vertices.push_back(triMeshGeo.pos(i)[1]);
    vertices.push_back(triMeshGeo.pos(i)[2]);
  }

  std::vector<int> elementVertexIndices = shellStencils(triMeshGeo);

  int numElements = (int)elementVertexIndices.size() / 6;
  std::vector<int> elementMaterialIndices(elementMaterialIndices_, elementMaterialIndices_ + numElements);

  // mat holds the materials the faces refer to, however many faces there are
  int numMaterials = 0;
  for (int ei = 0; ei < numElements; ei++) {
    if (elementMaterialIndices[ei] < 0)
      throw std::invalid_argument("Shell face " + std::to_string(ei) + " has a negative material index.");
    numMaterials = std::max(numMaterials, elementMaterialIndices[ei] + 1);
  }

  SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
    numElements, 6, elementVertexIndices.data(),
    elementMaterialIndices.data(), numMaterials, mat, SimulationMeshType::SHELL);

  return mesh;
}

SimulationMesh *pgo::SolidDeformationModel::loadTriMesh(const Mesh::TriMeshGeo &triMeshGeo, const SimulationMeshMaterial *mat, int toTriangle)
{
  if (toTriangle == 1) {
    std::vector<double> vertices(triMeshGeo.numVertices() * 3);
    std::vector<int> triangles(triMeshGeo.numTriangles() * 3);

    for (int i = 0; i < triMeshGeo.numVertices(); i++) {
      (ES::Mp<ES::V3d>(vertices.data() + i * 3)) = triMeshGeo.pos(i);
    }

    for (int i = 0; i < triMeshGeo.numTriangles(); i++) {
      (ES::Mp<ES::V3i>(triangles.data() + i * 3)) = triMeshGeo.tri(i);
    }

    std::vector<int> elementMaterialIndices(triMeshGeo.numTriangles(), 0);
    SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
      triMeshGeo.numTriangles(), 3, triangles.data(),
      elementMaterialIndices.data(), 1, &mat, SimulationMeshType::TRIANGLE);

    return mesh;
  }
  else {
    using EdgeIndex = std::pair<int, int>;
    std::map<EdgeIndex, std::array<int, 3>> edgeTriangles;

    for (int tri = 0; tri < triMeshGeo.numTriangles(); tri++) {
      for (int ei = 0; ei < 3; ei++) {
        int v0 = triMeshGeo.tri(tri)[ei];
        int v1 = triMeshGeo.tri(tri)[(ei + 1) % 3];

        if (v0 > v1)
          std::swap(v0, v1);

        EdgeIndex eidx(v0, v1);
        auto iter = edgeTriangles.find(eidx);
        // if it exist
        if (iter != edgeTriangles.end()) {
          PGO_ALOG(iter->second[2] < 2);

          iter->second[1] = tri;
          iter->second[2]++;
        }
        else {
          std::array<int, 3> idx = { tri, -1, 1 };
          edgeTriangles.emplace(eidx, idx);
        }
      }
    }

    std::vector<int> elementVertexIndices;

    for (const auto &pr : edgeTriangles) {
      int v0 = pr.first.first;
      int v1 = pr.first.second;

      // if the edge is not shared by two triangles, we skip
      if (pr.second[2] < 2)
        continue;

      // find v0 in the first triangle
      int vidx = 0;
      for (; vidx < 3; vidx++) {
        if (triMeshGeo.tri(pr.second[0])[vidx] == v0)
          break;
      }
      PGO_ALOG(vidx < 3);

      int vidxNext = (vidx + 1) % 3;
      int v2 = -1, v3 = -1;

      // v2 belongs to tri0
      if (triMeshGeo.tri(pr.second[0])[vidxNext] == v1) {
        v2 = triMeshGeo.tri(pr.second[0])[(vidxNext + 1) % 3];
        // find the index for v3
        uint64_t vAll = (uint64_t)triMeshGeo.tri(pr.second[1])[0] ^ (uint64_t)triMeshGeo.tri(pr.second[1])[1] ^ (uint64_t)triMeshGeo.tri(pr.second[1])[2];
        v3 = (int)(vAll ^ (uint64_t)v0 ^ (uint64_t)v1);
      }
      else {
        vidxNext = 0;
        for (; vidxNext < 3; vidxNext++) {
          if (triMeshGeo.tri(pr.second[1])[vidxNext] == v1)
            break;
        }
        PGO_ALOG(vidxNext < 3);

        v2 = triMeshGeo.tri(pr.second[1])[(vidxNext + 1) % 3];
        // find the index for v3
        uint64_t vAll = (uint64_t)triMeshGeo.tri(pr.second[0])[0] ^ (uint64_t)triMeshGeo.tri(pr.second[0])[1] ^ (uint64_t)triMeshGeo.tri(pr.second[0])[2];
        v3 = (int)(vAll ^ (uint64_t)v0 ^ (uint64_t)v1);
      }
      PGO_ALOG(v2 >= 0 && v3 >= 0);

      std::array<int, 4> quad = { v2, v0, v1, v3 };

      // LGI << fmt::format("{},{},{},{}->{},{},{}={},{},{}", v0, v1, v2, v3,
      //   surface.tri(pr.second[0])[0], surface.tri(pr.second[0])[1], surface.tri(pr.second[0])[2],
      //   surface.tri(pr.second[1])[0], surface.tri(pr.second[1])[1], surface.tri(pr.second[1])[2]);
      for (int vi = 0; vi < 4; vi++)
        elementVertexIndices.emplace_back(quad[vi]);
    }

    int nEdges = (int)elementVertexIndices.size() / 4;
    std::vector<int> elementMaterialIndices(nEdges, 0);

    std::vector<double> vertices;
    for (int vi = 0; vi < triMeshGeo.numVertices(); vi++) {
      vertices.push_back(triMeshGeo.pos(vi)[0]);
      vertices.push_back(triMeshGeo.pos(vi)[1]);
      vertices.push_back(triMeshGeo.pos(vi)[2]);
    }

    SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
      nEdges, 4, elementVertexIndices.data(),
      elementMaterialIndices.data(), 1, &mat,
      SimulationMeshType::EDGE_QUAD);

    return mesh;
  }
}

SimulationMesh *pgo::SolidDeformationModel::loadTriMesh(const Mesh::TriMeshGeo &triMeshGeo, int numMaterials, const SimulationMeshMaterial *const *const mat, const int *materialIndices, int toTriangle)
{
  if (toTriangle == 1) {
    std::vector<double> vertices(triMeshGeo.numVertices() * 3);
    std::vector<int> triangles(triMeshGeo.numTriangles() * 3);

    for (int i = 0; i < triMeshGeo.numVertices(); i++) {
      (ES::Mp<ES::V3d>(vertices.data() + i * 3)) = triMeshGeo.pos(i);
    }

    for (int i = 0; i < triMeshGeo.numTriangles(); i++) {
      (ES::Mp<ES::V3i>(triangles.data() + i * 3)) = triMeshGeo.tri(i);
    }

    std::vector<int> elementMaterialIndices(materialIndices, materialIndices + triMeshGeo.numTriangles());
    SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
      triMeshGeo.numTriangles(), 3, triangles.data(), elementMaterialIndices.data(),
      numMaterials, mat, SimulationMeshType::TRIANGLE);

    return mesh;
  }
  else {
    using EdgeIndex = std::pair<int, int>;
    std::map<EdgeIndex, std::array<int, 3>> edgeTriangles;

    for (int tri = 0; tri < triMeshGeo.numTriangles(); tri++) {
      for (int ei = 0; ei < 3; ei++) {
        int v0 = triMeshGeo.tri(tri)[ei];
        int v1 = triMeshGeo.tri(tri)[(ei + 1) % 3];

        if (v0 > v1)
          std::swap(v0, v1);

        EdgeIndex eidx(v0, v1);
        auto iter = edgeTriangles.find(eidx);
        // if it exist
        if (iter != edgeTriangles.end()) {
          PGO_ALOG(iter->second[2] < 2);

          iter->second[1] = tri;
          iter->second[2]++;
        }
        else {
          std::array<int, 3> idx = { tri, -1, 1 };
          edgeTriangles.emplace(eidx, idx);
        }
      }
    }

    std::vector<int> elementVertexIndices;
    std::vector<std::pair<int, int>> elementTriangles;

    for (const auto &pr : edgeTriangles) {
      int v0 = pr.first.first;
      int v1 = pr.first.second;

      // if the edge is not shared by two triangles, we skip
      if (pr.second[2] < 2)
        continue;

      // find v0 in the first triangle
      int vidx = 0;
      for (; vidx < 3; vidx++) {
        if (triMeshGeo.tri(pr.second[0])[vidx] == v0)
          break;
      }
      PGO_ALOG(vidx < 3);

      int vidxNext = (vidx + 1) % 3;
      int v2 = -1, v3 = -1;

      // v2 belongs to tri0
      if (triMeshGeo.tri(pr.second[0])[vidxNext] == v1) {
        v2 = triMeshGeo.tri(pr.second[0])[(vidxNext + 1) % 3];
        // find the index for v3
        uint64_t vAll = (uint64_t)triMeshGeo.tri(pr.second[1])[0] ^ (uint64_t)triMeshGeo.tri(pr.second[1])[1] ^ (uint64_t)triMeshGeo.tri(pr.second[1])[2];
        v3 = (int)(vAll ^ (uint64_t)v0 ^ (uint64_t)v1);
      }
      else {
        vidxNext = 0;
        for (; vidxNext < 3; vidxNext++) {
          if (triMeshGeo.tri(pr.second[1])[vidxNext] == v1)
            break;
        }
        PGO_ALOG(vidxNext < 3);

        v2 = triMeshGeo.tri(pr.second[1])[(vidxNext + 1) % 3];
        // find the index for v3
        uint64_t vAll = (uint64_t)triMeshGeo.tri(pr.second[0])[0] ^ (uint64_t)triMeshGeo.tri(pr.second[0])[1] ^ (uint64_t)triMeshGeo.tri(pr.second[0])[2];
        v3 = (int)(vAll ^ (uint64_t)v0 ^ (uint64_t)v1);
      }
      PGO_ALOG(v2 >= 0 && v3 >= 0);

      std::array<int, 4> quad = { v2, v0, v1, v3 };

      // LGI << fmt::format("{},{},{},{}->{},{},{}={},{},{}", v0, v1, v2, v3,
      //   surface.tri(pr.second[0])[0], surface.tri(pr.second[0])[1], surface.tri(pr.second[0])[2],
      //   surface.tri(pr.second[1])[0], surface.tri(pr.second[1])[1], surface.tri(pr.second[1])[2]);
      for (int vi = 0; vi < 4; vi++)
        elementVertexIndices.emplace_back(quad[vi]);

      elementTriangles.emplace_back(pr.second[0], pr.second[1]);
    }

    int nEdges = (int)elementVertexIndices.size() / 4;
    std::vector<double> vertices;
    for (int vi = 0; vi < triMeshGeo.numVertices(); vi++) {
      vertices.push_back(triMeshGeo.pos(vi)[0]);
      vertices.push_back(triMeshGeo.pos(vi)[1]);
      vertices.push_back(triMeshGeo.pos(vi)[2]);
    }

    std::vector<SimulationMeshMaterial *> materials(nEdges, nullptr);

    for (int edgei = 0; edgei < nEdges; edgei++) {
      int triIdx[2] = { elementTriangles[edgei].first, elementTriangles[edgei].second };
      double E = 0, nu = 0, h = 0;
      for (int trii = 0; trii < 2; trii++) {
        const SimulationMeshENuhMaterial *m = dynamic_cast<const SimulationMeshENuhMaterial *>(mat[materialIndices[triIdx[trii]]]);
        E += m->getE();
        nu += m->getNu();
        h += m->geth();
      }

      E *= 0.5;
      nu *= 0.5;
      h *= 0.5;

      materials[edgei] = new SimulationMeshENuhMaterial(E, nu, h);
    }
    std::vector<int> elementMaterialIndices(nEdges, 0);
    std::iota(elementMaterialIndices.begin(), elementMaterialIndices.end(), 0);

    SimulationMesh *mesh = new SimulationMesh(triMeshGeo.numVertices(), vertices.data(),
      nEdges, 4, elementVertexIndices.data(), elementMaterialIndices.data(),
      (int)materials.size(), materials.data(), SimulationMeshType::EDGE_QUAD);

    for (auto ptr : materials)
      delete ptr;

    return mesh;
  }
}

void pgo::SolidDeformationModel::computeTriangleUV(SimulationMesh *mesh, double scaleFactor)
{
  PGO_ALOG(mesh->getElementType() == SimulationMeshType::TRIANGLE);

  std::vector<double> uvs(mesh->getNumElements() * 3 * 2);
  for (int trii = 0; trii < mesh->getNumElements(); trii++) {
    ES::V3d restX[3];
    for (int j = 0; j < 3; j++) {
      mesh->getVertex(trii, j, restX[j].data());
    }

    ES::V2d restUV[3];

    ES::V3d edge0 = restX[1] - restX[0];
    ES::V3d edge1 = restX[2] - restX[0];

    restUV[0] = ES::V2d(0, 0);
    restUV[1] = ES::V2d(edge0.norm(), 0);

    ES::V3d norm0 = edge0.normalized();
    restUV[2](0) = edge1.dot(norm0);
    restUV[2](1) = sqrt(edge1.squaredNorm() - restUV[2](0) * restUV[2](0));

    for (int j = 0; j < 3; j++) {
      restUV[j] *= scaleFactor;
    }

    for (int j = 0; j < 3; j++) {
      uvs[trii * 3 * 2 + j * 2] = restUV[j][0];
      uvs[trii * 3 * 2 + j * 2 + 1] = restUV[j][1];
    }
  }
  mesh->assignElementUVs(uvs.data());
}
