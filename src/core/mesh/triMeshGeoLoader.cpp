#include "triMeshGeo.h"

#include <tiny_obj_loader.h>

#include <cstdint>
#include <filesystem>
#include <iostream>
#include <vector>

namespace
{
bool parseObjFile(const std::string &filename, bool triangulate, tinyobj::ObjReader &reader)
{
  tinyobj::ObjReaderConfig reader_config;
  reader_config.mtl_search_path = std::filesystem::path(filename).parent_path().string();
  reader_config.triangulate = triangulate;

  if (!reader.ParseFromFile(filename, reader_config)) {
    if (!reader.Error().empty()) {
      std::cerr << "TinyObjReader: " << reader.Error() << std::endl;
    }

    return false;
  }

  return true;
}

// Checks that every face has at least three vertices and only references
// existing vertices. tinyobj only warns about out-of-range indices: it passes
// them through for triangles, and silently drops the affected parts of
// polygons when it triangulates them.
bool validateObjFaces(const std::string &filename, const tinyobj::ObjReader &reader, bool &hasPolygons)
{
  const size_t numVertices = reader.GetAttrib().vertices.size() / 3;
  hasPolygons = false;

  for (const tinyobj::shape_t &shape : reader.GetShapes()) {
    const std::string shapeName = shape.name.empty() ? std::string() : " of shape '" + shape.name + "'";
    size_t index_offset = 0;
    for (size_t f = 0; f < shape.mesh.num_face_vertices.size(); f++) {
      const size_t fv = size_t(shape.mesh.num_face_vertices[f]);
      if (fv < 3 || index_offset + fv > shape.mesh.indices.size()) {
        std::cerr << "Error: " << filename << ": face " << f + 1 << shapeName << " has " << fv
                  << " vertices; a face needs at least 3." << std::endl;
        return false;
      }
      hasPolygons = hasPolygons || fv > 3;

      for (size_t v = 0; v < fv; v++) {
        const int vertexIndex = shape.mesh.indices[index_offset + v].vertex_index;
        if (vertexIndex < 0 || size_t(vertexIndex) >= numVertices) {
          std::cerr << "Error: " << filename << ": face " << f + 1 << shapeName << " references vertex "
                    << int64_t(vertexIndex) + 1 << ", but the file has " << numVertices << " vertices (OBJ indices start at 1)." << std::endl;
          return false;
        }
      }
      index_offset += fv;
    }
  }

  return true;
}
}  // namespace

bool pgo::Mesh::TriMeshGeo::load(const std::string &filename)
{
  // Parse without triangulation first, so that every face can be validated
  // as written in the file; triangulate (in a second pass) only if needed.
  tinyobj::ObjReader rawReader;
  if (!parseObjFile(filename, false, rawReader)) {
    return false;
  }

  bool hasPolygons = false;
  if (!validateObjFaces(filename, rawReader, hasPolygons)) {
    return false;
  }

  tinyobj::ObjReader triangulatedReader;
  if (hasPolygons && !parseObjFile(filename, true, triangulatedReader)) {
    return false;
  }
  const tinyobj::ObjReader &reader = hasPolygons ? triangulatedReader : rawReader;

  if (!reader.Warning().empty()) {
    std::cout << "TinyObjReader: " << reader.Warning() << std::endl;
  }

  static_assert(std::is_same<double, tinyobj::real_t>::value);

  auto &attrib = reader.GetAttrib();
  auto &shapes = reader.GetShapes();

  const int numVertices = (int)attrib.vertices.size() / 3;
  std::vector<Vec3i> triangles;

  // Loop over shapes
  for (size_t s = 0; s < shapes.size(); s++) {
    // Loop over faces(polygon)
    size_t index_offset = 0;
    for (size_t f = 0; f < shapes[s].mesh.num_face_vertices.size(); f++) {
      size_t fv = size_t(shapes[s].mesh.num_face_vertices[f]);
      if (fv != 3) {
        std::cerr << "Error: " << filename << ": triangulation produced a face with " << fv << " vertices." << std::endl;
        return false;
      }

      Vec3i tri;
      // Loop over vertices in the face.
      for (size_t v = 0; v < fv; v++) {
        // access to vertex
        tinyobj::index_t idx = shapes[s].mesh.indices[index_offset + v];
        tri[v] = int(idx.vertex_index);
        if (tri[v] < 0 || tri[v] >= numVertices) {
          std::cerr << "Error: " << filename << ": a triangle references vertex " << int64_t(tri[v]) + 1 << " of " << numVertices << "." << std::endl;
          return false;
        }
      }
      index_offset += fv;

      triangles.emplace_back(tri);
    }
  }

  // only replace the mesh once the whole file has been accepted
  clear();
  for (int vi = 0; vi < numVertices; vi++) {
    positions_.emplace_back(asVec3d(attrib.vertices.data() + vi * 3));
  }
  triangles_ = std::move(triangles);

  return true;
}
