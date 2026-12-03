#include <gtest/gtest.h>

#include "abcWriter.h"

#include <Alembic/AbcGeom/All.h>
#include <Alembic/AbcCoreFactory/All.h>

#include <chrono>
#include <filesystem>
#include <string>
#include <vector>

namespace
{
namespace fs = std::filesystem;
using namespace Alembic::AbcGeom;

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto uniqueSuffix = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    dir = fs::temp_directory_path() / ("libpgo-abc-writer-gtest-" + uniqueSuffix);
    fs::create_directories(dir);
  }

  ~ScopedTempDir()
  {
    std::error_code ec;
    fs::remove_all(dir, ec);
  }

  const fs::path &path() const { return dir; }

private:
  fs::path dir;
};

V3f triangleNormal(const V3f &a, const V3f &b, const V3f &c)
{
  return (b - a).cross(c - a);
}
}  // namespace

// Alembic stores polygons clockwise: its reference Maya exporter and
// importer (maya/AbcExport/MayaMeshWriter.cpp, maya/AbcImport/MeshHelper.cpp)
// reverse every face, with its per-face-vertex data, when converting from or
// to Maya's counter-clockwise convention, which is also the OBJ convention.
TEST(AbcWriterGTest, WritesFacesClockwiseWithMatchingFaceVaryingData)
{
  ScopedTempDir tempDir;
  const std::string filename = (tempDir.path() / "tri.abc").string();

  // counter-clockwise seen from +z (OBJ convention): front normal is +z
  const std::vector<float> positions = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0 };
  const std::vector<std::vector<int>> triangles = { { 0, 1, 2 }, { 1, 3, 2 } };
  // one UV per face corner, in the order of "triangles"; u encodes the vertex
  const std::vector<float> uv = { 0, 0.5f, 1, 0.5f, 2, 0.5f, 1, 0.5f, 3, 0.5f, 2, 0.5f };
  const std::vector<std::vector<float>> displacements = { std::vector<float>(12, 0.0f), std::vector<float>(12, 0.25f) };

  pgo::AnimationIO::dumpABC(filename.c_str(), "tri", positions, displacements, triangles, &uv);

  Alembic::AbcCoreFactory::IFactory factory;
  IArchive archive = factory.getArchive(filename);
  ASSERT_TRUE(archive.valid());
  IObject xform(archive.getTop(), "tri");
  ASSERT_TRUE(xform.valid());
  IPolyMesh mesh(xform, "triShape");
  ASSERT_TRUE(mesh.valid());
  IPolyMeshSchema &schema = mesh.getSchema();
  ASSERT_EQ(schema.getNumSamples(), 2u);

  IPolyMeshSchema::Sample sample;
  schema.get(sample, ISampleSelector((index_t)1));
  ASSERT_EQ(sample.getFaceCounts()->size(), 2u);
  ASSERT_EQ(sample.getFaceIndices()->size(), 6u);
  ASSERT_EQ(sample.getPositions()->size(), 4u);

  // positions are written unchanged (rest + displacement)
  for (size_t i = 0; i < 4; i++)
    for (int d = 0; d < 3; d++)
      EXPECT_FLOAT_EQ((*sample.getPositions())[i][d], positions[i * 3 + d] + 0.25f);

  const Alembic::Util::int32_t *indices = sample.getFaceIndices()->get();
  const P3fArraySamplePtr P = sample.getPositions();

  IV2fGeomParam::Sample uvSample;
  schema.getUVsParam().getExpanded(uvSample, ISampleSelector((index_t)1));
  ASSERT_EQ(uvSample.getVals()->size(), 6u);

  for (size_t f = 0; f < triangles.size(); f++) {
    SCOPED_TRACE(f);
    const int *stored = indices + 3 * f;
    // the face is the OBJ face reversed ...
    EXPECT_EQ(stored[0], triangles[f][2]);
    EXPECT_EQ(stored[1], triangles[f][1]);
    EXPECT_EQ(stored[2], triangles[f][0]);

    // ... so reading it back clockwise (as Alembic's Maya importer does) gives the +z front side
    const V3f n = triangleNormal((*P)[stored[2]], (*P)[stored[1]], (*P)[stored[0]]);
    EXPECT_GT(n.z, 0.0f);

    // each face corner keeps the UV of its vertex
    for (int c = 0; c < 3; c++)
      EXPECT_FLOAT_EQ((*uvSample.getVals())[3 * f + c].x, (float)stored[c]);
  }
}
