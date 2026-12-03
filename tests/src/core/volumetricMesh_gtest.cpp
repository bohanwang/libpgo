#include <gtest/gtest.h>

#include "tetMesh.h"
#include "volumetricMeshENuMaterial.h"
#include "volumetricMeshMooneyRivlinMaterial.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#if defined(__linux__)
#  include <dirent.h>
#endif

#if defined(__GLIBC__)
#  include <malloc.h>
#  if __GLIBC_PREREQ(2, 33)
#    define LIBPGO_TEST_HAS_MALLINFO2 1
#  endif
#endif

using namespace pgo;
using namespace pgo::VolumetricMeshes;

namespace
{
namespace fs = std::filesystem;

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto uniqueSuffix = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    dir = fs::temp_directory_path() / ("libpgo-volumetric-mesh-gtest-" + uniqueSuffix);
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

void writeTextFile(const fs::path &path, const std::string &contents)
{
  std::ofstream out(path);
  ASSERT_TRUE(out.is_open());
  out << contents;
}

std::string unitTetVeg(const std::string &materialLine)
{
  return "*VERTICES\n4 3 0 0\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n\n"
         "*ELEMENTS\nTET\n1 4 0\n1 1 2 3 4\n\n"
         "*MATERIAL mat\n" +
    materialLine +
    "\n\n"
    "*REGION\nallElements, mat\n";
}

#if defined(__linux__)
int countOpenFileDescriptors()
{
  int count = 0;
  DIR *dir = opendir("/proc/self/fd");
  if (dir == nullptr)
    return -1;
  while (readdir(dir) != nullptr)
    count++;
  closedir(dir);
  return count;
}
#endif
}  // namespace

TEST(VolumetricMeshGTest, MooneyRivlinMaterialSurvivesAnAsciiRoundTrip)
{
  ScopedTempDir tempDir;
  const fs::path path = tempDir.path() / "mooney.veg";

  TetMesh mesh(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1));
  VolumetricMesh::MooneyRivlinMaterial material("mr", 1000.0, 200000.0, 3000000.0, 0.4);
  mesh.setMaterial(0, &material);
  ASSERT_EQ(mesh.saveToAscii(path.string().c_str()), 0);

  TetMesh loaded(path.string().c_str(), VolumetricMesh::ASCII, 0);
  ASSERT_EQ(loaded.getNumMaterials(), 1);
  const VolumetricMesh::MooneyRivlinMaterial *reloaded = downcastMooneyRivlinMaterial(loaded.getMaterial(0));
  ASSERT_NE(reloaded, nullptr);
  EXPECT_DOUBLE_EQ(reloaded->getDensity(), 1000.0);
  EXPECT_DOUBLE_EQ(reloaded->getmu01(), 200000.0);
  EXPECT_DOUBLE_EQ(reloaded->getmu10(), 3000000.0);
  EXPECT_DOUBLE_EQ(reloaded->getv1(), 0.4);
}

TEST(VolumetricMeshGTest, MaterialLinesWithMissingFieldsAreRejected)
{
  ScopedTempDir tempDir;
  const fs::path path = tempDir.path() / "material.veg";

  // complete lines load
  writeTextFile(path, unitTetVeg("ENU, 1000, 10000000, 0.45"));
  {
    TetMesh mesh(path.string().c_str(), VolumetricMesh::ASCII, 0);
    const VolumetricMesh::ENuMaterial *material = downcastENuMaterial(mesh.getMaterial(0));
    ASSERT_NE(material, nullptr);
    EXPECT_DOUBLE_EQ(material->getDensity(), 1000.0);
    EXPECT_DOUBLE_EQ(material->getE(), 10000000.0);
    EXPECT_DOUBLE_EQ(material->getNu(), 0.45);
  }
  writeTextFile(path, unitTetVeg("MOONEYRIVLIN, 1000, 200000, 3000000, 0.4"));
  {
    TetMesh mesh(path.string().c_str(), VolumetricMesh::ASCII, 0);
    const VolumetricMesh::MooneyRivlinMaterial *material = downcastMooneyRivlinMaterial(mesh.getMaterial(0));
    ASSERT_NE(material, nullptr);
    EXPECT_DOUBLE_EQ(material->getv1(), 0.4);
  }

  // a missing field used to leave the last parameter uninitialized:
  // "ENU, 1000, 0.45" loaded E = 0.45 and an arbitrary nu
  for (const char *line : { "ENU, 1000, 0.45", "ENU, 1000", "ENU, 1000, 1e7, abc",
         "MOONEYRIVLIN, 1000, 200000, 3000000", "MOONEYRIVLIN, 1000, 200000, 3000000 0.4", "MOONEYRIVLIN, 1000" }) {
    SCOPED_TRACE(line);
    writeTextFile(path, unitTetVeg(line));
    EXPECT_ANY_THROW(TetMesh(path.string().c_str(), VolumetricMesh::ASCII, 0));
  }
}

#if defined(__linux__)
TEST(VolumetricMeshGTest, FailedBinaryLoadsCloseTheirFile)
{
  ScopedTempDir tempDir;
  const fs::path path = tempDir.path() / "bad.vegb";

  // version, element type TET, then a negative vertex count: parsing throws
  {
    FILE *out = fopen(path.string().c_str(), "wb");
    ASSERT_NE(out, nullptr);
    const double version = 1.0;
    const int elementType = VolumetricMesh::TET;
    const int numVertices = -5;
    fwrite(&version, sizeof(version), 1, out);
    fwrite(&elementType, sizeof(elementType), 1, out);
    fwrite(&numVertices, sizeof(numVertices), 1, out);
    fclose(out);
  }

  const int before = countOpenFileDescriptors();
  ASSERT_GT(before, 0);
  for (int i = 0; i < 5; i++)
    EXPECT_ANY_THROW(TetMesh(path.string().c_str(), VolumetricMesh::BINARY, 0));
  EXPECT_EQ(countOpenFileDescriptors(), before);
}
#endif

TEST(VolumetricMeshGTest, InterpolationWeightsAreDefinedForLocationsBeyondTheZeroThreshold)
{
  TetMesh mesh(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1));
  const double targets[6] = { 0.1, 0.2, 0.3, 100.0, 100.0, 100.0 };

  int *vertices = nullptr;
  double *weights = nullptr;
  const int numExternal = mesh.generateInterpolationWeights(2, targets, &vertices, &weights, 1.0);
  ASSERT_NE(vertices, nullptr);
  ASSERT_NE(weights, nullptr);
  EXPECT_EQ(numExternal, 1);

  // the inside location keeps its barycentric weights
  EXPECT_NEAR(weights[0], 0.4, 1e-12);
  EXPECT_NEAR(weights[1], 0.1, 1e-12);
  EXPECT_NEAR(weights[2], 0.2, 1e-12);
  EXPECT_NEAR(weights[3], 0.3, 1e-12);

  // the far location gets the closest element's vertices with zero weights
  for (int j = 0; j < 4; j++) {
    EXPECT_GE(vertices[4 + j], 0);
    EXPECT_LT(vertices[4 + j], mesh.getNumVertices());
    EXPECT_EQ(weights[4 + j], 0.0);
  }

  // so interpolation leaves it in place
  const double u[12] = { 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4 };
  double uTarget[6] = { -1, -1, -1, -1, -1, -1 };
  VolumetricMesh::interpolate(u, uTarget, 2, 4, vertices, weights);
  EXPECT_NEAR(uTarget[0], 0.4 * 1 + 0.1 * 2 + 0.2 * 3 + 0.3 * 4, 1e-12);
  EXPECT_EQ(uTarget[3], 0.0);
  EXPECT_EQ(uTarget[4], 0.0);
  EXPECT_EQ(uTarget[5], 0.0);

  free(vertices);
  free(weights);
}

#if defined(LIBPGO_TEST_HAS_MALLINFO2)
TEST(VolumetricMeshGTest, GeneratingInterpolationWeightsDoesNotLeak)
{
  TetMesh mesh(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1));
  const int numTargets = 1000;
  std::vector<double> targets(numTargets * 3, 0.1);

  auto heapInUse = []() {
    struct mallinfo2 info = mallinfo2();
    return (long long)info.uordblks + (long long)info.hblkhd;
  };

  auto generateAndFree = [&]() {
    int *vertices = nullptr;
    double *weights = nullptr;
    mesh.generateInterpolationWeights(numTargets, targets.data(), &vertices, &weights);
    free(vertices);
    free(weights);
  };

  generateAndFree();
  const long long before = heapInUse();
  for (int i = 0; i < 100; i++)
    generateAndFree();
  // each call used to leak a second pair of arrays (48 KB here)
  EXPECT_LT(heapInUse() - before, 1000000ll);
}
#endif

namespace
{
// Two tets sharing a face; both start in the default "allElements" region.
TetMesh makeTwoTetMesh(double density)
{
  const std::vector<Vec3d> vertices = { Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1), Vec3d(1, 1, 1) };
  const std::vector<Vec4i> elements = { Vec4i(0, 1, 2, 3), Vec4i(1, 2, 3, 4) };
  return TetMesh(vertices, elements, 1e6, 0.4, density);
}

// Number of regions whose set contains each element.
std::vector<int> regionCountPerElement(const VolumetricMesh &mesh)
{
  std::vector<int> count(mesh.getNumElements(), 0);
  for (int r = 0; r < mesh.getNumRegions(); r++)
    for (int el : mesh.getSet(mesh.getRegion(r).getSetIndex()).getElements())
      count[el]++;
  return count;
}

double inertiaMass(const VolumetricMesh &mesh)
{
  double mass = 0;
  Vec3d centerOfMass;
  Mat3d inertiaTensor;
  mesh.getInertiaParameters(mass, centerOfMass, inertiaTensor);
  return mass;
}
}  // namespace

TEST(VolumetricMeshGTest, AddMaterialAssignsEachElementToExactlyOneRegion)
{
  const VolumetricMesh::ENuMaterial hard("hard", 3000.0, 1e8, 0.4);

  // part of the mesh: element 1 moves to the new material, element 0 keeps the old one
  {
    TetMesh mesh = makeTwoTetMesh(1000.0);
    const double v0 = mesh.getElementVolume(0), v1 = mesh.getElementVolume(1);
    ASSERT_NEAR(mesh.getMass(), 1000.0 * (v0 + v1), 1e-12);

    VolumetricMesh::Set set("hardSet");
    set.insert(1);
    mesh.addMaterial(&hard, set, true, true);

    EXPECT_EQ(regionCountPerElement(mesh), std::vector<int>({ 1, 1 }));
    EXPECT_DOUBLE_EQ(mesh.getElementMaterial(0)->getDensity(), 1000.0);
    EXPECT_DOUBLE_EQ(mesh.getElementMaterial(1)->getDensity(), 3000.0);
    // getMass() sums over regions; an element in two regions was counted twice
    EXPECT_NEAR(mesh.getMass(), 1000.0 * v0 + 3000.0 * v1, 1e-12);
    EXPECT_NEAR(inertiaMass(mesh), 1000.0 * v0 + 3000.0 * v1, 1e-12);

    // the regions written to disk give the same mesh back
    ScopedTempDir tempDir;
    const fs::path path = tempDir.path() / "two-materials.veg";
    ASSERT_EQ(mesh.saveToAscii(path.string().c_str()), 0);
    TetMesh loaded(path.string().c_str(), VolumetricMesh::ASCII, 0);
    EXPECT_EQ(regionCountPerElement(loaded), std::vector<int>({ 1, 1 }));
    EXPECT_NEAR(loaded.getMass(), 1000.0 * v0 + 3000.0 * v1, 1e-12);
    EXPECT_DOUBLE_EQ(loaded.getElementMaterial(1)->getDensity(), 3000.0);
  }

  // the whole mesh: the old material is left without elements
  for (bool removeEmpty : { true, false }) {
    SCOPED_TRACE(removeEmpty);
    TetMesh mesh = makeTwoTetMesh(1000.0);
    const double volume = mesh.getElementVolume(0) + mesh.getElementVolume(1);

    VolumetricMesh::Set set("hardSet");
    set.insert(0);
    set.insert(1);
    mesh.addMaterial(&hard, set, removeEmpty, removeEmpty);

    EXPECT_EQ(regionCountPerElement(mesh), std::vector<int>({ 1, 1 }));
    EXPECT_NEAR(mesh.getMass(), 3000.0 * volume, 1e-12);
    EXPECT_NEAR(inertiaMass(mesh), 3000.0 * volume, 1e-12);
    if (removeEmpty) {
      EXPECT_EQ(mesh.getNumMaterials(), 1);
      EXPECT_EQ(mesh.getNumRegions(), 1);
    }
  }
}

namespace
{
const char *kUnitTetVertices = "1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n";
const char *kUnitTetElementsAndMaterial = "*ELEMENTS\nTET\n1 4 0\n1 1 2 3 4\n"
                                          "*MATERIAL mat\nENU, 1000, 1e6, 0.4\n*REGION\nallElements, mat\n";

void expectUnitTet(const fs::path &path)
{
  SCOPED_TRACE(path.string());
  try {
    TetMesh mesh(path.string().c_str(), VolumetricMesh::ASCII, 0);
    ASSERT_EQ(mesh.getNumVertices(), 4);
    ASSERT_EQ(mesh.getNumElements(), 1);
    EXPECT_EQ(mesh.getVertex(1), Vec3d(1, 0, 0));
    EXPECT_EQ(mesh.getVertex(3), Vec3d(0, 0, 1));
    EXPECT_DOUBLE_EQ(mesh.getElementMaterial(0)->getDensity(), 1000.0);
  }
  catch (int code) {
    FAIL() << "loading threw " << code;
  }
}
}  // namespace

TEST(VolumetricMeshGTest, IncludedFilesAreParsedLikeTheIncludingFile)
{
  ScopedTempDir tempDir;
  const fs::path &dir = tempDir.path();

  // an included file may start with comments and blank lines
  writeTextFile(dir / "commented.inc", std::string("# the vertex block\n\n4 3 0 0\n") + kUnitTetVertices);
  writeTextFile(dir / "commented.veg", std::string("*VERTICES\n*INCLUDE commented.inc\n") + kUnitTetElementsAndMaterial);
  expectUnitTet(dir / "commented.veg");

  // an empty included file contributes nothing; the following line keeps its spaces
  writeTextFile(dir / "empty.inc", "");
  writeTextFile(dir / "empty.veg", std::string("*VERTICES\n4 3 0 0\n1 0 0 0\n*INCLUDE empty.inc\n2 1 0 0\n3 0 1 0\n4 0 0 1\n") + kUnitTetElementsAndMaterial);
  expectUnitTet(dir / "empty.veg");

  // a nested include is found next to the file that includes it
  fs::create_directories(dir / "parts");
  writeTextFile(dir / "parts" / "vertices.inc", std::string("4 3 0 0\n") + kUnitTetVertices);
  writeTextFile(dir / "parts" / "mesh.inc", std::string("*VERTICES\n*INCLUDE vertices.inc\n") + kUnitTetElementsAndMaterial);
  writeTextFile(dir / "nested.veg", "# the whole mesh is included\n*INCLUDE parts/mesh.inc\n");
  expectUnitTet(dir / "nested.veg");

  // ... and, as before, also next to the top-level file
  writeTextFile(dir / "top-vertices.inc", std::string("4 3 0 0\n") + kUnitTetVertices);
  writeTextFile(dir / "parts" / "top.inc", std::string("*VERTICES\n*INCLUDE top-vertices.inc\n") + kUnitTetElementsAndMaterial);
  writeTextFile(dir / "top.veg", "*INCLUDE parts/top.inc\n");
  expectUnitTet(dir / "top.veg");

  // an absolute path is used as is
  writeTextFile(dir / "absolute.veg", "*VERTICES\n*INCLUDE " + fs::absolute(dir / "parts" / "vertices.inc").generic_string() + "\n" + kUnitTetElementsAndMaterial);
  expectUnitTet(dir / "absolute.veg");

  // a missing include file and an include cycle are errors, not crashes
  writeTextFile(dir / "missing.veg", std::string("*VERTICES\n*INCLUDE no-such-file.inc\n") + kUnitTetElementsAndMaterial);
  EXPECT_ANY_THROW(TetMesh((dir / "missing.veg").string().c_str(), VolumetricMesh::ASCII, 0));
  writeTextFile(dir / "cycle.veg", "*INCLUDE cycle.veg\n");
  EXPECT_ANY_THROW(TetMesh((dir / "cycle.veg").string().c_str(), VolumetricMesh::ASCII, 0));
}
