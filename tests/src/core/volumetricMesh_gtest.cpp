#include <gtest/gtest.h>

#include "cubicMesh.h"
#include "tetMesh.h"
#include "volumetricMeshENuMaterial.h"
#include "volumetricMeshMooneyRivlinMaterial.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <vector>

#if defined(__linux__)
#  include <dirent.h>
#  include <sys/resource.h>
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

TEST(VolumetricMeshGTest, SavesReportWriteErrors)
{
  ScopedTempDir tempDir;
  TetMesh mesh(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1));
  ASSERT_EQ(mesh.saveToAscii((tempDir.path() / "good.veg").string().c_str()), 0);
  ASSERT_EQ(mesh.saveToBinary((tempDir.path() / "good.vegb").string().c_str()), 0);
  EXPECT_NE(mesh.saveToAscii((tempDir.path() / "missing" / "bad.veg").string().c_str()), 0);

  // a device that accepts the open but fails every write; a mesh this small
  // fits in the stdio buffer, so the failure only shows when the file is closed
  if (!fs::exists("/dev/full"))
    GTEST_SKIP() << "no /dev/full";
  for (const char *name : { "full.veg", "full.vegb" }) {
    const fs::path full = tempDir.path() / name;
    fs::create_symlink("/dev/full", full);
  }
  EXPECT_NE(mesh.saveToAscii((tempDir.path() / "full.veg").string().c_str()), 0);
  EXPECT_NE(mesh.saveToBinary((tempDir.path() / "full.vegb").string().c_str()), 0);
  EXPECT_NE(mesh.save((tempDir.path() / "full.veg").string().c_str()), 0);
}

TEST(VolumetricMeshGTest, InterpolationWeightSavesReportWriteErrors)
{
  ScopedTempDir tempDir;
  const int vertices[4] = { 0, 1, 2, 3 };
  const double weights[4] = { 0.25, 0.25, 0.25, 0.25 };
  ASSERT_EQ(VolumetricMesh::saveInterpolationWeights((tempDir.path() / "good.interp").string().c_str(), 1, 4, vertices, weights), 0);
  ASSERT_EQ(VolumetricMesh::saveInterpolationWeightsBinary((tempDir.path() / "good.interpb").string().c_str(), 1, 4, vertices, weights), 0);
  EXPECT_NE(VolumetricMesh::saveInterpolationWeights((tempDir.path() / "missing" / "bad.interp").string().c_str(), 1, 4, vertices, weights), 0);

  // a device that accepts the open but fails every write; these weights fit
  // in the stdio buffer, so the failure only shows when the file is closed
  if (!fs::exists("/dev/full"))
    GTEST_SKIP() << "no /dev/full";
  const fs::path full = tempDir.path() / "full.interp";
  fs::create_symlink("/dev/full", full);
  EXPECT_NE(VolumetricMesh::saveInterpolationWeights(full.string().c_str(), 1, 4, vertices, weights), 0);
  EXPECT_NE(VolumetricMesh::saveInterpolationWeightsBinary(full.string().c_str(), 1, 4, vertices, weights), 0);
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

namespace
{
// The fields of a one-tet .vegb file with one material, one set and one
// region; tests change one field at a time. The data that follows each
// field is always the valid one-tet data.
struct VegbFields
{
  int numVertices = 4;
  std::vector<int> tet = { 0, 1, 2, 3 };
  int numElements = 1;
  int numMaterials = 1;
  std::optional<int> materialNameLength;  // default: the length of the name that is written
  int numSets = 2;              // allElements and "tetSet"
  std::optional<int> setNameLength;
  int setCardinality = 1;
  int setElement = 0;
  int numRegions = 1;
  int regionMaterial = 0;
  int regionSet = 1;
  size_t padding = 0;  // zero bytes appended to the file
};

std::string makeVegb(const VegbFields &f)
{
  std::string bytes;
  auto put = [&bytes](auto value) { bytes.append(reinterpret_cast<const char *>(&value), sizeof(value)); };
  put(1.0);
  put(int(VolumetricMesh::TET));
  put(f.numVertices);
  for (double coordinate : { 0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0., 1. })
    put(coordinate);
  put(f.numElements);
  put(4);
  for (int vertex : f.tet)
    put(vertex);
  put(f.numMaterials);
  const std::string materialName = "mat";
  put(f.materialNameLength.value_or((int)materialName.size()));
  bytes += materialName;
  put(int(VolumetricMesh::Material::ENU));
  for (double property : { 1000.0, 1e6, 0.4 })  // density, E, nu
    put(property);
  put(f.numSets);
  const std::string setName = "tetSet";
  put(f.setNameLength.value_or((int)setName.size()));
  bytes += setName;
  put(f.setCardinality);
  put(f.setElement);
  put(f.numRegions);
  put(f.regionMaterial);
  put(f.regionSet);
  bytes.append(f.padding, '\0');
  return bytes;
}

#if defined(__linux__)
// Caps the address space while alive, so that an attempt to allocate memory
// for a bogus element count fails instead of succeeding lazily.
class ScopedAddressSpaceLimit
{
public:
  explicit ScopedAddressSpaceLimit(size_t extraBytes)
  {
    getrlimit(RLIMIT_AS, &saved);
    size_t current = 0;
    std::ifstream status("/proc/self/status");
    for (std::string line; std::getline(status, line);)
      if (line.rfind("VmSize:", 0) == 0)
        current = std::stoull(line.substr(7)) * 1024;
    rlimit limited = saved;
    limited.rlim_cur = current + extraBytes;
    active = current > 0 && setrlimit(RLIMIT_AS, &limited) == 0;
  }
  ~ScopedAddressSpaceLimit()
  {
    if (active)
      setrlimit(RLIMIT_AS, &saved);
  }

private:
  rlimit saved {};
  bool active = false;
};
#endif
}  // namespace

TEST(VolumetricMeshGTest, MalformedBinaryMeshesAreRejected)
{
  ScopedTempDir tempDir;
  const fs::path path = tempDir.path() / "mesh.vegb";

  auto writeVegb = [&](const VegbFields &fields) {
    std::ofstream out(path, std::ios::binary);
    out << makeVegb(fields);
  };

  // the valid file loads, from a file and from memory
  {
    writeVegb(VegbFields());
    TetMesh mesh(path.string().c_str(), VolumetricMesh::BINARY, 0);
    EXPECT_EQ(mesh.getNumVertices(), 4);
    EXPECT_EQ(mesh.getNumElements(), 1);
    EXPECT_EQ(mesh.getNumSets(), 2);
    EXPECT_EQ(mesh.getNumRegions(), 1);
    EXPECT_DOUBLE_EQ(mesh.getElementMaterial(0)->getDensity(), 1000.0);

    std::string bytes = makeVegb(VegbFields());
    TetMesh fromMemory(bytes.data(), 1);
    EXPECT_EQ(fromMemory.getNumElements(), 1);
  }

  struct Case
  {
    const char *name;
    VegbFields fields;
  };
  std::vector<Case> cases;
  auto add = [&cases](const char *name, auto change) {
    VegbFields fields;
    change(fields);
    cases.push_back({ name, fields });
  };
  // counts that do not fit the data
  add("negative vertex count", [](VegbFields &f) { f.numVertices = -5; });
  add("vertex count beyond the file", [](VegbFields &f) { f.numVertices = 100000000; });
  add("element count beyond the file", [](VegbFields &f) { f.numElements = 100000000; });
  add("element count that overflows int", [](VegbFields &f) { f.numElements = 0x40000000; });
  add("material count beyond the file", [](VegbFields &f) { f.numMaterials = 100000000; });
  add("set count beyond the file", [](VegbFields &f) { f.numSets = 100000000; });
  add("region count beyond the file", [](VegbFields &f) { f.numRegions = 100000000; });
  add("set size beyond the file", [](VegbFields &f) { f.setCardinality = 100000000; });
  add("negative set count", [](VegbFields &f) { f.numSets = -1; });
  add("no allElements set", [](VegbFields &f) { f.numSets = 0; });
  add("negative region count", [](VegbFields &f) { f.numRegions = -1; });
  add("negative set size", [](VegbFields &f) { f.setCardinality = -1; });
  // names that do not fit the name buffer
  add("negative material name length", [](VegbFields &f) { f.materialNameLength = -2; f.padding = 8000; });
  add("material name longer than the buffer", [](VegbFields &f) { f.materialNameLength = 5000; f.padding = 8000; });
  add("set name longer than the buffer", [](VegbFields &f) { f.setNameLength = 5000; f.padding = 8000; });
  // indices out of range
  add("negative element vertex", [](VegbFields &f) { f.tet = { 0, 1, 2, -1 }; });
  add("element vertex past the last vertex", [](VegbFields &f) { f.tet = { 0, 1, 2, 4 }; });
  add("set element past the last element", [](VegbFields &f) { f.setElement = 1; });
  add("negative set element", [](VegbFields &f) { f.setElement = -1; });
  add("region material out of range", [](VegbFields &f) { f.regionMaterial = 1; });
  add("region set out of range", [](VegbFields &f) { f.regionSet = 2; });
  add("negative region set", [](VegbFields &f) { f.regionSet = -1; });

  for (const Case &c : cases) {
    SCOPED_TRACE(c.name);
    writeVegb(c.fields);
#if defined(__linux__)
    // a valid one-tet mesh needs far less than this
    ScopedAddressSpaceLimit limit(size_t(512) << 20);
#endif
    EXPECT_THROW(TetMesh(path.string().c_str(), VolumetricMesh::BINARY, 0), int);
  }

  // a file cut short anywhere is rejected
  const std::string bytes = makeVegb(VegbFields());
  for (size_t length = 0; length < bytes.size(); length++) {
    SCOPED_TRACE(length);
    {
      std::ofstream out(path, std::ios::binary);
      out.write(bytes.data(), (std::streamsize)length);
    }
    EXPECT_THROW(TetMesh(path.string().c_str(), VolumetricMesh::BINARY, 0), int);
  }
}

namespace
{
// Exposes the protected parallelepipedMode of a CubicMesh.
class CubicMeshProbe : public CubicMesh
{
public:
  using CubicMesh::CubicMesh;
  int getParallelepipedMode() const { return parallelepipedMode; }
};
}  // namespace

TEST(VolumetricMeshGTest, CubicSubmeshKeepsTheParallelepipedModeOfItsSource)
{
  int voxels[6] = { 0, 0, 0, 1, 0, 0 };
  std::unique_ptr<CubicMesh> source(CubicMesh::createFromUniformGrid(2, 2, voxels));
  // shear the cubes into parallelepipeds: x += 0.5 y
  for (int vi = 0; vi < source->getNumVertices(); vi++) {
    Vec3d p = source->getVertex(vi);
    p[0] += 0.5 * (p[1] + 0.5);
    source->setVertex(vi, p);
  }

  int element = 0;
  const Vec3d query = source->getElementCenter(element);
  for (int mode : { 0, 1 }) {
    SCOPED_TRACE(mode);
    source->setParallelepipedMode(mode);
    double expected[8];
    source->computeBarycentricWeights(element, query, expected);

    // build the submesh in memory that holds stale bytes, as reused heap memory does
    // (volatile, so that the compiler cannot drop the stores before the constructor)
    for (unsigned char fill : { 0x00, 0xA5 }) {
      SCOPED_TRACE(int(fill));
      alignas(CubicMeshProbe) unsigned char storage[sizeof(CubicMeshProbe)];
      volatile unsigned char *bytes = storage;
      for (size_t i = 0; i < sizeof(storage); i++)
        bytes[i] = fill;
      CubicMeshProbe *submesh = new (storage) CubicMeshProbe(*source, 1, &element);
      EXPECT_EQ(submesh->getParallelepipedMode(), mode);

      double weights[8];
      submesh->computeBarycentricWeights(0, query, weights);
      for (int j = 0; j < 8; j++)
        EXPECT_NEAR(weights[j], expected[j], 1e-12) << j;
      submesh->~CubicMeshProbe();
    }
  }
}

TEST(VolumetricMeshGTest, InterpolatedGradientsAreRowMajorForTetAndCubicMeshes)
{
  // two vector fields, u0 = A x and u1 = B x + c, sampled at the mesh vertices;
  // per volumetricMesh.h, column f of grad holds du_f/dx row-major:
  // grad[9 f + 3 i + j] = d(u_f)_i / dx_j
  Mat3d A, B;
  A << 1, 2, 3, 4, 5, 6, 7, 8, 10;
  B << -2, 0.5, 0, 1, 3, -1, 0.25, -4, 2;
  const Vec3d c(0.1, -0.2, 0.3);

  int voxels[3] = { 0, 0, 0 };
  std::unique_ptr<CubicMesh> cubicMesh(CubicMesh::createFromUniformGrid(1, 1, voxels));
  TetMesh tetMesh(Vec3d(0, 0, 0), Vec3d(1, 0.2, 0), Vec3d(0.1, 1, 0.3), Vec3d(0.2, 0.1, 1));

  for (const VolumetricMesh *mesh : std::initializer_list<const VolumetricMesh *>{ &tetMesh, cubicMesh.get() }) {
    SCOPED_TRACE(mesh == &tetMesh ? "tet" : "cubic");
    const int n = mesh->getNumVertices();
    std::vector<double> U(3 * n * 2);  // 3n x 2, column-major
    for (int v = 0; v < n; v++) {
      const Vec3d x = mesh->getVertex(v);
      (Eigen::Map<Vec3d>(&U[3 * v])) = A * x;
      (Eigen::Map<Vec3d>(&U[3 * n + 3 * v])) = B * x + c;
    }

    const Vec3d pos = mesh->getElementCenter(0);
    double grad[18];
    EXPECT_EQ(mesh->interpolateGradient(U.data(), 2, pos, grad), 0);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        EXPECT_NEAR(grad[3 * i + j], A(i, j), 1e-10) << i << "," << j;
        EXPECT_NEAR(grad[9 + 3 * i + j], B(i, j), 1e-10) << i << "," << j;
      }

    // the same against central differences of the interpolated field
    // (taken in the element that contains pos)
    auto interpolate = [&](const Vec3d &p) {
      std::vector<double> w(mesh->getNumElementVertices());
      mesh->computeBarycentricWeights(0, p, w.data());
      Vec3d u = Vec3d::Zero();
      for (int k = 0; k < mesh->getNumElementVertices(); k++)
        u += w[k] * Eigen::Map<const Vec3d>(&U[3 * mesh->getVertexIndex(0, k)]);
      return u;
    };
    const double h = 1e-5;
    for (int j = 0; j < 3; j++) {
      const Vec3d dx = h * Vec3d::Unit(j);
      const Vec3d du = (interpolate(pos + dx) - interpolate(pos - dx)) / (2 * h);
      for (int i = 0; i < 3; i++)
        EXPECT_NEAR(grad[3 * i + j], du[i], 1e-6) << i << "," << j;
    }
  }

  // TetMesh::computeGradient is documented as column-major and stays so
  {
    const int n = tetMesh.getNumVertices();
    std::vector<double> U(3 * n);
    for (int v = 0; v < n; v++)
      (Eigen::Map<Vec3d>(&U[3 * v])) = A * tetMesh.getVertex(v);
    double grad[9];
    tetMesh.computeGradient(0, U.data(), 1, grad);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        EXPECT_NEAR(grad[i + 3 * j], A(i, j), 1e-10) << i << "," << j;
  }
}

TEST(VolumetricMeshGTest, InterpolationWeightsSurviveATextRoundTrip)
{
  ScopedTempDir tempDir;
  const fs::path path = tempDir.path() / "weights.interp";

  const int vertices[8] = { 0, 1, 2, 3, 4, 5, 6, 7 };
  const double weights[8] = { 1.0 / 3.0, 1.0 / 3.0, 1.0 / 7.0, 1.0 - 2.0 / 3.0 - 1.0 / 7.0,
    0.123456789012345678, 1.5e-9, -2.5e-12, 1.0 - 0.123456789012345678 - 1.5e-9 + 2.5e-12 };
  ASSERT_EQ(VolumetricMesh::saveInterpolationWeights(path.string().c_str(), 2, 4, vertices, weights), 0);

  int *loadedVertices = nullptr;
  double *loadedWeights = nullptr;
  ASSERT_EQ(VolumetricMesh::loadInterpolationWeights(path.string().c_str(), 2, 4, &loadedVertices, &loadedWeights), 0);
  for (int i = 0; i < 8; i++) {
    EXPECT_EQ(loadedVertices[i], vertices[i]) << i;
    // the text file used to keep 6 decimals, so 1.5e-9 came back as 0
    EXPECT_EQ(loadedWeights[i], weights[i]) << i;
  }
  free(loadedVertices);
  free(loadedWeights);

  // files written with the old 6-decimal format still load
  writeTextFile(path, "0 0 0.333333 1 0.333333 2 0.142857 3 0.190476\n1 4 0.123457 5 0.000000 6 -0.000000 7 0.876543\n");
  ASSERT_EQ(VolumetricMesh::loadInterpolationWeights(path.string().c_str(), 2, 4, &loadedVertices, &loadedWeights), 0);
  EXPECT_EQ(loadedVertices[7], 7);
  EXPECT_DOUBLE_EQ(loadedWeights[0], 0.333333);
  EXPECT_DOUBLE_EQ(loadedWeights[7], 0.876543);
  free(loadedVertices);
  free(loadedWeights);
}
