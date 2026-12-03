#include <gtest/gtest.h>

#include "pgo_c.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

namespace
{
namespace fs = std::filesystem;

constexpr const char *kTorusVegPath = LIBPGO_TEST_TORUS_VEG;
constexpr const char *kTetBoxVegPath = LIBPGO_TEST_TET_BOX_VEG;
constexpr const char *kTetBoxObjPath = LIBPGO_TEST_TET_BOX_OBJ;

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path_ = fs::temp_directory_path() / ("libpgo-pgo-c-gtest-" + std::to_string(stamp) + "-" + std::to_string(std::rand()));
    fs::create_directories(path_);
  }
  ~ScopedTempDir()
  {
    std::error_code ec;
    fs::remove_all(path_, ec);
  }
  const fs::path &path() const { return path_; }

private:
  fs::path path_;
};

// A dynamic simulation of the tet box example without contact.
fs::path writeBoxSimConfig(const fs::path &dir, const std::string &timestep, int numTimesteps)
{
  const fs::path configPath = dir / ("box-" + std::to_string(numTimesteps) + "-" + timestep + ".json");
  std::ofstream out(configPath);
  out << "{\n"
      << "  \"tet-mesh\": \"" << fs::path(kTetBoxVegPath).generic_string() << "\",\n"
      << "  \"surface-mesh\": \"" << fs::path(kTetBoxObjPath).generic_string() << "\",\n"
      << "  \"fixed-vertices\": [],\n"
      << "  \"g\": [0, -9.81, 0],\n"
      << "  \"init-vel\": [0, 0, 0],\n"
      << "  \"init-disp\": [0, 0, 0],\n"
      << "  \"scale\": 1.0,\n"
      << "  \"timestep\": " << timestep << ",\n"
      << "  \"num-timestep\": " << numTimesteps << ",\n"
      << "  \"damping-params\": [0, 0],\n"
      << "  \"sim-type\": \"dynamic\",\n"
      << "  \"contact-stiffness\": 0,\n"
      << "  \"contact-sample\": 1,\n"
      << "  \"contact-friction-coeff\": 0,\n"
      << "  \"contact-vel-eps\": 1e-5,\n"
      << "  \"solver-eps\": 1e-4,\n"
      << "  \"solver-max-iter\": 5,\n"
      << "  \"elastic-material\": \"stable-neo\",\n"
      << "  \"dump-interval\": 1,\n"
      << "  \"output\": \"" << (dir / "out").generic_string() << "\"\n"
      << "}\n";
  return configPath;
}
}  // namespace

TEST(PgoCTest, LoadsTetMeshFromExampleFile)
{
  pgo_init();

  auto tetmesh = pgo_create_tetmeshgeo_from_file(const_cast<char *>(kTorusVegPath));
  ASSERT_NE(tetmesh, nullptr);
  EXPECT_GT(pgo_tetmeshgeo_get_num_vertices(tetmesh), 0);
  EXPECT_GT(pgo_tetmeshgeo_get_num_tets(tetmesh), 0);

  pgo_destroy_tetmeshgeo(tetmesh);
}

TEST(PgoCTest, CreatesSmoothRSEnergyWhenSupported)
{
  pgo_init();

  auto tetmesh = pgo_create_tetmeshgeo_from_file(const_cast<char *>(kTorusVegPath));
  ASSERT_NE(tetmesh, nullptr);

  auto energy = pgo_create_smooth_rs_energy(tetmesh, 0.0, 1.0);
#if defined(PGO_HAS_MKL)
  ASSERT_NE(energy, nullptr);
  pgo_destroy_smooth_rs_energy(energy);
#else
  EXPECT_EQ(energy, nullptr);
#endif

  pgo_destroy_tetmeshgeo(tetmesh);
}

#if defined(PGO_HAS_MKL)
TEST(PgoCTest, SmoothRSEnergyHessianEntriesMatchFiniteDifferences)
{
  pgo_init();

  // two tets sharing a face
  double vertices[] = {
    0.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 0.0, 1.0,
    1.0, 1.0, 1.0,
  };
  int tets[] = { 0, 1, 2, 3, 1, 2, 3, 4 };
  auto tetmesh = pgo_create_tetmeshgeo(5, vertices, 2, tets);
  ASSERT_NE(tetmesh, nullptr);

  auto energy = pgo_create_smooth_rs_energy(tetmesh, 1.0, 1.0);
  ASSERT_NE(energy, nullptr);

  const int n = 15;
  std::vector<double> x(vertices, vertices + n);
  for (int i = 0; i < n; i++)
    x[i] = x[i] * 1.3 + 0.05 * std::sin(1.0 + i);

  const int64_t nnz = pgo_smooth_rs_energy_hess_num_entries(energy);
  ASSERT_GT(nnz, 0);
  std::vector<int> rows(nnz), cols(nnz);
  std::vector<double> values(nnz);
  pgo_smooth_rs_energy_hess(energy, x.data(), rows.data(), cols.data(), values.data());

  std::vector<double> H(n * n, 0.0);
  for (int64_t k = 0; k < nnz; k++) {
    ASSERT_GE(rows[k], 0);
    ASSERT_LT(rows[k], n);
    ASSERT_GE(cols[k], 0);
    ASSERT_LT(cols[k], n);
    H[rows[k] * n + cols[k]] += values[k];
  }

  // the values used to be truncated to integers
  const double h = 1e-6;
  std::vector<double> gp(n), gm(n);
  double maxError = 0, maxEntry = 0;
  for (int c = 0; c < n; c++) {
    const double xc = x[c];
    x[c] = xc + h;
    pgo_smooth_rs_energy_grad(energy, x.data(), gp.data());
    x[c] = xc - h;
    pgo_smooth_rs_energy_grad(energy, x.data(), gm.data());
    x[c] = xc;
    for (int r = 0; r < n; r++) {
      const double fd = (gp[r] - gm[r]) / (2 * h);
      maxError = std::max(maxError, std::abs(H[r * n + c] - fd));
      maxEntry = std::max(maxEntry, std::abs(fd));
    }
  }
  ASSERT_GT(maxEntry, 0.0);
  EXPECT_LT(maxError, 1e-5 * maxEntry);

  pgo_destroy_smooth_rs_energy(energy);
  pgo_destroy_tetmeshgeo(tetmesh);
}

TEST(PgoCTest, SmoothRSEnergyOutlivesItsTetMesh)
{
  pgo_init();

  double vertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  int tets[] = { 0, 1, 2, 3 };
  auto tetmesh = pgo_create_tetmeshgeo(4, vertices, 1, tets);
  ASSERT_NE(tetmesh, nullptr);
  auto energy = pgo_create_smooth_rs_energy(tetmesh, 1.0, 1.0);
  ASSERT_NE(energy, nullptr);

  double x[12];
  for (int i = 0; i < 12; i++)
    x[i] = vertices[i] * 1.1;
  const double f = pgo_smooth_rs_energy_func(energy, x);

  // the energy used to keep a reference to this mesh; a mesh created right
  // after the destroy typically reuses its memory and took its place
  pgo_destroy_tetmeshgeo(tetmesh);
  double otherVertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1 };
  int otherTets[] = { 0, 1, 2, 3, 1, 2, 3, 4 };
  auto otherTetmesh = pgo_create_tetmeshgeo(5, otherVertices, 2, otherTets);
  ASSERT_NE(otherTetmesh, nullptr);
  EXPECT_DOUBLE_EQ(pgo_smooth_rs_energy_func(energy, x), f);

  pgo_destroy_smooth_rs_energy(energy);
  pgo_destroy_tetmeshgeo(otherTetmesh);
}
#endif

TEST(PgoCTest, UpdatesTetMeshVerticesWithoutChangingSourceMesh)
{
  pgo_init();

  double vertices[] = {
    0.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 0.0, 1.0,
  };
  int elements[] = { 0, 1, 2, 3 };
  double translatedVertices[] = {
    1.0, 2.0, 3.0,
    2.0, 2.0, 3.0,
    1.0, 3.0, 3.0,
    1.0, 2.0, 4.0,
  };

  auto tetmesh = pgo_create_tetmesh(4, vertices, 1, elements, 1.0e5, 0.45, 1000.0);
  ASSERT_NE(tetmesh, nullptr);

  auto updatedTetmesh = pgo_tetmesh_update_vertices(tetmesh, translatedVertices);
  ASSERT_NE(updatedTetmesh, nullptr);
  ASSERT_NE(updatedTetmesh, tetmesh);

  double sourceVertices[12] = {};
  double updatedVertices[12] = {};
  pgo_tetmesh_get_vertices(tetmesh, sourceVertices);
  pgo_tetmesh_get_vertices(updatedTetmesh, updatedVertices);

  for (int i = 0; i < 12; ++i) {
    EXPECT_DOUBLE_EQ(sourceVertices[i], vertices[i]);
    EXPECT_DOUBLE_EQ(updatedVertices[i], translatedVertices[i]);
  }

  int updatedElements[4] = {};
  pgo_tetmesh_get_elements(updatedTetmesh, updatedElements);
  for (int i = 0; i < 4; ++i)
    EXPECT_EQ(updatedElements[i], elements[i]);

  pgo_destroy_tetmesh(updatedTetmesh);
  pgo_destroy_tetmesh(tetmesh);
}

TEST(PgoCTest, DestroyTetMeshAcceptsNull)
{
  pgo_destroy_tetmesh(nullptr);
}

TEST(PgoCTest, RunSimFromConfigReportsAMissingConfig)
{
  pgo_init();

  EXPECT_NE(pgo_run_sim_from_config("no-such-config-for-pgo-c-gtest.json"), 0);
  EXPECT_NE(pgo_run_sim_from_config(nullptr), 0);
}

TEST(PgoCTest, TetMeshBarycentricWeightsUseTheContainingTetForNegativelyOrientedTets)
{
  pgo_init();

  // a 3x3x3 grid of unit cubes, each split into 6 tets around its diagonal,
  // all negatively oriented
  const int g = 3;
  auto id = [g](int i, int j, int k) { return (i * (g + 1) + j) * (g + 1) + k; };
  std::vector<double> vertices;
  for (int i = 0; i <= g; i++)
    for (int j = 0; j <= g; j++)
      for (int k = 0; k <= g; k++)
        vertices.insert(vertices.end(), { double(i), double(j), double(k) });
  auto det = [&](const std::array<int, 4> &t) {
    const double *a = &vertices[t[0] * 3], *b = &vertices[t[1] * 3], *c = &vertices[t[2] * 3], *d = &vertices[t[3] * 3];
    const double u[3] = { b[0] - a[0], b[1] - a[1], b[2] - a[2] };
    const double v[3] = { c[0] - a[0], c[1] - a[1], c[2] - a[2] };
    const double w[3] = { d[0] - a[0], d[1] - a[1], d[2] - a[2] };
    return w[0] * (u[1] * v[2] - u[2] * v[1]) + w[1] * (u[2] * v[0] - u[0] * v[2]) + w[2] * (u[0] * v[1] - u[1] * v[0]);
  };
  const int perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
  std::vector<int> tets;
  for (int i = 0; i < g; i++)
    for (int j = 0; j < g; j++)
      for (int k = 0; k < g; k++)
        for (const auto &perm : perms) {
          int c[3] = { i, j, k };
          std::array<int, 4> t{ id(i, j, k), 0, 0, 0 };
          for (int s = 0; s < 3; s++) {
            c[perm[s]]++;
            t[s + 1] = id(c[0], c[1], c[2]);
          }
          if (det(t) > 0)
            std::swap(t[2], t[3]);
          ASSERT_LT(det(t), 0.0);
          tets.insert(tets.end(), t.begin(), t.end());
        }
  const int numTets = int(tets.size() / 4);

  auto tetmesh = pgo_create_tetmeshgeo(int(vertices.size() / 3), vertices.data(), numTets, tets.data());
  ASSERT_NE(tetmesh, nullptr);

  const int n = 12;
  std::vector<double> queries;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      for (int k = 0; k < n; k++)
        queries.insert(queries.end(), { g * (i + 0.5) / n, g * (j + 0.37) / n, g * (k + 0.71) / n });
  const int numQueries = int(queries.size() / 3);
  std::vector<double> weights(numQueries * 4);
  std::vector<int> elements(numQueries);
  pgo_tetmesh_barycentric_weights(tetmesh, numQueries, queries.data(), weights.data(), elements.data());

  int outside = 0;
  for (int qi = 0; qi < numQueries; qi++) {
    const double *w = &weights[qi * 4];
    ASSERT_GE(elements[qi], 0);
    ASSERT_LT(elements[qi], numTets);
    EXPECT_NEAR(w[0] + w[1] + w[2] + w[3], 1.0, 1e-12);
    if (*std::min_element(w, w + 4) < -1e-12)
      outside++;
    for (int dim = 0; dim < 3; dim++) {
      double x = 0;
      for (int vi = 0; vi < 4; vi++)
        x += w[vi] * vertices[tets[elements[qi] * 4 + vi] * 3 + dim];
      EXPECT_NEAR(x, queries[qi * 3 + dim], 1e-12);
    }
  }
  EXPECT_EQ(outside, 0) << "interior queries interpolated from a tet that does not contain them, out of " << numQueries;

  pgo_destroy_tetmeshgeo(tetmesh);
}

TEST(PgoCTest, RunSimFromConfigRejectsANonPositiveTimestep)
{
  pgo_init();
  ScopedTempDir tempDir;

  // A zero timestep makes the inertia term 1/h^2 infinite; a negative one
  // runs backwards.
  EXPECT_EQ(pgo_run_sim_from_config(writeBoxSimConfig(tempDir.path(), "0", 1).string().c_str()), 1);
  EXPECT_EQ(pgo_run_sim_from_config(writeBoxSimConfig(tempDir.path(), "-0.001", 1).string().c_str()), 1);
  EXPECT_FALSE(fs::exists(tempDir.path() / "out" / "ret0000.obj"));

  EXPECT_EQ(pgo_run_sim_from_config(writeBoxSimConfig(tempDir.path(), "0.001", 1).string().c_str()), 0);
  EXPECT_TRUE(fs::exists(tempDir.path() / "out" / "ret0000.obj"));
}

TEST(PgoCTest, TetMeshGeoWithoutTetsCopiesNoTets)
{
  pgo_init();

  double vertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  auto tetmesh = pgo_create_tetmeshgeo(4, vertices, 0, nullptr);
  ASSERT_NE(tetmesh, nullptr);
  ASSERT_EQ(pgo_tetmeshgeo_get_num_tets(tetmesh), 0);

  // a zero-length output buffer: the call must not touch it (it used to
  // print tets[0..3] after the copy loop)
  std::vector<int> tets;
  pgo_tetmeshgeo_get_tets(tetmesh, tets.data());

  pgo_destroy_tetmeshgeo(tetmesh);
}

TEST(PgoCTest, SaveTetMeshReportsWhetherTheFileWasWritten)
{
  pgo_init();

  double vertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  int tets[] = { 0, 1, 2, 3 };
  auto tetmesh = pgo_create_tetmesh(4, vertices, 1, tets, 1e6, 0.4, 1000);
  ASSERT_NE(tetmesh, nullptr);

  ScopedTempDir tempDir;
  for (const char *name : { "saved.veg", "saved.vegb" }) {
    SCOPED_TRACE(name);
    const fs::path path = tempDir.path() / name;
    EXPECT_EQ(pgo_save_tetmesh_to_file(tetmesh, path.string().c_str()), 0);
    auto loaded = pgo_create_tetmesh_from_file(path.string().c_str());
    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(pgo_tetmesh_get_num_tets(loaded), 1);
    pgo_destroy_tetmesh(loaded);
  }

  const fs::path unwritable = tempDir.path() / "no-such-directory" / "saved.veg";
  EXPECT_NE(pgo_save_tetmesh_to_file(tetmesh, unwritable.string().c_str()), 0);
  EXPECT_FALSE(fs::exists(unwritable));

  pgo_destroy_tetmesh(tetmesh);
}

TEST(PgoCTest, MeshSegmentationReportsThatItIsUnavailable)
{
  pgo_init();

  // the boundary of a tetrahedron
  double vertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  int triangles[] = { 0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3 };
  auto trimesh = pgo_create_trimeshgeo(4, vertices, 4, triangles);
  ASSERT_NE(trimesh, nullptr);

  // the segmentation is not implemented; it used to return without writing
  // the class IDs, leaving the caller with whatever the buffer held
  std::vector<int> classIDs(4, -7);
  EXPECT_NE(pgo_mesh_segmentation(trimesh, 2, classIDs.data()), 0);
  EXPECT_EQ(classIDs, std::vector<int>(4, -7));

  pgo_destroy_trimeshgeo(trimesh);
}

TEST(PgoCTest, RunSimFromConfigRejectsAnUnknownSimType)
{
  pgo_init();

  ScopedTempDir tempDir;
  const fs::path configPath = writeBoxSimConfig(tempDir.path(), "0.001", 1);
  std::string config;
  {
    std::ifstream in(configPath);
    config.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  const std::string dynamicEntry = "\"sim-type\": \"dynamic\"";
  const size_t pos = config.find(dynamicEntry);
  ASSERT_NE(pos, std::string::npos);
  config.replace(pos, dynamicEntry.size(), "\"sim-type\": \"dynamc\"");
  {
    std::ofstream out(configPath);
    out << config;
  }

  // a misspelled sim-type used to skip both branches and report success
  EXPECT_EQ(pgo_run_sim_from_config(configPath.string().c_str()), 1);
  EXPECT_FALSE(fs::exists(tempDir.path() / "out"));
}

TEST(PgoCTest, SparseMatricesReportTheirSizeForConjugateMv)
{
  pgo_init();

  // two tets sharing a face
  double vertices[] = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1 };
  int tets[] = { 0, 1, 2, 3, 1, 2, 3, 4 };
  auto tetmesh = pgo_create_tetmeshgeo(5, vertices, 2, tets);
  ASSERT_NE(tetmesh, nullptr);

  auto laplacian = pgo_create_tet_laplacian_matrix(tetmesh, 1, 3, 0);
  EXPECT_EQ(pgo_sparse_matrix_get_num_rows(laplacian), 6);
  EXPECT_EQ(pgo_sparse_matrix_get_num_cols(laplacian), 6);
  std::vector<double> v = { 1, 2, 3, 4, 5, 6 };
  EXPECT_TRUE(std::isfinite(pgo_conjugate_mv(laplacian, v.data())));

  // v^T M v is undefined for the 18 x 15 gradient matrix
  auto gradient = pgo_create_tet_gradient_matrix(tetmesh);
  EXPECT_EQ(pgo_sparse_matrix_get_num_rows(gradient), 18);
  EXPECT_EQ(pgo_sparse_matrix_get_num_cols(gradient), 15);
  std::vector<double> u(18, 1.0);
  EXPECT_TRUE(std::isnan(pgo_conjugate_mv(gradient, u.data())));

  pgo_destroy_sparse_matrix(gradient);
  pgo_destroy_sparse_matrix(laplacian);
  pgo_destroy_tetmeshgeo(tetmesh);
}

namespace
{
std::vector<std::array<double, 3>> readObjVertices(const fs::path &path)
{
  std::vector<std::array<double, 3>> vertices;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    std::array<double, 3> p;
    if (std::sscanf(line.c_str(), "v %lf %lf %lf", &p[0], &p[1], &p[2]) == 3)
      vertices.push_back(p);
  }
  return vertices;
}
}  // namespace

// The surface mesh is scaled by `scale` for the solve; the static result,
// like the dynamic frames, is written back in the input units.
TEST(PgoCTest, RunSimFromConfigWritesTheStaticResultInTheInputUnits)
{
  pgo_init();

  ScopedTempDir tempDir;
  // every vertex attached in place and no gravity: the solution is the rest pose
  auto tetmesh = pgo_create_tetmeshgeo_from_file(const_cast<char *>(kTetBoxVegPath));
  ASSERT_NE(tetmesh, nullptr);
  const fs::path fixedFile = tempDir.path() / "fixed.txt";
  {
    std::ofstream out(fixedFile);
    for (int vi = 0; vi < pgo_tetmeshgeo_get_num_vertices(tetmesh); vi++)
      out << vi << "\n";
  }
  pgo_destroy_tetmeshgeo(tetmesh);

  std::string config;
  {
    std::ifstream in(writeBoxSimConfig(tempDir.path(), "0.001", 1));
    config.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  const fs::path resultPath = tempDir.path() / "static" / "result.obj";
  auto replace = [&config](const std::string &from, const std::string &to) {
    const size_t pos = config.find(from);
    ASSERT_NE(pos, std::string::npos) << from;
    config.replace(pos, from.size(), to);
  };
  replace("\"fixed-vertices\": []", "\"fixed-vertices\": [ { \"filename\": \"" + fixedFile.generic_string() +
      "\", \"movement\": [0, 0, 0], \"coeff\": 1e5 } ]");
  replace("\"g\": [0, -9.81, 0]", "\"g\": [0, 0, 0]");
  replace("\"scale\": 1.0", "\"scale\": 2.0");
  replace("\"sim-type\": \"dynamic\"", "\"sim-type\": \"static\"");
  replace("\"output\": \"" + (tempDir.path() / "out").generic_string() + "\"", "\"output\": \"" + resultPath.generic_string() + "\"");
  const fs::path configPath = tempDir.path() / "static.json";
  {
    std::ofstream out(configPath);
    out << config;
  }

  ASSERT_EQ(pgo_run_sim_from_config(configPath.string().c_str()), 0);
  const auto input = readObjVertices(kTetBoxObjPath);
  const auto result = readObjVertices(resultPath);
  ASSERT_FALSE(input.empty());
  ASSERT_EQ(result.size(), input.size());
  double maxError = 0;
  for (size_t vi = 0; vi < input.size(); vi++)
    for (int d = 0; d < 3; d++)
      maxError = std::max(maxError, std::abs(result[vi][d] - input[vi][d]));
  // the result used to be written in scaled units (twice the input)
  EXPECT_LT(maxError, 1e-6);
}
