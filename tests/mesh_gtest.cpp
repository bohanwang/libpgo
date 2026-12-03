#include <gtest/gtest.h>

#include "boundingVolumeTree.h"
#include "geometryQuery.h"
#include "initPredicates.h"
#include "pointInsideOutsideQuery.h"
#include "rectKey.h"
#include "tetMeshGeo.h"
#include "triangle.h"
#include "triMeshGeo.h"
#include "triMeshNeighbor.h"
#include "triMeshPseudoNormal.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <tuple>
#include <vector>

namespace
{
using pgo::Mesh::TriMeshBVTree;
using pgo::Mesh::TriMeshGeo;
using pgo::Mesh::TriMeshNeighbor;
using pgo::Vec3d;
using pgo::Vec3i;

TriMeshGeo makeUnitSquareMesh()
{
  std::vector<Vec3d> vertices{
    Vec3d(0.0, 0.0, 0.0),
    Vec3d(1.0, 0.0, 0.0),
    Vec3d(1.0, 1.0, 0.0),
    Vec3d(0.0, 1.0, 0.0),
  };
  std::vector<Vec3i> triangles{
    Vec3i(0, 1, 2),
    Vec3i(0, 2, 3),
  };
  return TriMeshGeo(std::move(vertices), std::move(triangles));
}
}

TEST(MeshGTest, ComputesBasicTriangleGeometry)
{
  const Vec3d v0(0.0, 0.0, 0.0);
  const Vec3d v1(1.0, 0.0, 0.0);
  const Vec3d v2(0.0, 1.0, 0.0);

  const auto scaledNormal = pgo::Mesh::getTriangleScaledNormal(v0, v1, v2);
  const auto normal = pgo::Mesh::getTriangleNormal(v0, v1, v2);
  const auto center = pgo::Mesh::getTriangleCenterOfMass(v0, v1, v2);
  const auto bary = pgo::Mesh::getBarycentricWeightProjectedOnTrianglePlane(Vec3d(0.25, 0.25, 0.0), v0, v1, v2);

  EXPECT_NEAR(pgo::Mesh::getTriangleArea(v0, v1, v2), 0.5, 1e-12);
  EXPECT_NEAR(scaledNormal[0], 0.0, 1e-12);
  EXPECT_NEAR(scaledNormal[1], 0.0, 1e-12);
  EXPECT_NEAR(scaledNormal[2], 1.0, 1e-12);
  EXPECT_NEAR(normal[0], 0.0, 1e-12);
  EXPECT_NEAR(normal[1], 0.0, 1e-12);
  EXPECT_NEAR(normal[2], 1.0, 1e-12);
  EXPECT_NEAR(center[0], 1.0 / 3.0, 1e-12);
  EXPECT_NEAR(center[1], 1.0 / 3.0, 1e-12);
  EXPECT_NEAR(center[2], 0.0, 1e-12);
  EXPECT_NEAR(bary[0], 0.5, 1e-12);
  EXPECT_NEAR(bary[1], 0.25, 1e-12);
  EXPECT_NEAR(bary[2], 0.25, 1e-12);
}

TEST(MeshGTest, BuildsNeighborInformationForUnitSquare)
{
  const auto mesh = makeUnitSquareMesh();
  TriMeshNeighbor neighbor(mesh);

  EXPECT_EQ(mesh.numVertices(), 4);
  EXPECT_EQ(mesh.numTriangles(), 2);
  EXPECT_NEAR(mesh.ref().computeSurfaceArea(), 1.0, 1e-12);

  const auto tri0Neighbors = neighbor.getTriangleNeighbors(0);
  const auto tri1Neighbors = neighbor.getTriangleNeighbors(1);

  EXPECT_EQ(tri0Neighbors[0], -1);
  EXPECT_EQ(tri0Neighbors[1], -1);
  EXPECT_EQ(tri0Neighbors[2], 1);

  EXPECT_EQ(tri1Neighbors[0], 0);
  EXPECT_EQ(tri1Neighbors[1], -1);
  EXPECT_EQ(tri1Neighbors[2], -1);
}

TEST(MeshGTest, QueriesClosestTriangleWithBVTree)
{
  const auto mesh = makeUnitSquareMesh();
  TriMeshBVTree bvTree;
  bvTree.buildByInertiaPartition(mesh);

  const auto query = Vec3d(0.75, 0.25, 1.0);
  const auto result = bvTree.closestTriangleQuery(mesh, query);

  ASSERT_EQ(result.triID, 0);
  EXPECT_NEAR(result.dist2, 1.0, 1e-12);
  EXPECT_NEAR(result.closestPosition[0], 0.75, 1e-12);
  EXPECT_NEAR(result.closestPosition[1], 0.25, 1e-12);
  EXPECT_NEAR(result.closestPosition[2], 0.0, 1e-12);
  EXPECT_NEAR(result.triBaryWeight.sum(), 1.0, 1e-12);
  EXPECT_NEAR(result.triBaryWeight[0], 0.25, 1e-12);
  EXPECT_NEAR(result.triBaryWeight[1], 0.5, 1e-12);
  EXPECT_NEAR(result.triBaryWeight[2], 0.25, 1e-12);
}

namespace
{
using pgo::Mesh::TriangleWithCollisionInfo;

// exact squared distance to the union of the three edges
double bruteForceSquaredDistanceToEdges(const Vec3d &q, const Vec3d v[3])
{
  double best = std::numeric_limits<double>::infinity();
  for (int e = 0; e < 3; e++)
    best = std::min(best, pgo::Mesh::getSquaredDistanceToLineSegment(q, v[e], v[(e + 1) % 3]));
  return best;
}

std::vector<Vec3d> makeQueryLattice(const Vec3d &lo, const Vec3d &hi, int n)
{
  std::vector<Vec3d> points;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      for (int k = 0; k < n; k++) {
        const Vec3d t((i + 0.5) / n, (j + 0.5) / n, (k + 0.5) / n);
        points.emplace_back(lo + t.cwiseProduct(hi - lo));
      }
  return points;
}

// distance, closest feature and barycentric weights must describe the same point
void expectConsistentTriangleQuery(const TriangleWithCollisionInfo &tri, const Vec3d v[3], const Vec3d &q, double expectedDist2)
{
  int feature = -1;
  double w[3] = { -1, -1, -1 };
  const double dist2 = tri.distanceToPoint2(q, &feature, &w[0], &w[1], &w[2]);
  const double tol = 1e-12 * (1.0 + expectedDist2);
  ASSERT_NEAR(dist2, expectedDist2, tol) << "q = " << q.transpose();
  ASSERT_GE(feature, 0);
  ASSERT_LE(feature, 6);
  EXPECT_NEAR(w[0] + w[1] + w[2], 1.0, 1e-12);
  const Vec3d fromWeights = w[0] * v[0] + w[1] * v[1] + w[2] * v[2];
  EXPECT_NEAR((q - fromWeights).squaredNorm(), dist2, 1e-9 * (1.0 + dist2)) << "q = " << q.transpose();
  const Vec3d fromFeature = pgo::Mesh::getClosestPointToTriangleWithFeature(q, v[0], v[1], v[2], feature);
  EXPECT_NEAR((q - fromFeature).squaredNorm(), dist2, 1e-9 * (1.0 + dist2)) << "q = " << q.transpose() << " feature " << feature;
}
}  // namespace

TEST(MeshGTest, CollisionInfoTriangleMeasuresDegenerateTrianglesExactly)
{
  {
    const TriangleWithCollisionInfo collinear(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0.5, 0, 0));
    int feature = -1;
    double a = -1, b = -1, c = -1;
    EXPECT_DOUBLE_EQ(collinear.distanceToPoint2(Vec3d(0.5, 5, 0), &feature, &a, &b, &c), 25.0);
    EXPECT_NE(feature, 6);
    const Vec3d closest = a * Vec3d(0, 0, 0) + b * Vec3d(1, 0, 0) + c * Vec3d(0.5, 0, 0);
    EXPECT_NEAR((closest - Vec3d(0.5, 0, 0)).norm(), 0.0, 1e-15);
    EXPECT_DOUBLE_EQ(collinear.distanceToPoint2(Vec3d(3, 0, 4)), 4.0 + 16.0);
  }
  {
    const TriangleWithCollisionInfo repeated(Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(1, 0, 0));
    EXPECT_DOUBLE_EQ(repeated.distanceToPoint2(Vec3d(0.5, 0, 7)), 49.0);
  }
  {
    const TriangleWithCollisionInfo point(Vec3d(1, 2, 3), Vec3d(1, 2, 3), Vec3d(1, 2, 3));
    int feature = -1;
    double a = -1, b = -1, c = -1;
    EXPECT_DOUBLE_EQ(point.distanceToPoint2(Vec3d(1, 2, 5), &feature, &a, &b, &c), 4.0);
    EXPECT_GE(feature, 0);
    EXPECT_LE(feature, 5);
    EXPECT_DOUBLE_EQ(a + b + c, 1.0);
  }

  // collinear triangles in every vertex order, off-axis, with repeated
  // vertices, and a sliver whose normal is pure rounding error
  const Vec3d dir = Vec3d(0.3, -0.8, 0.52).normalized();
  const Vec3d o(0.1, 0.2, -0.3);
  const std::vector<std::array<Vec3d, 3>> triangles = {
    { o, o + 2.0 * dir, o + 0.7 * dir },
    { o + 0.7 * dir, o, o + 2.0 * dir },
    { o + 2.0 * dir, o + 0.7 * dir, o },
    { o, o + 2.0 * dir, o + 2.0 * dir },
    { o, o, o + 2.0 * dir },
    { o, o + 2.0 * dir, o + 1.0 * dir + Vec3d(1e-17, -1e-17, 0.0) },
  };
  for (const auto &t : triangles) {
    const Vec3d v[3] = { t[0], t[1], t[2] };
    const TriangleWithCollisionInfo tri(v[0], v[1], v[2]);
    for (const Vec3d &q : makeQueryLattice(Vec3d(-2, -3, -2), Vec3d(2, 2, 2), 9))
      expectConsistentTriangleQuery(tri, v, q, bruteForceSquaredDistanceToEdges(q, v));
  }
}

TEST(MeshGTest, CollisionInfoTriangleMatchesExactDistanceForRegularTriangles)
{
  const std::vector<std::array<Vec3d, 3>> triangles = {
    { Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0) },
    { Vec3d(0.2, -0.1, 0.4), Vec3d(1.3, 0.5, -0.2), Vec3d(-0.4, 0.9, 0.7) },
    { Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0.5, 1e-4, 0) },  // thin but not degenerate
  };
  for (const auto &t : triangles) {
    const Vec3d v[3] = { t[0], t[1], t[2] };
    const TriangleWithCollisionInfo tri(v[0], v[1], v[2]);
    for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(2, 2, 2), 9))
      expectConsistentTriangleQuery(tri, v, q, pgo::Mesh::getSquaredDistanceToTriangle(q, v[0], v[1], v[2]));
  }
}

TEST(MeshGTest, InsideOutsideQueryIgnoresZeroAreaSliver)
{
  pgo::Mesh::initPredicates();

  // unit tet with its bottom face split at M, plus the zero-area sliver (A, M, B)
  const Vec3d A(0, 0, 0), B(1, 0, 0), C(0, 1, 0), D(0, 0, 1), M(0.5, 0, 0);
  const TriMeshGeo mesh({ A, B, C, D, M },
    { Vec3i(1, 2, 3), Vec3i(0, 3, 2), Vec3i(0, 1, 3), Vec3i(0, 2, 4), Vec3i(2, 1, 4), Vec3i(0, 4, 1) });
  pgo::Mesh::PointInsideOutsideQuery query(mesh);

  int wrong = 0, total = 0;
  for (const Vec3d &p : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(2, 2, 2), 23)) {
    const double margin = std::min({ p[0], p[1], p[2], 1.0 - p.sum() });
    if (std::abs(margin) < 1e-9)
      continue;
    const bool inside = margin > 0;
    if (query.isPointInside(p) != inside)
      wrong++;
    total++;
  }
  EXPECT_EQ(wrong, 0) << "out of " << total;
  EXPECT_FALSE(query.isPointInside(Vec3d(0.5, 0.5, -0.5)));
  EXPECT_TRUE(query.isPointInside(Vec3d(0.2, 0.2, 0.2)));
}

namespace
{
// independent reference: 0 if the barycentric weights are all non-negative,
// otherwise the closest of the four faces
double referenceSquaredDistanceToTet(const Vec3d &q, const Vec3d &a, const Vec3d &b, const Vec3d &c, const Vec3d &d)
{
  using pgo::Mesh::getSquaredDistanceToTriangle;
  if (pgo::Mesh::getTetDeterminant(a, b, c, d) != 0.0) {
    double w[4];
    pgo::Mesh::getTetBarycentricWeights(q, a, b, c, d, w);
    if (w[0] >= 0 && w[1] >= 0 && w[2] >= 0 && w[3] >= 0)
      return 0.0;
  }
  return std::min({ getSquaredDistanceToTriangle(q, b, c, d), getSquaredDistanceToTriangle(q, a, c, d),
    getSquaredDistanceToTriangle(q, a, b, d), getSquaredDistanceToTriangle(q, a, b, c) });
}

// Kuhn subdivision of an n^3 grid of unit cubes into 6 tets per cube, all
// with the requested orientation
pgo::Mesh::TetMeshGeo makeKuhnGrid(int n, bool positive)
{
  std::vector<Vec3d> positions;
  std::vector<pgo::Vec4i> tets;
  auto id = [n](int i, int j, int k) { return (i * (n + 1) + j) * (n + 1) + k; };
  for (int i = 0; i <= n; i++)
    for (int j = 0; j <= n; j++)
      for (int k = 0; k <= n; k++)
        positions.emplace_back(i, j, k);
  const int perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      for (int k = 0; k < n; k++)
        for (const auto &perm : perms) {
          int c[3] = { i, j, k };
          pgo::Vec4i t;
          t[0] = id(c[0], c[1], c[2]);
          for (int s = 0; s < 3; s++) {
            c[perm[s]]++;
            t[s + 1] = id(c[0], c[1], c[2]);
          }
          const double det = pgo::Mesh::getTetDeterminant(positions[t[0]], positions[t[1]], positions[t[2]], positions[t[3]]);
          if ((det > 0) != positive)
            std::swap(t[2], t[3]);
          tets.push_back(t);
        }
  return pgo::Mesh::TetMeshGeo(positions, tets);
}
}  // namespace

TEST(MeshGTest, SquaredDistanceToTetIsExactForAnyOrientationAndShape)
{
  using pgo::Mesh::getSquaredDistanceToTet;

  // flat, positively oriented: the first separating face is far from the closest one
  const Vec3d a(0, 0, 0), b(10, 0, 0), c(5, 0.1, 0), d(5, 0.05, 1);
  ASSERT_GT(pgo::Mesh::getTetDeterminant(a, b, c, d), 0.0);
  EXPECT_NEAR(getSquaredDistanceToTet(Vec3d(8, 1, 0.5), a, b, c, d), referenceSquaredDistanceToTet(Vec3d(8, 1, 0.5), a, b, c, d), 1e-12);
  EXPECT_LT(getSquaredDistanceToTet(Vec3d(8, 1, 0.5), a, b, c, d), 1.0);

  // negatively oriented unit tet: interior points are at distance 0
  const Vec3d A(0, 0, 0), B(1, 0, 0), C(0, 1, 0), D(0, 0, 1);
  ASSERT_LT(pgo::Mesh::getTetDeterminant(A, B, D, C), 0.0);
  EXPECT_EQ(getSquaredDistanceToTet(Vec3d(0.1, 0.1, 0.1), A, B, D, C), 0.0);
  EXPECT_EQ(getSquaredDistanceToTet(Vec3d(0.1, 0.1, 0.1), A, B, C, D), 0.0);
  EXPECT_NEAR(getSquaredDistanceToTet(Vec3d(-1, 0.2, 0.2), A, B, D, C), 1.0, 1e-15);

  // exactly flat tet (four coplanar points): distance to the quadrilateral they span
  const Vec3d P(0, 0, 0), Q(2, 0, 0), R(2, 2, 0), S(0, 2, 0);
  EXPECT_EQ(pgo::Mesh::getTetDeterminant(P, Q, R, S), 0.0);
  EXPECT_NEAR(getSquaredDistanceToTet(Vec3d(1.5, 1.6, 3), P, Q, R, S), 9.0, 1e-12);
  EXPECT_NEAR(getSquaredDistanceToTet(Vec3d(1.5, 1.6, 0), P, Q, R, S), 0.0, 1e-24);
  EXPECT_NEAR(getSquaredDistanceToTet(Vec3d(3, 1, 0), P, Q, R, S), 1.0, 1e-12);

  const std::vector<std::array<Vec3d, 4>> tets = {
    { a, b, c, d },
    { a, b, d, c },
    { A, B, C, D },
    { A, B, D, C },
    { Vec3d(0.3, -0.2, 0.1), Vec3d(1.4, 0.3, -0.3), Vec3d(0.1, 1.2, 0.4), Vec3d(0.6, 0.4, 1.5) },
    { Vec3d(0.3, -0.2, 0.1), Vec3d(0.1, 1.2, 0.4), Vec3d(1.4, 0.3, -0.3), Vec3d(0.6, 0.4, 1.5) },
    { P, Q, R, S },
  };
  for (size_t ti = 0; ti < tets.size(); ti++) {
    const auto &t = tets[ti];
    for (const Vec3d &q : makeQueryLattice(Vec3d(-2, -2, -2), Vec3d(11, 3, 3), 13)) {
      const double expected = referenceSquaredDistanceToTet(q, t[0], t[1], t[2], t[3]);
      ASSERT_NEAR(getSquaredDistanceToTet(q, t[0], t[1], t[2], t[3]), expected, 1e-12 * (1.0 + expected))
        << "tet " << ti << ", q = " << q.transpose();
    }
  }
}

TEST(MeshGTest, ClosestTetQueryFindsTheContainingTetForEitherOrientation)
{
  for (bool positive : { true, false }) {
    const pgo::Mesh::TetMeshGeo mesh = makeKuhnGrid(3, positive);
    pgo::Mesh::TetMeshBVTree tree;
    tree.buildByInertiaPartition(mesh.ref());

    int wrong = 0, total = 0;
    for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(4, 4, 4), 15)) {
      double best = std::numeric_limits<double>::infinity();
      for (int e = 0; e < mesh.numTets(); e++)
        best = std::min(best, referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)));
      const int e = tree.getClosestTet(mesh.ref(), q);
      ASSERT_GE(e, 0);
      const double got = referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3));
      if (got > best + 1e-12)
        wrong++;
      total++;
    }
    EXPECT_EQ(wrong, 0) << (positive ? "positive" : "negative") << " orientation, out of " << total;
  }
}

namespace
{
// writes an OBJ file into a fresh temporary directory and loads it
struct ObjLoadResult
{
  bool ok = false;
  TriMeshGeo mesh;
};

ObjLoadResult loadObjText(const std::string &name, const std::string &text, const TriMeshGeo &initial = TriMeshGeo())
{
  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
    ("libpgo-mesh-gtest-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  std::filesystem::create_directories(dir);
  const std::filesystem::path path = dir / (name + ".obj");
  {
    std::ofstream out(path);
    out << text;
  }
  ObjLoadResult result;
  result.mesh = initial;
  result.ok = result.mesh.load(path.string());
  std::filesystem::remove_all(dir);
  return result;
}
}  // namespace

TEST(MeshGTest, ObjLoaderRejectsOutOfRangeFaceIndices)
{
  const std::string vertices = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\n";

  const ObjLoadResult good = loadObjText("good", vertices + "f 1 2 3\nf 1 -1 2\n");
  ASSERT_TRUE(good.ok);
  ASSERT_EQ(good.mesh.numVertices(), 4);
  ASSERT_EQ(good.mesh.numTriangles(), 2);
  EXPECT_EQ(good.mesh.tri(0), Vec3i(0, 1, 2));
  EXPECT_EQ(good.mesh.tri(1), Vec3i(0, 3, 1));

  // quads and polygons are still triangulated
  const ObjLoadResult quad = loadObjText("quad", vertices + "f 1 2 3 4\n");
  ASSERT_TRUE(quad.ok);
  EXPECT_EQ(quad.mesh.numTriangles(), 2);
  for (int t = 0; t < quad.mesh.numTriangles(); t++)
    for (int i = 0; i < 3; i++) {
      EXPECT_GE(quad.mesh.tri(t)[i], 0);
      EXPECT_LT(quad.mesh.tri(t)[i], 4);
    }

  for (const std::string &face : { "f 1 2 400\n", "f 1 2 5\n", "f 1 2 -9\n", "f 1 2 3\nf 2 3 400\n", "f 1 2 3 400\n", "f 1 2 3 4 400\n" }) {
    const ObjLoadResult bad = loadObjText("bad", vertices + face);
    EXPECT_FALSE(bad.ok) << face;
  }

  // a rejected file leaves the mesh untouched
  const ObjLoadResult kept = loadObjText("kept", vertices + "f 1 2 400\n", makeUnitSquareMesh());
  EXPECT_FALSE(kept.ok);
  EXPECT_EQ(kept.mesh.numVertices(), 4);
  EXPECT_EQ(kept.mesh.numTriangles(), 2);
  EXPECT_EQ(kept.mesh.tri(1), Vec3i(0, 2, 3));
}

TEST(MeshGTest, HalfSpaceBoxTestUsesTheBoxDepth)
{
  using pgo::Mesh::HalfSpace;

  // HalfSpace(n, d) holds the points with n.x + d <= 0; this box spans z in [5, 6]
  const pgo::Mesh::BoundingBox box(Vec3d(0, 0, 5), Vec3d(1, 1, 6));
  EXPECT_FALSE(HalfSpace(Vec3d(0, 0, 1), -2.0).intersect(box));  // z <= 2
  EXPECT_TRUE(HalfSpace(Vec3d(0, 0, 1), -5.5).intersect(box));   // z <= 5.5
  EXPECT_TRUE(HalfSpace(Vec3d(0, 0, -1), 5.5).intersect(box));   // z >= 5.5
  EXPECT_FALSE(HalfSpace(Vec3d(0, 0, -1), 7.0).intersect(box));  // z >= 7
  EXPECT_TRUE(HalfSpace(Vec3d(1, 1, 1), -7.5).intersect(box));   // x + y + z <= 7.5
  EXPECT_FALSE(HalfSpace(Vec3d(1, 1, 1), -4.5).intersect(box));  // x + y + z <= 4.5

  // a range query prunes the tree with that box test
  std::vector<Vec3d> vertices;
  for (int i = 0; i <= 10; i++)
    for (int j = 0; j <= 10; j++)
      for (int k = 0; k <= 10; k++)
        vertices.emplace_back(0.1 * i, 0.1 * j, 5.0 + 0.1 * k);
  pgo::Mesh::VertexBVTree tree;
  tree.buildOctree(vertices);

  const HalfSpace upper(Vec3d(0, 0, -1), 5.55);  // z >= 5.55
  std::vector<int> found;
  tree.rangeQuery(vertices, upper, found);
  std::sort(found.begin(), found.end());
  found.erase(std::unique(found.begin(), found.end()), found.end());

  std::vector<int> expected;
  for (int i = 0; i < static_cast<int>(vertices.size()); i++)
    if (vertices[i][2] >= 5.55)
      expected.push_back(i);
  ASSERT_EQ(expected.size(), 11u * 11u * 5u);
  EXPECT_EQ(found, expected);
}

TEST(MeshGTest, ClosestTetQueryWorksOnTheExactOctree)
{
  for (bool positive : { true, false }) {
    const pgo::Mesh::TetMeshGeo mesh = makeKuhnGrid(3, positive);
    pgo::Mesh::TetMeshBVTree tree;
    tree.buildExactOctree(mesh.ref());

    int wrong = 0, total = 0;
    for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(4, 4, 4), 15)) {
      double best = std::numeric_limits<double>::infinity();
      for (int e = 0; e < mesh.numTets(); e++)
        best = std::min(best, referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)));
      const int e = tree.getClosestTet(mesh.ref(), q);
      ASSERT_GE(e, 0);
      ASSERT_LT(e, mesh.numTets());
      const double got = referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3));
      if (got > best + 1e-12)
        wrong++;
      total++;
    }
    EXPECT_EQ(wrong, 0) << (positive ? "positive" : "negative") << " orientation, out of " << total;
  }
}

TEST(MeshGTest, ClosestTetQueryHonorsElementFlagsForEitherBuild)
{
  const pgo::Mesh::TetMeshGeo mesh = makeKuhnGrid(2, true);
  std::vector<int> flags(mesh.numTets());
  for (int e = 0; e < mesh.numTets(); e++)
    flags[e] = (e % 3 == 0);

  for (bool exactOctree : { false, true }) {
    pgo::Mesh::TetMeshBVTree tree;
    tree.setElementFlags(static_cast<int>(flags.size()), flags.data());
    if (exactOctree)
      tree.buildExactOctree(mesh.ref());
    else
      tree.buildByInertiaPartition(mesh.ref());

    for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(3, 3, 3), 9)) {
      double best = std::numeric_limits<double>::infinity();
      for (int e = 0; e < mesh.numTets(); e++)
        if (flags[e])
          best = std::min(best, referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)));
      const int e = tree.getClosestTet(mesh.ref(), q);
      ASSERT_GE(e, 0);
      ASSERT_LT(e, mesh.numTets());
      EXPECT_TRUE(flags[e]) << (exactOctree ? "exact octree" : "inertia partition") << ", q = " << q.transpose();
      EXPECT_LE(referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)), best + 1e-12);
    }
  }
}

TEST(MeshGTest, ClosestTetQueryHonorsElementFlagsSetAfterTheBuild)
{
  const pgo::Mesh::TetMeshGeo mesh = makeKuhnGrid(3, true);
  const int numTets = mesh.numTets();

  // every third tet, and a single tet in a corner of the grid
  std::vector<int> everyThird(numTets), oneCorner(numTets, 0);
  for (int e = 0; e < numTets; e++)
    everyThird[e] = (e % 3 == 0);
  oneCorner[0] = 1;

  for (bool exactOctree : { false, true }) {
    for (const std::vector<int> *flags : { &everyThird, &oneCorner }) {
      SCOPED_TRACE(std::string(exactOctree ? "exact octree" : "inertia partition") + (flags == &oneCorner ? ", one tet" : ", every third tet"));
      // the tree holds every tet; the flags only arrive afterwards
      pgo::Mesh::TetMeshBVTree tree;
      if (exactOctree)
        tree.buildExactOctree(mesh.ref());
      else
        tree.buildByInertiaPartition(mesh.ref());
      tree.setElementFlags(numTets, flags->data());

      int wrong = 0, total = 0;
      for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(4, 4, 4), 11)) {
        double best = std::numeric_limits<double>::infinity();
        for (int e = 0; e < numTets; e++)
          if ((*flags)[e])
            best = std::min(best, referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)));
        const int e = tree.getClosestTet(mesh.ref(), q);
        ASSERT_GE(e, 0) << "q = " << q.transpose();
        ASSERT_LT(e, numTets);
        if (!(*flags)[e] || referenceSquaredDistanceToTet(q, mesh.pos(e, 0), mesh.pos(e, 1), mesh.pos(e, 2), mesh.pos(e, 3)) > best + 1e-12)
          wrong++;
        total++;
      }
      EXPECT_EQ(wrong, 0) << "out of " << total;
    }
  }
}

TEST(MeshGTest, RemoveIdenticalVerticesMergesEveryDuplicate)
{
  const std::vector<Vec3d> vertices = {
    Vec3d(0, 0, 0), Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(1, 0, 0), Vec3d(2, 0, 0), Vec3d(2, 0, 0), Vec3d(1, 0, 0),
  };
  const TriMeshGeo mesh(vertices, { Vec3i(0, 2, 4), Vec3i(1, 3, 5), Vec3i(6, 4, 0) });

  std::vector<int> newToOld, oldToNew;
  const TriMeshGeo merged = pgo::Mesh::removeIdenticalVertices(mesh.ref(), &newToOld, &oldToNew);
  ASSERT_EQ(merged.numVertices(), 3);
  ASSERT_EQ(newToOld.size(), 3u);
  ASSERT_EQ(oldToNew.size(), vertices.size());
  for (int i = 0; i < merged.numVertices(); i++)
    EXPECT_EQ(merged.pos(i), vertices[newToOld[i]]);
  for (size_t i = 0; i < vertices.size(); i++) {
    ASSERT_GE(oldToNew[i], 0);
    ASSERT_LT(oldToNew[i], 3);
    EXPECT_EQ(merged.pos(oldToNew[i]), vertices[i]);
  }
  ASSERT_EQ(merged.numTriangles(), 3);
  EXPECT_EQ(merged.tri(0), merged.tri(1));
  for (int t = 0; t < mesh.numTriangles(); t++)
    for (int k = 0; k < 3; k++)
      EXPECT_EQ(merged.pos(merged.tri(t)[k]), mesh.pos(t, k));

  newToOld.assign(5, 99);
  oldToNew.assign(5, 99);
  const std::vector<Vec3d> unique = pgo::Mesh::removeIdenticalVertices(vertices, &newToOld, &oldToNew);
  ASSERT_EQ(unique.size(), 3u);
  ASSERT_EQ(newToOld.size(), 3u);
  ASSERT_EQ(oldToNew.size(), vertices.size());
  for (size_t i = 0; i < unique.size(); i++)
    EXPECT_EQ(unique[i], vertices[newToOld[i]]);
  for (size_t i = 0; i < vertices.size(); i++) {
    ASSERT_GE(oldToNew[i], 0);
    ASSERT_LT(oldToNew[i], 3);
    EXPECT_EQ(unique[oldToNew[i]], vertices[i]);
  }
}

TEST(MeshGTest, BinaryObjSaveReportsWriteErrors)
{
  // large enough that the vertex block does not fit in the stdio buffer
  std::vector<Vec3d> vertices;
  std::vector<Vec3i> triangles;
  for (int i = 0; i < 2000; i++)
    vertices.emplace_back(i, (i % 7) * 0.5, (i % 3) * 0.25);
  for (int i = 0; i + 2 < 2000; i++)
    triangles.emplace_back(i, i + 1, i + 2);
  const TriMeshGeo large(vertices, triangles);
  const TriMeshGeo small = makeUnitSquareMesh();

  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
    ("libpgo-mesh-gtest-objb-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  std::filesystem::create_directories(dir);

  // a successful save writes as many bytes as its header announces
  const std::filesystem::path good = dir / "good.objb";
  ASSERT_TRUE(large.save(good.string()));
  {
    std::ifstream in(good, std::ios::binary);
    unsigned int headerBytes = 0;
    in.read(reinterpret_cast<char *>(&headerBytes), sizeof(headerBytes));
    EXPECT_EQ(static_cast<std::uintmax_t>(headerBytes), std::filesystem::file_size(good));
  }

  // a file that cannot be created
  EXPECT_FALSE(large.save((dir / "missing" / "bad.objb").string()));

  // a device that accepts the open but fails every write
  if (std::filesystem::exists("/dev/full")) {
    const std::filesystem::path full = dir / "full.objb";
    std::filesystem::create_symlink("/dev/full", full);
    EXPECT_FALSE(large.save(full.string()));
    EXPECT_FALSE(small.save(full.string()));
  }
  std::filesystem::remove_all(dir);
}

TEST(MeshGTest, AsciiObjSaveReportsWriteErrors)
{
  const TriMeshGeo mesh = makeUnitSquareMesh();
  const std::filesystem::path dir = std::filesystem::temp_directory_path() /
    ("libpgo-mesh-gtest-obj-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  std::filesystem::create_directories(dir);

  const std::filesystem::path good = dir / "good.obj";
  ASSERT_TRUE(mesh.save(good.string()));
  TriMeshGeo loaded;
  ASSERT_TRUE(loaded.load(good.string()));
  EXPECT_EQ(loaded.numVertices(), mesh.numVertices());
  EXPECT_EQ(loaded.numTriangles(), mesh.numTriangles());

  EXPECT_FALSE(mesh.save((dir / "missing" / "bad.obj").string()));

  // a device that accepts the open but fails every write
  if (std::filesystem::exists("/dev/full")) {
    const std::filesystem::path full = dir / "full.obj";
    std::filesystem::create_symlink("/dev/full", full);
    EXPECT_FALSE(mesh.save(full.string()));
  }
  std::filesystem::remove_all(dir);
}

TEST(MeshGTest, BoxInertiaTensorMatchesTheClosedForm)
{
  using pgo::Mesh::getBoxInertiaTensorAroundCOM;
  using pgo::Mesh::shiftInertiaTensorAroundMassCenterToReferencePoint;

  // solid box of sides (w, h, d) and mass m: m/12 diag(h^2 + d^2, w^2 + d^2, w^2 + h^2)
  const Vec3d side(1.0, 2.0, 3.0);
  const double mass = side.prod();
  const pgo::Mat3d I = getBoxInertiaTensorAroundCOM(side, mass);
  pgo::Mat3d expected = pgo::Mat3d::Zero();
  expected.diagonal() = Vec3d(6.5, 5.0, 2.5);
  EXPECT_LT((I - expected).norm(), 1e-12) << I;

  // the box is also the union of its two halves along each axis
  for (int axis = 0; axis < 3; axis++) {
    Vec3d halfSide = side, offset = Vec3d::Zero();
    halfSide[axis] *= 0.5;
    offset[axis] = 0.5 * halfSide[axis];
    const pgo::Mat3d halfI = getBoxInertiaTensorAroundCOM(halfSide, 0.5 * mass);
    const pgo::Mat3d sum = shiftInertiaTensorAroundMassCenterToReferencePoint(halfI, 0.5 * mass, offset) +
      shiftInertiaTensorAroundMassCenterToReferencePoint(halfI, 0.5 * mass, -offset);
    EXPECT_LT((sum - I).norm(), 1e-12) << "split along axis " << axis << "\n"
                                       << sum;
  }
}

TEST(MeshGTest, TetInertiaTensorHasTheProductsOfInertiaInPlace)
{
  // corner tet with legs (a, b, c) on the axes: around the origin, I_xy = -m ab / 20,
  // I_xz = -m ac / 20, I_yz = -m bc / 20 and I_xx = m (b^2 + c^2) / 10
  const double a = 2, b = 1, c = 3, m = a * b * c / 6;
  const Vec3d o(0, 0, 0), x(a, 0, 0), y(0, b, 0), z(0, 0, c);
  const pgo::Mat3d I = pgo::Mesh::getTetInertiaTensorAroudOrigin(o, x, y, z, pgo::Mesh::getTetDeterminant(o, x, y, z));
  EXPECT_NEAR(I(0, 1), -m * a * b / 20, 1e-12);
  EXPECT_NEAR(I(0, 2), -m * a * c / 20, 1e-12);
  EXPECT_NEAR(I(1, 2), -m * b * c / 20, 1e-12);
  EXPECT_NEAR(I(0, 0), m * (b * b + c * c) / 10, 1e-12);
  EXPECT_NEAR(I(1, 1), m * (a * a + c * c) / 10, 1e-12);
  EXPECT_NEAR(I(2, 2), m * (a * a + b * b) / 10, 1e-12);
  EXPECT_LT((I - I.transpose()).norm(), 1e-15);

  // the six positively oriented Kuhn tets of a box add up to the box
  const Vec3d side(1.0, 2.0, 3.0);
  const Vec3d center = 0.5 * side;
  const int perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
  pgo::Mat3d sum = pgo::Mat3d::Zero();
  for (const auto &perm : perms) {
    Vec3d v[4];
    v[0] = Vec3d::Zero();
    for (int s = 0; s < 3; s++) {
      v[s + 1] = v[s];
      v[s + 1][perm[s]] = side[perm[s]];
    }
    if (pgo::Mesh::getTetDeterminant(v[0], v[1], v[2], v[3]) < 0)
      std::swap(v[2], v[3]);
    sum += pgo::Mesh::shiftInertiaTensorAroundMassCenterToReferencePoint(pgo::Mesh::getTetInertiaTensorAroundCOM(v[0], v[1], v[2], v[3]),
      pgo::Mesh::getTetVolume(v[0], v[1], v[2], v[3]), center - pgo::Mesh::getTetCenterOfMass(v[0], v[1], v[2], v[3]));
  }
  const pgo::Mat3d box = pgo::Mesh::getBoxInertiaTensorAroundCOM(side, side.prod());
  EXPECT_LT((sum - box).norm(), 1e-12) << sum;

  // the solid inertia of a closed mesh, built from signed tets, for the same box away from the origin
  const Vec3d lo(0.5, -2.0, 1.5);
  std::vector<Vec3d> vertices;
  for (int i = 0; i < 8; i++)
    vertices.push_back(lo + Vec3d((i & 1) ? side[0] : 0, (i & 2) ? side[1] : 0, (i & 4) ? side[2] : 0));
  const TriMeshGeo boxMesh(vertices, { Vec3i(0, 2, 3), Vec3i(0, 3, 1), Vec3i(4, 5, 7), Vec3i(4, 7, 6), Vec3i(0, 1, 5), Vec3i(0, 5, 4),
                                       Vec3i(2, 6, 7), Vec3i(2, 7, 3), Vec3i(0, 4, 6), Vec3i(0, 6, 2), Vec3i(1, 3, 7), Vec3i(1, 7, 5) });
  double mass = 0;
  Vec3d com;
  pgo::Mat3d inertia;
  boxMesh.ref().computeSolidInertiaParameters(mass, com, inertia);
  EXPECT_NEAR(mass, side.prod(), 1e-12);
  EXPECT_LT((com - (lo + center)).norm(), 1e-12);
  EXPECT_LT((inertia - box).norm(), 1e-10) << inertia;
}

TEST(MeshGTest, TetInertiaPartitionSplitsAlongTheAxisOfLeastInertia)
{
  // Four thin needles of length L along z, centered at (+-1, 0, +-h). As
  // solids they have I_xx = 4 h^2 + 4 (3 L^2 / 80) = 4.96 and I_zz = 4.00
  // (per unit mass), so the first split is across z. Counting each needle's
  // own inertia only a sixth as much (I_xx = 2.96) would split across x.
  const double L = 4, w = 0.01, h = 0.8;
  const Vec3d centers[4] = { Vec3d(-1, 0, -h), Vec3d(-1, 0, h), Vec3d(1, 0, -h), Vec3d(1, 0, h) };
  const Vec3d needle[4] = { Vec3d(0, 0, 0), Vec3d(w, 0, 0), Vec3d(0, w, 0), Vec3d(0, 0, L) };
  const Vec3d needleCenter = pgo::Mesh::getTetCenterOfMass(needle[0], needle[1], needle[2], needle[3]);
  std::vector<Vec3d> positions;
  std::vector<pgo::Vec4i> tets;
  for (const Vec3d &c : centers) {
    const int base = static_cast<int>(positions.size());
    for (const Vec3d &v : needle)
      positions.push_back(c + v - needleCenter);
    tets.emplace_back(base, base + 1, base + 2, base + 3);
  }
  const pgo::Mesh::TetMeshGeo mesh(positions, tets);

  pgo::Mesh::TetMeshBVTree tree;
  tree.buildByInertiaPartition(mesh.ref(), INT_MAX, 2);
  const int root = tree.getRootNodeID();
  ASSERT_EQ(tree.getNumChildNodes(root), 2);
  for (int j = 0; j < 2; j++) {
    const int child = tree.getChildNodeID(root, j);
    ASSERT_EQ(tree.getNumElements(child), 2);
    const int a = tree.getElementID(child, 0), b = tree.getElementID(child, 1);
    EXPECT_EQ(centers[a][2] > 0, centers[b][2] > 0) << "child " << j << " holds needles " << a << " and " << b;
  }
}

TEST(MeshGTest, ORectKeyReverseFlipsTheCycle)
{
  using pgo::Mesh::OEdgeKey;
  using pgo::Mesh::ORectKey;
  const std::array<int, 4> quads[] = { { 0, 1, 2, 3 }, { 5, 2, 7, 3 }, { 9, 4, 6, 1 } };
  for (const auto &q : quads) {
    const ORectKey key(q[0], q[1], q[2], q[3]);
    ORectKey reversed = key;
    reversed.reverse();
    EXPECT_TRUE(reversed == key.getReversedRectKey());
    EXPECT_TRUE(reversed == ORectKey(q[3], q[2], q[1], q[0]));
    // every directed edge of the quad appears flipped in the reversed key
    for (int i = 0; i < 4; i++) {
      const OEdgeKey edge = key.oEdgeKey(i);
      bool found = false;
      for (int j = 0; j < 4; j++)
        found = found || reversed.oEdgeKey(j) == OEdgeKey(edge[1], edge[0]);
      EXPECT_TRUE(found) << "edge " << i << " of quad " << q[0] << " " << q[1] << " " << q[2] << " " << q[3];
    }
    reversed.reverse();
    EXPECT_TRUE(reversed == key);
  }
}

TEST(MeshGTest, TetBoundaryFacesAreTheUnsharedFacesFacingOutward)
{
  const int n = 2;
  const pgo::Mesh::TetMeshGeo mesh = makeKuhnGrid(n, true);
  std::vector<pgo::Vec4i> tets;
  for (int e = 0; e < mesh.numTets(); e++)
    tets.push_back(mesh.tet(e));
  const pgo::Mesh::TetNeighbor neighbor(tets);

  // neighbors share the face opposite the corresponding vertex, and know each other
  int numInteriorFaces = 0;
  for (int e = 0; e < mesh.numTets(); e++)
    for (int i = 0; i < 4; i++) {
      const int nbr = neighbor.getTetNeighbors(e)[i];
      if (nbr < 0)
        continue;
      ASSERT_LT(nbr, mesh.numTets());
      ASSERT_NE(nbr, e);
      numInteriorFaces++;
      int shared = 0;
      for (int j = 0; j < 4; j++)
        if (j != i && (tets[nbr].array() == tets[e][j]).any())
          shared++;
      EXPECT_EQ(shared, 3) << "tet " << e << " face " << i << " neighbor " << nbr;
      EXPECT_FALSE((tets[nbr].array() == tets[e][i]).any()) << "tet " << e << " face " << i << " neighbor " << nbr;
      EXPECT_TRUE((neighbor.getTetNeighbors(nbr).array() == e).any()) << "tet " << e << " neighbor " << nbr;
    }
  EXPECT_EQ(numInteriorFaces + 12 * n * n, 4 * mesh.numTets());

  const auto boundary = neighbor.findTetBoundaries(tets);

  // the boundary of the grid is the surface of the cube [0, n]^3: 6 sides of n^2 squares, two triangles each
  ASSERT_EQ(boundary.size(), static_cast<size_t>(12 * n * n));
  std::vector<pgo::Mesh::UTriKey> seen;
  for (const auto &[tetID, face] : boundary) {
    const Vec3d a = mesh.pos(face[0]), b = mesh.pos(face[1]), c = mesh.pos(face[2]);
    // the face belongs to the tet it is reported with
    int opposite = -1;
    for (int i = 0; i < 4; i++) {
      const int v = tets[tetID][i];
      if (v != face[0] && v != face[1] && v != face[2])
        opposite = v;
    }
    ASSERT_GE(opposite, 0) << "face is not a face of tet " << tetID;
    // it lies on a side of the cube
    bool onSide = false;
    for (int axis = 0; axis < 3; axis++)
      for (double side : { 0.0, double(n) })
        onSide = onSide || (a[axis] == side && b[axis] == side && c[axis] == side);
    EXPECT_TRUE(onSide) << "interior face " << face << " of tet " << tetID;
    // and it faces away from the rest of its tet
    EXPECT_GT(pgo::Mesh::getTriangleScaledNormal(a, b, c).dot(a - mesh.pos(opposite)), 0.0) << "face " << face << " of tet " << tetID;
    seen.emplace_back(face[0], face[1], face[2]);
  }
  std::sort(seen.begin(), seen.end());
  EXPECT_TRUE(std::adjacent_find(seen.begin(), seen.end()) == seen.end());
}

TEST(MeshGTest, TriangulatePolygonRobustKeepsDegeneratePolygons)
{
  using pgo::Mesh::triangulatePolygonRobust;
  EXPECT_TRUE(triangulatePolygonRobust({}).empty());
  const std::vector<Vec3i> point = triangulatePolygonRobust({ 7 });
  ASSERT_EQ(point.size(), 1u);
  EXPECT_EQ(point[0], Vec3i(7, 7, 7));
  const std::vector<Vec3i> segment = triangulatePolygonRobust({ 7, 9 });
  ASSERT_EQ(segment.size(), 1u);
  EXPECT_EQ(segment[0], Vec3i(7, 9, 9));
  const std::vector<Vec3i> quad = triangulatePolygonRobust({ 1, 2, 3, 4 });
  ASSERT_EQ(quad.size(), 2u);
  EXPECT_EQ(quad[0], Vec3i(1, 2, 3));
  EXPECT_EQ(quad[1], Vec3i(1, 3, 4));
}

TEST(MeshGTest, CollisionInfoClosestTriangleQueryReturnsWeightsOfTheClosestPoint)
{
  const TriMeshGeo mesh = makeUnitSquareMesh();
  TriMeshBVTree tree;
  tree.buildByInertiaPartition(mesh.ref());
  std::vector<TriangleWithCollisionInfo> triangles;
  for (int t = 0; t < mesh.numTriangles(); t++)
    triangles.emplace_back(mesh.pos(t, 0), mesh.pos(t, 1), mesh.pos(t, 2));

  std::vector<std::tuple<double, double, int>> nodeStack;
  for (const Vec3d &q : makeQueryLattice(Vec3d(-1, -1, -1), Vec3d(2, 2, 1), 9)) {
    const auto got = tree.closestTriangleQuery(triangles.data(), q, nodeStack);
    const auto reference = tree.closestTriangleQuery(mesh.ref(), q);
    ASSERT_GE(got.triID, 0);
    EXPECT_NEAR(got.dist2, reference.dist2, 1e-12) << "q = " << q.transpose();
    EXPECT_NEAR((got.closestPosition - q).squaredNorm(), got.dist2, 1e-12) << "q = " << q.transpose();

    const Vec3d &w = got.triBaryWeight;
    EXPECT_NEAR(w.sum(), 1.0, 1e-12);
    EXPECT_GE(w.minCoeff(), -1e-12) << "q = " << q.transpose() << ", weights " << w.transpose();
    const Vec3d fromWeights = w[0] * mesh.pos(got.triID, 0) + w[1] * mesh.pos(got.triID, 1) + w[2] * mesh.pos(got.triID, 2);
    EXPECT_LT((fromWeights - got.closestPosition).norm(), 1e-12) << "q = " << q.transpose() << ", weights " << w.transpose();
  }
}

TEST(MeshGTest, PseudoNormalsReportDegenerateTrianglesFromEveryLoop)
{
  // many zero-area triangles, each with its own vertices, so the error is
  // raised from many parallel iterations at once
  std::vector<Vec3d> vertices;
  std::vector<Vec3i> triangles;
  for (int i = 0; i < 4000; i++) {
    vertices.emplace_back(i, 0, 0);
    vertices.emplace_back(i + 0.5, 0, 0);
    vertices.emplace_back(i + 1, 0, 0);
    triangles.emplace_back(3 * i, 3 * i + 1, 3 * i + 2);
  }
  const TriMeshGeo degenerate(vertices, triangles);
  const TriMeshNeighbor degenerateNeighbor(degenerate);
  pgo::Mesh::TriMeshPseudoNormal normals;
  EXPECT_EQ(normals.buildPseudoNormals(degenerate.ref(), &degenerateNeighbor), 1);
  EXPECT_EQ(normals.buildPseudoNormals(degenerate.ref()), 1);

  // a closed tet surface is fine
  const TriMeshGeo tet({ Vec3d(0, 0, 0), Vec3d(1, 0, 0), Vec3d(0, 1, 0), Vec3d(0, 0, 1) },
    { Vec3i(1, 2, 3), Vec3i(0, 3, 2), Vec3i(0, 1, 3), Vec3i(0, 2, 1) });
  const TriMeshNeighbor tetNeighbor(tet);
  EXPECT_EQ(normals.buildPseudoNormals(tet.ref(), &tetNeighbor), 0);
  EXPECT_EQ(normals.buildPseudoNormals(tet.ref()), 0);
  EXPECT_LT((normals.vtxNormal(0) + Vec3d(1, 1, 1).normalized()).norm(), 1e-12);
}
