#include <gtest/gtest.h>

#include "tetMeshOccupation.h"
#include "geometryQuery.h"

#include <tbb/global_control.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
using pgo::Vec3d;
using pgo::Vec3i;
using pgo::Vec4i;

struct Grid
{
  std::vector<Vec3d> vertices;
  std::vector<Vec4i> tets;
};

// Kuhn subdivision of an n^3 grid of unit cubes, six tets per cube
Grid makeKuhnGrid(int n)
{
  Grid g;
  auto id = [n](int i, int j, int k) { return (i * (n + 1) + j) * (n + 1) + k; };
  for (int i = 0; i <= n; i++)
    for (int j = 0; j <= n; j++)
      for (int k = 0; k <= n; k++)
        g.vertices.emplace_back(i, j, k);
  const int perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      for (int k = 0; k < n; k++)
        for (const auto &perm : perms) {
          int c[3] = { i, j, k };
          Vec4i t;
          t[0] = id(c[0], c[1], c[2]);
          for (int s = 0; s < 3; s++) {
            c[perm[s]]++;
            t[s + 1] = id(c[0], c[1], c[2]);
          }
          g.tets.push_back(t);
        }
  return g;
}

// closed, outward-facing triangle mesh of the box [lo, hi]
void makeBoxSurface(const Vec3d &lo, const Vec3d &hi, std::vector<Vec3d> &vertices, std::vector<Vec3i> &triangles)
{
  vertices.clear();
  for (int i = 0; i < 8; i++)
    vertices.emplace_back((i & 1) ? hi[0] : lo[0], (i & 2) ? hi[1] : lo[1], (i & 4) ? hi[2] : lo[2]);
  triangles = {
    Vec3i(0, 2, 3), Vec3i(0, 3, 1), Vec3i(4, 5, 7), Vec3i(4, 7, 6), Vec3i(0, 1, 5), Vec3i(0, 5, 4),
    Vec3i(2, 6, 7), Vec3i(2, 7, 3), Vec3i(0, 4, 6), Vec3i(0, 6, 2), Vec3i(1, 3, 7), Vec3i(1, 7, 5),
  };
}

const Vec3d boxLo(0.5, 0.75, 1.0), boxHi(2.75, 3.0, 2.5);
constexpr double minThreshold = 1e-3;
constexpr int sampleCount = 48;

std::vector<double> occupationOfBox(const Grid &g)
{
  const Vec3d bb[2] = { boxLo, boxHi };
  std::vector<double> weights(g.tets.size(), -1.0);
  pgo::SolidDeformationModel::computeTetMeshOccupation(static_cast<int>(g.vertices.size()), g.vertices.data(),
    static_cast<int>(g.tets.size()), g.tets.data(), bb, minThreshold, sampleCount, weights.data());
  return weights;
}

std::vector<double> occupationOfSurface(const Grid &g)
{
  std::vector<Vec3d> surfaceVertices;
  std::vector<Vec3i> surfaceTriangles;
  makeBoxSurface(boxLo, boxHi, surfaceVertices, surfaceTriangles);
  std::vector<double> weights(g.tets.size(), -1.0);
  pgo::SolidDeformationModel::computeTetMeshOccupation(static_cast<int>(g.vertices.size()), g.vertices.data(),
    static_cast<int>(g.tets.size()), g.tets.data(), static_cast<int>(surfaceVertices.size()), surfaceVertices.data(),
    static_cast<int>(surfaceTriangles.size()), surfaceTriangles.data(), minThreshold, sampleCount, weights.data());
  return weights;
}

// every weight is a sample fraction clamped from below; tets entirely inside or
// outside the box get exact answers, and the weighted volume matches the box
void expectPlausibleOccupation(const Grid &g, const std::vector<double> &weights)
{
  double occupiedVolume = 0;
  for (size_t e = 0; e < g.tets.size(); e++) {
    const Vec3d *v[4];
    Vec3d lo = g.vertices[g.tets[e][0]], hi = lo;
    for (int i = 0; i < 4; i++) {
      v[i] = &g.vertices[g.tets[e][i]];
      lo = lo.cwiseMin(*v[i]);
      hi = hi.cwiseMax(*v[i]);
    }
    ASSERT_GE(weights[e], minThreshold);
    ASSERT_LE(weights[e], 1.0);
    const double samples = weights[e] * sampleCount;
    if (weights[e] > minThreshold) {
      EXPECT_NEAR(samples, std::round(samples), 1e-9);
    }
    if ((lo.array() >= boxLo.array()).all() && (hi.array() <= boxHi.array()).all()) {
      EXPECT_EQ(weights[e], 1.0) << "tet " << e;
    }
    if ((hi.array() <= boxLo.array()).any() || (lo.array() >= boxHi.array()).any()) {
      EXPECT_EQ(weights[e], minThreshold) << "tet " << e;
    }
    occupiedVolume += (weights[e] > minThreshold ? weights[e] : 0.0) *
      std::abs(pgo::Mesh::getTetDeterminant(*v[0], *v[1], *v[2], *v[3])) / 6.0;
  }
  const double boxVolume = (boxHi - boxLo).prod();
  EXPECT_NEAR(occupiedVolume, boxVolume, 0.05 * boxVolume);
}
}  // namespace

TEST(TetMeshOccupationGTest, BoundingBoxOccupationIsReproducible)
{
  const Grid g = makeKuhnGrid(4);
  const std::vector<double> first = occupationOfBox(g);
  expectPlausibleOccupation(g, first);
  EXPECT_EQ(first, occupationOfBox(g));

  // the answer does not depend on how the tets are scheduled
  tbb::global_control oneThread(tbb::global_control::max_allowed_parallelism, 1);
  EXPECT_EQ(first, occupationOfBox(g));
}

TEST(TetMeshOccupationGTest, SurfaceOccupationIsReproducible)
{
  const Grid g = makeKuhnGrid(4);
  const std::vector<double> first = occupationOfSurface(g);
  expectPlausibleOccupation(g, first);
  EXPECT_EQ(first, occupationOfSurface(g));

  tbb::global_control oneThread(tbb::global_control::max_allowed_parallelism, 1);
  EXPECT_EQ(first, occupationOfSurface(g));
}
