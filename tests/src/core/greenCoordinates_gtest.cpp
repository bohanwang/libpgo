#include <gtest/gtest.h>

#include "GreenCoordinates.h"
#include "triMeshGeo.h"

#include <cmath>
#include <functional>
#include <vector>

namespace
{
using pgo::Vec3d;
using pgo::Vec3i;
using pgo::InterpolationCoordinates::GreenCoordinates;

// the cube [-1, 1]^3 with outward-facing triangles
pgo::Mesh::TriMeshGeo makeCubeCage()
{
  std::vector<Vec3d> vertices;
  for (int i = 0; i < 8; i++)
    vertices.emplace_back((i & 1) ? 1.0 : -1.0, (i & 2) ? 1.0 : -1.0, (i & 4) ? 1.0 : -1.0);
  const std::vector<Vec3i> triangles = {
    Vec3i(0, 2, 3), Vec3i(0, 3, 1),  // z = -1
    Vec3i(4, 5, 7), Vec3i(4, 7, 6),  // z = +1
    Vec3i(0, 1, 5), Vec3i(0, 5, 4),  // y = -1
    Vec3i(2, 6, 7), Vec3i(2, 7, 3),  // y = +1
    Vec3i(0, 4, 6), Vec3i(0, 6, 2),  // x = -1
    Vec3i(1, 3, 7), Vec3i(1, 7, 5),  // x = +1
  };
  return pgo::Mesh::TriMeshGeo(std::move(vertices), triangles);
}

// points in general position inside the cube
const std::vector<Vec3d> interiorPoints = {
  Vec3d(0.3, -0.2, 0.5),
  Vec3d(0.7, 0.6, -0.4),
  Vec3d(-0.5, 0.1, 0.2),
  Vec3d(-0.8, -0.75, 0.85),
};

// deforms the cage by moving every vertex v to map(v), and checks that every
// interior point p moves to map(p)
void expectCageMapCarriesInteriorPoints(const std::function<Vec3d(const Vec3d &)> &map, double tolerance,
  const std::vector<Vec3d> &points = interiorPoints)
{
  const pgo::Mesh::TriMeshGeo cage = makeCubeCage();

  std::vector<double> locations;
  for (const Vec3d &p : points)
    locations.insert(locations.end(), { p[0], p[1], p[2] });
  const GreenCoordinates coordinates(static_cast<int>(points.size()), locations.data(), cage.ref());

  std::vector<double> cageDisp;
  for (int i = 0; i < cage.numVertices(); i++) {
    const Vec3d d = map(cage.pos(i)) - cage.pos(i);
    cageDisp.insert(cageDisp.end(), { d[0], d[1], d[2] });
  }

  std::vector<double> pointDisp(locations.size(), 1e30);
  coordinates.deform(cageDisp.data(), pointDisp.data());

  for (size_t i = 0; i < points.size(); i++) {
    const Vec3d expected = map(points[i]) - points[i];
    const Vec3d got(pointDisp[3 * i], pointDisp[3 * i + 1], pointDisp[3 * i + 2]);
    EXPECT_LT((got - expected).norm(), tolerance) << "point " << points[i].transpose() << ": got " << got.transpose()
                                                  << ", expected " << expected.transpose();
  }
}
}  // namespace

TEST(GreenCoordinatesGTest, RestCageLeavesInteriorPointsInPlace)
{
  expectCageMapCarriesInteriorPoints([](const Vec3d &v) { return v; }, 1e-12);
}

TEST(GreenCoordinatesGTest, CageTranslationTranslatesInteriorPoints)
{
  const Vec3d t(0.4, -1.3, 2.2);
  expectCageMapCarriesInteriorPoints([&](const Vec3d &v) { return Vec3d(v + t); }, 1e-8);
}

TEST(GreenCoordinatesGTest, UniformCageScaleScalesInteriorPoints)
{
  expectCageMapCarriesInteriorPoints([](const Vec3d &v) { return Vec3d(2.5 * v); }, 1e-8);
  expectCageMapCarriesInteriorPoints([](const Vec3d &v) { return Vec3d(0.3 * v); }, 1e-8);
}

TEST(GreenCoordinatesGTest, CageRotationRotatesInteriorPoints)
{
  const Eigen::Matrix3d R = Eigen::AngleAxisd(0.7, Vec3d(1.0, 2.0, -0.5).normalized()).toRotationMatrix();
  expectCageMapCarriesInteriorPoints([&](const Vec3d &v) { return Vec3d(R * v); }, 1e-8);
}

TEST(GreenCoordinatesGTest, CageSimilarityTransformsInteriorPoints)
{
  const Eigen::Matrix3d R = Eigen::AngleAxisd(-1.1, Vec3d(0.3, -0.4, 1.0).normalized()).toRotationMatrix();
  const Vec3d t(-0.7, 0.2, 0.9);
  expectCageMapCarriesInteriorPoints([&](const Vec3d &v) { return Vec3d(1.7 * (R * v) + t); }, 1e-8);
}

TEST(GreenCoordinatesGTest, PointsLevelWithCageEdgesAreHandled)
{
  // each of these projects onto the line through an edge of some cage face
  // (the face diagonals lie in the planes x = y, x = z and y = z)
  const std::vector<Vec3d> points = {
    Vec3d(0.0, 0.0, 0.0),
    Vec3d(0.3, 0.3, 0.5),
    Vec3d(0.2, -0.4, 0.2),
    Vec3d(-0.6, 0.1, 0.1),
    Vec3d(0.5, 0.5, 0.5),
    Vec3d(0.1, 0.1 + 1e-15, -0.3),
  };
  const Eigen::Matrix3d R = Eigen::AngleAxisd(-1.1, Vec3d(0.3, -0.4, 1.0).normalized()).toRotationMatrix();
  const Vec3d t(-0.7, 0.2, 0.9);
  expectCageMapCarriesInteriorPoints([](const Vec3d &v) { return v; }, 1e-12, points);
  expectCageMapCarriesInteriorPoints([&](const Vec3d &v) { return Vec3d(v + t); }, 1e-8, points);
  expectCageMapCarriesInteriorPoints([&](const Vec3d &v) { return Vec3d(1.7 * (R * v) + t); }, 1e-8, points);
}
