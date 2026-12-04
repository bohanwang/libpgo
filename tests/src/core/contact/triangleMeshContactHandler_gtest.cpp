#include <gtest/gtest.h>

#include "pgoLogging.h"
#include "triangleMeshExternalContactHandler.h"
#include "triangleMeshSelfContactHandler.h"

#include <tbb/global_control.h>

#include <array>
#include <stdexcept>
#include <vector>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::Contact::TriangleMeshExternalContactHandler;
using pgo::Contact::TriangleMeshSelfContactHandler;

void initializeLogging()
{
  static const bool initialized = []() {
    pgo::Logging::init();
    return true;
  }();
  (void)initialized;
}

// Closed tetrahedron surface; every vertex belongs to a triangle.
std::vector<ES::V3d> makeVertices()
{
  return { ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), ES::V3d(0, 1, 0), ES::V3d(0, 0, 1) };
}

std::vector<ES::V3i> makeTriangles()
{
  return { ES::V3i(0, 2, 1), ES::V3i(0, 1, 3), ES::V3i(0, 3, 2), ES::V3i(1, 2, 3) };
}

ES::VXd makeDisplacement(int n3)
{
  ES::VXd u(n3);
  for (int i = 0; i < n3; ++i)
    u[i] = 0.01 * (i + 1) * ((i % 2) ? -1.0 : 1.0);
  return u;
}

// The interpolation matrix must map simulation displacements to the same
// sample positions that the handler computes from the triangles directly.
template<class Handler>
void expectInterpolationMatchesSamples(const Handler &handler, const std::vector<ES::V3d> &vertices)
{
  const int n3 = static_cast<int>(vertices.size()) * 3;
  const ES::SpMatD &W = handler.getSampleEmbeddingMatrix();
  ASSERT_EQ(W.cols(), n3);

  const ES::VXd u = makeDisplacement(n3);
  ES::VXd restP(n3);
  for (int vi = 0; vi < static_cast<int>(vertices.size()); ++vi)
    restP.segment<3>(3 * vi) = vertices[vi];

  const std::vector<ES::V3d> samples = handler.getSamplePoints(u.data());
  ASSERT_EQ(W.rows(), static_cast<ES::IDX>(samples.size()) * 3);
  const ES::VXd mapped = W * ES::VXd(restP + u);
  for (int si = 0; si < static_cast<int>(samples.size()); ++si)
    EXPECT_LT((mapped.segment<3>(3 * si) - samples[si]).norm(), 1e-12) << "sample " << si;
}

void expectIdentity(const ES::SpMatD &W, int n3)
{
  ASSERT_EQ(W.rows(), n3);
  ASSERT_EQ(W.cols(), n3);
  ES::SpMatD I(n3, n3);
  I.setIdentity();
  EXPECT_EQ((W - I).norm(), 0.0);
}
}  // namespace

TEST(TriangleMeshContactHandlerGTest, SelfContactDirectSamplingUsesIdentityInterpolation)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;

  TriangleMeshSelfContactHandler handler(V, T, n3, 1);
  expectIdentity(handler.getSampleEmbeddingMatrix(), n3);
  expectInterpolationMatchesSamples(handler, V);
}

TEST(TriangleMeshContactHandlerGTest, SelfContactSubdividedSamplingInterpolatesAllVertexDOFs)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;

  TriangleMeshSelfContactHandler handler(V, T, n3, 3);
  EXPECT_GT(handler.getSampleEmbeddingMatrix().rows(), n3);
  expectInterpolationMatchesSamples(handler, V);
}

TEST(TriangleMeshContactHandlerGTest, SelfContactWithoutEmbeddingRejectsMismatchedDOFs)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;

  EXPECT_THROW(TriangleMeshSelfContactHandler(V, T, n3 + 3, 1), std::invalid_argument);
  EXPECT_THROW(TriangleMeshSelfContactHandler(V, T, n3 + 3, 3), std::invalid_argument);
}

TEST(TriangleMeshContactHandlerGTest, ExternalContactDirectSamplingUsesIdentityInterpolation)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;
  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;

  TriangleMeshExternalContactHandler handler(V, T, n3, noExternalSurfaces, 1);
  expectIdentity(handler.getSampleEmbeddingMatrix(), n3);
  expectInterpolationMatchesSamples(handler, V);
}

TEST(TriangleMeshContactHandlerGTest, ExternalContactSubdividedSamplingInterpolatesAllVertexDOFs)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;
  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;

  TriangleMeshExternalContactHandler handler(V, T, n3, noExternalSurfaces, 3);
  EXPECT_GT(handler.getSampleEmbeddingMatrix().rows(), n3);
  expectInterpolationMatchesSamples(handler, V);
}

TEST(TriangleMeshContactHandlerGTest, ExternalContactWithoutEmbeddingRejectsMismatchedDOFs)
{
  initializeLogging();
  const auto V = makeVertices();
  const auto T = makeTriangles();
  const int n3 = static_cast<int>(V.size()) * 3;
  const std::vector<pgo::Mesh::TriMeshRef> noExternalSurfaces;

  EXPECT_THROW(TriangleMeshExternalContactHandler(V, T, n3 + 3, noExternalSurfaces, 1), std::invalid_argument);
  EXPECT_THROW(TriangleMeshExternalContactHandler(V, T, n3 + 3, noExternalSurfaces, 3), std::invalid_argument);
}

namespace
{
// The closed box [-1, 1] x [-1, 0] x [-1, 1], with outward-facing triangles.
pgo::Mesh::TriMeshGeo makeGroundBox()
{
  std::vector<ES::V3d> V;
  for (int i = 0; i < 8; ++i)
    V.emplace_back((i & 1) ? 1.0 : -1.0, (i & 2) ? 0.0 : -1.0, (i & 4) ? 1.0 : -1.0);
  const std::vector<ES::V3i> T{
    { 2, 6, 7 }, { 2, 7, 3 },  // y = 0
    { 0, 1, 5 }, { 0, 5, 4 },  // y = -1
    { 1, 3, 7 }, { 1, 7, 5 },  // x = 1
    { 0, 4, 6 }, { 0, 6, 2 },  // x = -1
    { 4, 5, 7 }, { 4, 7, 6 },  // z = 1
    { 0, 2, 3 }, { 0, 3, 1 },  // z = -1
  };
  return pgo::Mesh::TriMeshGeo(V, T);
}

// The number of the vertices of a small horizontal triangle 1 cm under the
// box's top face that the handler finds in contact. `faceUp` orients the
// triangle's normal along +y, the same way as the face it is under.
int countGroundContacts(bool faceUp, bool twoSided)
{
  const pgo::Mesh::TriMeshGeo ground = makeGroundBox();
  const std::vector<pgo::Mesh::TriMeshRef> grounds{ pgo::Mesh::TriMeshRef(ground) };
  const std::vector<ES::V3d> V{ ES::V3d(0, -0.01, 0), ES::V3d(0.1, -0.01, 0), ES::V3d(0, -0.01, 0.1) };
  const std::vector<ES::V3i> T{ faceUp ? ES::V3i(0, 2, 1) : ES::V3i(0, 1, 2) };

  TriangleMeshExternalContactHandler handler(V, T, 9, grounds, 1);
  handler.setTwoSidedSurface(twoSided);
  const ES::VXd u = ES::VXd::Zero(9);
  handler.execute(u.data());
  return handler.getNumCollidingSamples();
}
}  // namespace

// A closed surface is in contact only where it faces the object; an open
// sheet whose normal faces away from the object must not pass through it.
TEST(TriangleMeshContactHandlerGTest, ExternalContactOfATwoSidedSurfaceIgnoresWhichWayItFaces)
{
  initializeLogging();
  EXPECT_EQ(countGroundContacts(false, false), 3);
  EXPECT_EQ(countGroundContacts(true, false), 0);
  EXPECT_EQ(countGroundContacts(false, true), 3);
  EXPECT_EQ(countGroundContacts(true, true), 3);
}

namespace
{
// Appends an n x n grid of triangles spanning origin + [0, 1] * du + [0, 1] * dv.
void appendGrid(std::vector<ES::V3d> &V, std::vector<ES::V3i> &T, int n, const ES::V3d &origin, const ES::V3d &du, const ES::V3d &dv)
{
  const int base = static_cast<int>(V.size());
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i)
      V.push_back(origin + du * (double(i) / n) + dv * (double(j) / n));
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const int v00 = base + j * (n + 1) + i, v10 = v00 + 1, v01 = v00 + n + 1, v11 = v01 + 1;
      T.emplace_back(v00, v10, v11);
      T.emplace_back(v00, v11, v01);
    }
  }
}
}  // namespace

TEST(TriangleMeshContactHandlerGTest, SelfContactDCDChoosesTheSameTrianglesOnEveryThreadCount)
{
  initializeLogging();
  // A horizontal sheet pierced by a vertical one; the vertical sheet sits on a
  // grid line of the horizontal one, so many samples are equally close to two
  // triangles.
  std::vector<ES::V3d> V;
  std::vector<ES::V3i> T;
  appendGrid(V, T, 12, ES::V3d(0, 0, 0), ES::V3d(1, 0, 0), ES::V3d(0, 1, 0));
  appendGrid(V, T, 12, ES::V3d(0.04, 0.5, -0.5), ES::V3d(1, 0, 0), ES::V3d(0, 0, 1));
  const int n3 = static_cast<int>(V.size()) * 3;

  TriangleMeshSelfContactHandler handler(V, T, n3, 3);
  auto detect = [&]() {
    handler.execute(V);
    handler.handleContactDCD(0.0, 100);
    return handler.getCollidingVtxTriPairs();
  };

  std::vector<std::array<int, 4>> serial;
  {
    tbb::global_control oneThread(tbb::global_control::max_allowed_parallelism, 1);
    serial = detect();
  }
  ASSERT_FALSE(handler.getCollidingTrianglePair().empty());
  ASSERT_FALSE(serial.empty());

  for (int run = 0; run < 20; ++run)
    EXPECT_EQ(detect(), serial) << "run " << run;
}
