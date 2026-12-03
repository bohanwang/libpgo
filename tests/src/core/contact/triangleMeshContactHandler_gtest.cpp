#include <gtest/gtest.h>

#include "pgoLogging.h"
#include "triangleMeshExternalContactHandler.h"
#include "triangleMeshSelfContactHandler.h"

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
