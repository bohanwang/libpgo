/*
author: Bohan Wang
copyright to USC,MIT,NUS
*/

#include "tetMeshOccupation.h"

#include "windingNumberTree.h"
#include "pgoLogging.h"
#include "triMeshPseudoNormal.h"
#include "boundingVolumeTree.h"

#include <tbb/parallel_for.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/cache_aligned_allocator.h>

#include <vector>
#include <atomic>
#include <cstdint>

namespace
{
// Random points in one tet. Every tet gets its own generator, seeded from a
// fixed seed and the tet index, so the occupation does not depend on how the
// tets are scheduled and is the same from run to run.
class TetSampler
{
public:
  explicit TetSampler(int tetIndex):
    state(mix(0x5851f42d4c957f2dull + static_cast<uint64_t>(tetIndex))) {}

  // a point uniformly distributed in the tet
  pgo::Vec3d samplePoint(const pgo::Vec3d *tetVertices, const pgo::Vec4i &tet)
  {
    double s = uniform();
    double t = uniform();
    double u = uniform();
    if (s + t > 1.0) {  // cut'n fold the cube into a prism

      s = 1.0 - s;
      t = 1.0 - t;
    }

    if (t + u > 1.0) {  // cut'n fold the prism into a tetrahedron

      double tmp = u;
      u = 1.0 - s - t;
      t = 1.0 - tmp;
    }
    else if (s + t + u > 1.0) {
      double tmp = u;
      u = s + t + u - 1.0;
      s = 1 - t - tmp;
    }

    // s, t, u and 1 - s - t - u are the barycentric coordinates of the random point
    const double w[4] = { s, t, u, 1 - s - t - u };
    pgo::Vec3d p = pgo::Vec3d::Zero();
    for (int vi = 0; vi < 4; vi++)
      p += w[vi] * tetVertices[tet[vi]];
    return p;
  }

private:
  // SplitMix64 (Steele, Lea and Flood 2014)
  static uint64_t mix(uint64_t z)
  {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  }
  // uniform in [0, 1), from the top 53 bits
  double uniform()
  {
    state += 0x9e3779b97f4a7c15ull;
    return static_cast<double>(mix(state) >> 11) * 0x1.0p-53;
  }

  uint64_t state;
};
}  // namespace

void pgo::SolidDeformationModel::computeTetMeshOccupation(int numTetVertices, const Vec3d *tetVertices, int numTets, const Vec4i *tets,
  int numSurfaceVertices, const Vec3d *surfaceVertices, int numTriangles, const Vec3i *triangles,
  double minThreshold, int sampleCount, double *weights)
{
  Mesh::TriMeshRef surfaceMeshRef(numSurfaceVertices, surfaceVertices, numTriangles, triangles);
  Mesh::TriMeshBVTree surfaceMeshBVTree;
  surfaceMeshBVTree.buildByInertiaPartition(surfaceMeshRef);

  Mesh::TriMeshPseudoNormal surfaceMeshNormal;
  surfaceMeshNormal.buildPseudoNormals(surfaceMeshRef);
  // WindingNumberTree windingNumberTree;
  // windingNumberTree.build(surfaceMeshRef);

  std::atomic<int> numFinished(0);

  SPDLOG_LOGGER_INFO(pgo::Logging::lgr(), "#tets: {}", numTets);

  tbb::parallel_for(0, numTets, [&](int ei) {
    TetSampler sampler(ei);
    int insideCounter = 0;
    for (int si = 0; si < sampleCount; si++) {
      Vec3d p = sampler.samplePoint(tetVertices, tets[ei]);

      auto ret = surfaceMeshBVTree.closestTriangleQuery(surfaceMeshRef, p);
      Vec3d diff = p - ret.closestPosition;
      Vec3d n = surfaceMeshNormal.getPseudoNormal(surfaceMeshRef.triangles(), ret.triID, ret.feature);

      if (diff.dot(n) < 0) {
        insideCounter++;
      }
      // if (windingNumberTree.windingNumber(surfaceMeshRef, p) > 0.5) {
      //   insideCounter++;
      // }
    }

    weights[ei] = std::max((double)insideCounter / sampleCount, minThreshold);

    int cur = numFinished.fetch_add(1, std::memory_order_relaxed);

    if (cur % 1000 == 0) {
      std::cout << cur << ' ' << std::flush;
    }
  });

  std::cout << std::endl;
}

void pgo::SolidDeformationModel::computeTetMeshOccupation(int numTetVertices, const Vec3d *tetVertices, int numTets, const Vec4i *tets,
  const Vec3d bbIn[2], double minThreshold, int sampleCount, double *weights)
{
  std::atomic<int> numFinished(0);

  Mesh::BoundingBox bb(bbIn[0], bbIn[1]);
  SPDLOG_LOGGER_INFO(pgo::Logging::lgr(), "#tets: {}", numTets);

  tbb::parallel_for(0, numTets, [&](int ei) {
    TetSampler sampler(ei);
    int insideCounter = 0;
    for (int si = 0; si < sampleCount; si++) {
      Vec3d p = sampler.samplePoint(tetVertices, tets[ei]);

      if (bb.checkInside(p)) {
        insideCounter++;
      }
    }

    weights[ei] = std::max((double)insideCounter / sampleCount, minThreshold);

    int cur = numFinished.fetch_add(1, std::memory_order_relaxed);

    if (cur % 1000 == 0) {
      std::cout << cur << ' ' << std::flush;
    }
  });

  std::cout << std::endl;
}