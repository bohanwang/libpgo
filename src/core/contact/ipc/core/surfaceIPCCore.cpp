/*
copyright to Bohan Wang
*/

// Full implementation of Codimensional IPC collision handling.
// =============================================================================

#include "ipc/core/surfaceIPCCore.h"
#include "scopedProfileSection.h"
#include "ipc/broadPhase/surfaceIPCSelfBroadPhase.h"
#include "ipc/core/surfaceIPCBarrierAssembler.h"
#include "ipc/core/surfaceIPCMaxStep.h"
#include "ipc/profiling/surfaceIPCProfiling.h"

#include "pgoLogging.h"
#include "boundingVolumeTree.h"
#include "initPredicates.h"
#include "predicates.h"
#include "triMeshGeo.h"

#include <tbb/parallel_for.h>

#include <atomic>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace pgo {
namespace Contact {
namespace CIPC {
static constexpr double kSmallContactAlphaWarnThreshold = 1e-2;

namespace
{
// Two coplanar triangles sharing the edge (p, q), with opposite vertices r and
// s, overlap away from that edge exactly when r and s lie on the same side of
// it. The sides are decided by exact 2D orientations in a coordinate
// projection that does not collapse the common plane.
bool coplanarEdgeNeighborsOverlap(const double *p, const double *q, const double *r, const double *s)
{
  for (int dropped = 0; dropped < 3; ++dropped) {
    const int i = (dropped + 1) % 3, j = (dropped + 2) % 3;
    const double p2[2] = { p[i], p[j] }, q2[2] = { q[i], q[j] };
    const double r2[2] = { r[i], r[j] }, s2[2] = { s[i], s[j] };
    const double sideR = Mesh::orient2d(p2, q2, r2);
    const double sideS = Mesh::orient2d(p2, q2, s2);
    if (sideR == 0.0 && sideS == 0.0)
      continue;  // This projection collapses the plane onto a line.

    // The projection is one-to-one on the plane, so a zero orientation means a
    // zero-area triangle lying on the shared edge's line: it can meet the
    // other triangle only on that edge.
    if (sideR == 0.0 || sideS == 0.0)
      return false;
    return (sideR > 0.0) == (sideS > 0.0);
  }
  // All four points are collinear: both triangles are degenerate and cannot
  // be certified as separate.
  return true;
}

// Whether triangles a and b of the surface at positions x intersect anywhere
// other than at the vertices or edge they share. Adjacent triangles always
// touch along their shared boundary; that contact is part of the mesh.
bool trianglesIntersectAwayFromSharedBoundary(const double *x, const std::array<int, 3> &a, const std::array<int, 3> &b)
{
  auto pos = [x](int vertex) { return x + 3 * vertex; };

  std::array<int, 3> shared{};
  int numShared = 0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      if (a[i] == b[j])
        shared[numShared++] = a[i];

  switch (numShared) {
  case 0:
    return Mesh::intersectTriTri(pos(a[0]), pos(a[1]), pos(a[2]), pos(b[0]), pos(b[1]), pos(b[2]));

  case 1: {
    // Both triangles contain the shared vertex v, so their intersection is a
    // convex set containing v. It contains another point exactly when the
    // edge opposite v of one triangle touches the other triangle.
    auto oppositeEdgeTouches = [&](const std::array<int, 3> &tri, const std::array<int, 3> &other) {
      int k = 0;
      while (tri[k] != shared[0])
        ++k;
      return Mesh::intersectSegTri(pos(tri[(k + 1) % 3]), pos(tri[(k + 2) % 3]),
        pos(other[0]), pos(other[1]), pos(other[2]));
    };
    return oppositeEdgeTouches(a, b) || oppositeEdgeTouches(b, a);
  }

  case 2: {
    int oppositeA = -1, oppositeB = -1;
    for (int i = 0; i < 3; ++i) {
      if (a[i] != shared[0] && a[i] != shared[1])
        oppositeA = a[i];
      if (b[i] != shared[0] && b[i] != shared[1])
        oppositeB = b[i];
    }
    // Triangles in different planes through the shared edge meet only on it.
    if (Mesh::orient3d(pos(shared[0]), pos(shared[1]), pos(oppositeA), pos(oppositeB)) != 0.0)
      return false;
    return coplanarEdgeNeighborsOverlap(pos(shared[0]), pos(shared[1]), pos(oppositeA), pos(oppositeB));
  }

  default:
    // The same three vertices: duplicate faces cover the same surface.
    return true;
  }
}
}  // namespace

void updateMinAtomic(std::atomic<double> &target, double value)
{
  double current = target.load(std::memory_order_relaxed);
  while (value < current && !target.compare_exchange_weak(current, value, std::memory_order_relaxed)) {
  }
}

SurfaceIPCCore::SurfaceIPCCore(const SurfaceIPCCore &other):
  dhat(other.dhat),
  kappa(other.kappa),
  eps_ee(other.eps_ee),
  slackness(other.slackness),
  topology_(other.topology_),
  contactClampCount_(other.contactClampCount_.load(std::memory_order_relaxed)),
  minContactFeasibleAlphaThisSolve_(other.minContactFeasibleAlphaThisSolve_.load(std::memory_order_relaxed)),
  ptPairs_(other.ptPairs_),
  eePairs_(other.eePairs_),
  hasPreparedState_(other.hasPreparedState_),
  preparedPositions_(other.preparedPositions_)
{
}

SurfaceIPCCore &SurfaceIPCCore::operator=(const SurfaceIPCCore &other)
{
  if (this == &other)
    return *this;

  dhat = other.dhat;
  kappa = other.kappa;
  eps_ee = other.eps_ee;
  slackness = other.slackness;
  topology_ = other.topology_;
  contactClampCount_.store(other.contactClampCount_.load(std::memory_order_relaxed), std::memory_order_relaxed);
  minContactFeasibleAlphaThisSolve_.store(other.minContactFeasibleAlphaThisSolve_.load(std::memory_order_relaxed), std::memory_order_relaxed);
  ptPairs_ = other.ptPairs_;
  eePairs_ = other.eePairs_;
  hasPreparedState_ = other.hasPreparedState_;
  preparedPositions_ = other.preparedPositions_;
  return *this;
}

void SurfaceIPCCore::setParameters(const Parameters &params)
{
  if (!std::isfinite(params.dhat) || params.dhat <= 0.0)
    throw std::invalid_argument("SurfaceIPCCore::Parameters::dhat must be finite and positive.");
  if (!std::isfinite(params.kappa) || params.kappa <= 0.0)
    throw std::invalid_argument("SurfaceIPCCore::Parameters::kappa must be finite and positive.");
  if (!std::isfinite(params.eps_ee) || params.eps_ee < 0.0)
    throw std::invalid_argument("SurfaceIPCCore::Parameters::eps_ee must be finite and non-negative.");
  if (!std::isfinite(params.slackness) || params.slackness <= 0.0 || params.slackness > 1.0)
    throw std::invalid_argument("SurfaceIPCCore::Parameters::slackness must be finite and in (0, 1].");

  dhat = params.dhat;
  kappa = params.kappa;
  eps_ee = params.eps_ee;
  slackness = params.slackness;
  invalidatePreparedState();
}

SurfaceIPCCore::Parameters SurfaceIPCCore::getParameters() const
{
  Parameters params;
  params.dhat = dhat;
  params.kappa = kappa;
  params.eps_ee = eps_ee;
  params.slackness = slackness;
  return params;
}

void SurfaceIPCCore::resetContactMaxStepStats() const
{
  contactClampCount_.store(0, std::memory_order_relaxed);
  minContactFeasibleAlphaThisSolve_.store(1.0, std::memory_order_relaxed);
}

// =========================================================================
//  CollisionIPC  —  mesh setup
// =========================================================================

void SurfaceIPCCore::setMesh(const MXd &V, const MXi &F)
{
  if (V.cols() != 3 || V.rows() <= 0)
    throw std::invalid_argument("SurfaceIPCCore mesh vertices must be a non-empty N x 3 matrix.");
  if (!V.allFinite())
    throw std::invalid_argument("SurfaceIPCCore mesh vertices must be finite.");
  if (F.cols() != 3)
    throw std::invalid_argument("SurfaceIPCCore mesh triangles must be an M x 3 index matrix.");
  if (F.size() > 0 && (F.minCoeff() < 0 || F.maxCoeff() >= V.rows()))
    throw std::invalid_argument("SurfaceIPCCore mesh triangles contain an out-of-range vertex index.");
  for (Eigen::Index fi = 0; fi < F.rows(); ++fi) {
    if (F(fi, 0) == F(fi, 1) || F(fi, 1) == F(fi, 2) || F(fi, 2) == F(fi, 0))
      throw std::invalid_argument("SurfaceIPCCore mesh triangles must reference three distinct vertices.");
  }

  topology_.setMesh(V, F);
  invalidatePreparedState();
}

// =========================================================================
//  Spatial hash grid for O(n) broad-phase collision detection
// =========================================================================

// =========================================================================
//  Broad phase: find candidate PT and EE pairs using spatial hashing
//  Uses insert-then-query: insert one type, query with the other.
// =========================================================================
void SurfaceIPCCore::findCollisionPairs(const VXd &positions) const
{
  SurfaceIPCSelfBroadPhase().buildPairs(topology_, positions, dhat, ptPairs_, eePairs_);
}

void SurfaceIPCCore::invalidatePreparedState() const
{
  hasPreparedState_ = false;
  preparedPositions_.resize(0);
  ptPairs_.clear();
  eePairs_.clear();
}

bool SurfaceIPCCore::isPreparedFor(EigenSupport::ConstRefVecXd x_surf) const
{
  return hasPreparedState_ &&
    preparedPositions_.size() == x_surf.size() &&
    (preparedPositions_.array() == x_surf.array()).all();
}

void SurfaceIPCCore::prepareForSurfacePositions(EigenSupport::ConstRefVecXd x_surf) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kPrepareActivePairs);
  validateSurfaceState(x_surf, "surface positions");
  preparedPositions_ = x_surf;
  findCollisionPairs(preparedPositions_);
  hasPreparedState_ = true;
}

void SurfaceIPCCore::validateSurfaceState(EigenSupport::ConstRefVecXd x_surf, const char *argumentName) const
{
  if (x_surf.size() != topology_.numSurfaceDOFs())
    throw std::invalid_argument(std::string("SurfaceIPCCore ") + argumentName + " size must equal 3 * numSurfaceVertices.");
  if (!x_surf.allFinite())
    throw std::invalid_argument(std::string("SurfaceIPCCore ") + argumentName + " must be finite.");
}

void SurfaceIPCCore::validateSurfaceGradient(EigenSupport::RefVecXd g_surf) const
{
  if (g_surf.size() != topology_.numSurfaceDOFs())
    throw std::invalid_argument("SurfaceIPCCore gradient size must equal 3 * numSurfaceVertices.");
}

void SurfaceIPCCore::requirePreparedState() const
{
  if (!hasPreparedState_)
    throw std::logic_error("SurfaceIPCCore prepared active pairs are missing. Call prepareForSurfacePositions() first.");
}

// =========================================================================
//  1)  Maximum step size  (CCD-based line search with spatial hashing)
// =========================================================================
double SurfaceIPCCore::computeMaxStepSize(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd dx) const
{
  validateSurfaceState(x, "surface positions");
  validateSurfaceState(dx, "surface displacement");
  // Zero means the step cannot be certified collision-free; do not raise it to
  // a positive floor, which would let the solver step into contact.
  const double alpha = SurfaceIPCMaxStep().compute(topology_, x, dx, dhat, slackness);
  updateMinAtomic(minContactFeasibleAlphaThisSolve_, alpha);

  if (alpha < 1.0) {
    const std::int64_t clampCount = contactClampCount_.fetch_add(1, std::memory_order_relaxed) + 1;

    auto logger = Logging::lgr();
    if (logger && alpha < kSmallContactAlphaWarnThreshold) {
      SPDLOG_LOGGER_WARN(logger,
        "IPC contact max step produced small contactFeasibleAlpha={} (contactClampCount={}, slackness={}).",
        alpha, clampCount, slackness);
    }

    if (logger && logger->should_log(spdlog::level::trace)) {
      SPDLOG_LOGGER_TRACE(logger,
        "IPC contact clamp: contactFeasibleAlpha={} contactClampCount={} slackness={}.",
        alpha, clampCount, slackness);
    }
  }

  return alpha;
}

// =========================================================================
//  Collision-free check of a start state
// =========================================================================
void SurfaceIPCCore::validateCollisionFreeSurfacePositions(EigenSupport::ConstRefVecXd x_surf) const
{
  validateSurfaceState(x_surf, "surface positions");
  const VXd positions = x_surf;

  // Positive point-triangle and edge-edge distances do not rule out triangles
  // that already pass through each other, so test the triangles themselves
  // with exact predicates; a bounding volume tree finds the candidate pairs.
  const int numTriangles = static_cast<int>(topology_.triangles.size());
  if (numTriangles > 1) {
    static const bool predicatesReady = []() {
      Mesh::initPredicates();
      return true;
    }();
    (void)predicatesReady;

    std::vector<int> triangleIndices;
    triangleIndices.reserve(topology_.triangles.size() * 3);
    for (const auto &tri : topology_.triangles)
      triangleIndices.insert(triangleIndices.end(), tri.begin(), tri.end());
    const Mesh::TriMeshRef mesh(topology_.numVerts, positions.data(), numTriangles, triangleIndices.data());

    Mesh::TriMeshBVTree tree;
    tree.buildByInertiaPartition(mesh);
    const auto &triangleBoxes = tree.triangleBoundingBoxes();

    std::vector<std::pair<int, int>> candidates;
    tree.selfIntersectionQuery([&](int first, int second) {
      if (triangleBoxes[first].intersect(triangleBoxes[second]))
        candidates.emplace_back(std::min(first, second), std::max(first, second));
    });
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    std::vector<char> intersects(candidates.size(), 0);
    tbb::parallel_for(std::size_t(0), candidates.size(), [&](std::size_t ci) {
      intersects[ci] = trianglesIntersectAwayFromSharedBoundary(positions.data(),
        topology_.triangles[candidates[ci].first], topology_.triangles[candidates[ci].second]);
    });

    // Report the first intersecting pair in sorted order.
    const auto hit = std::find(intersects.begin(), intersects.end(), 1);
    if (hit != intersects.end()) {
      const auto &[first, second] = candidates[hit - intersects.begin()];
      throw std::invalid_argument("The IPC surface is not intersection-free: triangle " + std::to_string(first) +
        " intersects triangle " + std::to_string(second) + ".");
    }
  }

  // Exactly touching pairs (zero distance) are outside the barrier's support
  // and leave CCD no room to move.
  std::vector<PTPair> ptPairs;
  std::vector<EEPair> eePairs;
  SurfaceIPCSelfBroadPhase().buildPairs(topology_, positions, dhat, ptPairs, eePairs);

  auto pairKey = [](const auto &pair) {
    if constexpr (std::is_same_v<std::decay_t<decltype(pair)>, PTPair>)
      return std::array<int, 4>{ pair.p, pair.t0, pair.t1, pair.t2 };
    else
      return std::array<int, 4>{ pair.ea0, pair.ea1, pair.eb0, pair.eb1 };
  };

  // The pairs arrive in a thread-dependent order; report the smallest one.
  const PTPair *touchingPT = nullptr;
  for (const PTPair &pair : ptPairs) {
    const double d2 = distance::computePTSqDist(vtx(positions, pair.p), vtx(positions, pair.t0), vtx(positions, pair.t1), vtx(positions, pair.t2));
    if ((!std::isfinite(d2) || d2 <= 0.0) && (!touchingPT || pairKey(pair) < pairKey(*touchingPT)))
      touchingPT = &pair;
  }
  if (touchingPT) {
    throw std::invalid_argument("The IPC surface is not collision-free: vertex " + std::to_string(touchingPT->p) +
      " touches triangle (" + std::to_string(touchingPT->t0) + ", " + std::to_string(touchingPT->t1) + ", " +
      std::to_string(touchingPT->t2) + ") at zero distance.");
  }

  const EEPair *touchingEE = nullptr;
  for (const EEPair &pair : eePairs) {
    const double d2 = distance::computeEESqDist(vtx(positions, pair.ea0), vtx(positions, pair.ea1), vtx(positions, pair.eb0), vtx(positions, pair.eb1));
    if ((!std::isfinite(d2) || d2 <= 0.0) && (!touchingEE || pairKey(pair) < pairKey(*touchingEE)))
      touchingEE = &pair;
  }
  if (touchingEE) {
    throw std::invalid_argument("The IPC surface is not collision-free: edge (" + std::to_string(touchingEE->ea0) + ", " +
      std::to_string(touchingEE->ea1) + ") touches edge (" + std::to_string(touchingEE->eb0) + ", " +
      std::to_string(touchingEE->eb1) + ") at zero distance.");
  }
}

// =========================================================================
//  2)  Energy
// =========================================================================
double SurfaceIPCCore::computeEnergy(EigenSupport::ConstRefVecXd pos) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kEnergy);
  prepareForSurfacePositions(pos);
  return computeEnergyWithPreparedPairs();
}

double SurfaceIPCCore::computeEnergyWithPreparedPairs() const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kPreparedEnergy);
  requirePreparedState();
  return SurfaceIPCBarrierAssembler().computeEnergy(preparedPositions_, ptPairs_, eePairs_, topology_.numVerts, dhat, kappa, eps_ee);
}

// =========================================================================
//  2)  Gradient
// =========================================================================
void SurfaceIPCCore::computeGradient(EigenSupport::ConstRefVecXd pos, EigenSupport::RefVecXd grad) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kGradient);
  validateSurfaceGradient(grad);
  prepareForSurfacePositions(pos);
  computeGradientWithPreparedPairs(grad);
}

void SurfaceIPCCore::computeGradientWithPreparedPairs(EigenSupport::RefVecXd grad) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kPreparedGradient);
  requirePreparedState();
  validateSurfaceGradient(grad);
  SurfaceIPCBarrierAssembler().computeGradient(preparedPositions_, ptPairs_, eePairs_, topology_.numVerts, dhat, kappa, eps_ee, grad);
}

// =========================================================================
//  2)  Sparse Hessian
// =========================================================================
void SurfaceIPCCore::computeHessian(EigenSupport::ConstRefVecXd pos, SpMatD &hess) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kHessian);
  prepareForSurfacePositions(pos);
  computeHessianWithPreparedPairs(hess);
}

void SurfaceIPCCore::computeHessianWithPreparedPairs(SpMatD &hess) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kPreparedHessian);
  requirePreparedState();
  SurfaceIPCBarrierAssembler().computeHessian(preparedPositions_, ptPairs_, eePairs_, topology_.numVerts, dhat, kappa, eps_ee, hess);
}

// =========================================================================
//  Combined computation (single broad-phase pass)
// =========================================================================
void SurfaceIPCCore::computeAll(EigenSupport::ConstRefVecXd x,
  double &energy, VXd &grad, SpMatD &hess) const
{
  Profiling::ScopedProfileSection scopedProfile(SurfaceIPCProfileSections::kCombined);
  prepareForSurfacePositions(x);
  computeAllWithPreparedPairs(energy, grad, hess);
}

void SurfaceIPCCore::computeAllWithPreparedPairs(double &energy, VXd &grad, SpMatD &hess) const
{
  requirePreparedState();
  SurfaceIPCBarrierAssembler().computeAll(preparedPositions_, ptPairs_, eePairs_, topology_.numVerts, dhat, kappa, eps_ee, energy, grad, hess);
}

}  // namespace CIPC
}  // namespace Contact
}  // namespace pgo
