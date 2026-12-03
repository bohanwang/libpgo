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

#include <atomic>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace pgo {
namespace Contact {
namespace CIPC {
static constexpr double kSmallContactAlphaWarnThreshold = 1e-2;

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
