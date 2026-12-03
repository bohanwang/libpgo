/*
author: Bohan Wang
copyright to USC, MIT
*/

#include "multiVertexSlidingSoftConstraints.h"
#include "pgoLogging.h"

#include <tbb/parallel_for.h>
#include <tbb/enumerable_thread_specific.h>

#include <algorithm>
#include <cstring>
#include <numeric>
#include <iostream>

namespace pgo::ConstraintPotentialEnergies
{
struct MultipleVertexSlidingBuf
{
  MultipleVertexSlidingBuf():
    energyTLS(0.0) {}

  tbb::enumerable_thread_specific<double> energyTLS;

  // The entries sorted by vertex; the entries of group g are
  // entriesByVertex[vertexGroupStart[g] .. vertexGroupStart[g + 1]).
  std::vector<int> entriesByVertex;
  std::vector<int> vertexGroupStart;
};
}  // namespace pgo::ConstraintPotentialEnergies

using namespace pgo::ConstraintPotentialEnergies;

namespace ES = pgo::EigenSupport;

namespace
{
// Entries with a smaller coefficient are off in the energy and all of its derivatives.
constexpr double inactiveCoeff = 1e-10;

// Sums the 3x3 Hessian blocks of the entries of each vertex in a fixed order,
// in parallel over vertices, and stores the sums at the vertex's offsets.
template<typename EntryHessian>
void assembleByVertex(const MultipleVertexSlidingBuf &buf, const pgo::EigenSupport::EigenArray<pgo::EigenSupport::M3i> &hessianIndices,
  EntryHessian entryHessian, double *values)
{
  const std::vector<int> &entries = buf.entriesByVertex, &groupStart = buf.vertexGroupStart;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, groupStart.size() - 1),
    [&](const tbb::blocked_range<size_t> &r) {
      for (size_t gi = r.begin(); gi != r.end(); ++gi) {
        ES::M3d sum = ES::M3d::Zero();
        for (int k = groupStart[gi]; k < groupStart[gi + 1]; ++k)
          sum += entryHessian(entries[k]);

        const ES::M3i &offsets = hessianIndices[entries[groupStart[gi]]];
        for (int dofi = 0; dofi < 3; dofi++) {
          for (int dofj = 0; dofj < 3; dofj++) {
            values[offsets(dofi, dofj)] = sum(dofi, dofj);
          }
        }
      }
    });
}
}  // namespace

MultipleVertexSliding::MultipleVertexSliding(const ES::SpMatD &Koff, const EigenSupport::VXd &restPositionsAll,
  int numPoints, const double *constraintCoeffs, const double *constraintTargetPositions, const double *constraintNormals, const int *idx,
  double bcCoeff, int useN, int cp, int isd):
  PotentialEnergyAligningMeshConnectivity(Koff),
  restpAll(restPositionsAll),
  coeffAll(bcCoeff), useNormal(useN), checkPenetration(cp), isDisp(isd)
{
  tgtp = ES::Mp<const ES::VXd>(constraintTargetPositions, numPoints * 3);
  normals = ES::Mp<const ES::VXd>(constraintNormals, numPoints * 3);
  coeffs = ES::Mp<const ES::VXd>(constraintCoeffs, numPoints);

  vertexIndices.assign(idx, idx + numPoints);

  hessianIndices.resize(numPoints);
  for (int pi = 0; pi < numPoints; pi++) {
    hessianIndices[pi].setConstant(-1);

    ES::M3i &idx = hessianIndices[pi];
    int vid = vertexIndices[pi];

    for (int dofi = 0; dofi < 3; dofi++) {
      for (int dofj = 0; dofj < 3; dofj++) {
        int localRow = dofi;
        int localCol = dofj;

        int globalRow = vid * 3 + dofi;
        int globalCol = vid * 3 + dofj;

        idx(localRow, localCol) = (int)ES::findEntryOffset(Koff, globalRow, globalCol);
        PGO_ALOG(idx(localRow, localCol) >= 0);
      }
    }
  }
  hessianConstant = Koff;

  // Group the entries by vertex, so that the gradient and the Hessian sum
  // the entries of a vertex in a fixed order and without concurrent writes.
  buf = std::make_shared<MultipleVertexSlidingBuf>();
  buf->entriesByVertex.resize(numPoints);
  std::iota(buf->entriesByVertex.begin(), buf->entriesByVertex.end(), 0);
  std::stable_sort(buf->entriesByVertex.begin(), buf->entriesByVertex.end(),
    [this](int a, int b) { return vertexIndices[a] < vertexIndices[b]; });
  for (int k = 0; k < numPoints; k++) {
    if (k == 0 || vertexIndices[buf->entriesByVertex[k]] != vertexIndices[buf->entriesByVertex[k - 1]])
      buf->vertexGroupStart.push_back(k);
  }
  buf->vertexGroupStart.push_back(numPoints);

  if (checkPenetration == 0)
    computeHessian();
}

double MultipleVertexSliding::func(ES::ConstRefVecXd u) const
{
  for (auto &val : buf->energyTLS) {
    val = 0.0;
  }

  tbb::parallel_for(
    0, (int)coeffs.size(), [&](int ci) {
  // for (int ci = 0; ci < (int)coeffs.size(); ci++) {
    if (std::abs(coeffs[ci]) < inactiveCoeff)
      return;
      // continue;

    int vid = vertexIndices[ci];
    ES::V3d n = normals.segment<3>(ci * 3);
    ES::V3d p0 = tgtp.segment<3>(ci * 3);
    ES::V3d p;
    if (isDisp) {
      p = u.segment<3>(vid * 3) + restpAll.segment<3>(vid * 3);
    }
    else {
      p = u.segment<3>(vid * 3);
    }

    double &energyLocal = buf->energyTLS.local();

    if (useNormal) {
      double proj = (p - p0).dot(n);

      if ((checkPenetration && proj < 0) || checkPenetration == 0) {
        energyLocal += proj * proj * 0.5 * coeffs[ci];
      }
    }
    else {
      energyLocal += (p - p0).squaredNorm() * 0.5 * coeffs[ci];
    }
  }  ,    tbb::static_partitioner());

  double energyAll = std::accumulate(buf->energyTLS.begin(), buf->energyTLS.end(), 0.0) * coeffAll;

  return energyAll;
}

void MultipleVertexSliding::gradient(ES::ConstRefVecXd u, ES::RefVecXd grad) const
{
  grad.setZero();

  // An entry is active where func counts it: with useNormal and
  // checkPenetration only behind its plane.
  auto entryGradient = [&](int ci) -> ES::V3d {
    if (std::abs(coeffs[ci]) < inactiveCoeff)
      return ES::V3d::Zero();

    int vid = vertexIndices[ci];
    ES::V3d n = normals.segment<3>(ci * 3);
    ES::V3d p0 = tgtp.segment<3>(ci * 3);
    ES::V3d p;
    if (isDisp) {
      p = u.segment<3>(vid * 3) + restpAll.segment<3>(vid * 3);
    }
    else {
      p = u.segment<3>(vid * 3);
    }
    ES::V3d diff = p - p0;

    if (useNormal) {
      double proj = diff.dot(n);
      if (checkPenetration && proj >= 0)
        return ES::V3d::Zero();

      return n * proj * coeffs[ci];
    }
    else {
      return diff * coeffs[ci];
    }
  };

  const std::vector<int> &entries = buf->entriesByVertex, &groupStart = buf->vertexGroupStart;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, groupStart.size() - 1),
    [&](const tbb::blocked_range<size_t> &r) {
      for (size_t gi = r.begin(); gi != r.end(); ++gi) {
        ES::V3d sum = ES::V3d::Zero();
        for (int k = groupStart[gi]; k < groupStart[gi + 1]; ++k)
          sum += entryGradient(entries[k]);
        grad.segment<3>(vertexIndices[entries[groupStart[gi]]] * 3) = sum * coeffAll;
      }
    });
}

void MultipleVertexSliding::computeHessian()
{
  memset(hessianConstant.valuePtr(), 0, sizeof(double) * hessianConstant.nonZeros());

  assembleByVertex(
    *buf, hessianIndices, [&](int ci) -> ES::M3d {
      if (std::abs(coeffs[ci]) < inactiveCoeff)
        return ES::M3d::Zero();

      if (useNormal == 0)
        return ES::M3d::Identity() * coeffs[ci];

      ES::V3d n = normals.segment<3>(ci * 3);
      return ES::tensorProduct(n, n) * coeffs[ci];
    },
    hessianConstant.valuePtr());
}

void MultipleVertexSliding::hessian(ES::ConstRefVecXd u, ES::SpMatD &hess) const
{
  // Evaluate the current coefficients, normals and contact mode, which the
  // setters may have changed since construction.
  memset(hess.valuePtr(), 0, sizeof(double) * hess.nonZeros());

  assembleByVertex(
    *buf, hessianIndices, [&](int ci) -> ES::M3d {
      if (std::abs(coeffs[ci]) < inactiveCoeff)
        return ES::M3d::Zero();

      if (useNormal == 0)
        return ES::M3d::Identity() * coeffs[ci];

      int vid = vertexIndices[ci];
      ES::V3d n = normals.segment<3>(ci * 3);
      if (checkPenetration) {
        ES::V3d p0 = tgtp.segment<3>(ci * 3);
        ES::V3d p;
        if (isDisp) {
          p = u.segment<3>(vid * 3) + restpAll.segment<3>(vid * 3);
        }
        else {
          p = u.segment<3>(vid * 3);
        }

        if ((p - p0).dot(n) >= 0)
          return ES::M3d::Zero();
      }

      return ES::tensorProduct(n, n) * coeffs[ci];
    },
    hess.valuePtr());

  (ES::Mp<ES::VXd>(hess.valuePtr(), hess.nonZeros())) *= coeffAll;
}

void MultipleVertexSliding::setCoeff(const double *v)
{
  memcpy(coeffs.data(), v, coeffs.size() * sizeof(double));
}

void MultipleVertexSliding::setTargetPos(const double *tgt)
{
  memcpy(tgtp.data(), tgt, tgtp.size() * sizeof(double));
}

void MultipleVertexSliding::setNormals(const double *n)
{
  memcpy(normals.data(), n, normals.size() * sizeof(double));
}

void MultipleVertexSliding::printErrorInfo(ES::ConstRefVecXd u) const
{
  ES::VXd dist(coeffs.size());
  ES::VXd dist2(coeffs.size());

  tbb::parallel_for(
    0, (int)coeffs.size(), [&](int ci) {
      int vid = vertexIndices[ci];
      ES::V3d n = normals.segment<3>(ci * 3);
      ES::V3d p0 = tgtp.segment<3>(ci * 3);
      ES::V3d p;
      if (isDisp) {
        p = u.segment<3>(vid * 3) + restpAll.segment<3>(vid * 3);
      }
      else {
        p = u.segment<3>(vid * 3);
      }

      ES::V3d diff = p - p0;
      dist[ci] = std::abs(diff.dot(n));
      dist2[ci] = diff.norm();
    },
    tbb::static_partitioner());

  double mind = 1e100, maxd = 0, avgd = 0;
  for (ES::IDX i = 0; i < dist.size(); i++) {
    if (std::abs(coeffs[i]) < 1e-9)
      continue;

    double d = dist[i];
    mind = std::min(mind, d);
    maxd = std::max(maxd, d);
    avgd += d;
  }
  avgd /= (double)(dist.size());
  std::cout << "distance error info (proj): " << mind << '/' << avgd << '/' << maxd << std::endl;

  mind = 1e100, maxd = 0, avgd = 0;
  for (ES::IDX i = 0; i < dist.size(); i++) {
    if (std::abs(coeffs[i]) < 1e-9)
      continue;

    double d = dist2[i];
    mind = std::min(mind, d);
    maxd = std::max(maxd, d);
    avgd += d;
  }
  avgd /= (double)(dist2.size());
  std::cout << "distance error info: " << mind << '/' << avgd << '/' << maxd << std::endl;
}
