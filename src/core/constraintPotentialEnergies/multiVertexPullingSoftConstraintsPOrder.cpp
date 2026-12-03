/*
author: Bohan Wang
copyright to USC, MIT
*/

#include "multiVertexPullingSoftConstraintsPOrder.h"
#include "pgoLogging.h"

#include <tbb/parallel_for.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <numeric>

namespace pgo::ConstraintPotentialEnergies
{
struct MultipleVertexPullingSoftConstraintsPOrderBuf
{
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
}  // namespace

MultipleVertexPullingSoftConstraintsPOrder::MultipleVertexPullingSoftConstraintsPOrder(const ES::SpMatD &Koff, const EigenSupport::VXd &restPositionsAll,
  int numPoints, const double *constraintCoeffs, const double *constraintTargetPositions, const double *constraintNormals, const int *idx,
  double bcCoeff, int useN, int isd, double pval):
  PotentialEnergyAligningMeshConnectivity(Koff),
  restpAll(restPositionsAll), coeffAll(bcCoeff), useNormal(useN), isDisp(isd),
  pvalue(pval)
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
  buf = std::make_shared<MultipleVertexPullingSoftConstraintsPOrderBuf>();
  buf->entriesByVertex.resize(numPoints);
  std::iota(buf->entriesByVertex.begin(), buf->entriesByVertex.end(), 0);
  std::stable_sort(buf->entriesByVertex.begin(), buf->entriesByVertex.end(),
    [this](int a, int b) { return vertexIndices[a] < vertexIndices[b]; });
  for (int k = 0; k < numPoints; k++) {
    if (k == 0 || vertexIndices[buf->entriesByVertex[k]] != vertexIndices[buf->entriesByVertex[k - 1]])
      buf->vertexGroupStart.push_back(k);
  }
  buf->vertexGroupStart.push_back(numPoints);

  if (std::abs(pvalue - 2) < 1e-10) {
    isL2 = true;
  }
  else {
    isL2 = false;
  }
}

// Entry ci measures the distance r = |(p - p0) . n| to the target plane with
// useNormal, and r = |p - p0| otherwise, and its energy is 0.5 * c * r^p.
// With z = r^2 and g = (1/2) dz/dp (g = ((p - p0) . n) n or g = p - p0),
//   dE/dp   = c * (p/2) z^(p/2 - 1) g,
//   d2E/dp2 = c * ((p/2)(p/2 - 1) z^(p/2 - 2) 2 g g^T + (p/2) z^(p/2 - 1) dg/dp),
// where dg/dp = n n^T or I.

double MultipleVertexPullingSoftConstraintsPOrder::func(ES::ConstRefVecXd u) const
{
  double energyAll = 0;
  for (int ci = 0; ci < (int)coeffs.size(); ci++) {
    if (std::abs(coeffs[ci]) < inactiveCoeff)
      continue;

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

    double proj = 0;
    if (useNormal) {
      proj = (p - p0).dot(n);
    }
    else {
      proj = (p - p0).norm();
    }

    if (isL2) {
      energyAll += proj * proj * 0.5 * coeffs[ci];
    }
    else {
      energyAll += std::pow(std::abs(proj), pvalue) * 0.5 * coeffs[ci];
    }
  }

  return energyAll * coeffAll;
}

void MultipleVertexPullingSoftConstraintsPOrder::gradient(ES::ConstRefVecXd u, ES::RefVecXd grad) const
{
  grad.setZero();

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
    ES::V3d g = useNormal ? ES::V3d(diff.dot(n) * n) : diff;
    if (isL2)
      return g * coeffs[ci];

    double proj2 = useNormal ? diff.dot(n) * diff.dot(n) : diff.squaredNorm();
    double halfPower = pvalue * 0.5;
    if (halfPower - 1 < 0) {
      if (proj2 < 1e-20) {
        proj2 = 1e-20;
      }
    }

    return halfPower * std::pow(proj2, halfPower - 1) * g * coeffs[ci];
  };

  const std::vector<int> &entries = buf->entriesByVertex, &groupStart = buf->vertexGroupStart;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, groupStart.size() - 1),
    [&](const tbb::blocked_range<size_t> &r) {
      for (size_t gi = r.begin(); gi != r.end(); ++gi) {
        ES::V3d sum = ES::V3d::Zero();
        for (int k = groupStart[gi]; k < groupStart[gi + 1]; ++k)
          sum += entryGradient(entries[k]);
        grad.segment<3>(vertexIndices[entries[groupStart[gi]]] * 3) = sum;
      }
    });

  grad *= coeffAll;
}

void MultipleVertexPullingSoftConstraintsPOrder::hessian(ES::ConstRefVecXd u, ES::SpMatD &hess) const
{
  memset(hess.valuePtr(), 0, sizeof(double) * hess.nonZeros());

  auto entryHessian = [&](int ci) -> ES::M3d {
    if (std::abs(coeffs[ci]) < inactiveCoeff)
      return ES::M3d::Zero();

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
    ES::M3d dgdp = useNormal ? ES::M3d(ES::tensorProduct(n, n)) : ES::M3d(ES::M3d::Identity());
    if (isL2)
      return dgdp * coeffs[ci];

    ES::V3d g = useNormal ? ES::V3d(diff.dot(n) * n) : diff;
    double proj2 = useNormal ? diff.dot(n) * diff.dot(n) : diff.squaredNorm();
    double halfPower = pvalue * 0.5;
    if (halfPower - 1 < 0) {
      if (proj2 < 1e-20) {
        proj2 = 1e-20;
      }
    }

    ES::M3d hessianLocal = halfPower * (halfPower - 1) * std::pow(proj2, halfPower - 2) * g * g.transpose() * 2;
    hessianLocal += halfPower * std::pow(proj2, halfPower - 1) * dgdp;
    return hessianLocal * coeffs[ci];
  };

  const std::vector<int> &entries = buf->entriesByVertex, &groupStart = buf->vertexGroupStart;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, groupStart.size() - 1),
    [&](const tbb::blocked_range<size_t> &r) {
      for (size_t gi = r.begin(); gi != r.end(); ++gi) {
        ES::M3d sum = ES::M3d::Zero();
        for (int k = groupStart[gi]; k < groupStart[gi + 1]; ++k)
          sum += entryHessian(entries[k]);

        const ES::M3i &offsets = hessianIndices[entries[groupStart[gi]]];
        for (int dofi = 0; dofi < 3; dofi++) {
          for (int dofj = 0; dofj < 3; dofj++) {
            hess.valuePtr()[offsets(dofi, dofj)] = sum(dofi, dofj);
          }
        }
      }
    });

  (ES::Mp<ES::VXd>(hess.valuePtr(), hess.nonZeros())) *= coeffAll;
}

void MultipleVertexPullingSoftConstraintsPOrder::setCoeff(const double *v)
{
  memcpy(coeffs.data(), v, coeffs.size() * sizeof(double));
}

void MultipleVertexPullingSoftConstraintsPOrder::setTargetPos(const double *tgt)
{
  memcpy(tgtp.data(), tgt, tgtp.size() * sizeof(double));
}

void MultipleVertexPullingSoftConstraintsPOrder::setNormals(const double *n)
{
  memcpy(normals.data(), n, normals.size() * sizeof(double));
}

void MultipleVertexPullingSoftConstraintsPOrder::printErrorInfo(ES::ConstRefVecXd u) const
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
