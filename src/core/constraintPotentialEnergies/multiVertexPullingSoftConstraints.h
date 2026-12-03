/*
author: Bohan Wang
copyright to USC, MIT
*/

#pragma once

#include "potentialEnergyAligningMeshConnectivity.h"

namespace pgo
{
namespace ConstraintPotentialEnergies
{
class MultipleVertexPulling : public PotentialEnergyAligningMeshConnectivity
{
public:
  MultipleVertexPulling(const EigenSupport::SpMatD &Koff, const double *restPositionsAll,
    int numPts, const int *vertexIndices, const double *tgt, const double *bcCoeff, int isDisp);
  virtual double func(EigenSupport::ConstRefVecXd u) const override;
  virtual void gradient(EigenSupport::ConstRefVecXd u, EigenSupport::RefVecXd grad) const override;
  virtual void hessian(EigenSupport::ConstRefVecXd, EigenSupport::SpMatD &hess) const override;

  virtual double computeMaxStepSize(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd dx) const override { return 1.0; }

  void setCoeff(double v) { coeffAll = v; }
  void setCoeff(const double *v);
  void setMasks(const double *v);
  void setTargetPos(const double *tgt);

  void printErrorInfo(EigenSupport::ConstRefVecXd u) const;

protected:
  typedef Eigen::Matrix<EigenSupport::IDX, 3, 3> M3i;
  std::vector<M3i, Eigen::aligned_allocator<M3i>> KIndices;

  EigenSupport::VXd tgtp, restpAll;

  double coeffAll = 1.0;
  EigenSupport::VXd coeffs, masks;
  std::vector<int> vertexIndices;

  // The entries grouped by vertex: entries entriesByVertex[vertexGroupStart[g]]
  // to entriesByVertex[vertexGroupStart[g + 1] - 1] pull the same vertex. A
  // vertex listed more than once gets the sum of its entries' gradients and
  // Hessians, as func() sums their energies.
  std::vector<int> entriesByVertex;
  std::vector<int> vertexGroupStart;

  int isDisp;
};
}  // namespace ConstraintPotentialEnergies
}  // namespace pgo
