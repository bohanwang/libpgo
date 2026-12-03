/*
author: Bohan Wang
copyright to USC, MIT
*/

#pragma once

#include "potentialEnergy.h"
#include "EigenSupport.h"
#include "tetMeshGeo.h"

#include <memory>

class TetMesh;

namespace pgo
{
namespace PredefinedPotentialEnergies
{
struct SmoothRSEnergyBuffer;

class SmoothRSEnergy : public NonlinearOptimization::PotentialEnergy
{
public:
  SmoothRSEnergy(const Mesh::TetMeshGeo &tetMesh, const EigenSupport::SpMatD &G, const EigenSupport::SpMatD &L, const double coeffs[2], int isPosition = 1, int dofOffsets = 0);
  virtual ~SmoothRSEnergy();

  // owns symbolic-multiplication data and MKL handles
  SmoothRSEnergy(const SmoothRSEnergy &) = delete;
  SmoothRSEnergy &operator=(const SmoothRSEnergy &) = delete;

  virtual double func(EigenSupport::ConstRefVecXd x) const;
  virtual void gradient(EigenSupport::ConstRefVecXd x, EigenSupport::RefVecXd grad) const;
  virtual void hessian(EigenSupport::ConstRefVecXd x, EigenSupport::SpMatD &hess) const;

  virtual void createHessian(EigenSupport::SpMatD &hess) const { hess = hessTemplate; }

  virtual void getDOFs(std::vector<int> &dofs) const { dofs = allDOFs; }
  virtual int getNumDOFs() const { return (int)allDOFs.size(); }

  virtual double computeMaxStepSize(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd dx) const override { return 1.0; }

  static void convertRowMajorFG(const EigenSupport::SpMatD &GRowMajor, EigenSupport::SpMatD &GColMajor);

protected:
  void getu(const EigenSupport::ConstRefVecXd x, EigenSupport::VXd &u) const;

  EigenSupport::M3d getMat(const EigenSupport::VXd &matVec, int ei) const;
  EigenSupport::V9d packMat(const EigenSupport::M3d &m) const;

  void computeFSR(const EigenSupport::VXd &u, EigenSupport::VXd &F, EigenSupport::VXd &S, EigenSupport::VXd &R) const;

  template<int blockDim, typename MatrixType>
  void computeBlockSparsePattern(const EigenSupport::SpMatD &LTL, std::unordered_map<std::pair<int, int>, MatrixType, EigenSupport::IntPairHash, EigenSupport::IntPairEqual> &blocks) const;

  // a copy: the energy must stay valid after the caller's mesh is gone
  const Mesh::TetMeshGeo tetMesh;
  EigenSupport::SpMatD LTL9;
  EigenSupport::SpMatD G;
  EigenSupport::VXd restPositions;

  double coeffR, coeffS;
  int inputIsPosition;
  int dofOffsets;

  EigenSupport::SpMatD hessTemplate, dF;
  std::vector<EigenSupport::M9i> dFblocks;
  EigenSupport::EntryMap hessMap;
  std::vector<int> allDOFs;

  EigenSupport::SymbolicMmData *dFGMapping = nullptr, *LTLdFGMapping = nullptr, *h1Mapping = nullptr, *h2Mapping = nullptr;
  EigenSupport::SpMatI h1ToHess, h2ToHess;

  std::shared_ptr<SmoothRSEnergyBuffer> evaluationBuf;
};
}  // namespace PredefinedPotentialEnergies
}  // namespace pgo
