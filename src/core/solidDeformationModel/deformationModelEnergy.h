/*
author: Bohan Wang
copyright to USC,MIT,NUS
*/

#pragma once

#include "potentialEnergy.h"

#include <atomic>
#include <cstdint>
#include <vector>

namespace pgo
{
namespace SolidDeformationModel
{
class DeformationModelAssembler;

class DeformationModelEnergy : public NonlinearOptimization::PotentialEnergy
{
public:
  // offset is the position of this energy's first DOF inside an aggregate
  // (see PotentialEnergies); func/gradient/hessian/computeMaxStepSize take
  // vectors of this energy's own DOFs, i.e. of size getNumDOFs().
  DeformationModelEnergy(std::shared_ptr<DeformationModelAssembler> fma, const EigenSupport::VXd *restPosition = nullptr, int offset = 0);
  virtual ~DeformationModelEnergy();

  virtual double func(EigenSupport::ConstRefVecXd x) const override;
  virtual void gradient(EigenSupport::ConstRefVecXd x, EigenSupport::RefVecXd grad) const override;
  virtual void hessian(EigenSupport::ConstRefVecXd x, EigenSupport::SpMatD &hess) const override;
  virtual void createHessian(EigenSupport::SpMatD &hess) const override;
  virtual void getDOFs(std::vector<int> &dofs) const override { dofs = this->allDOFs; }
  virtual int getNumDOFs() const override { return (int)allDOFs.size(); }

  virtual double computeMaxStepSize(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd dx) const override;

  void setElasticParams(const EigenSupport::ConstRefVecXd elasticParams) { this->elasticParams = elasticParams; }
  void setPlasticParams(const EigenSupport::ConstRefVecXd plasticParams) { this->plasticParams = plasticParams; }
  void setEnableMaterialMaxStep(bool enable) { enableMaterialMaxStep_ = enable; }
  bool isMaterialMaxStepEnabled() const { return enableMaterialMaxStep_; }
  std::int64_t getMaterialClampCount() const { return materialClampCount_.load(); }
  double getMinMaterialFeasibleAlphaThisSolve() const { return minMaterialFeasibleAlphaThisSolve_.load(std::memory_order_relaxed); }
  void resetMaterialMaxStepStats() const;

protected:
  std::shared_ptr<DeformationModelAssembler> forceModelAssembler;

  std::vector<int> allDOFs;
  EigenSupport::VXd restPosition;
  EigenSupport::VXd elasticParams;
  EigenSupport::VXd plasticParams;
  bool enableMaterialMaxStep_ = true;
  mutable std::atomic<std::int64_t> materialClampCount_{0};
  mutable std::atomic<double> minMaterialFeasibleAlphaThisSolve_{1.0};
};
}  // namespace SolidDeformationModel
}  // namespace pgo
