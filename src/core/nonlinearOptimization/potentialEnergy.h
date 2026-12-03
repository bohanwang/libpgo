/*
author: Bohan Wang
copyright to USC
*/

#pragma once

#include "EigenDef.h"

#include <memory>

namespace pgo
{
namespace NonlinearOptimization
{
class PotentialEnergy
{
public:
  PotentialEnergy() {}
  virtual ~PotentialEnergy() {}

  virtual double func(EigenSupport::ConstRefVecXd x) const = 0;
  virtual void gradient(EigenSupport::ConstRefVecXd x, EigenSupport::RefVecXd grad) const = 0;
  virtual void hessian(EigenSupport::ConstRefVecXd x, EigenSupport::SpMatD &hess) const = 0;
  virtual void hessianVector(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd vec, EigenSupport::RefVecXd hessVec) const;

  virtual double func_grad(EigenSupport::ConstRefVecXd x, EigenSupport::RefVecXd grad) const { gradient(x, grad); return func(x); }
  virtual double func_grad_hessian(EigenSupport::ConstRefVecXd x, EigenSupport::RefVecXd grad, EigenSupport::SpMatD &hess) const { gradient(x, grad), hessian(x, hess); return func(x); }

  virtual void hessianDirect(EigenSupport::ConstRefVecXd x, EigenSupport::SpMatD &hess) const;

  virtual void createHessian(EigenSupport::SpMatD &hess) const = 0;

  virtual void getDOFs(std::vector<int> &dofs) const = 0;
  virtual int getNumDOFs() const = 0;

  virtual int isQuadratic() const { return 0; }
  virtual int hasHessianVector() const { return 0; }
  virtual int hasHessian() const { return 1; }
  virtual int isHessianTopologyFixed() const { return 1; }

  virtual double computeMaxStepSize(EigenSupport::ConstRefVecXd x, EigenSupport::ConstRefVecXd dx) const = 0;

  // NewtonSolver calls this with the current iterate at the start of every
  // iteration and before it evaluates the returned state. Energies that lag a
  // quantity (e.g. the normal force scaling friction) refresh it here and keep
  // it fixed for the line search, so func, gradient and hessian stay
  // consistent within the iteration. The default does nothing.
  virtual void beginIteration(EigenSupport::ConstRefVecXd) const {}
  virtual void resetSolveMaxStepStats() const {}
  virtual void recordLineSearchStepDiagnostics(
    double,
    double,
    double) const
  {
  }
  virtual void getFeasibleAlphaClampBreakdown(
    double &materialAlpha,
    double &contactAlpha) const
  {
    materialAlpha = 1.0;
    contactAlpha = 1.0;
  }
};

typedef std::shared_ptr<PotentialEnergy> PotentialEnergy_p;
typedef std::shared_ptr<const PotentialEnergy> PotentialEnergy_const_p;

inline void PotentialEnergy::hessianVector(EigenSupport::ConstRefVecXd, EigenSupport::ConstRefVecXd, EigenSupport::RefVecXd) const
{
}

inline void PotentialEnergy::hessianDirect(EigenSupport::ConstRefVecXd x, EigenSupport::SpMatD &hess) const
{
  createHessian(hess);
  hessian(x, hess);
}

}  // namespace NonlinearOptimization
}  // namespace pgo
