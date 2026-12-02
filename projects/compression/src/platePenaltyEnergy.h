#pragma once

#include "potentialEnergy.h"

namespace pgo::Compression
{
// Frictionless penalty on one side of an axis-aligned plane. The energy takes
// displacements; height and rest coordinates are in the same world frame.
class PlatePenaltyEnergy final : public NonlinearOptimization::PotentialEnergy
{
public:
  struct Reading
  {
    double energy = 0, reaction = 0;
    int vertices = 0;
  };

  PlatePenaltyEnergy(EigenSupport::ConstRefVecXd rest, int axis, double height, double stiffness, bool lower);
  void setHeight(double value) { height = value; }
  Reading measure(EigenSupport::ConstRefVecXd u) const;
  double func(EigenSupport::ConstRefVecXd u) const override { return measure(u).energy; }
  void gradient(EigenSupport::ConstRefVecXd u, EigenSupport::RefVecXd g) const override;
  void createHessian(EigenSupport::SpMatD &H) const override;
  void hessian(EigenSupport::ConstRefVecXd u, EigenSupport::SpMatD &H) const override;
  int getNumDOFs() const override { return 3 * restAxis.size(); }
  void getDOFs(std::vector<int> &dofs) const override;

private:
  double penetration(int i, EigenSupport::ConstRefVecXd u) const;
  EigenSupport::VXd restAxis;
  int axis;
  double height, stiffness, sign;
};
}  // namespace pgo::Compression
