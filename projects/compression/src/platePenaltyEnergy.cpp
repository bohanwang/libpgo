#include "platePenaltyEnergy.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace pgo::Compression
{
namespace ES = EigenSupport;

PlatePenaltyEnergy::PlatePenaltyEnergy(ES::ConstRefVecXd rest, int axis, double height, double stiffness, bool lower):
  restAxis(rest.size() / 3), axis(axis), height(height), stiffness(stiffness), sign(lower ? -1 : 1)
{
  if (axis < 0 || axis > 2 || rest.size() == 0 || rest.size() % 3 || !rest.allFinite() ||
      !std::isfinite(height) || !std::isfinite(stiffness) || stiffness <= 0)
    throw std::invalid_argument("Invalid plate geometry or stiffness.");
  for (int i = 0; i < restAxis.size(); ++i)
    restAxis[i] = rest[3*i + axis];
}

double PlatePenaltyEnergy::penetration(int i, ES::ConstRefVecXd u) const
{
  return std::max(sign * ((restAxis[i] + u[3*i + axis]) - height), 0.0);
}

PlatePenaltyEnergy::Reading PlatePenaltyEnergy::measure(ES::ConstRefVecXd u) const
{
  Reading result;
  for (int i = 0; i < restAxis.size(); ++i) {
    const double p = penetration(i, u);
    result.vertices += p > 0;
    result.energy += 0.5 * stiffness * p * p;
    result.reaction += stiffness * p;
  }
  return result;
}

void PlatePenaltyEnergy::gradient(ES::ConstRefVecXd u, ES::RefVecXd g) const
{
  g.setZero();
  for (int i = 0; i < restAxis.size(); ++i)
    g[3*i + axis] = sign * stiffness * penetration(i, u);
}

void PlatePenaltyEnergy::getDOFs(std::vector<int> &dofs) const
{
  dofs.resize(getNumDOFs());
  std::iota(dofs.begin(), dofs.end(), 0);
}

void PlatePenaltyEnergy::createHessian(ES::SpMatD &H) const
{
  H.resize(getNumDOFs(), getNumDOFs());
  H.setZero();
  H.reserve(restAxis.size());
  for (int i = 0; i < restAxis.size(); ++i)
    H.insert(3*i + axis, 3*i + axis) = 0.0;
  H.makeCompressed();
}

void PlatePenaltyEnergy::hessian(ES::ConstRefVecXd u, ES::SpMatD &H) const
{
  for (int i = 0; i < restAxis.size(); ++i)
    H.valuePtr()[i] = penetration(i, u) > 0 ? stiffness : 0;
}
}  // namespace pgo::Compression
