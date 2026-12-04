#pragma once

#include "configFileJSON.h"

#include <cmath>
#include <stdexcept>

namespace pgo::RunSim
{
// The koiter-stvk material of the runShellSim and runIPCSim shells, which
// configs do not set: thickness h = 3 mm and the moduli the shell examples
// were tuned with. Those were E' = 1 MPa and nu' = 0.4 when the law still took
// the solid's Lame constants and the thickness h (not h / 4) on the membrane;
// the plane-stress law gives the same energy with
//   E = 4 E' / (1 - nu'^2) (about 4.76 MPa) for the membrane,
//   E_b = E' / (1 - nu'^2) (about 1.19 MPa) for bending,
//   nu = nu_b = nu' / (1 - nu') = 2/3.
struct ShellMaterial
{
  double youngsModulus, poissonRatio;
  double bendingYoungsModulus, bendingPoissonRatio;
  double thickness;
};

inline constexpr double kShellTunedYoungsModulus = 1e6;
inline constexpr double kShellTunedPoissonRatio = 0.4;

inline constexpr ShellMaterial kShellMaterial = {
  4 * kShellTunedYoungsModulus / (1 - kShellTunedPoissonRatio * kShellTunedPoissonRatio),
  kShellTunedPoissonRatio / (1 - kShellTunedPoissonRatio),
  kShellTunedYoungsModulus / (1 - kShellTunedPoissonRatio * kShellTunedPoissonRatio),
  kShellTunedPoissonRatio / (1 - kShellTunedPoissonRatio),
  3e-3,
};

// The element parameters [E, nu, E_b, nu_b, h] of ElasticModel2DFundamentalFormsSTVK.
inline void fillShellElasticParams(const ShellMaterial &material, double params[5])
{
  params[0] = material.youngsModulus;
  params[1] = material.poissonRatio;
  params[2] = material.bendingYoungsModulus;
  params[3] = material.bendingPoissonRatio;
  params[4] = material.thickness;
}

// `ipc-heuristic`'s barrier stiffness h E (1 + 2 nu) / (4 (1 + nu)^2): the
// thickness times the in-plane modulus E' the membrane had before it took the
// plane-stress law (3000 N/m for the material above, as before).
inline double shellHeuristicIPCKappa(const ShellMaterial &material)
{
  const double nu = material.poissonRatio;
  return material.thickness * material.youngsModulus * (1 + 2 * nu) / (4 * (1 + nu) * (1 + nu));
}

// `shell-areal-density` of a runShellSim or runIPCSim shell config: the shell's
// mass per rest area in kg/m^2, independent of the thickness. Without the key
// it is 100, the value these shells always had.
inline constexpr double kDefaultShellArealDensity = 100;

inline double parseShellArealDensity(const ConfigFileJSON &jconfig)
{
  const double density = jconfig.exist("shell-areal-density") ? jconfig.getDouble("shell-areal-density", 1) : kDefaultShellArealDensity;
  if (!std::isfinite(density) || density <= 0)
    throw std::invalid_argument("`shell-areal-density` must be finite and strictly positive.");
  return density;
}
}  // namespace pgo::RunSim
