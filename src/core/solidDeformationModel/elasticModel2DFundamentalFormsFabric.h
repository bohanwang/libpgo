#pragma once

#include "elasticModel2DFundamentalForms.h"
#include "EigenDef.h"

namespace pgo
{
namespace SolidDeformationModel
{
// koiter-fabric: an anisotropic woven-fabric law of the fundamental forms.
// Parameters [mu0, k1 warp, k2 warp, k1 weft, k2 weft, ks, alpha, kappa11,
// kappa22, kappa12, I8_0, h]; with C = abar^-1 a and e1, e2 the warp and weft
// of unit length in abar,
//   psi_a = h [ mu0/2 (tr C + 1/det C - 3)                 isotropic matrix
//             + sum_f k1_f/(2 k2_f) (exp(k2_f r(I_f - 1)^2) - 1)  fibers, I4 = e1.a e1, I6 = e2.a e2
//             + ks/2 d^2 / (1 + alpha d^2) ],                 shear, d = e1.a e2 - I8_0
//   psi_b = h^3/12 * 1/2 (kappa11 b11^2 + kappa22 b22^2 + 2 kappa12 b12^2), bij = ei.(b - bbar) ej,
// where r is a C1 ramp (fibers resist tension only) and k2 must be positive.
// The directions are in the element's own parametric coordinates, in which
// abar and a are given; the invariants are 1, 1 and 0 at rest when warp and
// weft are orthogonal in abar (koiterFabricFrame.h). DeformationModelManager
// sets them so on triangle shells.
class ElasticModel2DFundamentalFormsFabric : public ElasticModel2DFundamentalForms
{
public:
  ElasticModel2DFundamentalFormsFabric(const EigenSupport::V2d &warpDir_, const EigenSupport::V2d &weftDir_):
    warpDir(warpDir_), weftDir(weftDir_) {}
  virtual ~ElasticModel2DFundamentalFormsFabric() {}

  void setFiberDirections(const EigenSupport::V2d &warp, const EigenSupport::V2d &weft)
  {
    warpDir = warp;
    weftDir = weft;
  }

  double compute_psi_a(const double *param, const double a[4], const double abar[4]) const override;
  double compute_psi_b(const double *param, const double b[4], const double abar[4], const double bbar[4]) const override;

  void compute_dpsi_da(const double *param, const double a[4], const double abar[4], double da[4]) const override;
  void compute_dpsi_db(const double *param, const double b[4], const double abar[4], const double bbar[4], double db[4]) const override;

  void compute_d2psi_da2(const double *param, const double a[4], const double abar[4], double da2[16]) const override;
  void compute_d2psi_db2(const double *param, const double b[4], const double abar[4], const double bbar[4], double db2[16]) const override;

  void compute_d2psi_dadabar(const double *param, const double a[4], const double abar[4], double dadabar[16]) const override;
  void compute_d2psi_db_dabar(const double *param, const double b[4], const double abar[4], const double bbar[4], double dbdabar[16]) const override;
  void compute_d2psi_db_dbbar(const double *param, const double b[4], const double abar[4], const double bbar[4], double dbdbbar[16]) const override;

  void compute_d2psi_da_dparam(const double *param, const double a[4], const double abar[4], double d2psi_dadparam[/*4 x 12*/]) const override;
  void compute_d2psi_db_dparam(const double *param, const double b[4], const double abar[4], const double bbar[4], double d2psi_dbdparam[/*4 x 12*/]) const override;

  int getNumParameters() const override { return 12; };

protected:
  // Fiber directions in reference configuration
  EigenSupport::V2d warpDir;  // warp
  EigenSupport::V2d weftDir;  // weft

  // C1 smoothing radii for warp/weft fibers (Macauley smoothing)
  double eps4 = 1e-6;
  double eps6 = 1e-6;
};

}  // namespace SolidDeformationModel
}  // namespace pgo