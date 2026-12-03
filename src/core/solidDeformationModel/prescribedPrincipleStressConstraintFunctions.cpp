/*
author: Bohan Wang
copyright to USC,MIT,NUS
*/

#include "prescribedPrincipleStressConstraintFunctions.h"
#include "tetMeshDeformationModel.h"
#include "deformationModelManager.h"
#include "simulationMesh.h"

#include "plasticModel3DDeformationGradient.h"
#include "svdDerivatives.h"
#include "pgoLogging.h"

#include <algorithm>
#include <array>
#include <cstring>

using namespace pgo;
using namespace pgo::SolidDeformationModel;

namespace
{
// The constraint has no plastic state of its own, so the elements are
// evaluated at the rest plastic state Fp = I, whatever the plastic model.
ES::V12d restPlasticParameters(const DeformationModel *fem)
{
  const auto *pm = dynamic_cast<const PlasticModel3DDeformationGradient *>(fem->getPlasticModel());
  PGO_ALOG(pm != nullptr);

  ES::V12d param = ES::V12d::Zero();
  PGO_ALOG(pm->getNumParameters() <= (int)param.size());

  const ES::M3d I = ES::M3d::Identity();
  pm->toParam(I.data(), param.data());
  return param;
}

// The Jacobi SVD returns the singular values of P in no fixed order and with
// no fixed signs: the order follows the coordinate axes, and the signs of a
// pair flip with the rounding of a nearly symmetric 2x2 block, so the rows of
// g jumped as x changed. Put P = U diag(S) V^T in a canonical form instead:
// orient each pair (u_k, v_k) so that u_k^T F v_k >= 0, which for an isotropic
// material, whose P shares its singular vectors with F, makes S the signed
// principal stresses whatever the rotation, and sort S in descending order.
// The SVD derivatives only need U and V to be orthogonal, so they still apply.
void computePrincipalStresses(const ES::M3d &P, const ES::M3d &F, ES::V3d &S, ES::M3d &U, ES::M3d &V)
{
  ES::V3d S0;
  ES::M3d U0, V0;
  NonlinearOptimization::SVDDerivatives::unorderedSquareMatrixSVD3(P, S0, &U0, &V0);
  for (int k = 0; k < 3; k++) {
    if (U0.col(k).dot(F * V0.col(k)) < 0) {
      S0[k] = -S0[k];
      U0.col(k) = -U0.col(k);
    }
  }

  std::array<int, 3> order = { 0, 1, 2 };
  std::sort(order.begin(), order.end(), [&](int a, int b) { return S0[a] > S0[b]; });
  for (int k = 0; k < 3; k++) {
    S[k] = S0[order[k]];
    U.col(k) = U0.col(order[k]);
    V.col(k) = V0.col(order[k]);
  }
}
}  // namespace

PrescribedPrincipleStressConstraintFunctions::PrescribedPrincipleStressConstraintFunctions(int nAll, int doff, int numElements, const int *elementIDs, const DeformationModelManager *tmdmm):
  ConstraintFunctions(nAll), dofStart(doff), tetMeshDMM(tmdmm)
{
  elements.assign(elementIDs, elementIDs + numElements);
  targetPrincipleStress.resize(numElements * 3);

  elementCacheData.assign(numElements, nullptr);
  for (int ei = 0; ei < numElements; ei++) {
    elementCacheData[ei] = tetMeshDMM->getDeformationModel(elements[ei])->allocateCacheData();
  }

  std::vector<ES::TripletD> entries;
  for (int i = 0; i < numElements; i++) {
    for (int r = 0; r < 3; r++) {
      for (int j = 0; j < 4; j++) {
        for (int dof = 0; dof < 3; dof++) {
          entries.emplace_back(i * 3 + r, dofStart + tetMeshDMM->getMesh()->getVertexIndex(elements[i], j) * 3 + dof, 1.0);
        }
      }
    }
  }
  jacobianTemplate.resize(numElements * 3, nAll);
  jacobianTemplate.setFromTriplets(entries.begin(), entries.end());
  ES::buildEntryMap(jacobianTemplate, jacEntries);

  entries.clear();
  for (int i = 0; i < numElements; i++) {
    for (int vi = 0; vi < 4; vi++) {
      for (int dofi = 0; dofi < 3; dofi++) {
        int row = tetMeshDMM->getMesh()->getVertexIndex(elements[i], vi) * 3 + dofi;
        for (int vj = 0; vj < 4; vj++) {
          for (int dofj = 0; dofj < 3; dofj++) {
            int col = tetMeshDMM->getMesh()->getVertexIndex(elements[i], vj) * 3 + dofj;
            entries.emplace_back(dofStart + row, dofStart + col, 1.0);
          }
        }
      }
    }
  }

  lambdahTemplate.resize(nAll, nAll);
  lambdahTemplate.setFromTriplets(entries.begin(), entries.end());
  ES::buildEntryMap(lambdahTemplate, hessEntries);

  hessLocks = std::vector<tbb::spin_mutex>(nAll);
}

// g = S(P) - Pbar
void PrescribedPrincipleStressConstraintFunctions::func(ES::ConstRefVecXd x, ES::RefVecXd g) const
{
  for (int i = 0; i < (int)elements.size(); i++) {
    ES::V3d Phat = targetPrincipleStress.segment<3>(i * 3);
    int eleID = elements[i];
    ES::V18d localp;
    for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
      int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
      ES::V3d vtxp;
      xToPosFunc(x.segment<3>(dofStart + vid * 3), dofStart + vid * 3, vtxp);
      localp.segment<3>(j * 3) = vtxp;
    }

    const TetMeshDeformationModel *fem = dynamic_cast<const TetMeshDeformationModel *>(tetMeshDMM->getDeformationModel(eleID));
    const ES::V12d plasticParam = restPlasticParameters(fem);
    ES::V12d elasticParam;
    elasticParam.setZero();

    fem->prepareData(localp.data(), plasticParam.data(), elasticParam.data(), elementCacheData[i]);

    ES::M3d P, F;
    fem->computeP(elementCacheData[i], 0, P.data());
    fem->computeF(localp.data(), 0, F.data());

    ES::V3d S;
    ES::M3d U, V;
    computePrincipalStresses(P, F, S, U, V);

    g.segment<3>(i * 3) = S - Phat;
  }
}

void PrescribedPrincipleStressConstraintFunctions::computeForceFromTargetPHat(ES::ConstRefVecXd x, ES::RefVecXd fext) const
{
  fext.setZero();

  for (int i = 0; i < (int)elements.size(); i++) {
    ES::V3d Phat = targetPrincipleStress.segment<3>(i * 3);
    int eleID = elements[i];
    ES::V18d localp;
    for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
      int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
      ES::V3d vtxp;
      xToPosFunc(x.segment<3>(dofStart + vid * 3), dofStart + vid * 3, vtxp);
      localp.segment<3>(j * 3) = vtxp;
    }

    const TetMeshDeformationModel *fem = dynamic_cast<const TetMeshDeformationModel *>(tetMeshDMM->getDeformationModel(eleID));
    const ES::V12d plasticParam = restPlasticParameters(fem);
    ES::V12d elasticParam;
    elasticParam.setZero();

    fem->prepareData(localp.data(), plasticParam.data(), elasticParam.data(), elementCacheData[i]);

    ES::M3d P, F;
    fem->computeP(elementCacheData[i], 0, P.data());
    fem->computeF(localp.data(), 0, F.data());

    ES::V3d S;
    ES::M3d U, V;
    computePrincipalStresses(P, F, S, U, V);

    ES::M3d P1 = U * Phat.asDiagonal() * V.transpose();
    // ES::M3d P1 = Phat.asDiagonal();
    ES::V12d f;
    f.setZero();
    
    fem->computeForceFromP(elementCacheData[i], P1.data(), f.data());
    for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
      int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
      // vertices shared by several elements receive the sum of their forces
      fext.segment<3>(vid * 3) += f.segment<3>(j * 3);
    }
  }
}

double PrescribedPrincipleStressConstraintFunctions::computeSurfaceNormalTractionFromElement(ES::ConstRefVecXd x, const ES::V3d &n, int eleID) const
{
  const TetMeshDeformationModel *fem = dynamic_cast<const TetMeshDeformationModel *>(tetMeshDMM->getDeformationModel(eleID));
  DeformationModel::CacheData *cache = fem->allocateCacheData();
  const ES::V12d plasticParam = restPlasticParameters(fem);
  ES::V12d elasticParam;
  elasticParam.setZero();

  ES::V18d localp;
  for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
    int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
    ES::V3d vtxp;
    xToPosFunc(x.segment<3>(dofStart + vid * 3), dofStart + vid * 3, vtxp);
    localp.segment<3>(j * 3) = vtxp;
  }
  fem->prepareData(localp.data(), plasticParam.data(), elasticParam.data(), cache);

  ES::M3d P;
  fem->computeP(cache, 0, P.data());

  fem->freeCacheData(cache);

  return (P * n).dot(n);
}

// dg/dx = dS/dP dP/dF dF/dx
void PrescribedPrincipleStressConstraintFunctions::jacobian(ES::ConstRefVecXd x, ES::SpMatD &jac) const
{
  for (int i = 0; i < (int)elements.size(); i++) {
    ES::V3d Phat = targetPrincipleStress.segment<3>(i * 3);
    int eleID = elements[i];
    ES::V18d localp;
    for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
      int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
      ES::V3d vtxp;
      xToPosFunc(x.segment<3>(dofStart + vid * 3), dofStart + vid * 3, vtxp);
      localp.segment<3>(j * 3) = vtxp;
    }

    const TetMeshDeformationModel *fem = dynamic_cast<const TetMeshDeformationModel *>(tetMeshDMM->getDeformationModel(eleID));
    const ES::V12d plasticParam = restPlasticParameters(fem);
    ES::V12d elasticParam;
    elasticParam.setZero();

    fem->prepareData(localp.data(), plasticParam.data(), elasticParam.data(), elementCacheData[i]);

    ES::M3d P, F;
    fem->computeP(elementCacheData[i], 0, P.data());
    fem->computeF(localp.data(), 0, F.data());

    ES::V3d S;
    ES::M3d U, V;
    computePrincipalStresses(P, F, S, U, V);

    ES::V3d dSdPi[9];
    for (int i = 0; i < 9; i++) {
      ES::M3d dP;
      dP.setZero();
      dP.data()[i] = 1.0;
      NonlinearOptimization::SVDDerivatives::unorderedSquareMatrixSVD3Derivatices(P, S, U, V, dP, dSdPi[i]);
    }

    ES::M9d dPdF;
    ES::M9x12d dFdx;
    fem->computedPdF(elementCacheData[i], 0, dPdF.data());
    fem->computedFdx(elementCacheData[i], 0, dFdx.data());

    ES::M9x12d dPdx = dPdF * dFdx;

    Eigen::Matrix<double, 3, 12> dSdx;
    dSdx.setZero();

    // dS/dPi dPi/dx
    for (int i = 0; i < 9; i++) {
      Eigen::Matrix<double, 1, 12> v = dPdx.row(i);
      dSdx += dSdPi[i] * v;
    }

    for (int ci = 0; ci < 12; ci++) {
      for (int ri = 0; ri < 3; ri++) {
        int vid = ci / 3;
        int dof = ci % 3;

        auto it = jacEntries.find(std::make_pair(i * 3 + ri, dofStart + tetMeshDMM->getMesh()->getVertexIndex(eleID, vid) * 3 + dof));
        PGO_ALOG(it != jacEntries.end());

        jac.valuePtr()[it->second] = dSdx(ri, ci);
      }
    }
  }
}

// dg/dx = dSdP dPdx
// d2g/dx2 = dPdx d2SdP2 dPdx + dSdP d2Pdx2
void PrescribedPrincipleStressConstraintFunctions::hessian(ES::ConstRefVecXd x, ES::ConstRefVecXd lambda, ES::SpMatD &hess) const
{
  memset(hess.valuePtr(), 0, sizeof(double) * hess.nonZeros());

  for (int ei = 0; ei < (int)elements.size(); ei++) {
    int eleID = elements[ei];
    ES::V18d localp;
    for (int j = 0; j < tetMeshDMM->getMesh()->getNumElementVertices(); j++) {
      int vid = tetMeshDMM->getMesh()->getVertexIndex(eleID, j);
      ES::V3d vtxp;
      xToPosFunc(x.segment<3>(dofStart + vid * 3), dofStart + vid * 3, vtxp);
      localp.segment<3>(j * 3) = vtxp;
    }

    const TetMeshDeformationModel *fem = dynamic_cast<const TetMeshDeformationModel *>(tetMeshDMM->getDeformationModel(eleID));
    const ES::V12d plasticParam = restPlasticParameters(fem);
    ES::V12d elasticParam;
    elasticParam.setZero();

    fem->prepareData(localp.data(), plasticParam.data(), elasticParam.data(), elementCacheData[ei]);

    ES::M3d P, F;
    fem->computeP(elementCacheData[ei], 0, P.data());
    fem->computeF(localp.data(), 0, F.data());

    ES::V3d S;
    ES::M3d U, V;
    computePrincipalStresses(P, F, S, U, V);

    // The SVD derivatives give the second derivative of S along one direction,
    // D2S[dP, dP]; the mixed ones follow by polarization:
    // D2S[e_i, e_j] = (D2S[e_i + e_j, e_i + e_j] - D2S[e_i, e_i] - D2S[e_j, e_j]) / 2
    const ES::M3d zero = ES::M3d::Zero();
    auto derivativesAlong = [&](const ES::M3d &dP, ES::V3d &dS, ES::V3d &d2S) {
      NonlinearOptimization::SVDDerivatives::unorderedSquareMatrixSVD3Derivatices(P, S, U, V,
        dP, dS, nullptr, nullptr, &zero, &d2S);
    };

    ES::V3d d2SdPidPj[9][9], dSdPi[9];
    for (int i = 0; i < 9; i++) {
      ES::M3d dP = ES::M3d::Zero();
      dP.data()[i] = 1.0;
      derivativesAlong(dP, dSdPi[i], d2SdPidPj[i][i]);
    }
    for (int i = 0; i < 9; i++) {
      for (int j = i + 1; j < 9; j++) {
        ES::M3d dP = ES::M3d::Zero();
        dP.data()[i] = 1.0;
        dP.data()[j] = 1.0;
        ES::V3d dS, d2S;
        derivativesAlong(dP, dS, d2S);
        d2SdPidPj[i][j] = d2SdPidPj[j][i] = 0.5 * (d2S - d2SdPidPj[i][i] - d2SdPidPj[j][j]);
      }
    }

    ES::M9d dPdF;
    ES::M9x12d dFdx;
    fem->computedPdF(elementCacheData[ei], 0, dPdF.data());
    fem->computedFdx(elementCacheData[ei], 0, dFdx.data());
    ES::M9x12d dPdx = dPdF * dFdx;

    ES::M12d hessLocal;
    hessLocal.setZero();

    ES::V3d lambdaLocal = lambda.segment<3>(ei * 3);

    // d2g/dx2 = dPdx d2SdP2 dPdx + dSdP d2Pdx2
    // second term is omit
    for (int si = 0; si < 3; si++) {
      for (int i = 0; i < 9; i++) {
        ES::V12d dPidx = dPdx.row(i);

        for (int j = 0; j < 9; j++) {
          ES::V12d dPjdx = dPdx.row(j);

          ES::M12d h;
          ES::tensorProduct(h, dPjdx, dPidx);
          hessLocal += d2SdPidPj[i][j][si] * lambdaLocal[si] * h;
        }
      }
    }

    for (int ci = 0; ci < 12; ci++) {
      for (int ri = 0; ri < 12; ri++) {
        int vi = ci / 3;
        int dofi = ci % 3;

        int vj = ri / 3;
        int dofj = ri % 3;

        int globalRow = dofStart + tetMeshDMM->getMesh()->getVertexIndex(eleID, vj) * 3 + dofj;
        int globalCol = dofStart + tetMeshDMM->getMesh()->getVertexIndex(eleID, vi) * 3 + dofi;

        auto it = hessEntries.find(std::make_pair(globalRow, globalCol));
        PGO_ALOG(it != hessEntries.end());

        hessLocks[globalRow].lock();

        hess.valuePtr()[it->second] += hessLocal(ri, ci);

        hessLocks[globalRow].unlock();
      }
    }
  }
}
