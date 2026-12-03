#include <gtest/gtest.h>

#include "deformationModelAssembler.h"
#include "deformationModelEnergy.h"
#include "deformationModel.h"
#include "deformationModelManager.h"
#include "plasticModel3DDeformationGradient.h"
#include "potentialEnergies.h"
#include "pgoLogging.h"
#include "simulationMesh.h"

#include <algorithm>
#include <cmath>
#include <memory>

namespace
{
namespace ES = pgo::EigenSupport;
using pgo::SolidDeformationModel::DeformationModelAssembler;
using pgo::SolidDeformationModel::DeformationModelElasticMaterial;
using pgo::SolidDeformationModel::DeformationModelEnergy;
using pgo::SolidDeformationModel::DeformationModelManager;
using pgo::SolidDeformationModel::DeformationModelPlasticMaterial;
using pgo::SolidDeformationModel::PlasticModel3DDeformationGradient;
using pgo::SolidDeformationModel::SimulationMesh;
using pgo::SolidDeformationModel::SimulationMeshENuMaterial;
using pgo::SolidDeformationModel::SimulationMeshType;

std::shared_ptr<SimulationMesh> makeSingleElementTetSimulationMesh()
{
  const double vertices[] = {
    0.0, 0.0, 0.0,
    1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 0.0, 1.0,
  };
  const int elementVertices[] = { 0, 1, 2, 3 };
  const int elementMaterialIndices[] = { 0 };
  SimulationMeshENuMaterial baseMaterial(1200.0, 0.45);
  const pgo::SolidDeformationModel::SimulationMeshMaterial *materials[] = { &baseMaterial };

  return std::shared_ptr<SimulationMesh>(new SimulationMesh(
    4, vertices,
    1, 4, elementVertices,
    elementMaterialIndices, 1, materials,
    SimulationMeshType::TET));
}
}  // namespace

TEST(DeformationModelEnergyOffsetGTest, EnergyWithAggregateOffsetIndexesItsOwnDOFs)
{
  pgo::Logging::init();

  std::shared_ptr<SimulationMesh> mesh = makeSingleElementTetSimulationMesh();
  auto dmm = std::make_shared<DeformationModelManager>();
  dmm->setMesh(mesh.get());
  dmm->init(DeformationModelPlasticMaterial::VOLUMETRIC_DOF6, DeformationModelElasticMaterial::STABLE_NEO);
  auto assembler = std::make_shared<DeformationModelAssembler>(dmm, nullptr);

  ES::VXd plasticParams(dmm->getNumPlasticParameters() * mesh->getNumElements());
  const auto *plasticModel = dynamic_cast<const PlasticModel3DDeformationGradient *>(
    dmm->getDeformationModel(0)->getPlasticModel());
  ASSERT_NE(plasticModel, nullptr);
  const ES::M3d identity = ES::M3d::Identity();
  for (int ei = 0; ei < mesh->getNumElements(); ei++)
    plasticModel->toParam(identity.data(), plasticParams.data() + ei * dmm->getNumPlasticParameters());
  const ES::VXd elasticParams = ES::VXd::Zero(dmm->getNumElasticParameters() * mesh->getNumElements());

  const int n = assembler->getNumDOFs();
  ES::VXd rest(n);
  ES::VXd u(n);
  for (int vi = 0; vi < mesh->getNumVertices(); vi++) {
    double p[3];
    mesh->getVertex(vi, p);
    rest.segment<3>(vi * 3) = ES::V3d(p[0], p[1], p[2]);
    u.segment<3>(vi * 3) = ES::V3d(1e-3 * ((vi % 3) - 1), 5e-4 * ((vi % 5) - 2), 7.5e-4 * ((vi % 7) - 3));
  }

  auto makeEnergy = [&](int offset) {
    auto energy = std::make_shared<DeformationModelEnergy>(assembler, &rest, offset);
    energy->setPlasticParams(plasticParams);
    energy->setElasticParams(elasticParams);
    return energy;
  };

  const auto reference = makeEnergy(0);
  const double energy0 = reference->func(u);
  ES::VXd gradient0 = ES::VXd::Zero(n);
  reference->gradient(u, gradient0);
  ES::SpMatD hessian0;
  reference->createHessian(hessian0);
  reference->hessian(u, hessian0);
  EXPECT_GT(gradient0.norm(), 0.0);

  // Placed after 5 unrelated DOFs inside an aggregate, the energy must see the
  // same local vector and scatter into DOFs 5..5+n.
  constexpr int offset = 5;
  pgo::NonlinearOptimization::PotentialEnergies aggregate(offset + n);
  aggregate.addPotentialEnergy(makeEnergy(offset));
  aggregate.init();

  ES::VXd xAll = ES::VXd::Constant(offset + n, 7.0);  // garbage in the unrelated DOFs
  xAll.tail(n) = u;
  EXPECT_NEAR(aggregate.func(xAll), energy0, 1e-12 * std::max(1.0, std::abs(energy0)));

  ES::VXd gradientAll = ES::VXd::Zero(offset + n);
  aggregate.gradient(xAll, gradientAll);
  EXPECT_EQ(gradientAll.head(offset).norm(), 0.0);
  EXPECT_LT((gradientAll.tail(n) - gradient0).norm(), 1e-12 * std::max(1.0, gradient0.norm()));

  ES::SpMatD hessianAll;
  aggregate.createHessian(hessianAll);
  aggregate.hessian(xAll, hessianAll);
  const ES::MXd block = ES::MXd(hessianAll).block(offset, offset, n, n);
  EXPECT_LT((block - ES::MXd(hessian0)).norm(), 1e-12 * std::max(1.0, ES::MXd(hessian0).norm()));
  EXPECT_EQ(ES::MXd(hessianAll).topLeftCorner(offset, offset).norm(), 0.0);

  // The material step limit is evaluated on the same local slice.
  ES::VXd du = ES::VXd::Zero(n);
  du.segment<3>(9) = ES::V3d(0.0, 0.0, -2.0);  // pushes the apex through the base plane
  ES::VXd duAll = ES::VXd::Zero(offset + n);
  duAll.tail(n) = du;
  const double alpha0 = reference->computeMaxStepSize(u, du);
  EXPECT_LT(alpha0, 1.0);
  EXPECT_DOUBLE_EQ(aggregate.computeMaxStepSize(xAll, duAll), alpha0);
}
