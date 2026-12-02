#pragma once

// Shared volumetric FEM setup for simulation runners.
#include "deformationModelManager.h"
#include "EigenSupport.h"

#include <memory>

namespace pgo
{
class ConfigFileJSON;

namespace SolidDeformationModel
{
class SimulationMesh;
class DeformationModelAssembler;
class DeformationModelEnergy;
}

namespace VolumetricMeshes
{
class VolumetricMesh;
}

namespace RunSim
{
struct InitializedVolumetricSimulation
{
  std::shared_ptr<SolidDeformationModel::SimulationMesh> simMesh;
  std::shared_ptr<SolidDeformationModel::DeformationModelManager> dmm;
  std::shared_ptr<SolidDeformationModel::DeformationModelAssembler> assembler;
  std::shared_ptr<SolidDeformationModel::DeformationModelEnergy> elasticEnergy;
  EigenSupport::VXd plasticity;
  EigenSupport::VXd restPosition;
};

bool configuredElasticHessianProjection(const ConfigFileJSON &config);

InitializedVolumetricSimulation initializeVolumetricSimulation(
  const VolumetricMeshes::VolumetricMesh &volumetricMesh,
  SolidDeformationModel::DeformationModelElasticMaterial elasticMat,
  SolidDeformationModel::DeformationModelPlasticMaterial plasticMat =
    SolidDeformationModel::DeformationModelPlasticMaterial::VOLUMETRIC_DOF6,
  bool enableMaterialMaxStep = true, bool projectElasticHessian = true);
}  // namespace RunSim
}  // namespace pgo
