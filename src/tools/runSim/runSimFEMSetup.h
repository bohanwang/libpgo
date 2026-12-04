#pragma once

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

InitializedVolumetricSimulation initializeVolumetricSimulation(
  const VolumetricMeshes::VolumetricMesh &volumetricMesh,
  SolidDeformationModel::DeformationModelElasticMaterial elasticMat,
  SolidDeformationModel::DeformationModelPlasticMaterial plasticMat =
    SolidDeformationModel::DeformationModelPlasticMaterial::VOLUMETRIC_DOF6,
  bool enableMaterialMaxStep = false);

// `enable-material-max-step` of a runSim or runIPCSim config: whether Newton
// steps are shortened so that no element inverts. Off unless the config turns
// it on: the check visits every element on every Newton iteration, and the
// volume materials (stable-neo, stvk-vol) stay finite when an element inverts.
bool parseEnableMaterialMaxStep(const ConfigFileJSON &jconfig);
}  // namespace RunSim
}  // namespace pgo
