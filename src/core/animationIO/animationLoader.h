#pragma once

#include "EigenDef.h"
#include "triMeshGeo.h"
#include "tetMesh.h"
#include "barycentricCoordinates.h"

#include <string>
#include <vector>
#include <memory>

namespace pgo
{
namespace AnimationIO
{
struct AnimationSequence
{
  std::string name;
  std::string drivingMeshFilename;
  std::string displayMeshFilename;
  std::string sequenceName;
  std::string sequenceType;
  // "scale": "embedded,embedding,displacement" (default "1,1,1").
  // - embedding scales the driving mesh (the .obj/.veg the sequence moves),
  // - embedded scales the display mesh (display-mesh, embedded into the
  //   scaled driving mesh),
  // - displacement multiplies the motion.
  // "objmesh" frames are positions in the driving mesh file's units; their
  // displacements (frame - rest) are multiplied by embedding * displacement,
  // so they are in the units of the scaled rest pose and a frame equal to the
  // rest pose has zero displacement.
  // "u"/"uall" files are displacements multiplied by displacement only; if a
  // file is in the driving mesh file's units, set displacement = embedding.
  // The opt-in cache <name>-uAll.u stores the displacements before any
  // scaling.
  std::string scaleString;
  std::vector<int> sequenceRange;

  //
  std::shared_ptr<Mesh::TriMeshGeo> triMesh;
  std::shared_ptr<VolumetricMeshes::TetMesh> tetMesh;
  EigenSupport::MXd drivingDisplacements;

  std::shared_ptr<InterpolationCoordinates::BarycentricCoordinates> bary;
  EigenSupport::VXd displayMeshV;
  std::vector<std::vector<int>> displayMeshF;
  EigenSupport::MXd displayDisplacements;
};

class AnimationLoader
{
public:
  AnimationLoader() {}
  ~AnimationLoader() {}

  int load(const char *filename);
  int saveABC(const char *prefix);

  const std::vector<AnimationSequence> &sequences() const { return seqs; }

private:
  std::vector<AnimationSequence> seqs;
};
}  // namespace AnimationIO
}  // namespace pgo