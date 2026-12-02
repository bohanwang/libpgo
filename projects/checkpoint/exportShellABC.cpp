#include "configuredThreadLimit.h"
#include "exportShellABC.h"
#include "configFileJSON.h"
#include "triMeshGeo.h"

#include <Alembic/AbcCoreOgawa/All.h>
#include <Alembic/AbcGeom/All.h>
#include <algorithm>
#include <iostream>

namespace fs = std::filesystem;
using namespace pgo;

namespace
{
std::vector<int> acceptedSteps(const fs::path &output)
{
  std::vector<int> steps;
  for (const auto &entry : fs::directory_iterator(output)) {
    const auto name = entry.path().filename().string();
    if (name.rfind("frame_", 0) != 0)
      continue;
    const int step = std::stoi(name.substr(6));
    if (step <= 0 || name != Checkpoint::frameName(step) || !entry.is_directory())
      throw std::runtime_error("Invalid checkpoint directory: " + name);
    steps.push_back(step);
  }
  std::sort(steps.begin(), steps.end());
  if (steps.empty() || steps.back() - steps.front() != static_cast<int>(steps.size() - 1))
    throw std::runtime_error("Expected a nonempty, consecutive range of accepted checkpoints.");
  return steps;
}

void writeAnimation(const fs::path &file, const ConfigFileJSON &config, const fs::path &output,
  const std::vector<int> &steps, const nlohmann::json &identity, Checkpoint::NormalizeCase normalize)
{
  namespace Abc = Alembic::AbcGeom;
  Mesh::TriMeshGeo rest;
  if (!rest.load(config.getResolvedPath("surface-mesh", 1)))
    throw std::runtime_error("Cannot load shell mesh.");
  const double scale = config.getDouble("scale", 1);
  EigenSupport::VXd u = EigenSupport::VXd::Zero(3 * rest.numVertices());
  std::vector<Abc::V3f> positions(rest.numVertices());
  std::vector<int32_t> indices;
  indices.reserve(3 * rest.numTriangles());
  for (const auto &face : rest.triangles())
    for (int i = 0; i < 3; ++i)
      indices.push_back(face[i]);
  std::vector<int32_t> counts(rest.numTriangles(), 3);

  Abc::OArchive archive(Alembic::AbcCoreOgawa::WriteArchive(), file.string());
  Abc::OPolyMesh mesh(archive.getTop(), "shell", archive.addTimeSampling(Abc::TimeSampling(1.0 / 24, 0.0)));
  auto append = [&]() {
    for (int i = 0; i < rest.numVertices(); ++i) {
      const auto x = (scale * rest.pos(i) + u.segment<3>(3 * i)).cast<float>().eval();
      positions[i] = Abc::V3f(x[0], x[1], x[2]);
    }
    Abc::OPolyMeshSchema::Sample sample;
    sample.setPositions(Abc::P3fArraySample(positions));
    if (mesh.getSchema().getNumSamples() == 0) {
      sample.setFaceIndices(Abc::Int32ArraySample(indices));
      sample.setFaceCounts(Abc::Int32ArraySample(counts));
    }
    mesh.getSchema().set(sample);
  };
  if (steps.front() == 1)
    append();
  for (int step : steps) {
    const auto report = Checkpoint::loadFrame(output / Checkpoint::frameName(step), identity, u, normalize);
    if (report.at("step") != step)
      throw std::runtime_error("Checkpoint number differs from its directory.");
    append();
  }
}
}

int pgo::Checkpoint::exportShellABC(int argc, char **argv, const std::string &filename,
  MakeIdentity makeIdentity, NormalizeCase normalize)
{
  if (argc != 2) {
    std::cerr << "Usage: " << fs::path(argv[0]).filename().string() << " config.json\n";
    return 2;
  }
  try {
    const ConfigFileJSON config(argv[1]);
    const auto threadLimit = pgo::limitTbbThreads(pgo::configuredTbbThreads(config));
    const fs::path output = config.getResolvedPath("output", 1);
    const auto steps = acceptedSteps(output);
    const auto destination = output / filename;
    const auto staging = output / (".export-" + filename);
    if (!fs::create_directory(staging))
      throw std::runtime_error("Export staging directory already exists: " + staging.string());
    try {
      writeAnimation(staging / filename, config, output, steps, makeIdentity(config), normalize);
      fs::rename(staging / filename, destination);
    }
    catch (...) {
      fs::remove_all(staging);
      throw;
    }
    fs::remove(staging);
    std::cout << destination << " (" << steps.size() + (steps.front() == 1) << " samples)\n";
    return 0;
  }
  catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
