#include <gtest/gtest.h>

#include "animationLoader.h"
#include "EigenSupport.h"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

namespace
{
namespace fs = std::filesystem;

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto uniqueSuffix = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    dir = fs::temp_directory_path() / ("libpgo-animation-loader-gtest-" + uniqueSuffix);
    fs::create_directories(dir);
  }

  ~ScopedTempDir()
  {
    std::error_code ec;
    fs::remove_all(dir, ec);
  }

  const fs::path &path() const { return dir; }

private:
  fs::path dir;
};

void writeTextFile(const fs::path &path, const std::string &contents)
{
  fs::create_directories(path.parent_path());
  std::ofstream out(path);
  ASSERT_TRUE(out.is_open());
  out << contents;
}
}  // namespace

TEST(AnimationLoaderGTest, LoadsConfigRelativeDrivingMeshAndSequence)
{
  ScopedTempDir tempDir;
  const fs::path configPath = tempDir.path() / "anim" / "anim.json";
  const fs::path meshPath = configPath.parent_path() / "mesh.obj";
  const fs::path frame0Path = configPath.parent_path() / "frames" / "frame0000.obj";
  const fs::path frame1Path = configPath.parent_path() / "frames" / "frame0001.obj";

  writeTextFile(meshPath, "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n");
  writeTextFile(frame0Path, "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n");
  writeTextFile(frame1Path, "v 0 0 0\nv 1.2 0 0\nv 0 1 0\nf 1 2 3\n");
  writeTextFile(configPath, R"({
  "save-cache": 0,
  "meshes": [
    {
      "name": "tri",
      "driving-mesh": "mesh.obj",
      "sequence": "frames/frame{:04d}.obj",
      "sequence-type": "objmesh",
      "sequence-range": [0, 2]
    }
  ]
})");

  pgo::AnimationIO::AnimationLoader loader;
  EXPECT_EQ(loader.load(configPath.string().c_str()), 0);
}

namespace
{
namespace ES = pgo::EigenSupport;

const char *kTriangle = "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n";

void writeTriangleSequence(const fs::path &dir, int numFrames, const std::vector<int> &skip = {})
{
  writeTextFile(dir / "mesh.obj", kTriangle);
  for (int i = 0; i < numFrames; ++i) {
    if (std::find(skip.begin(), skip.end(), i) != skip.end())
      continue;
    const double dx = 0.1 * i;
    writeTextFile(dir / "frames" / ("frame000" + std::to_string(i) + ".obj"),
      "v 0 0 0\nv " + std::to_string(1.0 + dx) + " 0 0\nv 0 1 0\nf 1 2 3\n");
  }
}

std::string triangleConfig(int numFrames, const std::string &extra = "", const std::string &sequenceType = "objmesh",
  const std::string &sequence = "frames/frame{:04d}.obj")
{
  return "{\n  \"save-cache\": 0,\n  \"meshes\": [ { \"name\": \"tri\", \"driving-mesh\": \"mesh.obj\", \"sequence\": \"" + sequence +
    "\", \"sequence-type\": \"" + sequenceType + "\", \"sequence-range\": [0, " + std::to_string(numFrames) + "]" + extra + " } ]\n}\n";
}
}  // namespace

TEST(AnimationLoaderGTest, MissingOrEmptyFrameSequencesFailInsteadOfShiftingTime)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";

  // frame 1 of 3 missing: previously frames 2.. were silently written one sample early
  writeTriangleSequence(dir, 3, { 1 });
  writeTextFile(configPath, triangleConfig(3));
  pgo::AnimationIO::AnimationLoader missing;
  EXPECT_NE(missing.load(configPath.string().c_str()), 0);

  // nothing loads at all: previously indexed disp[0] on an empty vector
  writeTextFile(configPath, triangleConfig(3, "", "objmesh", "frames/nope{:04d}.obj"));
  pgo::AnimationIO::AnimationLoader none;
  EXPECT_NE(none.load(configPath.string().c_str()), 0);

  // complete sequence loads, with one column per frame in order
  writeTriangleSequence(dir, 3);
  writeTextFile(configPath, triangleConfig(3));
  pgo::AnimationIO::AnimationLoader ok;
  ASSERT_EQ(ok.load(configPath.string().c_str()), 0);
  ASSERT_EQ(ok.sequences().size(), 1u);
  const ES::MXd &u = ok.sequences()[0].drivingDisplacements;
  ASSERT_EQ(u.rows(), 9);
  ASSERT_EQ(u.cols(), 3);
  EXPECT_NEAR(u(3, 1), 0.1, 1e-12);
  EXPECT_NEAR(u(3, 2), 0.2, 1e-12);
  EXPECT_EQ(ok.saveABC(dir.string().c_str()), 0);
  EXPECT_GT(fs::file_size(dir / "tri.abc"), 0u);
}

TEST(AnimationLoaderGTest, DisplayMeshIsLoadedAndEmbeddedIntoTheDrivingMesh)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTriangleSequence(dir, 2);
  // a smaller triangle whose first vertex is the midpoint of the driving edge 0-1
  writeTextFile(dir / "skin.obj", "v 0.5 0 0\nv 0.25 0.25 0\nv 0.1 0.1 0\nf 1 2 3\n");
  writeTextFile(configPath, triangleConfig(2, ", \"display-mesh\": \"skin.obj\""));

  pgo::AnimationIO::AnimationLoader loader;
  ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
  ASSERT_EQ(loader.sequences().size(), 1u);
  const auto &seq = loader.sequences()[0];
  EXPECT_EQ(seq.displayMeshV.size(), 9);
  EXPECT_EQ(seq.displayMeshF.size(), 1u);
  ASSERT_EQ(seq.displayDisplacements.rows(), 9);
  ASSERT_EQ(seq.displayDisplacements.cols(), 2);
  // vertex 1 of the driving mesh moves by 0.1 in frame 1, so its edge midpoint moves by 0.05
  EXPECT_NEAR(seq.displayDisplacements(0, 1), 0.05, 1e-9);
  EXPECT_NEAR(seq.displayDisplacements(1, 1), 0.0, 1e-9);
  EXPECT_EQ(loader.saveABC(dir.string().c_str()), 0);
  EXPECT_GT(fs::file_size(dir / "tri.abc"), 0u);

  // a display mesh that cannot be loaded is an error, not an empty archive
  writeTextFile(configPath, triangleConfig(2, ", \"display-mesh\": \"missing.obj\""));
  pgo::AnimationIO::AnimationLoader missing;
  EXPECT_NE(missing.load(configPath.string().c_str()), 0);
}

TEST(AnimationLoaderGTest, DisplacementCacheIsWrittenReusedAndValidated)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  const fs::path cachePath = dir / "tri-uAll.u";
  writeTriangleSequence(dir, 3);
  std::string config = triangleConfig(3);
  config.replace(config.find("\"save-cache\": 0"), 15, "\"save-cache\": 1");
  writeTextFile(configPath, config);

  pgo::AnimationIO::AnimationLoader first;
  ASSERT_EQ(first.load(configPath.string().c_str()), 0);
  ASSERT_TRUE(fs::exists(cachePath));
  const ES::MXd fromFrames = first.sequences()[0].drivingDisplacements;

  // remove the frames: the second load must come from the cache with identical data
  fs::remove_all(dir / "frames");
  pgo::AnimationIO::AnimationLoader second;
  ASSERT_EQ(second.load(configPath.string().c_str()), 0);
  const ES::MXd &fromCache = second.sequences()[0].drivingDisplacements;
  ASSERT_EQ(fromCache.rows(), fromFrames.rows());
  ASSERT_EQ(fromCache.cols(), fromFrames.cols());
  EXPECT_EQ((fromCache - fromFrames).norm(), 0.0);
  EXPECT_EQ(second.saveABC(dir.string().c_str()), 0);

  // a cache of the wrong size is rejected instead of producing an empty archive
  ES::MXd wrong = ES::MXd::Zero(9, 2);
  ASSERT_EQ(ES::writeMatrix(cachePath.string().c_str(), wrong), 0);
  pgo::AnimationIO::AnimationLoader stale;
  EXPECT_NE(stale.load(configPath.string().c_str()), 0);
}

TEST(AnimationLoaderGTest, DisplacementCacheIsOffByDefault)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTriangleSequence(dir, 3);
  std::string config = triangleConfig(3);
  const std::string cacheKey = "  \"save-cache\": 0,\n";
  config.replace(config.find(cacheKey), cacheKey.size(), "");
  ASSERT_EQ(config.find("save-cache"), std::string::npos);
  writeTextFile(configPath, config);

  pgo::AnimationIO::AnimationLoader loader;
  ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
  EXPECT_FALSE(fs::exists(dir / "tri-uAll.u"));
}

TEST(AnimationLoaderGTest, DisplacementCacheIsRebuiltWhenTheSequenceChanges)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  const fs::path cachePath = dir / "tri-uAll.u";
  writeTriangleSequence(dir, 3);
  std::string config = triangleConfig(3);
  config.replace(config.find("\"save-cache\": 0"), 15, "\"save-cache\": 1");
  writeTextFile(configPath, config);

  pgo::AnimationIO::AnimationLoader first;
  ASSERT_EQ(first.load(configPath.string().c_str()), 0);
  ASSERT_TRUE(fs::exists(cachePath));
  EXPECT_NEAR(first.sequences()[0].drivingDisplacements(3, 2), 0.2, 1e-12);

  // re-export frame 2 with a different motion; the cache is now older than it
  const fs::path frame2 = dir / "frames" / "frame0002.obj";
  writeTextFile(frame2, "v 0 0 0\nv 1.5 0 0\nv 0 1 0\nf 1 2 3\n");
  fs::last_write_time(frame2, fs::last_write_time(cachePath) + std::chrono::seconds(1));

  pgo::AnimationIO::AnimationLoader second;
  ASSERT_EQ(second.load(configPath.string().c_str()), 0);
  EXPECT_NEAR(second.sequences()[0].drivingDisplacements(3, 2), 0.5, 1e-12);

  // a corrupt cache is rebuilt from the frames instead of aborting the load
  writeTextFile(cachePath, "not a matrix");
  fs::last_write_time(cachePath, fs::last_write_time(frame2) + std::chrono::seconds(1));
  pgo::AnimationIO::AnimationLoader third;
  ASSERT_EQ(third.load(configPath.string().c_str()), 0);
  EXPECT_NEAR(third.sequences()[0].drivingDisplacements(3, 2), 0.5, 1e-12);
}

TEST(AnimationLoaderGTest, DisplacementFileSequencesLoadAndUnknownTypesFail)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTextFile(dir / "mesh.obj", kTriangle);
  fs::create_directories(dir / "u");

  ES::MXd uAll = ES::MXd::Zero(9, 3);
  for (int i = 0; i < 3; ++i) {
    uAll(3, i) = 0.1 * i;
    ES::MXd frame = uAll.col(i);
    ASSERT_EQ(ES::writeMatrix((dir / "u" / ("u000" + std::to_string(i) + ".u")).string().c_str(), frame), 0);
  }
  ASSERT_EQ(ES::writeMatrix((dir / "uall.u").string().c_str(), uAll), 0);

  writeTextFile(configPath, triangleConfig(3, "", "u", "u/u{:04d}.u"));
  pgo::AnimationIO::AnimationLoader perFrame;
  ASSERT_EQ(perFrame.load(configPath.string().c_str()), 0);
  EXPECT_EQ((perFrame.sequences()[0].drivingDisplacements - uAll).norm(), 0.0);

  writeTextFile(configPath, triangleConfig(3, "", "uall", "uall.u"));
  pgo::AnimationIO::AnimationLoader all;
  ASSERT_EQ(all.load(configPath.string().c_str()), 0);
  EXPECT_EQ((all.sequences()[0].drivingDisplacements - uAll).norm(), 0.0);
  EXPECT_EQ(all.saveABC(dir.string().c_str()), 0);

  writeTextFile(configPath, triangleConfig(3, "", "objMesh"));
  pgo::AnimationIO::AnimationLoader unknown;
  EXPECT_NE(unknown.load(configPath.string().c_str()), 0);
}

namespace
{
// Every scaled vertex position the archive would contain for frame i:
// display rest pose plus display displacement.
ES::VXd displayedPositions(const pgo::AnimationIO::AnimationSequence &seq, int frame)
{
  return seq.displayMeshV + seq.displayDisplacements.col(frame);
}

std::string withSaveCache(std::string config)
{
  config.replace(config.find("\"save-cache\": 0"), 15, "\"save-cache\": 1");
  return config;
}
}  // namespace

TEST(AnimationLoaderGTest, ObjMeshFramesAreScaledLikeTheRestPose)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  // frame 0 equals the rest pose; frame 1 moves vertex 1 by 0.1 along x
  writeTriangleSequence(dir, 2);
  writeTextFile(configPath, triangleConfig(2, ", \"scale\": \"1,2,1\""));

  pgo::AnimationIO::AnimationLoader loader;
  ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
  const auto &seq = loader.sequences()[0];
  ASSERT_EQ(seq.drivingDisplacements.rows(), 9);
  ASSERT_EQ(seq.drivingDisplacements.cols(), 2);

  // a frame identical to the rest pose has zero displacement (was frame - 2 rest)
  EXPECT_EQ(seq.drivingDisplacements.col(0).norm(), 0.0);
  // displacements are in the same (scaled) units as the scaled rest pose
  EXPECT_NEAR(seq.drivingDisplacements(3, 1), 0.2, 1e-12);
  EXPECT_NEAR(seq.drivingDisplacements.col(1).norm(), 0.2, 1e-12);

  // so the written frames are the input frames, scaled
  const ES::VXd frame1 = displayedPositions(seq, 1);
  const double expected[9] = { 0, 0, 0, 2.2, 0, 0, 0, 2, 0 };
  for (int i = 0; i < 9; i++)
    EXPECT_NEAR(frame1[i], expected[i], 1e-12) << i;
  EXPECT_EQ(loader.saveABC(dir.string().c_str()), 0);
}

TEST(AnimationLoaderGTest, DisplacementFilesAreScaledByTheDisplacementFactorOnly)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTextFile(dir / "mesh.obj", kTriangle);
  fs::create_directories(dir / "u");

  ES::MXd uAll = ES::MXd::Zero(9, 2);
  uAll(3, 1) = 0.1;
  uAll(7, 1) = -0.05;
  for (int i = 0; i < 2; ++i) {
    ES::MXd frame = uAll.col(i);
    ASSERT_EQ(ES::writeMatrix((dir / "u" / ("u000" + std::to_string(i) + ".u")).string().c_str(), frame), 0);
  }
  ASSERT_EQ(ES::writeMatrix((dir / "uall.u").string().c_str(), uAll), 0);

  const std::vector<std::pair<std::string, std::string>> fileSequences{ { "u", "u/u{:04d}.u" }, { "uall", "uall.u" } };

  // u/uall files are multiplied by the displacement scale (3) only; the
  // embedding scale (2) does not touch them
  for (const auto &[type, sequence] : fileSequences) {
    SCOPED_TRACE(type);
    writeTextFile(configPath, triangleConfig(2, ", \"scale\": \"1,2,3\"", type, sequence));
    pgo::AnimationIO::AnimationLoader loader;
    ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
    EXPECT_LT((loader.sequences()[0].drivingDisplacements - uAll * 3.0).norm(), 1e-12);
  }

  // files in the driving mesh file's units need displacement = embedding to
  // give the same motion as an objmesh sequence with embedding scale 2
  const ES::MXd expected = uAll * 2.0;
  for (const auto &[type, sequence] : fileSequences) {
    SCOPED_TRACE(type);
    writeTextFile(configPath, triangleConfig(2, ", \"scale\": \"1,2,2\"", type, sequence));
    pgo::AnimationIO::AnimationLoader loader;
    ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
    EXPECT_LT((loader.sequences()[0].drivingDisplacements - expected).norm(), 1e-12);
  }
  writeTextFile(dir / "frames" / "frame0000.obj", kTriangle);
  writeTextFile(dir / "frames" / "frame0001.obj", "v 0 0 0\nv 1.1 0 0\nv 0 0.95 0\nf 1 2 3\n");
  writeTextFile(configPath, triangleConfig(2, ", \"scale\": \"1,2,1\""));
  pgo::AnimationIO::AnimationLoader objLoader;
  ASSERT_EQ(objLoader.load(configPath.string().c_str()), 0);
  EXPECT_LT((objLoader.sequences()[0].drivingDisplacements - expected).norm(), 1e-12);
}

TEST(AnimationLoaderGTest, ScaledDisplayMeshFollowsTheScaledDrivingMesh)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTriangleSequence(dir, 2);
  // the display mesh is the driving triangle itself, scaled the same way
  writeTextFile(dir / "skin.obj", kTriangle);
  writeTextFile(configPath, triangleConfig(2, ", \"display-mesh\": \"skin.obj\", \"scale\": \"2,2,1\""));

  pgo::AnimationIO::AnimationLoader loader;
  ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
  const auto &seq = loader.sequences()[0];
  ASSERT_EQ(seq.displayDisplacements.rows(), 9);
  EXPECT_LT(seq.displayDisplacements.col(0).norm(), 1e-9);
  const ES::VXd frame1 = displayedPositions(seq, 1);
  const double expected[9] = { 0, 0, 0, 2.2, 0, 0, 0, 2, 0 };
  for (int i = 0; i < 9; i++)
    EXPECT_NEAR(frame1[i], expected[i], 1e-9) << i;
}

TEST(AnimationLoaderGTest, DisplacementCacheHoldsUnscaledSequenceDisplacements)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  const fs::path cachePath = dir / "tri-uAll.u";
  writeTriangleSequence(dir, 3);
  writeTextFile(configPath, withSaveCache(triangleConfig(3, ", \"scale\": \"1,2,3\"")));

  pgo::AnimationIO::AnimationLoader first;
  ASSERT_EQ(first.load(configPath.string().c_str()), 0);
  const ES::MXd fromFrames = first.sequences()[0].drivingDisplacements;
  EXPECT_NEAR(fromFrames(3, 2), 0.2 * 6.0, 1e-12);

  // the cache stores the displacements as read from the sequence, before scaling
  ASSERT_TRUE(fs::exists(cachePath));
  ES::MXd cached;
  ASSERT_EQ(ES::readMatrix(cachePath.string().c_str(), cached), 0);
  ASSERT_EQ(cached.rows(), 9);
  ASSERT_EQ(cached.cols(), 3);
  EXPECT_NEAR(cached(3, 2), 0.2, 1e-12);
  EXPECT_EQ(cached.col(0).norm(), 0.0);

  // reloading from the cache gives the same scaled displacements
  fs::remove_all(dir / "frames");
  pgo::AnimationIO::AnimationLoader second;
  ASSERT_EQ(second.load(configPath.string().c_str()), 0);
  EXPECT_EQ((second.sequences()[0].drivingDisplacements - fromFrames).norm(), 0.0);

  // and the cache does not depend on the scale: a different scale applied to
  // a still-current cache rescales the same sequence data
  writeTextFile(configPath, withSaveCache(triangleConfig(3, ", \"scale\": \"1,1,1\"")));
  fs::last_write_time(configPath, fs::last_write_time(cachePath) - std::chrono::seconds(10));
  pgo::AnimationIO::AnimationLoader unscaled;
  ASSERT_EQ(unscaled.load(configPath.string().c_str()), 0);
  EXPECT_LT((unscaled.sequences()[0].drivingDisplacements - cached).norm(), 1e-12);
}

TEST(AnimationLoaderGTest, DisplacementFileCacheIsScaledByTheDisplacementFactorOnly)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  const fs::path cachePath = dir / "tri-uAll.u";
  writeTextFile(dir / "mesh.obj", kTriangle);
  ES::MXd uAll = ES::MXd::Zero(9, 3);
  uAll(3, 1) = 0.1;
  uAll(3, 2) = 0.2;
  uAll(7, 2) = -0.05;
  ASSERT_EQ(ES::writeMatrix((dir / "uall.u").string().c_str(), uAll), 0);
  writeTextFile(configPath, withSaveCache(triangleConfig(3, ", \"scale\": \"1,2,3\"", "uall", "uall.u")));

  pgo::AnimationIO::AnimationLoader first;
  ASSERT_EQ(first.load(configPath.string().c_str()), 0);
  EXPECT_LT((first.sequences()[0].drivingDisplacements - uAll * 3.0).norm(), 1e-12);

  // the cache holds the file contents, before the displacement scale
  ES::MXd cached;
  ASSERT_EQ(ES::readMatrix(cachePath.string().c_str(), cached), 0);
  ASSERT_EQ(cached.rows(), 9);
  ASSERT_EQ(cached.cols(), 3);
  EXPECT_LT((cached - uAll).norm(), 1e-12);

  // reusing it gives the same displacements as reading the file
  fs::remove(dir / "uall.u");
  pgo::AnimationIO::AnimationLoader second;
  ASSERT_EQ(second.load(configPath.string().c_str()), 0);
  EXPECT_LT((second.sequences()[0].drivingDisplacements - uAll * 3.0).norm(), 1e-12);
}

TEST(AnimationLoaderGTest, MalformedScaleStringsAreRejected)
{
  ScopedTempDir tempDir;
  const fs::path dir = tempDir.path() / "anim";
  const fs::path configPath = dir / "anim.json";
  writeTriangleSequence(dir, 2);

  // three comma-separated numbers load; spaces around them are fine
  for (const char *scale : { "1,2,1", " 1, 2 ,1 ", "1e0,2.0,1" }) {
    SCOPED_TRACE(scale);
    writeTextFile(configPath, triangleConfig(2, std::string(", \"scale\": \"") + scale + "\""));
    pgo::AnimationIO::AnimationLoader loader;
    ASSERT_EQ(loader.load(configPath.string().c_str()), 0);
    EXPECT_NEAR(loader.sequences()[0].drivingDisplacements(3, 1), 0.2, 1e-12);
  }

  // anything else is an error; it used to log "ret == 3 failed" and load
  // with whatever factors had been parsed (the rest left at 1)
  for (const char *scale : { "2", "1,2", "1;2;1", "a,b,c", "1,2,1,4", "1,2,1x", "nan,1,1", "1,inf,1" }) {
    SCOPED_TRACE(scale);
    writeTextFile(configPath, triangleConfig(2, std::string(", \"scale\": \"") + scale + "\""));
    pgo::AnimationIO::AnimationLoader loader;
    EXPECT_NE(loader.load(configPath.string().c_str()), 0);
  }
}
