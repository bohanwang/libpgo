#include <gtest/gtest.h>

#include "EigenSupport.h"

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#if defined(__linux__)
#  include <dirent.h>
#endif

#if defined(PGO_HAS_MKL)
#  include <mkl.h>
#endif

namespace ES = pgo::EigenSupport;

namespace
{
namespace fs = std::filesystem;

class ScopedTempDir
{
public:
  ScopedTempDir()
  {
    const auto uniqueSuffix = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    dir = fs::temp_directory_path() / ("libpgo-eigen-support-gtest-" + uniqueSuffix);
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

ES::SpMatD tridiagonal(int n)
{
  std::vector<ES::TripletD> entries;
  for (int i = 0; i < n; i++) {
    entries.emplace_back(i, i, 2.0);
    if (i + 1 < n) {
      entries.emplace_back(i, i + 1, -1.0);
      entries.emplace_back(i + 1, i, -1.0);
    }
  }
  ES::SpMatD A(n, n);
  A.setFromTriplets(entries.begin(), entries.end());
  return A;
}

#if defined(__linux__)
int countOpenFileDescriptors()
{
  int count = 0;
  DIR *dir = opendir("/proc/self/fd");
  if (dir == nullptr)
    return -1;
  while (readdir(dir) != nullptr)
    count++;
  closedir(dir);
  return count;
}
#endif
}  // namespace

TEST(EigenSupportGTest, SparseMatrixRoundTripsThroughAFile)
{
  ScopedTempDir tempDir;
  const std::string path = (tempDir.path() / "A.spm").string();

  ES::SpMatD A = tridiagonal(50);
  ASSERT_EQ(ES::saveSparseMatrix(path.c_str(), A), 0);

  ES::SpMatD B;
  ASSERT_EQ(ES::loadSparseMatrix(path.c_str(), B), 0);
  EXPECT_EQ(B.rows(), A.rows());
  EXPECT_EQ(B.cols(), A.cols());
  EXPECT_EQ((B - A).norm(), 0.0);
}

#if defined(__linux__)
TEST(EigenSupportGTest, SparseMatrixIOErrorsCloseTheFile)
{
  ScopedTempDir tempDir;
  const std::string truncated = (tempDir.path() / "truncated.spm").string();

  // a valid header announcing entries that are not there
  {
    FILE *out = fopen(truncated.c_str(), "wb");
    ASSERT_NE(out, nullptr);
    const ES::IDX header[3] = { 4, 4, 5 };
    fwrite(header, sizeof(ES::IDX), 3, out);
    fclose(out);
  }

  const int before = countOpenFileDescriptors();
  ASSERT_GT(before, 0);
  for (int i = 0; i < 5; i++) {
    ES::SpMatD A;
    EXPECT_NE(ES::loadSparseMatrix(truncated.c_str(), A), 0);
  }
  EXPECT_EQ(countOpenFileDescriptors(), before);

  if (fs::exists("/dev/full")) {
    // a write error, whether reported by fwrite (large matrix) or only when
    // the buffer is flushed by fclose (small matrix), is an error
    for (int n : { 3, 5000 }) {
      SCOPED_TRACE(n);
      EXPECT_NE(ES::saveSparseMatrix("/dev/full", tridiagonal(n)), 0);
    }
    EXPECT_EQ(countOpenFileDescriptors(), before);
  }
}
#endif

#if defined(PGO_HAS_MKL)
TEST(EigenSupportGTest, SymbolicMultiplicationReleasesItsMKLHandles)
{
  ES::SpMatD A = tridiagonal(20000);

  auto multiply = [&](int transpose) {
    ES::SpMatD C;
    ES::SymbolicMmData *data = nullptr;
    ES::symbolicMm(A, A, C, &data, transpose);
    ASSERT_NE(data, nullptr);
    ES::destroySymbolicMmData(data);
  };

  multiply(0);
  multiply(1);

  int buffersBefore = 0;
  const long long bytesBefore = mkl_mem_stat(&buffersBefore);
  for (int i = 0; i < 20; i++) {
    multiply(0);
    multiply(1);
  }
  int buffersAfter = 0;
  const long long bytesAfter = mkl_mem_stat(&buffersAfter);

  // each call used to keep about 1.4 MB of MKL memory for the three handles
  EXPECT_LT(bytesAfter - bytesBefore, 1000000ll);
  EXPECT_LE(buffersAfter - buffersBefore, 5);
}
#endif
