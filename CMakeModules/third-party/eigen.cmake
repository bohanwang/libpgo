if(TARGET Eigen3::Eigen)
else()
  message(STATUS "Loading eigen...")

  set(BUILD_EXAMPLES OFF CACHE BOOL "eigen build examples" FORCE)
  set(EIGEN_BUILD_CMAKE_PACKAGE ON CACHE BOOL "eigen build cmake package" FORCE)

  # Eigen registers its build tree in the user package registry
  # (~/.cmake/packages) by default. Other projects' configures then pick that
  # tree up, together with the interface settings libpgo adds below (MKL), and
  # break when it changes or disappears. Neither export to nor search the
  # registry; an installed Eigen is still used when it is new enough.
  set(CMAKE_EXPORT_PACKAGE_REGISTRY OFF)
  set(CMAKE_EXPORT_NO_PACKAGE_REGISTRY ON)

  include(FetchContent)
  FetchContent_Declare(
    Eigen3
    URL https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
    URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
    EXCLUDE_FROM_ALL
    DOWNLOAD_EXTRACT_TIMESTAMP ON
    FIND_PACKAGE_ARGS 5.0.1 NAMES Eigen3 NO_CMAKE_PACKAGE_REGISTRY
  )

  # Report the release version; otherwise Eigen appends "-dev" and the
  # revision of the enclosing (libpgo) git repository.
  set(EIGEN_PRERELEASE_VERSION "")
  set(EIGEN_BUILD_VERSION "")

  # As a subproject, Eigen 5 builds none of its tests, BLAS or LAPACK, so it
  # no longer probes for a Fortran compiler. It does declare BUILD_TESTING with
  # cmake_dependent_option(), which rewrites the cache entry from the normal
  # variable (OFF while dependencies configure); keep the user's setting.
  set(_pgo_build_testing_cache "$CACHE{BUILD_TESTING}")
  FetchContent_MakeAvailable(Eigen3)
  if(DEFINED CACHE{BUILD_TESTING})
    set_property(CACHE BUILD_TESTING PROPERTY TYPE BOOL)
    set_property(CACHE BUILD_TESTING PROPERTY VALUE "${_pgo_build_testing_cache}")
  endif()
  unset(_pgo_build_testing_cache)

  message(STATUS "Done.")
endif()

get_property(aliased_target TARGET Eigen3::Eigen PROPERTY ALIASED_TARGET)
if("${aliased_target}" STREQUAL "")
  set(REAL_TGT Eigen3::Eigen)
else()
  set(REAL_TGT ${aliased_target})
endif()

if(TARGET MKL::MKL)
  target_link_libraries(${REAL_TGT} INTERFACE MKL::MKL)
  target_compile_definitions(${REAL_TGT} INTERFACE EIGEN_DONT_PARALLELIZE)
  target_compile_definitions(${REAL_TGT} INTERFACE EIGEN_USE_MKL_ALL)
  target_compile_definitions(${REAL_TGT} INTERFACE EIGEN_MKL_NO_DIRECT_CALL)
endif()

target_compile_definitions(${REAL_TGT} INTERFACE EIGEN_MAX_ALIGN_BYTES=32)

# Eigen's memory layout depends on the instruction set a file is compiled for:
# the alignment of fixed-size types (and so the size of any struct holding one)
# and of heap allocations follows EIGEN_IDEAL_MAX_ALIGN_BYTES. libpgo is built
# for the host CPU (see compilation_flag), so every file that uses Eigen must
# be too, including tests and dependencies such as Ceres. Otherwise objects
# pass between files that disagree on their layout; with Eigen 5, sparse
# matrices then abort in realloc. Attach the architecture flags to Eigen.
add_flag_poxis(${REAL_TGT} INTERFACE -march=native)

if(HAVE_AVX512_EXTENSIONS)
  add_flag(${REAL_TGT} MSVC All INTERFACE /arch:AVX512)
elseif(HAVE_AVX2_EXTENSIONS)
  add_flag(${REAL_TGT} MSVC All INTERFACE /arch:AVX2)
elseif(HAVE_AVX_EXTENSIONS)
  add_flag(${REAL_TGT} MSVC All INTERFACE /arch:AVX)
endif()
