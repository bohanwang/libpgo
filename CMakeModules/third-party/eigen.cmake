if(TARGET Eigen3::Eigen)
else()
  message(STATUS "Loading eigen...")

  set(BUILD_TESTING OFF CACHE BOOL "eigen build test" FORCE)
  set(BUILD_EXAMPLES OFF CACHE BOOL "eigen build examples" FORCE)
  set(EIGEN_BUILD_CMAKE_PACKAGE ON CACHE BOOL "eigen build cmake package" FORCE)

  include(FetchContent)
  FetchContent_Declare(
    Eigen3
    URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
    # GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    # GIT_TAG fb2fca90be39783f76ba05b521360afeeda265f2
    EXCLUDE_FROM_ALL
    DOWNLOAD_EXTRACT_TIMESTAMP ON
    FIND_PACKAGE_ARGS NAMES Eigen3
  )

  # Eigen 3.4 configures its optional BLAS target even when BUILD_TESTING is
  # off. On Windows, CheckLanguage can pick up an unrelated MinGW gfortran from
  # PATH and then fail to combine it with MSVC. libpgo does not use Eigen's
  # BLAS target, so suppress only that probe unless Fortran was set explicitly.
  if(WIN32 AND NOT DEFINED CMAKE_Fortran_COMPILER)
    set(CMAKE_Fortran_COMPILER NOTFOUND)
    set(_pgo_suppressed_eigen_fortran_probe TRUE)
  endif()

  FetchContent_MakeAvailable(Eigen3)

  if(_pgo_suppressed_eigen_fortran_probe)
    unset(CMAKE_Fortran_COMPILER)
    unset(_pgo_suppressed_eigen_fortran_probe)
  endif()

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
