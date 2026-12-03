if(TARGET MKL::MKL)
  return()
endif()

if(PGO_USE_MKL)
  message(STATUS "Searching for MKL")

  set(MKL_THREADING tbb_thread)
  set(MKL_INTERFACE lp64)

  if(PGO_MKL_LINK_DYNAMIC)
    set(MKL_LINK dynamic)
  else()
    set(MKL_LINK static)
  endif()

  # Honor an MKL_DIR given on the command line or in the cache; the conda and
  # oneAPI defaults below are only fallbacks. (Setting a normal variable here
  # would hide a user-provided cache value.)
  if(MKL_DIR)
    message(STATUS "Using MKL_DIR: ${MKL_DIR}")
  elseif(PGO_CHECK_CONDA AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
      set(CANDIDATE_PATH "$ENV{CONDA_PREFIX}/lib/cmake/mkl")
      message(STATUS "MKL_CMAKE:${CANDIDATE_PATH}")

      if(EXISTS ${CANDIDATE_PATH})
        set(MKL_DIR ${CANDIDATE_PATH})
      endif()
    elseif(WIN32)
      set(CANDIDATE_PATH "$ENV{CONDA_PREFIX}/Library/lib/cmake/mkl")

      if(EXISTS ${CANDIDATE_PATH})
        set(MKL_DIR ${CANDIDATE_PATH})
      endif()
    endif()
  else()
    message(STATUS "MKL Not using conda")
    # Prefer the oneMKL that MKLROOT selects (oneAPI's setvars/vars scripts set
    # it): MKLConfig refuses a package whose version differs from MKLROOT's, so
    # defaulting to "latest" fails whenever another version was sourced.
    set(_pgo_mklroot "")
    if(DEFINED ENV{MKLROOT})
      file(TO_CMAKE_PATH "$ENV{MKLROOT}" _pgo_mklroot)
    endif()

    if(_pgo_mklroot AND EXISTS "${_pgo_mklroot}/lib/cmake/mkl")
      set(MKL_DIR "${_pgo_mklroot}/lib/cmake/mkl")
    elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
      if(EXISTS /opt/intel/oneapi/mkl/latest/lib/cmake/mkl)
        set(MKL_DIR /opt/intel/oneapi/mkl/latest/lib/cmake/mkl)
      endif()
    elseif(WIN32)
      if(EXISTS "C:/Program Files (x86)/Intel/oneAPI/mkl/latest/lib/cmake/mkl")
        set(MKL_DIR "C:/Program Files (x86)/Intel/oneAPI/mkl/latest/lib/cmake/mkl")
      endif()
    endif()
  endif()

  find_package(MKL CONFIG)

  if(TARGET MKL::MKL)
    set(HAS_MKL 1)
  else()
    set(HAS_MKL 0)
    message(FATAL_ERROR "Cannot find MKL")
  endif()
else()
  message(STATUS "Not using MKL")
  set(HAS_MKL 0)
endif()
