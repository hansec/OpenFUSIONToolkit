# FindCUDSS.cmake
#
# Finds the NVIDIA cuDSS library (version 1.0 or later) and the CUDA runtime
# for use with the Open FUSION Toolkit. Set `OFT_CUDSS_ROOT` to the folder
# containing cuDSS's "include" and "lib" folders. The CUDA toolkit is located
# from `CUDAToolkit_ROOT` or the `nvcc` on the current path, and must have the
# same major version as the cuDSS build (cuDSS is released for each separately).
#
# cuDSS loads cuBLAS and NVRTC from the CUDA toolkit at run time, so the
# toolkit's library folder must be on the library search path (eg.
# `LD_LIBRARY_PATH`) unless it is known to the system.
#
# This will define the following variables
#
#    CUDSS_FOUND
#    CUDSS_VERSION
#    CUDSS_INCLUDE_DIRS (cuDSS and CUDA runtime)
#    CUDSS_LIBRARIES (cuDSS and CUDA runtime)
#
# Author: Chris Hansen

find_package(CUDAToolkit QUIET)

find_path(CUDSS_INCLUDE_DIR
  NAMES cudss.h
  HINTS ${OFT_CUDSS_ROOT}
  PATH_SUFFIXES include
)

# Some packages install one folder per major version of CUDA
find_library(CUDSS_LIBRARY
  NAMES cudss
  HINTS ${OFT_CUDSS_ROOT}
  PATH_SUFFIXES lib lib64 lib/${CUDAToolkit_VERSION_MAJOR} libcudss/${CUDAToolkit_VERSION_MAJOR}
)

if(CUDSS_INCLUDE_DIR)
  file(STRINGS "${CUDSS_INCLUDE_DIR}/cudss.h" cudss_defines REGEX "#define[ \t]+CUDSS_(VERSION_)?(MAJOR|MINOR|PATCH)")
  foreach(part MAJOR MINOR PATCH)
    if(cudss_defines MATCHES "CUDSS_(VERSION_)?${part}[ \t]+([0-9]+)")
      set(cudss_${part} ${CMAKE_MATCH_2})
    endif()
  endforeach()
  if(DEFINED cudss_MAJOR AND DEFINED cudss_MINOR AND DEFINED cudss_PATCH)
    set(CUDSS_VERSION "${cudss_MAJOR}.${cudss_MINOR}.${cudss_PATCH}")
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(CUDSS
  REQUIRED_VARS
    CUDSS_LIBRARY
    CUDSS_INCLUDE_DIR
    CUDAToolkit_INCLUDE_DIRS
    CUDA_cudart_LIBRARY
  VERSION_VAR CUDSS_VERSION
)

if(CUDSS_FOUND)
  set(CUDSS_INCLUDE_DIRS ${CUDSS_INCLUDE_DIR} ${CUDAToolkit_INCLUDE_DIRS})
  set(CUDSS_LIBRARIES ${CUDSS_LIBRARY} ${CUDA_cudart_LIBRARY})
endif()
