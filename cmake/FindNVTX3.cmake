# NVTX 3 provides its C API through headers and the platform dynamic loader.
find_path(
  NVTX3_INCLUDE_DIR nvtx3/nvToolsExt.h
  HINTS ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES} ${CUDAToolkit_INCLUDE_DIRS}
        ENV CUDA_HOME ENV CUDA_PATH
  PATH_SUFFIXES include
)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(NVTX3 REQUIRED_VARS NVTX3_INCLUDE_DIR)
mark_as_advanced(NVTX3_INCLUDE_DIR)

if(NVTX3_FOUND AND NOT TARGET NVTX3::NVTX3)
  add_library(NVTX3::NVTX3 INTERFACE IMPORTED)
  target_include_directories(
    NVTX3::NVTX3 SYSTEM INTERFACE "${NVTX3_INCLUDE_DIR}"
  )
  target_link_libraries(NVTX3::NVTX3 INTERFACE ${CMAKE_DL_LIBS})
endif()
