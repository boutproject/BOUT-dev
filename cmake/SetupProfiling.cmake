option(USE_NVTX "Enable NVTX host profiling ranges" OFF)
option(USE_ROCTX "Enable ROCTX host profiling ranges" OFF)

if(USE_NVTX AND USE_ROCTX)
  message(FATAL_ERROR "Enable only one of USE_NVTX and USE_ROCTX")
endif()

if(USE_NVTX)
  find_package(NVTX3 REQUIRED)
  target_compile_definitions(bout++ PUBLIC USE_NVTX=1)
  target_link_libraries(bout++ PUBLIC NVTX3::NVTX3)
elseif(USE_ROCTX)
  find_package(rocprofiler-sdk-roctx REQUIRED CONFIG)
  target_compile_definitions(bout++ PUBLIC USE_ROCTX=1)
  target_link_libraries(
    bout++ PUBLIC rocprofiler-sdk-roctx::rocprofiler-sdk-roctx
  )
endif()
