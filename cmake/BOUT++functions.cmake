# Helper functions for building BOUT++ models

# Copy FILENAME from source directory to build directory
macro(bout_copy_file FILENAME)
  configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/${FILENAME}
    ${CMAKE_CURRENT_BINARY_DIR}/${FILENAME} COPYONLY
  )
endmacro()

# Handle the REQUIRES and CONFLICTS arguments for models, examples,
# and tests. Returns from those functions if REQUIRES are not met, or
# if CONFLICTS are true
macro(bout_handle_requires_conflicts TYPENAME TYPEVAR)
  set(multiValueArgs REQUIRES CONFLICTS)
  cmake_parse_arguments(BOUT_HANDLE_OPTIONS "" "" "${multiValueArgs}" ${ARGN})

  foreach(REQUIREMENT IN LISTS BOUT_HANDLE_OPTIONS_REQUIRES)
    if(NOT ${REQUIREMENT})
      message(
        STATUS
          "Not building ${TYPENAME} ${TYPEVAR}, requirement not met: ${REQUIREMENT}"
      )
      return()
    endif()
  endforeach()

  foreach(CONFLICT IN LISTS BOUT_HANDLE_OPTIONS_CONFLICTS)
    if(${CONFLICT})
      message(
        STATUS
          "Not building ${TYPENAME} ${TYPEVAR}, conflicts with: ${CONFLICT}"
      )
      return()
    endif()
  endforeach()
endmacro()

function(bout_target_enable_hip TARGET_NAME)
  if(BOUT_HAS_HIP)
    get_target_property(model_sources ${TARGET_NAME} SOURCES)
    list(FILTER model_sources INCLUDE REGEX ".*\\.(cxx|cpp|cc)$")
    if(model_sources)
      set_source_files_properties(${model_sources} PROPERTIES LANGUAGE HIP)
    endif()
    set_target_properties(
      ${TARGET_NAME}
      PROPERTIES HIP_STANDARD 20
                 HIP_STANDARD_REQUIRED ON
                 HIP_EXTENSIONS OFF
                 LINKER_LANGUAGE HIP
    )
  endif()
endfunction()

# Build a BOUT++ physics model
#
# This is basically just a simple wrapper around 'add_executable' and
# 'target_link_libraries'.
#
# Arguments:
# - MODEL: Name of the executable
# - SOURCES: List of source files to compile
# - REQUIRES: list of variables that must be true to build model
#   (note: use `CONFLICTS` to negate the variable, rather than `NOT
#   VARIABLE`)
# - CONFLICTS: list of variables that must be false to enable test
function(bout_add_model MODEL)
  set(multiValueArgs SOURCES REQUIRES CONFLICTS)
  cmake_parse_arguments(BOUT_MODEL_OPTIONS "" "" "${multiValueArgs}" ${ARGN})

  bout_handle_requires_conflicts(
    "model" MODEL
    REQUIRES ${BOUT_MODEL_OPTIONS_REQUIRES}
    CONFLICTS ${BOUT_MODEL_OPTIONS_CONFLICTS}
  )

  if(NOT BOUT_MODEL_OPTIONS_SOURCES)
    message(
      FATAL_ERROR "Required argument SOURCES missing from 'bout_add_model'"
    )
  endif()

  if("SOURCES" IN_LIST BOUT_MODEL_OPTIONS_KEYWORDS_MISSING_VALUES)
    message(FATAL_ERROR "SOURCES missing values from 'bout_add_model'")
  endif()

  add_executable(${MODEL} ${BOUT_MODEL_OPTIONS_SOURCES})
  bout_target_enable_hip(${MODEL})
  target_link_libraries(${MODEL} bout++::bout++)
  target_include_directories(
    ${MODEL} PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  )
endfunction()

# Build a BOUT++ example
#
# If called from a standalone project, just builds the example as a
# normal model. If called when building the BOUT++ library itself,
# also copy input files and optionally other files, like grid files,
# to the library build directory.
#
# Arguments:
# - EXAMPENAME: Name of the executable
# - SOURCES: List of source files to compile
# - DATA_DIRS: List of data directories to copy (default: 'data')
# - EXTRA_FILES: List of other files to copy
# - REQUIRES: list of variables that must be true to build example
#   (note: use `CONFLICTS` to negate the variable, rather than `NOT
#   VARIABLE`)
# - CONFLICTS: list of variables that must be false to enable test
function(bout_add_example EXAMPLENAME)
  set(multiValueArgs SOURCES REQUIRES CONFLICTS DATA_DIRS EXTRA_FILES)
  cmake_parse_arguments(BOUT_EXAMPLE_OPTIONS "" "" "${multiValueArgs}" ${ARGN})

  bout_handle_requires_conflicts(
    "example" ${EXAMPLENAME}
    REQUIRES ${BOUT_EXAMPLE_OPTIONS_REQUIRES}
    CONFLICTS ${BOUT_EXAMPLE_OPTIONS_CONFLICTS}
  )

  bout_add_model(${EXAMPLENAME} SOURCES ${BOUT_EXAMPLE_OPTIONS_SOURCES})

  # If this is a standalone project, we can stop here. Otherwise, we
  # need to copy the various input files to the build directory
  get_directory_property(HAS_PARENT PARENT_DIRECTORY)
  if(NOT HAS_PARENT)
    return()
  endif()

  # Copy the documentation if it exists
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/README.md)
    bout_copy_file(README.md)
  endif()

  # Copy the input file
  if(NOT BOUT_EXAMPLE_OPTIONS_DATA_DIRS)
    bout_copy_file(data/BOUT.inp)
  else()
    foreach(DATA_DIR IN LISTS BOUT_EXAMPLE_OPTIONS_DATA_DIRS)
      bout_copy_file(${DATA_DIR}/BOUT.inp)
    endforeach()
  endif()

  # Copy any other needed files
  if(BOUT_EXAMPLE_OPTIONS_EXTRA_FILES)
    foreach(FILE ${BOUT_EXAMPLE_OPTIONS_EXTRA_FILES})
      bout_copy_file("${FILE}")
    endforeach()
  endif()

  set_target_properties(${EXAMPLENAME} PROPERTIES FOLDER examples)

  add_dependencies(build-all-examples ${EXAMPLENAME})
endfunction()

# Add a new integrated or MMS test. By default, the executable is
# named like the first source, stripped of its file extension. If no
# sources are given, then you probably at least want to set
# USE_RUNTEST
#
# Required arguments:
#
# - BUILD_CHECK_TARGET: the specific build-check target that should
#   depend on this test
#
# - TESTNAME: name of the test
#
# Optional arguments:
#
# - SOURCES: list of source files
#
# - USE_RUNTEST: if given, the test uses a Python script as the test
#   command (`PYTHON_TEST_FILE` if given, otherwise `./runtest`),
#   otherwise it uses the executable
#
# - PYTHON_TEST_FILE: pytest file to run the test with. This is set
#   automatically by `bout_add_integrated_test` and `bout_add_mms_test`
#
# - USE_DATA_BOUT_INP: if given, copy `data/BOUT.inp`
#
# - EXTRA_FILES: any extra files that are required to run the test
#
# - REQUIRES: list of variables that must be true to enable test
#   (note: use `CONFLICTS` to negate the variable, rather than `NOT
#   VARIABLE`)
#
# - CONFLICTS: list of variables that must be false to enable test
#
# - EXECUTABLE_NAME: name of the executable, if different from the
#   first source name
#
# - EXTRA_DEPENDS: list of other targets that this test depends on
#
function(bout_add_integrated_or_mms_test BUILD_CHECK_TARGET TESTNAME)
  set(options USE_RUNTEST USE_DATA_BOUT_INP)
  set(oneValueArgs EXECUTABLE_NAME PROCESSORS DOWNLOAD DOWNLOAD_NAME
                   PYTHON_TEST_FILE
  )
  set(multiValueArgs SOURCES EXTRA_FILES REQUIRES CONFLICTS TESTARGS
                     EXTRA_DEPENDS
  )
  cmake_parse_arguments(
    BOUT_TEST_OPTIONS "${options}" "${oneValueArgs}" "${multiValueArgs}"
    ${ARGN}
  )

  bout_handle_requires_conflicts(
    "test" ${TESTNAME}
    REQUIRES ${BOUT_TEST_OPTIONS_REQUIRES}
    CONFLICTS ${BOUT_TEST_OPTIONS_CONFLICTS}
  )

  if(BOUT_TEST_OPTIONS_SOURCES)
    # We've got some sources, so compile them into an executable and
    # link against BOUT++
    add_executable(${TESTNAME} ${BOUT_TEST_OPTIONS_SOURCES})
    bout_target_enable_hip(${TESTNAME})
    target_link_libraries(${TESTNAME} bout++)
    target_include_directories(
      ${TESTNAME} PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    )
    set_target_properties(${TESTNAME} PROPERTIES FOLDER tests/integrated)

    # Set the name of the executable. We either take it as an option,
    # or use the first source file, stripping the file suffix
    if(BOUT_TEST_OPTIONS_EXECUTABLE_NAME)
      set_target_properties(
        ${TESTNAME} PROPERTIES OUTPUT_NAME ${BOUT_TEST_OPTIONS_EXECUTABLE_NAME}
      )
    else()
      # If more than one source file, just get the first one
      list(LENGTH ${BOUT_TEST_OPTIONS_SOURCES} BOUT_SOURCES_LENGTH)
      if(BOUT_SOURCES_LENGTH GREATER 0)
        list(GET ${BOUT_TEST_OPTIONS_SOURCES} 0 BOUT_TEST_FIRST_SOURCE)
      else()
        set(BOUT_TEST_FIRST_SOURCE ${BOUT_TEST_OPTIONS_SOURCES})
      endif()
      # Strip the directory and file extension from the source file
      get_filename_component(
        BOUT_TEST_EXECUTABLE_NAME ${BOUT_TEST_FIRST_SOURCE} NAME_WE
      )
      set_target_properties(
        ${TESTNAME} PROPERTIES OUTPUT_NAME ${BOUT_TEST_EXECUTABLE_NAME}
      )
    endif()

    # Add the test to the build-check-integrated-tests target
    add_dependencies(${BUILD_CHECK_TARGET} ${TESTNAME})
  else()
    add_custom_target(${TESTNAME})
  endif()

  if(BOUT_TEST_OPTIONS_DOWNLOAD)
    if(NOT BOUT_TEST_OPTIONS_DOWNLOAD_NAME)
      message(FATAL_ERROR "We need DOWNLOAD_NAME if we should DOWNLOAD!")
    endif()
    set(output)
    add_custom_command(
      OUTPUT ${BOUT_TEST_OPTIONS_DOWNLOAD_NAME}
      COMMAND
        wget ${BOUT_TEST_OPTIONS_DOWNLOAD} -O ${BOUT_TEST_OPTIONS_DOWNLOAD_NAME}
        $ENV{BOUT_TEST_DOWNLOAD_FLAGS} || curl ${BOUT_TEST_OPTIONS_DOWNLOAD} -o
        ${BOUT_TEST_OPTIONS_DOWNLOAD_NAME}
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
      COMMENT "Downloading ${BOUT_TEST_OPTIONS_DOWNLOAD_NAME}"
    )
    add_custom_target(
      download_test_data DEPENDS ${BOUT_TEST_OPTIONS_DOWNLOAD_NAME}
    )
    add_dependencies(${TESTNAME} download_test_data)
  endif()

  if(BOUT_TEST_OPTIONS_EXTRA_DEPENDS)
    add_dependencies(${TESTNAME} ${BOUT_TEST_OPTIONS_EXTRA_DEPENDS})
  endif()

  if(NOT BOUT_TEST_OPTIONS_PROCESSORS)
    set(BOUT_TEST_OPTIONS_PROCESSORS 1)
  endif()

  # Set the actual test command
  if(BOUT_TEST_OPTIONS_USE_RUNTEST)
    if(BOUT_TEST_OPTIONS_PYTHON_TEST_FILE)
      # It's a test with a specific python file, run via pytest
      add_test(NAME ${TESTNAME}
               COMMAND pytest ${BOUT_TEST_OPTIONS_PYTHON_TEST_FILE}
                       ${BOUT_TEST_OPTIONS_TESTARGS}
      )
    else()
      # It's an MMS test still using the 'runtest' script
      add_test(NAME ${TESTNAME} COMMAND ./runtest ${BOUT_TEST_OPTIONS_TESTARGS})
    endif()

    set_tests_properties(
      ${TESTNAME} PROPERTIES ENVIRONMENT
                             PYTHONPATH=${BOUT_PYTHONPATH}:$ENV{PYTHONPATH}
    )
  else()
    add_test(NAME ${TESTNAME} COMMAND ${TESTNAME} ${BOUT_TEST_OPTIONS_TESTARGS})
  endif()

  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/runtest)
    bout_copy_file(runtest)
  endif()

  set_tests_properties(
    ${TESTNAME} PROPERTIES PROCESSORS ${BOUT_TEST_OPTIONS_PROCESSORS}
                           PROCESSOR_AFFINITY ON
  )

  # Copy the input file if needed
  if(BOUT_TEST_OPTIONS_USE_DATA_BOUT_INP)
    bout_copy_file(data/BOUT.inp)
  endif()

  # Copy any other needed files
  if(BOUT_TEST_OPTIONS_EXTRA_FILES)
    foreach(FILE ${BOUT_TEST_OPTIONS_EXTRA_FILES})
      bout_copy_file("${FILE}")
    endforeach()
  endif()
endfunction()

# Add a new integrated test. See `bout_add_integrated_or_mms_test` for arguments
function(bout_add_integrated_test TESTNAME)
  # Construct the Python test filename
  string(REGEX REPLACE "^(test-)?(.+)$" "test_\\2.py" TEST_FILENAME
                       "${TESTNAME}"
  )
  string(REPLACE "-" "_" TEST_FILENAME "${TEST_FILENAME}")
  string(REPLACE "test_test_" "test_" TEST_FILENAME "${TEST_FILENAME}")

  bout_add_integrated_or_mms_test(
    build-check-integrated-tests ${TESTNAME} PYTHON_TEST_FILE ${TEST_FILENAME}
    ${ARGV}
  )

  # Only copy the file if the test wasn't skipped due to missing requirements
  if(TARGET ${TESTNAME})
    bout_copy_file(${TEST_FILENAME})
  endif()
endfunction()
# Add a new MMS test. See `bout_add_integrated_or_mms_test` for arguments
#
# If the test directory has a pytest file named after the test (e.g.
# `MMS-foo-bar` -> `test_foo_bar.py`), the test is run with pytest,
# otherwise it falls back to running `./runtest`
function(bout_add_mms_test TESTNAME)
  # Construct the Python test filename
  string(REGEX REPLACE "^(MMS-)?(.+)$" "test_\\2.py" TEST_FILENAME
                       "${TESTNAME}"
  )
  string(REPLACE "-" "_" TEST_FILENAME "${TEST_FILENAME}")

  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${TEST_FILENAME}")
    bout_add_integrated_or_mms_test(
      build-check-mms-tests ${TESTNAME} PYTHON_TEST_FILE ${TEST_FILENAME}
      ${ARGN}
    )

    # Only copy the file if the test wasn't skipped due to missing requirements
    if(TARGET ${TESTNAME})
      bout_copy_file(${TEST_FILENAME})
    endif()
  else()
    # Not converted to pytest yet, so this will use `runtest`
    bout_add_integrated_or_mms_test(build-check-mms-tests ${TESTNAME} ${ARGN})
  endif()
endfunction()

# Add an alias for an imported target
# Workaround for CMAke < 3.18
# Taken from https://github.com/conan-io/conan/issues/2125#issuecomment-351176653
function(bout_add_library_alias dst src)
  add_library(${dst} INTERFACE IMPORTED)
  foreach(name INTERFACE_LINK_LIBRARIES INTERFACE_INCLUDE_DIRECTORIES
               INTERFACE_COMPILE_DEFINITIONS INTERFACE_COMPILE_OPTIONS
  )
    get_property(
      value
      TARGET ${src}
      PROPERTY ${name}
    )
    set_property(TARGET ${dst} PROPERTY ${name} ${value})
  endforeach()
endfunction()

# Call nx-config with an argument, and append the resulting path to a list
# Taken from https://github.com/LiamBindle/geos-chem/blob/feature/CMake/CMakeScripts/FindNetCDF.cmake
function(bout_inspect_netcdf_config VAR NX_CONFIG ARG)
  execute_process(
    COMMAND ${NX_CONFIG} ${ARG}
    OUTPUT_VARIABLE NX_CONFIG_OUTPUT
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  if(NX_CONFIG_OUTPUT)
    set(${VAR}
        ${NX_CONFIG_OUTPUT}
        PARENT_SCOPE
    )
  endif()
endfunction()
