# tests/CMakeLists.txt — one Catch2 executable per layer.
include(Catch)
# BLADEGEN_TEST_SPEC: a Catch2 test spec for test discovery, e.g. "~[slow]" (no preset sets one: every test runs,
# the sanitizer preset included)
set(BLADEGEN_TEST_SPEC "" CACHE STRING "Catch2 test spec for test discovery")
# the probes behind docs/turbolenza/ci_tolerances_v1.0.6.md (not tests; off by default)
option(BLADEGEN_BUILD_CI_PROBES "Build the CI-tolerance probes of docs/turbolenza/ci_probes" OFF)
if(BLADEGEN_BUILD_CI_PROBES)
    add_subdirectory(${PROJECT_SOURCE_DIR}/docs/turbolenza/ci_probes ${CMAKE_BINARY_DIR}/ci_probes)
endif()

function(bladegen_add_test name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE bladegen::lib bladegen::compiler_flags Catch2::Catch2WithMain)
    target_compile_definitions(${name} PRIVATE BLADEGEN_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
                                               BLADEGEN_TEST_OUTPUT="${CMAKE_BINARY_DIR}/test_output")
    set(_env "")
    if(WIN32 AND BLADEGEN_OCCT_BIN_DIR)
        set(_env "PATH=${BLADEGEN_OCCT_BIN_DIR}\;$ENV{PATH}")
        string(REPLACE ";" "\;" _env "${_env}")
    endif()
    catch_discover_tests(${name} DISCOVERY_MODE PRE_TEST TEST_SPEC "${BLADEGEN_TEST_SPEC}" PROPERTIES ENVIRONMENT "${_env}")
endfunction()

file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/test_output)
bladegen_add_test(test_math    math/test_bspline.cpp math/test_numerics.cpp)
bladegen_add_test(test_profile profile/test_profile.cpp profile/test_quality.cpp profile/test_blade2d_reference.cpp profile/test_camber.cpp)
bladegen_add_test(test_blade   blade/test_blade.cpp blade/test_flowpath.cpp)
bladegen_add_test(test_occt    occt/test_occt.cpp)
bladegen_add_test(test_fit     fit/test_fit.cpp)
bladegen_add_test(test_io      io/test_io.cpp io/test_section_export.cpp)
bladegen_add_test(test_naca    naca/test_naca65.cpp)
bladegen_add_test(test_design  design/test_design.cpp design/test_restagger.cpp design/test_scene.cpp design/test_cg.cpp design/test_stacking.cpp design/test_physical_thickness.cpp design/test_physical_thickness_analysis.cpp design/test_ps_offsets.cpp)

# TURBOlenza (src/turbolenza): one executable, every tests/turbolenza/test_*.cpp (globbed).
# The v1 reference comparisons SKIP when tests/turbolenza/data has not been generated.
file(GLOB TURBOLENZA_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/turbolenza/test_*.cpp)
if(TURBOLENZA_TESTS)
    add_executable(test_turbolenza ${TURBOLENZA_TESTS})
    target_link_libraries(test_turbolenza PRIVATE turbolenza::core bladegen::compiler_flags Catch2::Catch2WithMain)
    if(TARGET turbolenza::bladegen)
        target_link_libraries(test_turbolenza PRIVATE turbolenza::bladegen)
    endif()
    target_include_directories(test_turbolenza PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/turbolenza)
    target_compile_definitions(test_turbolenza PRIVATE BLADEGEN_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
                                                       BLADEGEN_TEST_OUTPUT="${CMAKE_BINARY_DIR}/test_output")
    # A v1-comparison test without its reference data SKIPs (Catch2 exit code 4), which ctest must report
    # as skipped.  The properties are a flat name/value list, so no value may contain a ';' or be empty:
    # a PATH with its separators (or an empty ENVIRONMENT on Linux / macOS) shifts every later pair and
    # loses SKIP_RETURN_CODE.  On Windows the OCCT / MKL DLL folder is prepended to PATH as one value.
    set(_props SKIP_RETURN_CODE 4)
    if(WIN32 AND BLADEGEN_OCCT_BIN_DIR)
        list(APPEND _props ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:${BLADEGEN_OCCT_BIN_DIR}")
    endif()
    catch_discover_tests(test_turbolenza DISCOVERY_MODE PRE_TEST TEST_SPEC "${BLADEGEN_TEST_SPEC}" PROPERTIES ${_props})
endif()

# The ENIGMAgrid port (src/enigma/PORT.md): ENIGMAgrid's own module tests (tests/check.hpp, no framework), one
# executable per module as in ENIGMAgrid, adapted only in the data path (tests/enigma/data).
# hgrid_station, hgrid_inside: not ENIGMAgrid's, the tests of the port's sections 6 (the fixed column) and 7 (the
# blade stations inside the passage)
set(ENIGMA_PORT_TESTS spacing poly function roots quadrature vec curve param transform block grid boundary tfi bladegen metrics hgrid hgrid_station hgrid_inside)
foreach(module ${ENIGMA_PORT_TESTS})
    add_executable(enigma_test_${module} enigma/test_${module}.cpp)
    target_link_libraries(enigma_test_${module} PRIVATE enigma::port bladegen::compiler_flags)
    target_include_directories(enigma_test_${module} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/enigma)
    target_compile_definitions(enigma_test_${module} PRIVATE ENIGMA_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/enigma")
    add_test(NAME enigma.${module} COMMAND enigma_test_${module})
    set_tests_properties(enigma.${module} PROPERTIES TIMEOUT 300)
endforeach()
