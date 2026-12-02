# docs/turbolenza/ci_probes: the probes behind docs/turbolenza/ci_tolerances_v1.0.6.md.  Built only with
# -DBLADEGEN_BUILD_CI_PROBES=ON (tests/CMakeLists.txt adds this directory); not part of the tests or of CI.
add_executable(probe_fit probe_fit.cpp)
target_link_libraries(probe_fit PRIVATE bladegen::lib)
add_executable(probe_naca probe_naca.cpp)
target_link_libraries(probe_naca PRIVATE bladegen::lib)
foreach(probe probe_hgrid probe_diff)
    add_executable(${probe} ${probe}.cpp)
    target_link_libraries(${probe} PRIVATE turbolenza::core turbolenza::bladegen)
endforeach()
