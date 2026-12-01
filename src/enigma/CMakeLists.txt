# src/enigma — the ENIGMAgrid modules TURBOlenza's H-grid needs, ported from ENIGMAgrid (the user's
# clean-room structured mesher, C:\Users\ASUS\Documents\ENIGMAgrid) at commit 0864a8a (main,
# "Merge tool/python-smoothing").  Namespace enigma::, headers and sources as in ENIGMAgrid
# (include/enigma/<layer>/<module>.hpp and src/<layer>/<module>.cpp both live here as
# src/enigma/<layer>/); what was ported, adapted and left out: src/enigma/PORT.md.
#   math      vec, function, poly, curve, quadrature, roots, param, spacing, transform
#   core      block, grid, boundary, tfi
#   quality   metrics
#   geometry  bladegen (the bladegen.sections reader and PlaneSection)
#   topology  hgrid
add_library(enigma_port STATIC
    math/spacing.cpp
    math/poly.cpp
    math/function.cpp
    math/roots.cpp
    math/quadrature.cpp
    math/vec.cpp
    math/curve.cpp
    math/param.cpp
    math/transform.cpp
    geometry/bladegen.cpp
    core/block.cpp
    core/grid.cpp
    core/boundary.cpp
    core/tfi.cpp
    quality/metrics.cpp
    topology/hgrid.cpp
)
add_library(enigma::port ALIAS enigma_port)
target_include_directories(enigma_port PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/..>)
target_link_libraries(enigma_port PRIVATE bladegen::compiler_flags)
# ENIGMAgrid's floating-point contract (its CMakeLists.txt, REGISTER ENG-141): no contraction of a*b+c into an
# FMA, so the bit-for-bit reference comparisons of its tests hold; /fp:precise on MSVC (its default, stated).
if(MSVC)
    target_compile_options(enigma_port PUBLIC /fp:precise)
else()
    target_compile_options(enigma_port PUBLIC -ffp-contract=off)
endif()
