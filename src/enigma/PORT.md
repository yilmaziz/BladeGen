# src/enigma: the ENIGMAgrid port

The modules of ENIGMAgrid (the user's clean-room structured blade-to-blade mesher,
`C:\Users\ASUS\Documents\ENIGMAgrid`) that its H-grid (`topology.hgrid`) needs, copied into BladeGen so that
TURBOlenza's general solver can run on that grid (`src/turbolenza/HGridMesh.hpp`).

**Source:** ENIGMAgrid `main` at commit `0864a8a` ("Merge tool/python-smoothing"), read on 2026-12-01.
ENIGMAgrid itself was not modified.  Nothing was taken from ENIGMAgrid's `docs/` (in particular nothing from
`docs/reference/`); the headers carry ENIGMAgrid's own source citations unchanged.

## What is ported

| layer | modules (header and source, verbatim) |
|---|---|
| math | vec, function, poly, curve, quadrature (+ the private `quadrature_bounded.hpp`), roots, param, spacing, transform |
| core | block, grid, boundary, tfi |
| quality | metrics |
| geometry | bladegen (the `bladegen.sections` reader and `PlaneSection`) |
| topology | hgrid |

Layout: ENIGMAgrid's `include/enigma/<layer>/<module>.hpp` and `src/<layer>/<module>.cpp` both live in
`src/enigma/<layer>/` (the include paths `"enigma/<layer>/<module>.hpp"` resolve from `src/`).  Namespace
`enigma::` as in ENIGMAgrid.  One static library, `enigma_port` (`enigma::port`), built with BladeGen's warnings
(MSVC `/W4 /permissive- /WX`) and ENIGMAgrid's floating-point contract (`/fp:precise`; `-ffp-contract=off`
elsewhere).  `turbolenza_core` links it.

Tests: ENIGMAgrid's own module tests (`tests/enigma/test_<module>.cpp`, its `check.hpp`, its generated reference
headers `tests/enigma/data/*_reference.hpp` and its two BladeGen JSON cases `tests/enigma/data/bladegen/`), one
executable per module, registered with ctest as `enigma.<module>`.

## Adaptations

- `tests/enigma/test_bladegen.cpp`, `tests/enigma/test_hgrid.cpp`: the data path only
  (`ENIGMA_SOURCE_DIR "/data/bladegen/"`, CMake defines `ENIGMA_SOURCE_DIR` as `tests/enigma`).
- Line endings normalized to LF (BladeGen's `.gitattributes`).
- Two warning fixes for BladeGen's CI compilers (branch `fix/v1.0.5-ci`), below.
- Every other file is byte-identical to `0864a8a` apart from the line endings (checked with
  `diff --strip-trailing-cr`).

### Warning fixes (not in ENIGMAgrid `0864a8a`)

ENIGMAgrid builds with its own flags; BladeGen's CI compilers stopped on these two lines (v1.0.5 CI run
46665186923).  Neither edit changes behaviour.

| file | line | compiler, warning | edit and reason |
|---|---|---|---|
| `src/enigma/math/quadrature.cpp` | 583 | AppleClang, `-Wunused-lambda-capture` (`-Werror`) | the lambda `decide` captured `u`, a `constexpr double`; reading a constexpr local is not an odr-use, so the capture was redundant.  Capture list `[&bound, u, probe]` -> `[&bound, probe]`; `u` keeps the same value. |
| `tests/enigma/test_curve.cpp` | 580 | MSVC 19.44 (VS 2022 17.14), C4127 "conditional expression is constant" (`/WX`) | `if (0.3 + 2 * kPi - 0.3 == 2 * kPi)` -> `if constexpr (...)`.  The condition is a constant expression either way; it holds (2 kPi is exact, 0.3 + 2 kPi - 0.3 rounds back to it), so the check still runs. |

## Left out

- `math.linalg`, `math.interp` (not used by the modules above), `topology.ogrid`, `smoother.elliptic`,
  ENIGMAgrid's apps (`spacing_demo`, `numerics_dump`, `math_demo`), the Python bindings and notebooks,
  `tools/` (check.sh, guard probes), the MSVC CRT-report self-test (`crt_report_selftest`; `check.hpp` itself,
  which installs the CRT hooks, is ported).
- The tests of the left-out modules.

## Changes made here (not in ENIGMAgrid)

Listed in the files themselves, marked "BladeGen port":

- `topology/hgrid.hpp`, `topology/hgrid.cpp`: section 6, a fixed column (`HGridOptions::station`,
  `station_nodes`, `station_cell`; `HGrid::i_station`).  Without a station the grid is ENIGMAgrid's, bit for bit.
- `topology/hgrid.hpp`, `topology/hgrid.cpp`: section 7, the blade stations inside the passage (Aungier 2003
  Sec. 5.3, Fig. 5-5; `HGridOptions::first_station`, `first_cell`, with `station` the last blade station): the
  walls from x_F to x_K by one Vinokur law with exact end cells, the periodic lines through the stations'
  mid-thickness points, transition cells, the loft (`core::loft_fill`).  Without `first_station` the grid is that of
  sections 1 to 6, bit for bit.  Test `enigma.hgrid_inside`.
