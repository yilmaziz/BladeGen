# CI-tolerance probes

The programs behind the measurements of `docs/turbolenza/ci_tolerances_v1.0.6.md`. They are not tests and are
not built by default or in CI.

## Build

Configure any preset with the option on and build the targets, for example on Windows (a VS developer shell,
the conda environment on `PATH`):

```
cmake --preset windows-msvc-release -DBLADEGEN_BUILD_CI_PROBES=ON
cmake --build build/windows-msvc-release --target probe_fit probe_hgrid probe_diff probe_naca
```

The executables land in `build/<preset>/bin/`.

## The probes

| probe | section | run | prints |
|---|---|---|---|
| `probe_fit` | 1 | `probe_fit [--more] [<platform>.txt ...]` | the production fit stage by stage, the scaled Jacobian's singular values and weak directions, 6 one-ulp perturbations of the targets, 2400 more iterations; with `--more`: one more stage, 20 perturbation seeds, the effect of +1e-6 on each parameter; a file of `name=value` lines (a platform's fitted parameters, 17 digits) is evaluated against this build's fit (cost, RMS, profile distance) |
| `probe_diff` | 2 | `probe_diff <out dir> [aungier=<run_summary.json>] [hgrid=<run_summary.json>]` | every numeric run_summary.json leaf of the two regression cases under 1- and 4-ulp changes of the inlet Mach number and the chord; a platform's files against this build's |
| `probe_hgrid` | 3 | `probe_hgrid [<dump dir> ...]` | the touching grid's node deviations under 1- and 4-ulp changes of the stagger and the inlet angle, L0 .. L3; a platform's node dumps (`hgrid_touching_L<k>_{built,rebuilt}.txt`: `ni nj`, then `x y` per node, 17 digits) against this build's |
| `probe_naca` | 4 | `probe_naca <out.txt>` | every sample (x, y, kappa, piece) of the four sections of the herrig fingerprint test, to compare two builds |

## The other measurements

* **System scale of `||F Psi - Q||_inf`** (section 2): `linear_residual_scale.patch` instruments
  `src/turbolenza/LinearSolver.cpp` (both solvers' residual computations) to print r, ||F||_inf, ||Psi||_inf,
  ||Q||_inf when `TL_PROBE_RESIDUAL` is set. Apply it (`git apply`), build `test_turbolenza`, run the diffusion
  regression test with `TL_PROBE_RESIDUAL=1` and stderr redirected, then revert the patch.
* **FMA build** (sections 1 to 4): the local MSVC 19.44 compiler with every `a * b + c` contracted:
  `cmake --preset windows-msvc-release -B build/msvc_fma "-DCMAKE_CXX_FLAGS=/DWIN32 /D_WINDOWS /EHsc /arch:AVX2 /fp:contract"`,
  then build and run `test_design`, `test_turbolenza`, `test_naca` and the probes from it.
* **1-ulp perturbations** are in the probes; the CI platforms' values come from the tests' own printouts
  (`ctest -V -R <test>`) and from the temporary dumps of runs 46815694690 and 46822778429.
