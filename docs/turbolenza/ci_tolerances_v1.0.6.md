# CI tolerances (v1.0.6): four regression tests that were exact on one platform

v1.0.5 added four regression tests that compared results bit for bit, or to a margin far below the
algorithm's own resolution, against values recorded with MSVC on the author's Windows 11 machine:

| test | what it compared | first CI failure (run 46678942017) |
|---|---|---|
| `Dunavant preset: the hard-coded fit agrees with a fresh fit_layer (TE excepted)` | 19 fitted parameters, margin 1e-6 | GCC 13 and MSVC 19.44 CI: t_te, shape_te, le.beta_deg, le.d_beta_ps_deg, le.stretch_ab |
| `diffusion: the run report and run_summary.json of 98b96d9 are unchanged` | every run_summary.json leaf as a string, every report line | 58 leaves; the report line `‖F Psi − Q‖_inf : 5.551e-16` |
| `hgrid mesh: the touching layout is the grid of 278247a, bit for bit` | an FNV-1a hash of the node bits | every level |
| `kovach_sandercock and emery_base: unchanged by the herrig variant (fingerprints)` | weighted sums of the samples, 1e-12 / 1e-10 | AppleClang only, when macOS first ran the tests (run 46822778429) |

All four pass with every compiler on the recording machine (MSVC 19.44 and 19.51, the same bits), and fail
with the same compiler (MSVC 19.44.35207) on the CI runner (the first three) or with AppleClang (the fourth). This page shows that the differences are
floating-point rounding, not an algorithm defect, and derives the bound each test now uses.

**Notation.** eps = 2^-52 = 2.22e-16 (`std::numeric_limits<double>::epsilon()`), u = eps / 2 (unit roundoff),
c = chord. "Platforms" below: **local** = MSVC 19.44 / 19.51, Windows 11 (the reference); **GCC CI** = GCC 13,
glibc, Ubuntu 24.04; **MSVC CI** = MSVC 19.44, Windows Server 2022 (other UCRT math library);
**FMA build** = the local MSVC 19.44 compiler with `/arch:AVX2 /fp:contract` (every `a * b + c` rounded once
instead of twice), a pure floating-point perturbation of every operation, built and run locally.

Every measurement below was made with the probes `probe_fit`, `probe_hgrid`, `probe_diff` and `probe_naca`
(`docs/turbolenza/ci_probes/`, built with `-DBLADEGEN_BUILD_CI_PROBES=ON`: they call the library functions
the tests call) and with the temporary CI dumps of run
46815694690 (artifacts `diag-linux`, `diag-windows`: the Dunavant fit's parameters at 17 digits, every node of
the touching grids, the two run_summary.json files).

## 1. The Dunavant fit (tests/design/test_design.cpp)

### Root cause

`fit_layer` calls `Fit::fit_naca65` with `naca65_fit_options()`: a bounded Levenberg–Marquardt fit of 24
profile parameters, 2 stages of 40 iterations. Measured locally (`probe_fit`, the same residual function):

* both stages end on **"max iterations"**: the fit stops at its iteration limit, not at a convergence test;
* the scaled Jacobian at the result has singular values from 1.38 down to 2.9e-4, then **2.6e-9, 1.2e-9,
  1.0e-10** (condition 1.4e10). The three weak directions are combinations of the thickness law:
  t_max, mprime_max, t_le, t_te, shape_le;
* |J^T r| = 5.0e-5 (scaled) at the result: not a stationary point.

A trajectory on such an objective, stopped by an iteration count, amplifies rounding. **Pure floating-point
perturbation**: the 200 target points multiplied by (1 + u_k eps), u_k uniform in [-1, 1] (at most one ulp
each), 20 seeds:

| | 1-ulp perturbations (max of 6 seeds) | GCC CI | MSVC CI | FMA build |
|---|---|---|---|---|
| t_te | 1.2e-6 | 1.6e-6 | 1.0e-6 | 2.2e-6 |
| le.beta_deg [deg] | 4.7e-4 | 1.6e-4 | 4.4e-4 | 2.9e-5 |
| le.d_beta_ps_deg [deg] | 5.4e-4 | 1.8e-4 | 5.1e-4 | 3.5e-5 |
| shape_te | 2.6e-5 | 3.4e-5 | 2.2e-5 | 4.7e-5 |
| largest scaled change dz = dx / (hi - lo) | 4.2e-5 (t_te) | 5.6e-5 (t_te) | 3.5e-5 (t_te) | — |
| RMS, relative to the reference (20 seeds for the perturbations) | 5.4e-8 | 2.4e-8 | 4.1e-8 | 1.3e-8 |
| largest profile distance [c] (20 seeds) | 5.4e-7 | 1.75e-7 | 5.2e-7 | 4.9e-8 |

AppleClang (macOS arm64, run 46822778429, the new test): RMS 1.5e-8, profile distance 2.8e-7 c, the
reference's RMS there 1.5e-13 relative.

The CI deviations are of the size a one-ulp perturbation of the
inputs produces. The RMS (the fit's objective) and the profile agree to 4e-8 and 5e-7 c: the fit determines
the profile, not its parameters.

**Is it a defect?** The fit is iteration-limited by design (`NacaFit.hpp`: "two LM stages of 40
iterations ... more iterations do not improve it"). Continuing it does not make the parameters
reproducible: 6 more stages of 400 iterations from the production result still end on "max iterations",
lower the cost by only 1.1e-6 relative, and move the parameters by up to dz = 1.5e-3 and the profile by
1.7e-5 c. Tightening the convergence would therefore not give reproducible parameters at a usable cost, and
it would change the production fit.

**Finding (no code change).** The Dunavant fit is iteration-limited and **not stationary**: at its result
|J^T r| = 5.0e-5 (scaled variables), and three directions of the thickness law (t_max, mprime_max, t_le, t_te,
shape_le; singular values 2.6e-9, 1.2e-9, 1.0e-10) are not identifiable from the target points. Its parameters
are therefore not reproducible across platforms; its profile and RMS are. Follow-up options, for a decision:
a regularisation of the weak directions (a small penalty toward the start values), a re-parameterisation of the
thickness law that removes them, or a convergence test on the scaled projected gradient instead of the
iteration count.

### What the test now compares, and the bounds

The reference is the local fit's full parameter vector at 17 digits (`kReferenceFit`), the fitted TE
included, and its RMS (`kReferenceRms` = 3.1704482751013973e-4).

1. **The preset is the reference rounded to 10 significant digits**: `|preset - ref| <= 5e-10 |ref|` for every
   non-TE parameter (half a unit of the 10th digit; exact arithmetic, no platform dependence). fit_rms is
   stored to 6 digits: 5e-6.
2. **The reference parameters' RMS on this platform** equals the recorded RMS within **1e-11 relative**.
   A fixed profile is measured against this platform's targets: each distance (~3e-4 c) is a difference of
   point coordinates of O(1) c, so it carries ~(1 / 3e-4) eps = 3e3 eps = 7e-13 relative; 1e-11 is 15 x
   that. Measured: 2.2e-15 (FMA build).
3. **The fresh fit's RMS** within **2e-7 relative** of (2), a bound from the rounding noise (decided
   2026-12-02, replacing a 1e-6 bound from the stopping rule, which let a one-stage fit pass). Measured:
   <= 5.4e-8 (1-ulp perturbations, 20 seeds), 4.1e-8 (MSVC CI), 2.4e-8 (GCC CI), 1.5e-8 (AppleClang),
   1.3e-8 (FMA build): **3.7 x the worst** (5.4e-8). The one-stage fit (below) gives 4.2e-7: **2.1 x the
   bound**. For reference, one more stage of 40 iterations lowers the RMS by 6.7e-8 and 2400 more iterations
   by 5.6e-7, so the bound also stays above what one stage more does and below what the fit still descends.
4. **The fresh profile** within **5e-6 c** of the reference profile (largest distance between the two
   closed contours, both ways). Derivation: one more stage of 40 iterations moves the profile by 4.7e-6 c, the
   resolution of the stopping rule. Measured: <= 5.4e-7 c (20 seeds), 5.2e-7 c (MSVC CI), 1.75e-7 c (GCC CI):
   margin 9.6. The distance's own floor (polyline sagitta at the LE, kappa ~ 75 / c, 4000 segments): 3.0e-9 c,
   measured between identical profiles. A noise-based profile bound was not adopted: to kill the one-stage
   fit (1.68e-6 c) with 2.5 x margin over the worst measured (5.4e-7 c) it would have to lie in 1.35e-6 ..
   1.68e-6 c, at most 1.25 x under the mutation; the RMS check (3) kills that mutation with 2.1 x.

### Mutations (local MSVC 19.44 release, the test run alone)

| mutation | effect | result |
|---|---|---|
| reference le.radius + 1e-6 | RMS of the reference here 1.1e-5 relative (check 2), RMS deviation 1.1e-5 > 2e-7 (check 3), preset rounding (check 1) | KILLED (3 checks) |
| reference te.radius + 1e-6 | RMS of the reference 1.7e-5 (check 2), RMS deviation 1.7e-5 (check 3); profile 4.1e-6 c, under 5e-6 | KILLED (2 checks) |
| reference le.beta_deg + 1e-6 | RMS of the reference 7.6e-9 relative > 1e-11 (check 2), preset rounding (check 1) | KILLED (2 checks) |
| `naca65_fit_options`: 1 stage instead of 2 (production code) | RMS deviation 4.16e-7 > 2e-7 (check 3); profile 1.68e-6 c, under 5e-6 | KILLED (1 check) |

(Rerun with the 2e-7 bound, local MSVC 19.44 release, 2026-12-02; with the former 1e-6 bound the one-stage
mutation survived.)

## 2. The diffusion regression (tests/turbolenza/test_diffusion.cpp)

### Root cause

The two cheap emery runs (Aungier and ENIGMAgrid H-grid families, very coarse grid) are a fixed-point
iteration stopped by its tolerances (density and Kutta, 1e-5). On every platform measured it stops after the
**same number of passes** (184, Aungier; integers, strings and booleans did not differ anywhere), so the
leaves differ only by the rounding carried through the passes. Deviation of each leaf, normalised as
|d| / (eps · max(|value|, scale)), with the scale the magnitude of what the leaf is formed from (m/s: 250,
Pa: 1e5, K: 300, deg: 90, kg/(m s): 20, Reynolds: 1e6, otherwise 1):

| perturbation | largest normalised deviation | at |
|---|---|---|
| inlet Mach or chord changed by 1 and 4 ulp (8 runs per family) | ~300 (4 ulp) | /results/kutta_residual_m_s |
| FMA build | 2259 | /kutta_te/beta1_deg |
| MSVC CI | 5575 | /kutta_te/beta0_deg |
| GCC CI | 7363 | /kutta_te/beta0_deg (8.948752067683959 vs 8.948752067536807) |
| AppleClang (run 46822778429, new test) | 6950 (0.106 of the bound) | /kutta_te/beta0_deg |

The most sensitive leaves are the TE flow angles of the Kutta form, angles of two nearly equal wall-speed
vectors; all physical results (Mach numbers, pressures, angles) differ by < 1e-12 relative. The relative
deviations of the "change" leaves (`/results/final_pass/*_change`, up to 4e-7 relative) are absolute
deviations of ~1e-14 on values that are themselves last-pass increments; the scale handles them. The old
report line `‖F Psi − Q‖_inf : 5.551e-16` is a pure rounding value (2.5 eps).

### Bound

`|now - ref| <= 65536 eps · max(|ref|, scale)` = 1.46e-11 · max(|ref|, scale). 65536 eps is the power of two
at least 8 x the largest measured deviation (7363): margin 8.9. The scales: m/s 250, Pa 1e5, K 300, deg 90,
kg/(m s) 20, Reynolds 1e6, otherwise 1 (Mach numbers, densities, chords, rad, relative changes and errors,
and the normalised residuals: `normalized_kutta_residual`, `/kutta_te/normalized_residual` are
dimensionless, scale 1). Arrays are compared element by element; integers, strings, booleans and null exactly
(a platform that needed another pass would differ by the last pass's change, ~1e-7, and is reported).
`/started` and `/runtime/logical_cpus_available` are skipped as before.

**Rounding floors**, checked on their own terms: the value and 98b96d9's value must both satisfy |v| <= bound
(a changed reference is caught as well as a changed run); they are not compared with each other.

* `/results/final_pass/linear_residual` = ||F Psi - Q||_inf of the final solve. A backward-stable sparse LU
  leaves |r| <= k eps S, S = ||F||_inf ||Psi||_inf + ||Q||_inf, the scale of the system. Measured with
  `ci_probes/linear_residual_scale.patch` over every pass of the two runs: S = 5.82 .. 5.99 (Aungier, 1035
  unknowns), 3.02 .. 3.08 (H-grid, 2991 unknowns); the test uses S = 5.8 and 3.0. r / (eps S):

  | | Aungier | H-grid |
  |---|---|---|
  | every pass, local | <= 0.99 | <= 2.22 |
  | final pass, local | 0.43 | 1.01 |
  | final pass, FMA build | 0.62 | 1.10 |
  | final pass, GCC CI | 0.47 | 1.25 |
  | final pass, MSVC CI | 0.41 | 1.33 |
  | final pass, AppleClang | 0.51 | 1.16 |

  k = 16: 7.2 x the largest (2.22, every pass locally; 12 x the largest final pass on CI, 1.33). Bounds 2.06e-14 (Aungier) and 1.07e-14 (H-grid).
* the H-grid family's mass-flow errors |flux / mdot - 1| (`/results/final_pass/mass_flow_error_max`,
  `/results/mass_flow/max_station_error`): the general scheme conserves the mass flow exactly (the boundary
  flux telescopes the psi differences), so the error is rounding: the sum of 24 positive segment fluxes,
  (N - 1) u; the psi differences, 2 u |psi| / |dpsi| per term, ~48 u in all; the products, ~10 u: ~82 u = 41 eps.
  Measured: 1 eps (local), 0 (FMA build), 1 eps (GCC CI), 0 (MSVC CI), 1 eps (AppleClang). Bound 128 eps =
  2.8e-14: 3.1 x the estimate. In the Aungier family these errors (3.7e-3) are discretisation errors and are
  compared as the other leaves.

**Report lines**: the text with every number replaced by `#` equal, integers equal, and each printed decimal
number within the bound of its own JSON leaf plus one unit of its last printed digit (two prints of values
within the bound round at most that far apart). The scale of a printed number is read from its unit (the unit
after it, or after the last number of a list such as `a, b m/s` or `a / b K`) with the leaf table above:
`+1.083e-03 m/s, 9.877e-06` takes 250 for the residual and 1 for eps_K. The rounding floors are checked as
their leaves: `||F Psi - Q||_inf` within the linear bound, `max station error` within 128 eps (H-grid). (The
former single scale 250 for every number allowed 3.6e-9 on `||F Psi - Q||_inf`.)

### /environment/

The keys `/environment/{compiler, eigen, openmp, pardiso}` must exist, as before, and their values are now
asserted to be this build's: `MSVC <_MSC_VER>`, `clang <major>.<minor>`, `gcc <major>.<minor>`; Eigen's
version macros; `TURBOLENZA_HAVE_OPENMP`; `pardiso_available()`. They are not compared with 98b96d9's
(recorded with MSVC 1951 and PARDISO). The text report has no environment block (it did not have one at
98b96d9 either).

### Mutations

| mutation | result |
|---|---|
| reference /results/beta_out_deg x (1 + 1e-6) | KILLED |
| reference /grid/dm_chords x (1 + 1e-9) | KILLED |
| reference report "max Mach : 0.6595" -> 0.6597 (two units of the last digit) | KILLED |
| reference report "Kutta residual : +9.945e-04 m/s" -> +9.965e-04 | KILLED |
| reference /results/iterations 184 -> 185 | KILLED |
| the case's kutta_relaxation x (1 + 1e-6) (code) | KILLED (30 checks; 2.1e4 x the bound) |
| the checker's: reference /results/final_pass/linear_residual -> 1e-11 (Aungier) | KILLED (2.06e-14 bound) |
| the checker's: reference report "||F Psi - Q||_inf : 1.000e-09" (Aungier) | KILLED |
| reference /results/final_pass/linear_residual -> 1e-11 (H-grid) | KILLED |
| reference /results/mass_flow/max_station_error -> 1e-11 (H-grid) | KILLED (2.8e-14 bound) |
| reference report "max station error : 1.000e-09" (H-grid) | KILLED |

(Rerun 2026-12-02 with the floors; local MSVC 19.44 release.)

## 3. The touching H-grid (tests/turbolenza/test_hgrid_fingerprint.cpp)

### Root cause

The grid is an explicit construction: the section's C2 curves (from BladeGen's NACA 65 section, built with
sin, cos, atan2, pow), the Vinokur stretching laws (a root of sinh(delta) / delta = B), the TFI fill. Each node
is a well-conditioned function of the inputs (`probe_hgrid`):

| perturbation | largest node deviation | |
|---|---|---|
| stagger or inlet angle changed by 1 and 4 ulp | <= 4.8 eps per ulp of input | |
| FMA build | 169 eps (3.8e-14 c) | |
| GCC CI | 25 eps (5.6e-15 c), 82 % of the nodes differ | |
| MSVC CI | 433 eps (9.6e-14 c), 85 % of the nodes differ | |
| AppleClang (run 46822778429, new test) | 21 eps (L0); every line sum within 0.005 of its bound | |

(coordinates in chords, |x|, |y| <= 1.9.) A bit hash cannot hold across platforms; the node deviations are
rounding of the size the construction's conditioning predicts.

### What the test now compares, and the bounds

* **Topology exactly** (counts, segments, tags: integers), as a fingerprint recorded with the nodes.
* **L0, built and rebuilt, node by node** against `tests/turbolenza/regression/hgrid_touching_278247a/`
  (`L0_built.txt`, `L0_rebuilt.txt`, 17 digits), within **kNodeTol = 4096 eps = 9.1e-13 c** per coordinate:
  the power of two at least 8 x the largest measured deviation (433 eps): margin 9.5.
* **L0 .. L3, every tile of 8 x 8 nodes, x and y: four weighted projections** P = Σ w_n v_n against the
  recorded ones (`tile_projections.txt`, 275 kB), within kNodeTol Σ|w| (1 + (n + 1) u) + 2 (n + 1) u Σ|w v|
  (n nodes, each within kNodeTol, plus the rounding bound of both summations, u = eps / 2). The weights are a
  fixed integer stream (splitmix64, seeded per level and grid; no std:: distributions) mapped to ±[0.5, 1.5)
  with mixed signs, the same on every platform. A full tile's bound is ~6e-11 c, so a node moved by more than
  ~1.2e-10 c moves every projection of its tile beyond it (|w| >= 0.5); a zero-sum pattern (+d, -d / -d, +d on a
  2 x 2 block, invisible to row and column sums) does not cancel in projections with independent weights.
  This replaces the line sums (one L3 node could move ~3e-10 c inside a row's bound, and zero-sum patterns
  were invisible). Storing L1 .. L3 node by node would take 3.5 MB.
  Measured (largest projection deviation over its bound): MSVC CI 0.091, GCC CI 0.0049, AppleClang 0.0040.
* **The exit rebuild keeps the columns 0 .. i_te bit for bit**: an L-infinity of exactly 0 between the rebuilt and
  the built grid over those columns, on every level (an internal check, no stored data).
* 278247a's bit fingerprints are printed, with "yes" on the recording platform: informational, not a gate.
* The reference files are written by the hidden test `hgrid mesh: write the touching layout's reference`
  (`[.generate]`), which refuses to write unless the node bits are 278247a's.

### Mutations

| mutation | result |
|---|---|
| one L0 node (n = 1000) of the reference moved by 1e-6 c | KILLED |
| one L3 tile projection of the reference + 1e-9 | KILLED |
| one L3 node (i 150, j 30) moved by 3e-10 c in x (code) | KILLED (4.9 x its tile's bound, built and rebuilt) |
| a 2 x 2 zero-sum pattern of 3e-10 c at L3 (i 150..151, j 30..31), in x (code) | KILLED (14 x) |
| the same in y (code) | KILLED (12 x) |
| the touching settings' kutta_cell x (1 + 1e-6) (code) | KILLED (3.6e4 x) |

(Rerun 2026-12-02 with the tile projections; local MSVC 19.44 release.)

## 4. The NACA 65 fingerprints on AppleClang (tests/naca/test_naca65.cpp)

`kovach_sandercock and emery_base: unchanged by the herrig variant (fingerprints)` failed on macOS only
(run 46822778429, AppleClang, arm64): for kovach_sandercock 0.8 / 0.08, A = Σ x_i (i + 1) + y_i (i + 7) of
`sample_loop(40, 160)` differed by 1.04e-11 relative (bound 1e-12) and K = Σ κ_i (i mod 13 + 1) by 8.1e-10
(bound 1e-10). macOS had never run the tests before (its build stopped at the first compiler error).

**Root cause.** Clang contracts `a * b + c` into fused multiply-adds by default on arm64
(`-ffp-contract=on`); BladeGen's own sources do not set `-ffp-contract=off` (the ENIGMAgrid port does). The FMA
build reproduces the failure with the same magnitudes: A 1.0e-11 and K 8.1e-10 relative (`probe_naca`, every
sample of the four sections, local against FMA build). The largest sample deviation is at the Kovach TE, x =
0.995 (the taper's tangency to the TE circle): 5.5e-11 c (2.5e5 eps), curvature 1.3e-8 relative; the three
other sections move by at most 1.8e-12 c. The tangency construction amplifies rounding; the geometric
difference (5.5e-11 c) is negligible.

**Bounds**, per section, about 10 x the largest deviation measured, relative:

| section | A measured | A bound | K measured | K bound |
|---|---|---|---|---|
| kovach 1.2 / 0.10 | 1.3e-12 (FMA) | 1.5e-11 (11.5 x) | 4.7e-12 (FMA) | 1e-10, the former bound (21 x) |
| kovach 0.8 / 0.08 | 1.04e-11 (AppleClang), 1.0e-11 (FMA) | 1e-10 (9.6 x) | 8.1e-10 (both) | 1e-8 (12 x) |
| emery 1.2 / 0.10 | 1.3e-12 (FMA) | 1.5e-11 (11.5 x) | 1.0e-11 (FMA) | 1e-10, the former bound (10 x) |
| emery 0.8 / 0.08 | 4.2e-13 (FMA) | 5e-12 (12 x) | 4.1e-12 (FMA) | 1e-10, the former bound (24 x) |

The former A bound (1e-12) is restored for no section: the FMA build exceeds it for kovach 1.2 and emery 1.2
(1.3e-12) and leaves only 2.4 x for emery 0.8. The CI platforms' values (run 46869463123 / 46877642894, the test prints them), A / K relative:

| section | GCC CI | MSVC CI | AppleClang |
|---|---|---|---|
| kovach 1.2 / 0.10 | 6.4e-15 / 6.0e-14 | 2.3e-13 / 2.3e-12 | 2.9e-13 / 3.0e-12 |
| kovach 0.8 / 0.08 | 2.7e-13 / 1.5e-12 | 0 / 3.7e-16 | 1.04e-11 / 8.1e-10 |
| emery 1.2 / 0.10 | 6.6e-15 / 1.3e-13 | 2.3e-13 / 4.9e-12 | 2.9e-13 / 6.6e-12 |
| emery 0.8 / 0.08 | 2.7e-13 / 2.6e-12 | 0 / 1.6e-16 | 8.1e-14 / 8.0e-13 |

All within the bounds; the FMA build remains the largest for every section but kovach 0.8 / 0.08.
max_thickness and h(0.97) keep 1e-13 (they passed everywhere).

**Mutations.** KOVACH_TE_RADIUS x (1 + 1e-6): KILLED (A, K, h(0.97) for both kovach sections).
KOVACH_BLEND x (1 + 1e-6): SURVIVED, with the old bounds as well (1e-12, 1e-10): the fingerprint does not
resolve a 5e-9 change of the blend width, before or after.

## 5. The sanitizer job

Run 46678942017 (v1.0.5 head + the warning fixes): the single Debug + ASan/UBSan job, `-O0`, `ctest` serial,
`~[slow]` excluded (446 tests), was cancelled at GitHub's 6 h limit after 214 tests. The slowest tests at -O0
were the physical-thickness solves (3815 s, 2074 s, 1217 s, ...; 3.2 s in Release): Eigen without inlining.
`designer_self_test` timed out at its 300 s limit.

Changes, in the order the brief gave them:

1. `ctest -j 2` on the 4-core runner;
2. four shards: `ctest -I s,,4` runs tests s, s + 4, s + 8, ... (every test in exactly one shard; ctest's own
   numbering). `cli_build` read `cli_demo`'s output through an order-only `DEPENDS`; a shard holding only
   `cli_build` failed, so the two are now a ctest fixture (`FIXTURES_SETUP` / `FIXTURES_REQUIRED`): a shard
   holding `cli_build` runs `cli_demo` first (it also runs in its own shard);
3. `-O1` (`CMAKE_CXX_FLAGS_DEBUG = -g -O1` in the `linux-asan` preset), `-fsanitize=address,undefined
   -fno-omit-frame-pointer` unchanged (`-fno-sanitize-recover` was not used before and is not added);
4. `timeout-minutes`, about 2 x the longest job measured (runs 46841056137 and 46849540922, set-up to
   clean-up): the sanitizer shards took up to 52.1 min -> **120**; the Release jobs up to 48.0 min (Windows),
   44.4 (Linux, with a slow apt mirror), 29.9 (macOS) -> **100** (2.1 x).

The `~[slow]` test spec of the `linux-asan` preset is removed: every Catch2 test, the slow fits included, now
runs under the sanitizers: 456 tests in the four shards (114 each), against 446 before (10 `[slow]` tests were
excluded); the 2 Python tests (`python_bindings`, `python_notebooks`) are not built in the sanitizer job
(`BLADEGEN_BUILD_PYTHON=OFF`, as before) and run in the Release jobs.

Run 46815694690 (four shards, -O1, -j 2), Test step per shard: 12.5 min (shard 1), 37.6 min (2), 31.0 min (3),
16.8 min (4), plus 13 to 17 min of build each; no `runtime error:` or `AddressSanitizer` report in any shard.
The slowest single tests: `run file: an ENIGMAgrid H-grid run saved, loaded, and run again` 891 s,
`general solver: exit_mesh, on_pass and cancel` 759 s, `inverse fit of the published NACA 65-(12)10
coordinates` 569 s.

Run 46829305990 (the same layout, every test, the slow fits included): Test step per shard 12.1 min (shard 1),
20.7 min (2), 29.5 min (3), 28.4 min (4), build 11 to 18 min; 455 of the 456 tests pass, no sanitizer report.

**`designer_self_test`** exceeds a 300 s `TIMEOUT` under the sanitizers: 300.1 s in shard 3 (two tests at a
time); run alone in the same job (a temporary timed step, `timeout 3000`), it completes correctly ("113 view
renders OK") in **300 s**; in run 46841056137 it passed at 297.4 s. It took 110 s at -O0 on 2026-11-25
(6ebaa94, before the PS & Thickness tab's physical edits joined the self-test) and 12 s in Release now.
Decision (2026-12-02): full coverage under the sanitizers, no reduced variant; its `TIMEOUT` is **900 s when
`BLADEGEN_ENABLE_ASAN` is on** (apps/designer/CMakeLists.txt), the value `designer_turbolenza_self_test` has,
3 x the 300 s it takes alone; **300 s otherwise** (the Release jobs, unchanged).

## 6. Not verified

* WSL could not start (the ext4.vhdx was locked by another process), so GCC 13 ran only on CI; the local GCC
  checks used msys2 GCC 16 (compile only, the CI flags).
* The bounds rest on the platforms measured (local MSVC, MSVC CI, GCC CI, AppleClang CI, the FMA build). Another
  compiler or math library may round more differently; the margins (8.9 to 9.6 x; 3.7 x for the fit's RMS and 9.6 x for its profile) are
  the only allowance for that.
* AppleClang's per-sample deviations of the NACA sections were not dumped; the FMA build stands in for them
  (the same A and K deviations).
* The FMA build is a local experiment. The probes (`probe_fit`, `probe_hgrid`, `probe_diff`, `probe_naca`) and
  the residual-scale instrumentation are in `docs/turbolenza/ci_probes/` (README.md there: how to build and run
  them; `-DBLADEGEN_BUILD_CI_PROBES=ON`, off by default, not built in CI).
* `designer_turbolenza_self_test` failed once on macOS (run 46829305990, attempt 1: "the H-grid live preview did
  not build exactly once", 3 changes -> 1 build but the mesh not current) and passed in run 46822778429 on the
  same designer code, and again on the rerun of the job (attempt 2, all 458 tests): a timing-dependent check of
  the 250 ms debounce, not touched here. It also failed once locally (MSVC 19.44, Windows 11, a full ctest
  under load, 2026-12-02) and passed when run again alone.
