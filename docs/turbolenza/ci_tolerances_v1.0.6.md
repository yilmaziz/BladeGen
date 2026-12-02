# CI tolerances (v1.0.6): three regression tests that were exact on one platform

v1.0.5 added three regression tests that compared results bit for bit, or to a margin far below the
algorithm's own resolution, against values recorded with MSVC on the author's Windows 11 machine:

| test | what it compared | first CI failure (run 46678942017) |
|---|---|---|
| `Dunavant preset: the hard-coded fit agrees with a fresh fit_layer (TE excepted)` | 19 fitted parameters, margin 1e-6 | GCC 13 and MSVC 19.44 CI: t_te, shape_te, le.beta_deg, le.d_beta_ps_deg, le.stretch_ab |
| `diffusion: the run report and run_summary.json of 98b96d9 are unchanged` | every run_summary.json leaf as a string, every report line | 58 leaves; the report line `‖F Psi − Q‖_inf : 5.551e-16` |
| `hgrid mesh: the touching layout is the grid of 278247a, bit for bit` | an FNV-1a hash of the node bits | every level |

All three pass with every compiler on the recording machine (MSVC 19.44 and 19.51, the same bits), and fail
with the same compiler (MSVC 19.44.35207) on the CI runner. This page shows that the differences are
floating-point rounding, not an algorithm defect, and derives the bound each test now uses.

**Notation.** eps = 2^-52 = 2.22e-16 (`std::numeric_limits<double>::epsilon()`), u = eps / 2 (unit roundoff),
c = chord. "Platforms" below: **local** = MSVC 19.44 / 19.51, Windows 11 (the reference); **GCC CI** = GCC 13,
glibc, Ubuntu 24.04; **MSVC CI** = MSVC 19.44, Windows Server 2022 (other UCRT math library);
**FMA build** = the local MSVC 19.44 compiler with `/arch:AVX2 /fp:contract` (every `a * b + c` rounded once
instead of twice), a pure floating-point perturbation of every operation, built and run locally.

Every measurement below was made with the probes `probe_fit`, `probe_hgrid` and `probe_diff` (local, not
committed: they call the library functions the tests call) and with the temporary CI dumps of run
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

The CI deviations are of the size a one-ulp perturbation of the
inputs produces. The RMS (the fit's objective) and the profile agree to 4e-8 and 5e-7 c: the fit determines
the profile, not its parameters.

**Is it a defect?** The fit is iteration-limited by design (`NacaFit.hpp`: "two LM stages of 40
iterations ... more iterations do not improve it"). Continuing it does not make the parameters
reproducible: 6 more stages of 400 iterations from the production result still end on "max iterations",
lower the cost by only 1.1e-6 relative, and move the parameters by up to dz = 1.5e-3 and the profile by
1.7e-5 c. Tightening the convergence would therefore not give reproducible parameters at a usable cost, and
it would change the production fit. **This is reported as a finding (the parameters of an iteration-limited
fit on an ill-conditioned objective are not reproducible across platforms), not changed.**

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
3. **The fresh fit's RMS** within **1e-6 relative** of (2). Derivation from the stopping rule: the fit stops
   at a point on a descending trajectory; two stopping points of the same iteration on two platforms differ
   in RMS by at most what the iteration still has to descend. One more stage of 40 iterations lowers the RMS
   by 6.7e-8; 2400 more iterations lower the cost by 1.1e-6 (RMS 5.6e-7). Bound: 1e-6. Measured: <= 5.4e-8
   (20 seeds), 4.1e-8 (MSVC CI), 2.4e-8 (GCC CI): margin 18.
4. **The fresh profile** within **5e-6 c** of the reference profile (largest distance between the two
   closed contours, both ways). Derivation: one more stage of 40 iterations moves the profile by 4.7e-6 c, the
   resolution of the stopping rule. Measured: <= 5.4e-7 c (20 seeds), 5.2e-7 c (MSVC CI), 1.75e-7 c (GCC CI):
   margin 9.6. The distance's own floor (polyline sagitta at the LE, kappa ~ 75 / c, 4000 segments): 3.0e-9 c,
   measured between identical profiles.

### Mutations (local MSVC 19.44 release, the test run alone)

| mutation | effect | result |
|---|---|---|
| reference le.radius + 1e-6 | RMS of the reference here 1.1e-5 relative (check 2), RMS deviation 1.1e-5 (check 3) | KILLED (3 checks) |
| reference te.radius + 1e-6 | RMS 1.7e-5 relative, profile distance 4.1e-6 c | KILLED (2 checks) |
| reference le.beta_deg + 1e-6 | RMS of the reference 7.6e-9 relative > 1e-11 (check 2) | KILLED (2 checks) |
| `naca65_fit_options`: 1 stage instead of 2 (production code) | RMS 4.2e-7, profile 1.7e-6 c | **SURVIVED**: within one stage's progress, by construction of the bound |

A change of the fit itself by less than one stage of iterations is below what the test can see with a bound
derived from the stopping rule. A bound derived from the measured noise instead (8 x 5.4e-8 = 4.3e-7 RMS)
would sit at the size of that mutation; this was not adopted (see open questions).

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

The most sensitive leaves are the TE flow angles of the Kutta form, angles of two nearly equal wall-speed
vectors; all physical results (Mach numbers, pressures, angles) differ by < 1e-12 relative. The relative
deviations of the "change" leaves (`/results/final_pass/*_change`, up to 4e-7 relative) are absolute
deviations of ~1e-14 on values that are themselves last-pass increments; the scale handles them. The old
report line `‖F Psi − Q‖_inf : 5.551e-16` is a pure rounding value (2.5 eps).

### Bound

`|now - ref| <= 65536 eps · max(|ref|, scale)` = 1.46e-11 · max(|ref|, scale). 65536 eps is the power of two
at least 8 x the largest measured deviation (7363): margin 8.9. Arrays are compared element by element;
integers, strings, booleans and null exactly (a platform that needed another pass would differ by the last
pass's change, ~1e-7, and is reported). Report lines: the text with every number replaced by `#` equal,
integers equal, each printed decimal number within the same bound with scale 250 (the largest leaf scale)
plus one unit of its last printed digit (two prints of values within the bound round at most that far
apart). `/started` and `/runtime/logical_cpus_available` are skipped as before.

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
| reference /results/iterations 184 -> 185 | KILLED |
| the case's kutta_relaxation x (1 + 1e-6) (code) | KILLED (30 checks; 2.1e4 x the bound) |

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

(coordinates in chords, |x|, |y| <= 1.9.) A bit hash cannot hold across platforms; the node deviations are
rounding of the size the construction's conditioning predicts.

### What the test now compares, and the bounds

* **Topology exactly** (counts, segments, tags: integers), as a fingerprint recorded with the nodes.
* **L0, built and rebuilt, node by node** against `tests/turbolenza/regression/hgrid_touching_278247a/`
  (`L0_built.txt`, `L0_rebuilt.txt`, 17 digits), within **kNodeTol = 4096 eps = 9.1e-13 c** per coordinate:
  the power of two at least 8 x the largest measured deviation (433 eps): margin 9.5.
* **L0 .. L3, every column and every row**: the sums of x and of y against the recorded sums
  (`line_sums.txt`), within n kNodeTol + 2 (n - 1) u Σ|a| (n nodes, each within kNodeTol, plus the
  rounding bound of both summations). A node moved by more than that moves its column's and its row's sum.
  Storing L1 .. L3 node by node would add 3.5 MB; the sums take 87 kB.
* 278247a's bit fingerprints are printed, with "yes" on the recording platform: informational, not a gate.
* The reference files are written by the hidden test `hgrid mesh: write the touching layout's reference`
  (`[.generate]`), which refuses to write unless the node bits are 278247a's.

### Mutations

| mutation | result |
|---|---|
| one L0 node (n = 1000) of the reference moved by 1e-6 c | KILLED |
| one L3 column sum of the reference + 1e-6 | KILLED |
| the touching settings' kutta_cell x (1 + 1e-6) (code) | KILLED (1.1e5 x the node bound) |

## 4. Not verified

* WSL could not start (the ext4.vhdx was locked by another process), so GCC 13 was run only on CI; the local
  GCC checks used msys2 GCC 16.
* AppleClang deviations: see the CI run in the branch's report (macOS had not run the tests before).
* The FMA build and the probes are local experiments; their sources are not committed.
