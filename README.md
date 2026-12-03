# ITURBO

**An integrated turbomachinery design suite: blade generation, blade-to-blade meshing and flow analysis in
one C++ program.** You design a compressor blade row, take one of its sections into a cascade, mesh the
passage and solve the compressible blade-to-blade flow, with the same geometry all the way through.

[![CI](https://github.com/yilmaziz/ITURBO/actions/workflows/ci.yml/badge.svg)](https://github.com/yilmaziz/ITURBO/actions/workflows/ci.yml)
![C++23](https://img.shields.io/badge/C%2B%2B-23-blue) ![OCCT](https://img.shields.io/badge/OpenCASCADE-7.6%20%7C%207.9-green)
![platforms](https://img.shields.io/badge/platforms-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

<p align="center">
  <img src="assets/designer.png" width="98%" alt="BladeGen Designer, the main window of ITURBO"/>
  <br/><em>BladeGen Designer, the main window: the parameter panel on the left; the meridional metal-angle
  contour, the 3-D blade, the blade-to-blade view, the curvature and the angle / thickness plots of all layers
  on the right.</em>
</p>

## What is in it

| Module | What it does | Where |
|---|---|---|
| **BladeGen**: geometry | Meridional channel, five design layers (NACA 65 series or custom C2 profiles), stacking and re-stagger, curvature-quality checks, inverse fit to published coordinates, C2 NURBS solid with a rolling-ball hub fillet, STEP / IGES / STL export, section export for meshers | `src/math`, `profile`, `naca`, `blade`, `design`, `fit`, `occt`, `io` |
| **Mesher** | Aungier's blade-to-blade grid (five standard levels) and the ENIGMAgrid H-grid (a port of ENIGMAgrid's spacing, boundary curves, Coons fill, quality metrics and H-grid topology) | `src/turbolenza/Grid*`, `src/enigma` |
| **TURBOlenza**: solver | Compressible potential flow in a cascade (Aungier 2003, Ch. 5) with the Kutta condition, a coupled boundary layer (Sec. 5.6), diffusion indicators and a mesh-independence study | `src/turbolenza` |

All three run in one window program, **BladeGen Designer** (C++ / Qt 6). TURBOlenza opens from its menu
(*TURBOlenza → TURBOlenza...*) and works on a copy of one design layer, so solver experiments never change
the 3-D design. The geometry also has a command-line tool (`bladegen`), a Python module (`import bladegen`)
and Jupyter notebooks.

```
 BladeGen (geometry)             Mesher                           TURBOlenza (solver)
 channel, layers, profiles ──▶  Aungier grid or ENIGMAgrid ──▶  potential flow, Kutta, boundary layer
 3-D solid, STEP, sections       H-grid on the cascade section    Mach / pressure, loading, β_out, D_eq, DF
```

## Quick start

You need [Miniforge / Miniconda](https://conda-forge.org/download/) and a C++ compiler: Visual Studio 2022 or
later with *Desktop development with C++* on Windows, GCC 13+ on Linux, the Xcode command-line tools on macOS.

```bash
git clone https://github.com/yilmaziz/ITURBO.git
cd ITURBO
conda env create -f environment.yml        # OCCT 7.9, Qt 6, Eigen, Catch2, pybind11, Ninja, JupyterLab
```

Open the program. The first run builds it (a few minutes); later runs start at once.

```bat
:: Windows (cmd or PowerShell, in the repository folder)
tools\designer.cmd                 :: optional: a design .json ; --rebuild after changing C++ code
```

```bash
# Linux / macOS (needs a desktop session)
conda activate bladegen
bash tools/designer.sh
```

For the solver, follow the step-by-step guide in [docs/turbolenza/README.md](docs/turbolenza/README.md):
Blade → Cascade → Mesh → Solver → Run → post-processing. The window opens on the NACA 65-(12A10)10 cascade of
Dunavant (1955), with his measured loading available as an overlay.

The geometry notebooks open with `tools\jupyter.cmd` (Windows) or `bash tools/jupyter.sh` (Linux / macOS).

## Highlights

**Geometry**
- Profiles are built in the conformal (m′, θ) plane and mapped onto the stream surfaces, after the DLR
  parameterization (Voß et al., *Computers and Fluids* 292, 2025), so angles in (m′, θ) are true flow angles.
- The NACA 65-(Cl0 A10) series with a C2 monotone-curvature leading edge, in the Emery, Kovach–Sandercock and
  Herrig round-TE variants. The Emery section equals TURBOlenza v1's frozen geometry to 5·10⁻⁸ chord.
- The curvature of both sides, from LE to TE, is checked on every change; S-shaped edges, loops and
  self-intersections are reported in the views.
- NASA Rotor 67 rebuilt from its 14 published sections (TP-2879): 3-D RMS 1.6–16 µm.
- A C2 periodic NURBS skin (OpenCASCADE's own periodic interpolation is only C1 at the seam).

**Mesh and solver**
- A C++ port of the verified TURBOlenza v1 Python solver: on the M1 0.65 medium case both give 254 passes and
  β_out 23.5712°.
- Two grid families: Aungier's (first and last blade nodes inside the passage, his Fig. 5-5) and the ENIGMAgrid
  H-grid, solved by a general curvilinear operator.
- Kutta conditions after Aungier 2003 Eq. 5-34 (default) or Aungier 2000 Eq. 13-58, and Gostelow's rounded-TE
  closure as a study option.
- A boundary layer coupled one way, or two way by transpiration, compared with Aungier's Fig. 5-15.
- The equivalent diffusion ratio, the de Haller number and Lieblein's diffusion factor on the contour plot.
- Eigen SparseLU, or Intel MKL PARDISO when it is installed; 1 to 10 cores.
- Runs are saved to disk and loaded back without re-solving.

## Status and known issues

The current release is **v1.0.6**. Before you use solver results, read the *Known issues* and *Known
limitations* of v1.0.5 and v1.0.6 in the [CHANGELOG](CHANGELOG.md). The main ones:

- On a symmetric section at zero incidence, the Aungier grid gives β_out 2–3° instead of 0. This may bias
  every Aungier-grid result; it is under investigation.
- The H-grid levels do not yet refine one geometry, so an H-grid level study is not a grid-convergence result.
- The verification of the general operator is still open.
- Aungier (2003) Ch. 6 (correlations), Ch. 7 (through-flow) and Ch. 8 (end-wall boundary layers) are library
  code with tests. The program does not use them yet, and they are still under review.

Planned: the quasi-3D analysis of Aungier Ch. 12, which couples the through-flow and the blade-to-blade solver
on several stream sheets.

## Build and test

```bat
tools\win_dev.cmd windows-msvc-release        :: Windows: finds Visual Studio, configures, builds, runs ctest
tools\win_dev.cmd python                      :: + the Python module and the notebook tests
```

```bash
bash tools/linux_dev.sh linux-release         # Linux; macos-release on macOS
```

Dependencies: CMake ≥ 3.25, Ninja, a C++23 compiler, OpenCASCADE ≥ 7.6, Eigen 3, Qt 6 Widgets (for the
designer), nlohmann/json, Catch2 3, and pybind11 for Python. Every preset builds with warnings as errors.

| Platform | Compiler | OpenCASCADE | CI |
|---|---|---|---|
| Windows 10 / 11 x64 | MSVC 19.4x (VS 2022), 19.5x (VS 2026) | 7.9 (conda-forge) | ✓ |
| Linux x86-64 (Ubuntu 24.04) | GCC 13 (apt), GCC 16 (conda) | 7.6 (apt), 7.9 (conda) | ✓, also ASan + UBSan |
| macOS arm64 | AppleClang | 7.9 (conda-forge) | ✓ |

Every public function is tested against a closed form, a published value or its own defining equation, plus
invalid input. CI runs the tests on all three platforms and under the sanitizers, renders every designer view
offscreen and runs a self-test of the TURBOlenza window.

## Documentation

| Document | Content |
|---|---|
| [docs/bladegen.md](docs/bladegen.md) | Geometry: pipeline, parameter families, profile continuity, quality checks, NACA 65 series, designer details, Rotor 67, command line, Python, tests, what the port found |
| [docs/turbolenza/README.md](docs/turbolenza/README.md) | The TURBOlenza window step by step; boundary layer, Kutta forms, diffusion indicators, parallel solve |
| [docs/turbolenza/PORT.md](docs/turbolenza/PORT.md) | How the C++ solver matches the v1 Python solver; open items |
| [docs/turbolenza/mesh_format.md](docs/turbolenza/mesh_format.md) | The `turbolenza.mesh` JSON format for external grids |
| [src/enigma/PORT.md](src/enigma/PORT.md) | What is ported from ENIGMAgrid, and from which commit |
| [CHANGELOG.md](CHANGELOG.md) | Release notes, known issues and limitations |

## Relation to the other projects

- **ENIGMAgrid** is a separate C++20 multi-block blade-to-blade mesher, written from the published
  grid-generation literature. ITURBO holds a verbatim copy of the modules its H-grid needs (`src/enigma`), and
  ENIGMAgrid reads ITURBO's blade sections through the versioned `bladegen.sections` JSON
  (`bladegen export-sections`).
- **TURBOlenza v1** is the original Python blade-to-blade solver. Its geometry (the NACA 65 cascade) and its
  solver now live here in C++, matched to round-off.

The name `bladegen` stays inside the code (namespace, build targets, conda environment, Python module, file
formats): BladeGen is the geometry module of ITURBO, and saved design files stay readable.

## License

ITURBO is free software under the **GNU General Public License v3.0 or later** ([LICENSE](LICENSE)), the same
license as the ITU-TUMAM BladeGen that its geometry module follows. Third-party libraries keep their own
licenses: OpenCASCADE (LGPL 2.1 with exception), Qt (LGPL 3), Eigen (MPL 2.0), nlohmann/json (MIT), Catch2
(BSL 1.0), pybind11 (BSD). The Rotor 67 tables in `data/rotor67` are transcribed from NASA TP-2879 (a US
government publication).

## Layout

```
src/math … src/io   BladeGen geometry library (see docs/bladegen.md)
src/turbolenza      TURBOlenza solver library: cascade, grids, potential flow, Kutta, boundary layer,
                    general curvilinear operator, Aungier Ch. 6 / 7 / 8, run files
src/enigma          the ENIGMAgrid port (math, core, quality, geometry, topology.hgrid)
apps/               bladegen CLI, rotor67; apps/designer: BladeGen Designer (Qt 6) and its TURBOlenza window
python/             pybind11 module, notebook helpers, notebooks, pytest
tests/              Catch2 tests per layer, reference data
docs/               module documentation
data/rotor67        NASA TP-2879 blade sections and flowpath (transcribed)
tools/              launchers (designer, jupyter), win_dev.cmd, linux_dev.sh, reference generators
```
