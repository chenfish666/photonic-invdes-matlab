# photonic-invdes-matlab

[中文說明](README.zh-TW.md)

Electromagnetic solvers and adjoint-based inverse design for passive photonic devices, written in MATLAB, with GPU
acceleration (CUDA) of the 3D solver:

- a **3D FDTD** engine on a Yee grid with CPML, with a MATLAB reference core (CPU or `gpuArray`) and a
  **CUDA core** (MEX) that runs the same update equations;
- a **2D FDFD** engine (TE, stretched-coordinate PML, sparse direct solve);
- **discrete waveguide mode solvers** built from the same discrete operators as the simulators;
- **adjoint gradients** derived from the discrete update equations.

## Layout

| Folder | Contents |
|---|---|
| `core/` | Device-independent engine. Input: grid, per-cell permittivity / conductivity, sources, monitors. Output: frequency-domain fields, overlaps, fluxes and the gradient with respect to per-pixel permittivity and conductivity. |
| `examples/straight_waveguide/` | Minimal use of the 3D core with a hand-built scene. |
| `examples/grating_coupler/` | The grating-coupler example: design parameterization, scene, reference simulations, metrics, objective, 2D and 3D optimization loops and run tools. |
| `tests/` | Checks of the engines and of the example (`runAllTests`). |
| `docs/` | [Theory notes](docs/theory.md), [verification](docs/verification.md), [performance](docs/performance.md). |
| `compat/octave/` | Small shims to run the CPU paths under GNU Octave (not on the path by default). |

## Requirements

- MATLAB (developed and tested with R2026b). The 2D engine and the 3D reference core need base MATLAB only.
- GPU runs: Parallel Computing Toolbox, an NVIDIA GPU and the CUDA toolkit to compile the CUDA core
  (`fd3_buildCoreMex`, tested with CUDA 13.1 on compute capability 7.5 and 8.9).
- Optional: Image Processing Toolbox and the Python package `imageruler` (feature-size measurement),
  Symbolic Math Toolbox (one test), WGMODES (independent mode-solver check).

## Quick start

```matlab
setupPaths
run_straight_waveguide                     % 3D core on the CPU: mode injection into a straight wire
runAllTests('fast')                        % design chain and 2D checks (seconds to minutes)
fd3_buildCoreMex                           % compile the CUDA core for the selected GPU
run_straight_waveguide(struct('core', 'mex', 'prec', 'single'))
```

`examples/straight_waveguide/run_straight_waveguide.m` builds its grid, CPML profiles and permittivity by hand and
calls only `core/` functions.

## Hardware used and timings

| | Machine A | Machine B |
|---|---|---|
| GPUs | 2 x NVIDIA Quadro RTX 6000 (24 GB) | 2 x NVIDIA RTX 6000 Ada (48 GB) |
| CUDA core, production grid, 1 wavelength | 35.1 ms/step | 17.1 ms/step |
| same, 21 monitored wavelengths | 40.6 ms/step | 20.0 ms/step |

Production grid of the grating-coupler example: 825 x 375 x 386 cells (1.2e8 nodes, half domain with a
y-symmetry plane, 20 nm cells). GPU memory 5.1 GB for one wavelength (about 42.5 bytes per node), 10.1 GB for the
full domain without symmetry. Two GPUs used at the same time run at the same speed as one (ratio 0.9998 to 1.0019).

| Task | Time |
|---|---|
| One optimization iteration (3 forward + 1 adjoint simulations on 2 GPUs) | about 25 min on machine B |
| 2D objective with gradient (405,480 unknowns, 3 variants) | 14.7 s on the CPU of machine A |

More in [docs/performance.md](docs/performance.md).

## Verification

Selected checks, relative differences unless stated otherwise (details and conditions in
[docs/verification.md](docs/verification.md)):

| Check | Result |
|---|---|
| 3D adjoint gradient vs central finite differences (reference core, double, per pixel) | <= 1.1e-7 |
| CUDA core (single) vs reference core (double), gradient | 5.5e-8 |
| Vacuum: flux out of a closed box vs work done by the source | 1.5e-13 |
| Discrete mode injected into a straight waveguide: modal power vs Poynting flux / backward power | <= 5.5e-7 / -82.5 dB |
| Discrete mode solver vs WGMODES (440 x 220 nm wire, 5 nm grid) | 9.1e-4 (n_eff) |
| Half domain (symmetry plane) vs full domain | 5.6e-14 (CE), 3.0e-14 (gradient) |
| Thin 3D slice vs 2D FDFD | 1.1e-4 (CE) |
| Reciprocity (fiber -> waveguide vs waveguide -> fiber), production size | 6.9e-5 |
| Quadro RTX 6000 vs RTX 6000 Ada (production grid, binarized 500 x 500 pixel map) | <= 4.3e-8 (CE) |
| 2D adjoint gradient vs finite differences | 1.5e-8 (direction), <= 3.4e-6 (pixel) |

## Citation and license

If you use this code in academic work, please cite it (see [CITATION.cff](CITATION.cff)).
Released under the MIT License ([LICENSE](LICENSE)).
