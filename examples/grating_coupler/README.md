# Grating-coupler example

All parameters are in `params/gcParams.m` (device, 2D engine, optimizer) and `params/fd3_params.m` (3D scene and loop).

## Entry points

| File | Purpose |
|---|---|
| `optimize/gc2dOptimize.m` | 2D optimization of the xz cross-section (Adam) |
| `optimize/gcConfigBaseline.m`, `gcConfigCoarseScreen.m`, `gcConfigContinuation.m` | configurations of 3D runs: 20 nm grid from a uniform start, 44 nm coarse grid, one continuation stage on the 20 nm grid at fixed alpha_a and beta = 32 from a design in a `.mat` file (`xi0Path`) |
| `optimize/fd3_optMainResume.m`, `run_supervised.sh` | 3D optimization run with checkpoints and restart |
| `scene/fd3_xiConvert.m` | design transfer between the 2D, coarse and 20 nm grids |
| `measure/fd3_measureFinal.m` | binarized variants over a wavelength list, with the power budget |
| `tools/fd3_exportDesign.m`, `tools/fd3_exportField.m` | layout and field export |

Each 3D run lives in a run directory created by `optimize/startRun.m`. `fd3_optMainResume('init', runDir, cfg)`
freezes the configuration (`cfg` from `gcConfigBaseline`, `gcConfigCoarseScreen` or `gcConfigContinuation`; the
directory must contain a `RUN_NOTES.md` file), and `optimize/run_supervised.sh <runDir>` executes it, restarting
MATLAB after a crash and resuming from the last checkpoint. The configurations set two GPUs (`gpuList = [1 2]`) and
the CUDA core in single precision. Each pool worker takes a lock file in `~/.fd3_gpulocks` and refuses a GPU on which
another process runs unless `FD3_GPU_COEXIST=1`.
`fd3_optMainResume('retune', ...)` changes the iteration limit or stop rules of a frozen run; a file named `STOP` in
the run directory ends it after the current iteration.

## Folder contents

| Folder | Contents |
|---|---|
| `params/` | parameter tables |
| `parameterization/` | design variable -> per-pixel permittivity and conductivity and the gradient back: conic filter, tanh projection, robust variants, artificial damping, binarization, gray fraction, feature size |
| `scene/` | 2D and 3D scene builders, coarse-grid variants, small test scenes, monitor layout, design resampling |
| `sim/` | design-independent reference simulations (vacuum, straight waveguide), single-simulation driver, GPU pool |
| `measure/` | coupling efficiency, reflections, power budget, spectra, binarized measurement, feature size |
| `objective/` | 2D and 3D objectives (worst case over variants, adjoint gradient back to the design variable) |
| `optimize/` | 2D and 3D optimization loops, run configurations, checkpoints, logs, launch scripts |
| `tools/` | export (layouts, ParaView volumes, field slices), plots, checkpoint measurement |
