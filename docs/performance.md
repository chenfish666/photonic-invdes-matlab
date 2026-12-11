# Performance

## Hardware

| | Machine A | Machine B |
|---|---|---|
| GPUs | 2 x NVIDIA Quadro RTX 6000, 24 GB, compute capability 7.5 | 2 x NVIDIA RTX 6000 Ada Generation, 48 GB, compute capability 8.9 |
| CPU | 32 cores / 64 threads | 16 cores / 32 threads |
| Software | Linux, MATLAB R2026b, CUDA 13.1 | same |

## 3D CUDA core

Production grid of the grating-coupler example: 825 x 375 x 386 cells = 826 x 376 x 387 nodes (1.2e8), 20 nm cells,
half domain (PEC symmetry plane at y = 0), 25-cell CPML, about 67 plane-monitor components. Fields in single
precision, running DFT accumulators in double precision. Medians of 7 x 100 steps.

| | Machine A | Machine B |
|---|---|---|
| Time per step, 1 wavelength | 35.1 ms | 17.1 ms |
| Time per step, 21 wavelengths | 40.6 ms | 20.0 ms |
| One simulation incl. setup and read-out (forward / adjoint) | 35.3 / 33.9 ms per step | 17.3 / 16.6 ms per step |
| GPU memory, 1 / 21 wavelengths | 5.1 / 6.2 GB | same |
| Full domain (826 x 751 x 387 nodes), memory | 10.1 GB | same |

- Memory is about 42.5 bytes per node: 36 B for six single-precision field components and three update-coefficient
  arrays, the rest for CPML auxiliary fields, accumulators, monitors and sources.
- One simulation per GPU; two GPUs used at the same time run at the same speed as one (ratio 0.9998 to 1.0019).
- Small test scene: reference core 127 ms/step (CPU, double) and 59 ms/step (`gpuArray`, double), CUDA core
  2.5 ms/step.

## Steps per simulation

A run stops when the residual r = sqrt(U/Umax) of the field energy U falls below a threshold (1e-4 inside the
optimization loop, 1e-6 for measurement runs), checked every 200 steps, with a cap of 80000 steps.

| Case | Steps |
|---|---|
| Vacuum reference run | 7000 |
| Straight-waveguide reference run | 80000 (cap; r = 1.1e-6, threshold 1e-6) |

## Optimization wall time (grating-coupler example)

| Task | Time |
|---|---|
| Reference simulations of the scene (vacuum 7000 steps + straight waveguide with a 32000-step cap; computed once and cached) | 1379 s (machine A), 655 s (machine B) |
| One iteration: 3 forward + 1 adjoint simulation on 2 GPUs | about 25 min (machine B) |

## 2D FDFD engine

405,480 unknowns (930 x 436 grid, 20 nm, 1 um SC-PML). On the CPU of machine A (sparse LU, idle machine, 32 threads):

| Task | Time |
|---|---|
| LU factorization | 3.95 s |
| One right-hand side | 0.44 s |
| Objective with gradient, 3 robust variants (forward and adjoint share one factorization each) | 14.7 s |
