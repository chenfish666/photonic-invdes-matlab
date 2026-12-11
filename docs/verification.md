# Verification

Numbers measured with this code in MATLAB R2026b. "Reference core" is the MATLAB implementation (`fd3_coreRef`),
"CUDA core" the MEX (`fd3_core_mex`). Small test scenes are reduced copies of the grating-coupler scene
(`fd3_testScene`) with the same material rule, mostly on the 20 nm grid (the anisotropic variants use 40 nm cells in
x and/or y).
Relative differences unless stated otherwise.

## 3D FDTD engine

| Check | Conditions | Result |
|---|---|---|
| Adjoint gradient vs central finite differences, per pixel | reference core, double, small scenes, alpha_a = 0 / 0.5, isotropic and anisotropic cells, step 1e-3 in xi | 6.9e-10 to 1.1e-7 |
| Adjoint directional derivative vs finite differences | same | 2.3e-9 |
| CUDA core (single) vs reference core (double), gradient | small scene | 5.5e-8 (direction cosine 1.0000000000) |
| Directional derivative at production size | gray random design, forward run to residual 1e-6, adjoint capped at 130000 steps | 1.3e-5 |
| Same, all runs truncated at 58000 steps | | 9.4e-4 |
| Vacuum Poynting theorem: flux out of a closed box vs work done by the source | reference core, double | 1.5e-13 |
| Power-budget identities (two exact discrete identities) | double / CUDA core | ~1e-12 / <= 2.1e-8 |
| Power-budget closure (sum of all channels - 1) | production grid (825 x 375 x 386 cells), binarized 500 x 500 pixel map, 1310 nm | <= 1.9e-4 |
| Mode injected into a straight 440 x 220 nm wire: modal power / Poynting flux - 1 | 3 downstream planes | <= 5.5e-7 |
| Same: backward-launched TE0 power | | 5.6e-9 (-82.5 dB) |
| Discrete mode solver vs WGMODES (TE0 n_eff, 440 x 220 nm wire, 1310 nm) | both at 5 nm | 9.1e-4 |
| n_eff convergence of the discrete mode solver | 20 / 10 / 5 nm | 2.59502 / 2.59215 / 2.59140 (order 1.96) |
| Half domain (PEC symmetry plane) vs full domain | reference core, double, symmetric design | 5.6e-14 (CE), 3.0e-14 (gradient) |
| Same | CUDA core, single | <= 4.7e-8 (scalars), 3.6e-9 (gradient) |
| CUDA core vs reference core: frequency-domain monitor data | 3 small scenes, 2000 steps | <= 2.8e-7 |
| Thin y-periodic 3D slice vs 2D FDFD | uniform grating | 1.1e-4 (CE), 6.0e-7 (waveguide reflection) |
| Reciprocity: fiber -> waveguide vs waveguide -> fiber | thin slice / production size / production size with a binarized 500 x 500 pixel map | 5.1e-5 / 6.9e-5 / 7e-5 |
| All-air design: upward power vs angular-spectrum calculation of the layer stack | production size | up 0.106340 vs 0.106508 |
| CE on Quadro RTX 6000 vs RTX 6000 Ada | production grid (825 x 375 x 386 cells), binarized 500 x 500 pixel map, 3 variants, residual 1e-4 | <= 4.3e-8, identical step counts |
| Repeated measurement of the same binarized 500 x 500 pixel map | production grid, same GPU | bit-identical |
| Two-GPU parallel evaluation vs sequential | small scene | identical (0 difference) |
| Checkpoint / resume of the optimization loop vs uninterrupted run | small scene | bit-identical |
| CUDA core (single) vs reference core: raw time-domain fields, max abs difference / max abs field | small scenes, 2000 steps | 1e-4 to 1.4e-2 |
| CE and gradient error when stopping at residual r = sqrt(U/Umax) = 1e-4 | gray random test design | about 2e-4 (CE) and 1e-3 (gradient) |
| Reciprocity with the source-plane projection definition of the fiber side (`fibDef = 'proj'` in `fd3_measure`) | smallest test scene, 0.3 um beam waist | 3.5e-2 |
| Straight-waveguide reference run at production size: residual r at the 80000-step cap | threshold 1e-6 | 1.1e-6 |

## 2D FDFD engine

| Check | Result |
|---|---|
| Vacuum: work done by the source vs flux out of a box around it | 1.9e-16 |
| Power-budget closure / discrete identities (uniform grating) | -2.4e-5 / 2.3e-15 |
| Reciprocity (uniform grating, lossless) | 4.3e-4 |
| Adjoint gradient vs finite differences (500-pixel problem) | 1.5e-8 (direction), 7.7e-7 to 3.4e-6 (pixel) |
| PML reflection: guided mode / plane wave | 2.3e-14 / 2.7e-15 |
| CE change when thickening the PML from 1.0 to 1.5 um | 1.5e-6 |
| Discrete port source: downstream modal power / injected mode power - 1 | <= 1e-13 |
| 220 nm slab, normal incidence, transmission vs Airy formula (absolute) | 2.1e-2 / 5.3e-3 / 1.3e-3 at 20 / 10 / 5 nm (second order) |
| Lossy slab (damping as conductivity) vs Airy, T, R, A (absolute) | 1.9e-3 at 20 nm |
| Discrete slab TE0 n_eff vs analytic | 2.99411 vs 2.97905 at 20 nm |
