function D = fd3_defaults()
%FD3_DEFAULTS  Default settings of the 3D FDTD engine.
%   D = FD3_DEFAULTS() returns a struct with fields
%     .fd3_src_tau      width tau of the modulated Gaussian pulse (um/c)
%     .fd3_src_t0f      pulse center t0 = fd3_src_t0f * tau
%     .fd3_resid_tol    stop when sqrt(U/Umax) falls below this value
%     .fd3_resid_every  steps between field-energy evaluations
%     .fd3_max_steps    maximum number of steps
%     .fd3_core         update kernel: 'ref' (MATLAB reference core) or 'mex' (CUDA)
%     .fd3_eps_rule     cell-to-edge material rule: 'edge4avg' or 'edge4harm'
%     .fd3_npml         CPML thickness (cells)
%     .fd3_pml_m        CPML conductivity grading exponent
%     .fd3_pml_kappa    CPML kappa maximum
%     .fd3_pml_alpha    CPML alpha maximum = this value * omega0
D = struct('fd3_src_tau', 8.0, 'fd3_src_t0f', 5, 'fd3_resid_tol', 1e-6, 'fd3_resid_every', 200, ...
    'fd3_max_steps', 80000, 'fd3_core', 'ref', 'fd3_eps_rule', 'edge4avg', ...
    'fd3_npml', 25, 'fd3_pml_m', 3, 'fd3_pml_kappa', 5, 'fd3_pml_alpha', 0.1);
end
