function out = fd3_params(what)
%FD3_PARAMS  Parameters of the 3D FDTD grating-coupler simulation and optimization.
%   Q = FD3_PARAMS() returns gcParams() with the rows below added.
%   T = FD3_PARAMS('table') returns only the rows below as a cell table {name, value, unit, note}.
%
%   Positions are relative to the design region center in x and y; z = 0 is the BOX top
%   (bottom of the silicon layer). Lengths in um. Engine defaults come from fd3_defaults.
%
%   See also GCPARAMS, FD3_DEFAULTS.

D = fd3_defaults();
T = {
% ---- Domain and CPML ---------------------------------------------------------
 'fd3_wg_side',         3.5,                     'um',    'Design edge (x = -5) to left CPML';
 'fd3_npml',            D.fd3_npml,              'cells',     'CPML thickness';
 'fd3_pml_m',           D.fd3_pml_m,             '',      'CPML conductivity grading order';
 'fd3_pml_kappa',       D.fd3_pml_kappa,         '',      'CPML kappa maximum';
 'fd3_pml_alpha',       D.fd3_pml_alpha,         '',      'CPML alpha maximum = this value * omega0 (1/um)';
 'fd3_pml_R',           NaN,                     '',      'Unused; CPML uses sigma_max = 0.8(m+1)/(eta*dx) (Taflove optimum)';
% ---- Sources and monitor planes ----------------------------------------------
 'fd3_x_mon',           -7.0,                    'um',    'Modal overlap monitor plane; also the adjoint source plane';
 'fd3_x_monscan',       -5.5:-0.5:-8.0,          'um',    'Extra monitor planes recorded in forward runs only (scan)';
 'fd3_x_wgref',         -8.2,                    'um',    'Reflection into the waveguide; upstream of every monitor plane';
 'fd3_x_fluxL',         -8.4,                    'um',    'Power budget: left flux plane (through the waveguide)';
 'fd3_x_fluxR',         6.9,                     'um',    'Power budget: right flux plane';
 'fd3_y_fluxS',         6.9,                     'um',    'Power budget: y-side flux plane';
 'fd3_z_refl',          2.6,                     'um',    'Above the silicon top and the source plane; R_fib and upward reflection';
 'fd3_z_subpl',         0.2,                     'um',    'Below the BOX bottom; power into the substrate';
 'fd3_src_tau',         D.fd3_src_tau,           'um/c',  'Modulated Gaussian width';
 'fd3_src_t0f',         D.fd3_src_t0f,           '',      't0 = this value * tau';
 'fd3_mode_margin',     1.5,                     'um',    'Mode window margin around the waveguide';
 'fd3_pin_mode',        'box',                   '',      'Incident power aperture: box = budget-box cross section, plane = whole plane excluding PML';
 'fd3_fib_mode',        'E0up',                  '',      'Fiber mode for R_fib[plane]: upward beam of vacuum run E0 at the reflection plane';
 'fd3_fib_def',         'proj',                  '',      'R_fib, CE_wf use proj (source-plane b = sum(prof .* Ey)) or plane (E0up overlap); both reported';
 'fd3_eps_rule',        D.fd3_eps_rule,          '',      'Cell-to-edge material rule (edge4avg: mean of the four cells sharing an edge)';
% ---- Time stepping and residual ----------------------------------------------
 'fd3_resid_tol',       D.fd3_resid_tol,         '',      'Measurement runs: decayed when residual sqrt(U/Umax) is below this';
 'fd3_resid_tol_opt',   1e-4,                    '',      'Residual in the optimization loop (opt.tol or opt.obj.sim.tol override); not in cache key';
 'fd3_resid_every',     D.fd3_resid_every,       'steps',     'Steps between field-energy evaluations';
 'fd3_max_steps',       D.fd3_max_steps,         'steps',     'Step limit; not decayed by then sets residBad';
% ---- Execution ---------------------------------------------------------------
 'fd3_core',            D.fd3_core,              '',      'Update kernel: ref (MATLAB reference core) or mex (CUDA core)';
 'fd3_precision',       'single',                '',      'Field precision; accumulators and checks use double';
 'fd3_useGPU',          'auto',                  '',      'auto = canUseGPU(); otherwise CPU';
 'fd3_omega_prime',     false,                   '',      'Accumulate the DFT at the corrected frequency omega_prime; accepted value: false';
 'fd3_cacheVersion',    6,                       '',      'Ctx cache version, part of the cache key';
% ---- Optimization loop -------------------------------------------------------
 'fd3_resid_tol_opt_adj', NaN,                     '',      'Adjoint residual; NaN = fd3_resid_tol_opt. Must be NaN if sub_enable = false';
 'fd3_max_steps_loop',  80000,                   'steps',     'Step limit in the optimization loop';
 'sub_enable',          false,                   '',      'Adjoint only for the worst variant (fd3_objectiveSub); false = fd3_objectivePar';
 'sub_spec',            false,                   '',      'Speculative adjoint for the lower-CE variant after two forward runs';
 'sub_lastCorner',      1,                       '',      'Variant whose forward run goes last (1 = eroded, 2 = nominal, 3 = dilated)';
 'opt_badRerunFactor',  0,                       '',      'On residBad, rerun bad runs with maxSteps x this; 0 = ALERT and stop. Must be 0 if sub_enable = false';
 'opt_ckptKeep',        3,                       'ckpt',     'Recent checkpoints kept (initial, first, beta-stage ends, final always kept)';
 'opt_histEvery',       5,                       'iter',     'Interval for keeping H.xi, H.grad (plus recent, first, beta-stage ends, final)';
 'opt_diskStopGB',      20,                      'GB',    'ALERT disk and stop if free space on the runDir disk is below this';
 'opt_stopWin',         5,                       'iter',     'Window length of the relative convergence criterion';
 'opt_stopRel',         1e-3,                    '',      'Relative convergence threshold; applied only if opt.stop.effective includes rel';
};

if nargin > 0 && strcmp(what, 'table')
    out = T;
    return
end
out = gcParams();
for r = 1:size(T, 1)
    out.(T{r, 1}) = T{r, 2};
end
end
