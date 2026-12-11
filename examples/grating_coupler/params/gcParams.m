function out = gcParams(what)
%GCPARAMS  Parameter table of the grating-coupler example.
%   P = GCPARAMS() returns a struct with one field per parameter, plus the derived fields
%   w0, eps_si, eps_sio2, eps_air, R_filter and eta_xi.
%   T = GCPARAMS('table') returns the raw cell table, one row per parameter:
%   {name, value, unit, note}.
%
%   Lengths are in um. Design variable xi = 0 silicon, xi = 1 air.
%
%   See also PRINTPARAMS, FD3_PARAMS, GC2DPARAMSVARIANT.

T = {
% ---- Device, source and targets ----------------------------------------------
 'lam0',                1.310,                   'um',    'Center wavelength of the Gaussian beam (SMF-28)';
 'mfd',                 9.2,                     'um',    'O-band mode-field diameter; waist radius w0 = mfd/2 = 4.6';
 'theta_deg',           0,                       'deg',   'Incidence angle; 0 = normal incidence from above';
 'polarization',        'TE',                    '',      '';
 't_si',                0.220,                   'um',    'Top silicon thickness';
 't_box',               3.0,                     'um',    'Buried oxide thickness';
 'etch_depth',          0.220,                   'um',    'Full etch, single etch step';
 'cladding',            'air',                   '',      'Upper cladding: none (air)';
 'L_design',            10.0,                    'um',    'Design region length';
 'W_design',            10.0,                    'um',    'Design region width';
 'wg_out_width',        0.450,                   'um',    'Nominal output waveguide width; wg_width is the value on the 20 nm grid';
 'min_feature',         0.130,                   'um',    'Target minimum feature size';
 'max_iters',           300,                     '',      '';
 'fom_tol',             1e-4,                    '',      'FOM change between consecutive iterations';
 'target_ce_dB',        -3,                      'dB',    'Target coupling efficiency at 1310 nm';
 'target_bw_nm',        40,                      'nm',    'Target 3 dB bandwidth';
% ---- Method settings ---------------------------------------------------------
 'use_damping',         true,                    '',      'Enable artificial damping (imaginary permittivity of gray pixels)';
 'n_lambda',            1,                       '',      'Number of wavelengths in the objective (1310 nm only)';
 'w_s11',               0,                       '',      'Weight of a reflection penalty in the objective (0 = none)';
 'norm_by_Pin',         true,                    '',      'CE = modal overlap / incident power';
 'eps_interp',          'eps',                   '',      'Linear interpolation of eps';
 'beta_fixed',          false,                   '',      'Projection steepness beta is not fixed (see beta_schedule)';
 'pixel',               0.020,                   'um',    'Design pixel size';
 'iters_explore',       40,                      '',      'Default iteration limit (opt.maxIters) of gc2dOptimize and fd3_optRun';
 'init_value',          0.5,                     '',      'Uniform initial design (no preset geometry)';
 'wg_direct',           true,                    '',      'Output waveguide joins the design region directly (no taper)';
 'wg_width',            0.440,                   'um',    'Output waveguide width (22 cells)';
 'half_domain_y',       true,                    '',      'Simulate only half of the domain in y';
 'lateral_half',        7.0,                     'um',    'Lateral (x, y) half extent before the PML';
 'hardcut_field',       'xi_filtered',           '',      'Binarize the filtered field: nominal at 0.5, eroded/dilated at eta_solid';
 'light_budget',        true,                    '',      'Measure the power budget';
% ---- Robustness and optimization ---------------------------------------------
 'eta_solid',           [0.60 0.50 0.40],        '',      'Projection thresholds as silicon fraction: eroded, nominal, dilated';
 'filter_R',            0.230,                   'um',    'Conic filter radius';
 'beta_schedule',       [8 16 32],               '',      'Projection steepness per stage';
 'stop_consecutive',    5,                       '',      'Stop after this many consecutive iterations with |dFOM| < fom_tol';
 'worst_case',          'min',                   '',      'Worst case = minimum CE over the three variants';
 'optimizer',           'adam',                  '',      'Update rule for xi given the adjoint gradient';
 'adam_lr',             0.05,                    '',      'Adam learning rate';
 'mode_target',         'wire440',               '',      'Fundamental mode of the wg_width x 220 nm wire (vector in 3D, slab TE0 in 2D)';
% ---- Materials and domain ----------------------------------------------------
 'n_si',                3.503,                   '',      'Dispersionless';
 'n_sio2',              1.447,                   '',      'Dispersionless';
 'n_air',               1.0,                     '',      '';
 't_sub',               0.5,                     'um',    'Silicon substrate thickness inside the domain';
 'air_above',           3.0,                     'um',    '';
 'sim_time',            0.8e-12,                 's',     'Simulation time';
 'dpml',                0.5,                     'um',    'Absorbing layer thickness';
 'pad_x',               0.5,                     'um',    'Margin beside the design region (domain size set by lateral_half)';
 'src_height',          2.2,                     'um',    'Height of the source plane';
 'x_mon_wg',            -5.2,                    'um',    'Waveguide monitor plane position';
 'outside_material',    'air',                   '',      'Air on oxide outside the design region, except the output waveguide';
 'cd_bias_side',        [0.003 0.011],           'um',    'Range of per-side fabrication linewidth bias';
 'alpha_a',             NaN,                     '',      'Damping coefficient (NaN = unset; set per run)';
% ---- 2D frequency-domain solver ----------------------------------------------
 'damp_field',          'xi_bar',                '',      'Damping input: xi_bar (projected) or xi_tilde (filtered); eps uses xi_bar';
 'spec_lam',            1.260:0.005:1.360,       'um',    'Spectrum wavelengths; each with its own mode and incident power';
 'gray_tol',            0.05,                    '',      'Gray fraction = share of pixels in (gray_tol, 1-gray_tol); 4*mean(x(1-x)) also reported';
 'fd2_x_mon',           -7.0,                    'um',    'x of the 2D waveguide monitor plane (2 um from the design region)';
 'fd2_wg_side',         4.6,                     'um',    'Design edge (x = -5) to left PML';
 'fd2_x_port',          -8.6,                    'um',    'Waveguide port source (one-way mode source, +x)';
 'fd2_x_wgref',         -9.0,                    'um',    'Reflection into the waveguide (upstream of the port)';
 'fd2_x_fluxL',         -9.2,                    'um',    'Power budget: left flux plane';
 'fd2_x_fluxR',         6.9,                     'um',    'Power budget: right flux plane (0.1 um inside lateral_half)';
 'fd2_z_refl',          2.6,                     'um',    'Above the source plane; reflection into the fiber, upward flux';
 'fd2_z_subpl',         0.2,                     'um',    'Below the BOX bottom; flux into the substrate';
 'fd2_pml_thick',       1.0,                     'um',    'SC-PML thickness of the 2D solver (dpml is the 3D value)';
 'fd2_pml_m',           3,                       '',      'SC-PML conductivity grading order';
 'fd2_pml_R0',          1e-8,                    '',      'SC-PML normal-incidence reflection in air; sets sigma_max';
 'fd2_resid_tol',       1e-8,                    '',      'Flag solves with norm(Ax-b)/norm(b) above this';
 'fd2_wide_half',       20.0,                    'um',    'Half width of a widened vacuum box (full-beam incident power)';
 % ---- 2D optimization loop ---------------------------------------------------
 'adam_beta1',          0.9,                     '',      'Adam first-moment coefficient';
 'adam_beta2',          0.999,                   '',      'Adam second-moment coefficient';
 'adam_eps',            1e-8,                    '',      'Adam denominator offset';
 'beta_iters',          [14 13 13],              '',      'Iterations per beta stage; Adam state carries over';
 'ruler_timeout',       120,                     's',     'Timeout of one imageruler call';
 'meas_min_feature',    0.140,                   'um',    'Measurable minimum feature for 130 nm on 20 nm pixels (7 cells)';
% ---- Numerics ----------------------------------------------------------------
 'dx',                  0.020,                   'um',    'Grid spacing; equals the design pixel';
 'courant',             0.99,                    '',      'Time step = courant * dx / (c*sqrt(dims))';
 'precision',           'single',                '',      'Field precision; the running DFT accumulators are double';
};

if nargin > 0 && strcmp(what, 'table')
    out = T;
    return
end

out = struct();
for r = 1:size(T, 1)
    out.(T{r, 1}) = T{r, 2};
end

% ---- Derived quantities ----
out.w0       = out.mfd / 2;                 % Gaussian waist radius
out.eps_si   = out.n_si^2;
out.eps_sio2 = out.n_sio2^2;
out.eps_air  = out.n_air^2;
out.R_filter = out.filter_R;                % conic filter radius
% Thresholds in xi coordinates (xi = 1 is air): eroded, nominal, dilated
out.eta_xi   = 1 - out.eta_solid;
end
