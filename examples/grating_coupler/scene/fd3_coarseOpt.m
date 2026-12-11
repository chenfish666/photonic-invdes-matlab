function [opt, info] = fd3_coarseOpt(h, variant, extra)
%FD3_COARSEOPT  Scene options for the coarse-grid companion models of the production scene.
%   [OPT, INFO] = FD3_COARSEOPT(VARIANT) returns FD3_SCENE options for VARIANT (default 'C2'):
%     'C2'      dx = dy = 55 nm, dz = 44 nm, half domain, 12 CPML cells -> 273 x 142 x 150 nodes
%     'A44'     44 nm isotropic, half domain, 12 CPML cells            -> 333 x 175 x 150 nodes
%     'prod20'  20 nm production scene, half domain, 25 CPML cells     -> 826 x 376 x 387 nodes
%   [OPT, INFO] = FD3_COARSEOPT(H, VARIANT) uses grid step H (scalar or [dx dy dz], um; [] default)
%   [OPT, INFO] = FD3_COARSEOPT(H, VARIANT, EXTRA) with fields:
%     .npml        CPML thickness in cells (default per variant)
%     .half        half domain with PEC symmetry plane at y = 0 (default true)
%     .checkTable  require the default step and the node counts listed above (default true);
%                  false allows a custom H
%
%   t_si must be a multiple of dz and wg_width/2 a multiple of dy. For 'C2' and 'A44' all lengths
%   are rounded to whole cells, with L and W an even number of cells (L/2 and W/2 on nodes).
%   Every monitor plane must be at least 3 cells from the CPML.
%
%   Outputs
%     OPT    struct for FD3_SCENE(OPT)
%     INFO   node counts, dt, per-axis cell breakdown, monitor-to-CPML margins (cells) and
%            deviations from the production geometry
%
%   See also FD3_SCENE, FD3_PARAMS.

Q = fd3_params();

if nargin < 1 || (nargin == 1 && isempty(h))
    h = [];
    variant = 'C2';
    extra = struct();
elseif nargin == 1 && (ischar(h) || isstring(h))
    variant = char(h);
    h = [];
    extra = struct();
elseif nargin == 1
    error('fd3_coarseOpt:badArgs', 'fd3_coarseOpt: a numeric h requires a variant (''C2'', ''A44'', ''prod20'')');
else
    if nargin < 3 || isempty(extra), extra = struct(); end
    variant = char(variant);
end

assert(any(strcmp(variant, {'C2', 'A44', 'prod20'})), 'fd3_coarseOpt:badVariant', ...
    'fd3_coarseOpt: unknown variant ''%s'' (valid: ''C2'', ''A44'', ''prod20'')', variant);
assert(isstruct(extra), 'fd3_coarseOpt:badExtra', 'fd3_coarseOpt: extra must be a struct');

ex = struct('npml', [], 'half', true, 'checkTable', true);
fn = fieldnames(extra);
for q = 1:numel(fn)
    assert(isfield(ex, fn{q}), 'fd3_coarseOpt:badExtra', 'fd3_coarseOpt: unknown field extra.%s', fn{q});
    ex.(fn{q}) = extra.(fn{q});
end
assert(islogical(ex.half) && isscalar(ex.half), 'fd3_coarseOpt:badExtra', 'fd3_coarseOpt: extra.half must be a logical scalar');
assert(islogical(ex.checkTable) && isscalar(ex.checkTable), 'fd3_coarseOpt:badExtra', 'fd3_coarseOpt: extra.checkTable must be a logical scalar');

% ---- Default grid step and expected node counts (half and full domain in y)
switch variant
    case 'C2'
        dStd = [0.055, 0.055, 0.044];
        npStd = 12;
        NtblHalf = [273, 142, 150];
        NtblFull = [273, 283, 150];
    case 'A44'
        dStd = [0.044, 0.044, 0.044];
        npStd = 12;
        NtblHalf = [333, 175, 150];
        NtblFull = [333, 349, 150];
    case 'prod20'
        dStd = [0.020, 0.020, 0.020];
        npStd = 25;
        NtblHalf = [826, 376, 387];
        NtblFull = [826, 751, 387];  % full domain: 2*350 + 2*25 + 1 = 751 nodes
end

if isempty(h)
    d = dStd;
else
    assert(isnumeric(h) && all(isfinite(h(:))) && all(h(:) > 0), 'fd3_coarseOpt:badH', ...
        'fd3_coarseOpt: h must be positive real (scalar or 1x3 vector)');
    if isscalar(h)
        d = double(h) * [1, 1, 1];
    elseif numel(h) == 3
        d = double(h(:)');
    else
        error('fd3_coarseOpt:badH', 'fd3_coarseOpt: h must have 1 or 3 elements (got %d)', numel(h));
    end
end

dx = d(1); dy = d(2); dz = d(3);
npml = npStd;
if ~isempty(ex.npml)
    assert(isnumeric(ex.npml) && isscalar(ex.npml) && ex.npml >= 1 && ex.npml == round(ex.npml), ...
        'fd3_coarseOpt:badExtra', 'fd3_coarseOpt: extra.npml must be a positive integer');
    npml = double(ex.npml);
end

% ---- Silicon thickness and waveguide half width must be resolved exactly
chkDiv = @(v, step, nm) assert(abs(v / step - round(v / step)) < 1e-9, 'fd3_coarseOpt:notDivisible', ...
    'fd3_coarseOpt: %s = %g um is not a multiple of the grid step %g um (ratio %.6g)', nm, v, step, v / step);
chkDiv(Q.t_si, dz, 't_si');
chkDiv(Q.wg_width / 2, dy, 'wg_width/2');

% With the table check on, the step must match the variant default
if ex.checkTable
    assert(max(abs(d - dStd)) < 1e-12, 'fd3_coarseOpt:hMismatch', ...
        'fd3_coarseOpt: variant ''%s'' expects step %s um, got %s um', variant, mat2str(dStd), mat2str(d));
end

% ---- Geometry and monitor planes (integer cell counts times the step)
switch variant
    case 'prod20'
        opt = struct( ...
            'half',        ex.half, ...
            'd',           d, ...
            'npml',        npml, ...
            'L',           Q.L_design, ...
            'W',           Q.W_design, ...
            'wg_side',     Q.fd3_wg_side, ...
            'right',       Q.lateral_half - Q.L_design / 2, ...
            'yb',          Q.lateral_half, ...
            't_sub',       Q.t_sub, ...
            't_box',       Q.t_box, ...
            't_si',        Q.t_si, ...
            'air',         Q.air_above, ...
            'wg_width',    Q.wg_width, ...
            'z_src',       Q.src_height, ...
            'z_refl',      Q.fd3_z_refl, ...
            'z_sub',       Q.fd3_z_subpl, ...
            'x_mon',       Q.fd3_x_mon, ...
            'x_monscan',   Q.fd3_x_monscan, ...
            'x_wgref',     Q.fd3_x_wgref, ...
            'x_fluxL',     Q.fd3_x_fluxL, ...
            'x_fluxR',     Q.fd3_x_fluxR, ...
            'y_fluxS',     Q.fd3_y_fluxS, ...
            'mode_margin', Q.fd3_mode_margin);

    case {'C2', 'A44'}
        % Even cell counts: L/2, W/2 on nodes (C2: 182 = 10.010 um; A44: 228 = 10.032 um)
        nLhalf = round((Q.L_design / 2) / dx);
        nWhalf = round((Q.W_design / 2) / dy);
        nL = 2 * nLhalf;
        nW = 2 * nWhalf;

        % z at 44 nm: substrate 8 (0.352 um), BOX 68 (2.992), Si 5 (0.220), air 44 (1.936)
        nSub  = round(0.352 / dz);
        nBox  = round(Q.t_box / dz);
        nSi   = round(Q.t_si / dz);
        nAir  = round(1.936 / dz);
        nZsrc = round(1.100 / dz);
        nZref = round(1.540 / dz);
        nZsub = round(0.220 / dz);

        % Mode-window margin 1.100 um = 20 x 55 nm = 25 x 44 nm
        modeMargin = 1.100;
        chkDiv(modeMargin, dy, 'mode_margin(y)');
        chkDiv(modeMargin, dz, 'mode_margin(z)');

        % x and y padding
        if strcmp(variant, 'C2')
            % C2: wg_side 30 (1.650 um), L 182 (10.010), right 36 (1.980), yb 129 (7.095)
            nWgSide = round(1.650 / dx);      % 30
            nRight  = round(2.000 / dx);      % 36 (1.980 um)
            nYb     = round(7.095 / dy);      % 129 (7.095 um)
            iMonScanRel = [-100, -105, -110]; % -5.500, -5.775, -6.050 um
        else
            % A44: wg_side 34 (1.496 um), L 228 (10.032), right 46 (2.024), yb 162 (7.128)
            nWgSide = round(1.500 / dx);      % 34 (1.496 um)
            nRight  = round(2.024 / dx);      % 46 (2.024 um)
            nYb     = round(Q.lateral_half / dy) + 3;  % 159 + 3 = 162 (7.128 um)
            iMonScanRel = [-125, -131, -137]; % -5.500, -5.764, -6.028 um
        end

        iXa = -(nLhalf + nWgSide);
        iXb =  (nLhalf + nRight);
        iMon   = round(-5.5 / dx);
        iFluxL = iXa + 3;                      % 3 cells from the left CPML
        iWgref = iFluxL + 4;                   % 4 cells from fluxL, 7 from the CPML
        iFluxR = min(round(Q.fd3_x_fluxR / dx), iXb - 3);
        jFluxS = min(round(Q.fd3_y_fluxS / dy), nYb - 3);

        opt = struct( ...
            'half',        ex.half, ...
            'd',           d, ...
            'npml',        npml, ...
            'L',           nL * dx, ...
            'W',           nW * dy, ...
            'wg_side',     nWgSide * dx, ...
            'right',       nRight * dx, ...
            'yb',          nYb * dy, ...
            't_sub',       nSub * dz, ...
            't_box',       nBox * dz, ...
            't_si',        nSi * dz, ...
            'air',         nAir * dz, ...
            'wg_width',    Q.wg_width, ...
            'z_src',       nZsrc * dz, ...
            'z_refl',      nZref * dz, ...
            'z_sub',       nZsub * dz, ...
            'x_mon',       iMon * dx, ...
            'x_monscan',   iMonScanRel * dx, ...
            'x_wgref',     iWgref * dx, ...
            'x_fluxL',     iFluxL * dx, ...
            'x_fluxR',     iFluxR * dx, ...
            'y_fluxS',     jFluxS * dy, ...
            'mode_margin', modeMargin);
end

% ---- Node counts (as in fd3_scene) and monitor margins
nLx = round(opt.L / dx);
nWgS = round(opt.wg_side / dx);
nRgt = round(opt.right / dx);
Nx = nWgS + nLx + nRgt + 2 * npml + 1;

nYbC = round(opt.yb / dy);
if opt.half
    Ny = nYbC + npml + 1;
    nPixY = round((opt.W / 2) / dy);
else
    Ny = 2 * nYbC + 2 * npml + 1;
    nPixY = round(opt.W / dy);
end

nSubC = round(opt.t_sub / dz);
nBoxC = round(opt.t_box / dz);
nSiC  = round(opt.t_si / dz);
nAirC = round(opt.air / dz);
Nz = nSubC + nBoxC + nSiC + nAirC + 2 * npml + 1;
N = [Nx, Ny, Nz];

% Monitor planes at least 3 cells from the CPML
xa = -opt.L / 2 - opt.wg_side;
xb =  opt.L / 2 + opt.right;
mFluxL = round((opt.x_fluxL - xa) / dx);
mFluxR = round((xb - opt.x_fluxR) / dx);
mWgref = round((opt.x_wgref - xa) / dx);
mMon   = round((opt.x_mon - xa) / dx);
mFluxS = round((opt.yb - opt.y_fluxS) / dy);
mRefl  = round((opt.air - opt.z_refl) / dz);
mSub   = round((opt.t_sub - opt.z_sub) / dz);

assert(mFluxL >= 3 && mFluxR >= 3 && mWgref >= 3 && mMon >= 3 && mFluxS >= 3 && mRefl >= 3 && mSub >= 3, ...
    'fd3_coarseOpt:pmlMargin', ...
    'fd3_coarseOpt: monitor closer than 3 cells to the CPML (xL=%d xR=%d wgref=%d mon=%d yS=%d refl=%d sub=%d)', ...
    mFluxL, mFluxR, mWgref, mMon, mFluxS, mRefl, mSub);
assert(opt.x_fluxL < opt.x_wgref && opt.x_wgref <= opt.x_mon - 2 * dx && opt.x_mon < -opt.L / 2, ...
    'fd3_coarseOpt:monOrder', 'fd3_coarseOpt: invalid x order of monitor planes (need fluxL < wgref <= mon-2dx < -L/2)');
assert(all(opt.x_monscan > opt.x_wgref & opt.x_monscan < -opt.L / 2), ...
    'fd3_coarseOpt:monOrder', 'fd3_coarseOpt: x_monscan must lie in (x_wgref, -L/2)');
assert(opt.z_refl > opt.z_src && opt.z_src > dz, ...
    'fd3_coarseOpt:monOrder', 'fd3_coarseOpt: need z_refl > z_src > dz');
assert(opt.mode_margin < opt.t_box && opt.mode_margin < opt.air, ...
    'fd3_coarseOpt:modeWin', 'fd3_coarseOpt: mode_margin exceeds the BOX or air thickness');

% Expected node counts shift by 2*dnp per axis (dnp for half-domain y) when npml changes
if opt.half
    Nbase = NtblHalf;
    dNy = npml - npStd;
else
    Nbase = NtblFull;
    dNy = 2 * (npml - npStd);
end
expectedN = Nbase + [2 * (npml - npStd), dNy, 2 * (npml - npStd)];
if ex.checkTable
    assert(isequal(N, expectedN), 'fd3_coarseOpt:gridCountMismatch', ...
        'fd3_coarseOpt(%s): node count N = %s differs from expected %s', variant, mat2str(N), mat2str(expectedN));
end

% ---- Size and cost estimates
dt = Q.courant / sqrt(sum(1 ./ d.^2));
dt20 = Q.courant / sqrt(3 / Q.dx^2);
nCells = prod(N);

info = struct();
info.variant = variant;
info.d = d;
info.half = opt.half;
info.npml = npml;
info.N = N;
info.expectedN = expectedN;
info.nCells = nCells;
info.nPix = [nLx, nPixY];
info.dt = dt;
info.dtRatioTo20 = dt / dt20;
info.stepScaleFrom20 = dt20 / dt;
info.cellBreakdown = struct( ...
    'x', [npml, nWgS, nLx, nRgt, npml], ...
    'y', [opt.half * 0 + (~opt.half) * npml, nYbC * (1 + ~opt.half), npml], ...
    'z', [npml, nSubC, nBoxC, nSiC, nAirC, npml]);
info.margins = struct('xFluxL', mFluxL, 'xFluxR', mFluxR, 'xWgref', mWgref, ...
    'xMon', mMon, 'yFluxS', mFluxS, 'zRefl', mRefl, 'zSub', mSub);
info.deviationsFromProd20 = struct( ...
    'dBox', opt.t_box - Q.t_box, ...
    'dL', opt.L - Q.L_design, ...
    'dW', opt.W - Q.W_design, ...
    'dZsrc', opt.z_src - Q.src_height, ...
    'dZrefl', opt.z_refl - Q.fd3_z_refl, ...
    'dAir', opt.air - Q.air_above, ...
    'dTsub', opt.t_sub - Q.t_sub, ...
    'dXmon', opt.x_mon - Q.fd3_x_mon);
end
