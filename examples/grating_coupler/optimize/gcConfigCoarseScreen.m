function [cfg, meta] = gcConfigCoarseScreen(runDir, variant, optOrCacheDir)
%GCCONFIGCOARSESCREEN  Optimization configs for coarse-grid (44 nm) screening runs.
%   [CFG, META] = GCCONFIGCOARSESCREEN(RUNDIR, VARIANT) returns the config for one screening
%   variant on the A44 scene (dx = dy = dz = 44 nm), to be frozen with
%   fd3_optMainResume('init', RUNDIR, CFG).
%   [CFG, META] = GCCONFIGCOARSESCREEN(RUNDIR, VARIANT, CTXCACHEDIR)
%   [CFG, META] = GCCONFIGCOARSESCREEN(RUNDIR, VARIANT, OPT)
%
%   Inputs
%     RUNDIR    run directory, absolute path
%     VARIANT   one of
%                 'uniform'         half domain (333x175x150 nodes, 228x114 pixels), uniform
%                                   start xi = 0.5
%                 'from2d_a0'       start from a 2D design of gc2dOptimize with alpha_a = 0
%                                   (variable H.xiFinal or xi, before filtering and projection),
%                                   extruded along y; input file
%                                   <repoRoot>/examples/grating_coupler/data/xi2d_start_alpha0.mat
%                                   (error gcConfigCoarseScreen:missing_2d if absent)
%                 'from2d_a5'       as from2d_a0, 2D design with alpha_a = 5; input file
%                                   xi2d_start_alpha5.mat in the same folder
%                 'nominalOnly'     uniform start; the loop optimizes the nominal variant only
%                                   (loopCorners = 2); the final evaluation measures the binarized
%                                   CE of all three robust variants
%                 'fullDomain'      full domain (no symmetry plane; 333x349x150 nodes, 228x228
%                                   pixels), uniform 0.5 plus a seeded perturbation of amplitude 1e-3
%                 'from2d_a0_wide'  as from2d_a0 with a wide output waveguide (sceneKind 'A44Wide')
%     OPT       struct (a char argument is taken as .ctxCacheDir):
%       .ctxCacheDir  shared Ctx cache directory (default '' = <runDir>/cache)
%       .gpuList      MATLAB GPU indices, 1-based (default [1 2])
%       .xi0Path      from2d_* only: xi0 .mat file (default <runDir>/xi0.mat)
%       .writeXi0     from2d_* only: write xi0Path from the 2D input file if missing (default false)
%       .repoRoot     repository root used to locate the 2D input files (default: from this file)
%       .cpuSmoke     small CPU smoke-test scene: core 'ref', double, 2 iterations (default false)
%   Outputs
%     CFG    config struct for fd3_optMainResume
%     META   variant, step-scaling factors, 2D source file and resampling diagnostics
%
%   The physical filter radius (0.230 um; conic kernel support 5 cells on this grid), the
%   projection thresholds and the residual tolerances are the same as in the 20 nm configuration.
%   Step limits: ceil(80000 * (dt20 / dtA44) / 100) * 100 = 36400 steps (80000 steps at 20 nm,
%   dt20 / dtA44 = 20/44); residual check every 100 steps.
%
%   See also GCCONFIGBASELINE, FD3_OPTMAINRESUME, FD3_XICONVERT.

narginchk(2, 3);
if ~((ischar(runDir) && isrow(runDir)) || (isstring(runDir) && isscalar(runDir) && ~ismissing(runDir)))
    error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: runDir must be a nonempty string');
end
runDir = char(runDir);
if isempty(runDir) || runDir(1) ~= '/'
    error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: runDir must be an absolute path, got ''%s''', runDir);
end

if ~((ischar(variant) && isrow(variant)) || (isstring(variant) && isscalar(variant) && ~ismissing(variant)))
    error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: variant must be a nonempty string');
end
variant = char(variant);
validVariants = {'uniform', 'from2d_a0', 'from2d_a5', 'nominalOnly', 'fullDomain', 'from2d_a0_wide'};
if ~any(strcmp(variant, validVariants))
    error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: variant must be one of %s, got ''%s''', ...
        strjoin(validVariants, ' / '), variant);
end

thisFile = mfilename('fullpath');
defaultRoot = fileparts(fileparts(fileparts(fileparts(thisFile))));
o = struct('ctxCacheDir', '', 'gpuList', [1 2], 'xi0Path', '', 'writeXi0', false, ...
    'repoRoot', defaultRoot, 'cpuSmoke', false);
if nargin >= 3 && ~isempty(optOrCacheDir)
    if (ischar(optOrCacheDir) && isrow(optOrCacheDir)) || (isstring(optOrCacheDir) && isscalar(optOrCacheDir) && ~ismissing(optOrCacheDir))
        o.ctxCacheDir = char(optOrCacheDir);
    elseif isstruct(optOrCacheDir) && isscalar(optOrCacheDir)
        fn = fieldnames(optOrCacheDir);
        for q = 1:numel(fn)
            if ~isfield(o, fn{q})
                error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: unknown option opt.%s', fn{q});
            end
            o.(fn{q}) = optOrCacheDir.(fn{q});
        end
    else
        error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: third argument must be a ctxCacheDir string or a scalar struct');
    end
end
if isstring(o.ctxCacheDir) && isscalar(o.ctxCacheDir), o.ctxCacheDir = char(o.ctxCacheDir); end
if ~(ischar(o.ctxCacheDir) && (isempty(o.ctxCacheDir) || isrow(o.ctxCacheDir)))
    error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: ctxCacheDir must be a string');
end
o.writeXi0 = logical(o.writeXi0);
o.cpuSmoke = logical(o.cpuSmoke);

% Step limits scaled by dt (20 nm: 80000 steps -> A44: 36400 steps)
everyA44 = 100;
stepScaleA44 = 0.020 / 0.044;                                 % dt20 / dtA44 = 5/11
maxStepsA44 = ceil(80000 * stepScaleA44 / everyA44) * everyA44; % 36400

isFull = strcmp(variant, 'fullDomain');
cfg = struct();
cfg.alpha_a   = 5;                                            % artificial damping coefficient
cfg.dampField = 'xi_tilde';                                   % damping uses the filtered field before projection
cfg.betaSched = [8 16 32];                                    % tanh projection beta per segment
cfg.stop      = struct('effective', {{'maxIters', 'manual'}}); % stop at maxIters or on a STOP file

if o.cpuSmoke
    cfg.betaIters  = [1 1 1];
    cfg.maxIters   = 2;
    cfg.gpuList    = [];
    cfg.nCPU       = 2;
    cfg.production = false;
    if isFull
        cfg.sceneKind = 'coarse_test_full';
    elseif strcmp(variant, 'from2d_a0_wide')
        cfg.sceneKind = 'coarse_test_wide';
    else
        cfg.sceneKind = 'coarse_test_half';
    end
    cfg.obj = struct('sim', struct('core', 'ref', 'prec', 'double', 'tau', 2, 'tol', 1e-3, ...
        'every', 50, 'maxSteps', 18000));
    cfg.params = struct('sub_enable', true, 'sub_spec', true, ...
        'fd3_resid_tol_opt', 1e-3, 'fd3_max_steps_loop', 18000, 'fd3_max_steps', 18000, 'opt_diskStopGB', 0);
else
    g = o.gpuList;
    if ~(isnumeric(g) && isvector(g) && ~isempty(g) && all(isfinite(g(:))) && all(g(:) >= 1) ...
            && all(g(:) == round(g(:))) && numel(unique(g(:))) == numel(g))
        error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen: gpuList must be a nonempty vector of distinct positive integers (MATLAB GPU indices)');
    end
    cfg.betaIters  = [49 46 45];                              % 140 iterations in total
    cfg.maxIters   = 140;
    cfg.gpuList    = reshape(double(g), 1, []);
    cfg.nCPU       = 0;
    cfg.production = true;
    if isFull
        cfg.sceneKind = 'A44_full';
    elseif strcmp(variant, 'from2d_a0_wide')
        cfg.sceneKind = 'A44Wide';
    else
        cfg.sceneKind = 'A44';
    end
    cfg.obj = struct('sim', struct('core', 'mex', 'prec', 'single', 'every', everyA44));
    cfg.params = struct('sub_enable', true, 'sub_spec', true, ...
        'fd3_max_steps', maxStepsA44, 'fd3_max_steps_loop', maxStepsA44);
end

if isFull
    cfg.P = struct('pixel', 0.044, 'half_domain_y', false);
else
    cfg.P = struct('pixel', 0.044);
end
if ~isempty(o.ctxCacheDir)
    cfg.ctxCacheDir = o.ctxCacheDir;
end

meta = struct('variant', variant, 'dtRatioTo20', 1 / stepScaleA44, 'stepScaleFrom20', stepScaleA44, ...
    'maxStepsA44', maxStepsA44, 'everyA44', everyA44, 'src2dMat', '', 'xi0Diag', []);

switch variant
    case 'uniform'
        cfg.xi0spec = struct('kind', 'uniform');

    case {'from2d_a0', 'from2d_a5', 'from2d_a0_wide'}
        S = targetSceneForVariant(cfg.sceneKind);
        if any(strcmp(variant, {'from2d_a0', 'from2d_a0_wide'}))
            rel2d = fullfile('examples', 'grating_coupler', 'data', 'xi2d_start_alpha0.mat');
        else
            rel2d = fullfile('examples', 'grating_coupler', 'data', 'xi2d_start_alpha5.mat');
        end
        src2d = fullfile(o.repoRoot, rel2d);
        if ~isfile(src2d)
            error('gcConfigCoarseScreen:missing_2d', 'gcConfigCoarseScreen(%s): 2D design file not found: %s', variant, src2d);
        end
        [xiExpected, d2d] = fd3_xiConvert('from2d', src2d, S);
        xi0Path = o.xi0Path;
        if isempty(xi0Path), xi0Path = fullfile(runDir, 'xi0.mat'); end
        xi0Path = char(xi0Path);
        if isempty(xi0Path) || xi0Path(1) ~= '/'
            error('gcConfigCoarseScreen:bad_arg', 'gcConfigCoarseScreen(%s): xi0Path must be an absolute path, got ''%s''', variant, xi0Path);
        end
        if ~isfile(xi0Path)
            if ~o.writeXi0
                error('gcConfigCoarseScreen:missing_xi0', ...
                    'gcConfigCoarseScreen(%s): %s does not exist and opt.writeXi0 is false', variant, xi0Path);
            end
            saveXi0Atomic(xi0Path, xiExpected);
        end
        L = load(xi0Path, 'xi0');
        if ~isfield(L, 'xi0') || ~isequal(size(L.xi0), S.nPix) || max(abs(double(L.xi0(:)) - xiExpected(:))) > 1e-15
            error('gcConfigCoarseScreen:bad_xi0', ...
                'gcConfigCoarseScreen(%s): xi0 in %s does not match the resampled design from %s', variant, xi0Path, src2d);
        end
        cfg.xi0spec = struct('kind', 'file', 'path', xi0Path, 'sha', fd3_hash(L.xi0));
        meta.src2dMat = src2d;
        meta.xi0Diag = d2d;

    case 'nominalOnly'
        cfg.xi0spec = struct('kind', 'uniform');
        cfg.loopCorners = 2;                                  % optimize the nominal variant only

    case 'fullDomain'
        cfg.xi0spec = struct('kind', 'perturb', 'seed', 2, 'amp', 1e-3); % 0.5 + small perturbation
end
end

% ==========================================================================
function S = targetSceneForVariant(sceneKind)
switch sceneKind
    case {'A44', 'A44Wide'}                          % wide waveguide: same nPix
        S = fd3_scene(fd3_coarseOpt([], 'A44', struct('half', true)));
    case 'A44_full'
        S = fd3_scene(fd3_coarseOpt([], 'A44', struct('half', false)));
    case {'coarse_test_half', 'coarse_test_wide'}
        S = smallCoarseScene(true);
    case 'coarse_test_full'
        S = smallCoarseScene(false);
    otherwise
        error('gcConfigCoarseScreen:bad_scene', 'unsupported sceneKind %s', sceneKind);
end
end

function S = smallCoarseScene(isHalf)
h = 0.044;
g = struct('half', logical(isHalf), 'd', [h h h], 'npml', 8, 'L', 20 * h, 'W', 20 * h, ...
    'wg_side', 13 * h, 'right', 6 * h, 'yb', 14 * h, 't_sub', 4 * h, 't_box', 8 * h, ...
    't_si', 5 * h, 'air', 10 * h, 'wg_width', 0.440, 'z_src', 4 * h, 'z_refl', 7 * h, ...
    'z_sub', 2 * h, 'x_mon', -12 * h, 'x_monscan', [-12, -14] * h, 'x_wgref', -16 * h, ...
    'x_fluxL', -19 * h, 'x_fluxR', 13 * h, 'y_fluxS', 11 * h, 'w0', 0.30, 'mode_margin', 6 * h);
S = fd3_scene(g);
end

function saveXi0Atomic(dst, xi0) %#ok<INUSD>
[p, n, x] = fileparts(dst);
if ~isfolder(p), mkdir(p); end
tmp = fullfile(p, sprintf('tmp_%d_%s%s', feature('getpid'), n, x));
try
    save(tmp, 'xi0', '-v7');
    [ok, msg] = movefile(tmp, dst, 'f');
    if ~ok, error('gcConfigCoarseScreen:io', 'movefile to %s failed: %s', dst, msg); end
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
end
