function cfg = gcConfigBaseline(runDir, variant, ctxCacheDir)
%GCCONFIGBASELINE  Configuration of a 3D optimisation run on the 20 nm production grid.
%   CFG = GCCONFIGBASELINE(RUNDIR, VARIANT) returns the cfg struct to be frozen by
%   fd3_optMainResume('init', RUNDIR, CFG). The two variants differ only in the start
%   point CFG.xi0spec; all other fields are identical.
%   CFG = GCCONFIGBASELINE(RUNDIR, VARIANT, CTXCACHEDIR) also sets CFG.ctxCacheDir.
%
%   Inputs
%     RUNDIR       absolute path of the run directory (as returned by startRun). Only
%                  validated; no files are read or written and RUNDIR is not stored in CFG.
%     VARIANT      'main'  start from uniform xi = 0.5
%                  'rep'   uniform 0.5 plus a seeded uniform random perturbation of amplitude
%                          1e-3, clipped to [0, 1]
%     CTXCACHEDIR  optional, default ''. Empty: field omitted, and fd3_optMainResume resolves
%                  the cache to <runDir>/cache at each start. Non-empty: Ctx cache directory shared
%                  by several runs on one machine; the path is used as given.
%   Outputs
%     CFG          scalar struct of double / logical / char / cell / struct only (no function
%                  handles); hashable by fd3_hash.
%
%   Settings
%     alpha_a      5, artificial damping coefficient
%     dampField    'xi_tilde', damping driven by the filtered field before tanh projection
%                  (designToMaterial accepts 'xi_bar' or 'xi_tilde')
%     betaSched    [8 16 32], tanh projection steepness per stage
%     betaIters    [49 46 45] iterations per stage (140 in total)
%     maxIters     140
%     stop         only 'maxIters' and 'manual' (STOP file) end the run; the |dFOM| criterion
%                  is logged but not applied
%     gpuList      [1 2] (MATLAB GPU indices), nCPU = 0
%     production   true, sceneKind 'prod' (20 nm production grid)
%     obj          CUDA core in single precision; progressDir not set
%     params       sub_enable (adjoint only for the worst variant) and sub_spec (speculative
%                  adjoint) set to true; both default to false in fd3_params
%
%   Fields left at their defaults: P (gcParams), the remaining loop parameters (fd3_params)
%   and obj.ctx (fixed to measurement quality by fd3_optRun in production mode).
%
%   See also FD3_OPTMAINRESUME, GCCONFIGCONTINUATION, GCCONFIGCOARSESCREEN.
narginchk(2, 3);
if ~((ischar(runDir) && isrow(runDir)) || (isstring(runDir) && isscalar(runDir) && ~ismissing(runDir)))
    error('gcConfigBaseline:bad_arg', 'gcConfigBaseline: runDir must be a non-empty string');
end
runDir = char(runDir);
if isempty(runDir) || runDir(1) ~= '/'
    error('gcConfigBaseline:bad_arg', 'gcConfigBaseline: runDir must be an absolute path; got ''%s''', runDir);
end

if ~((ischar(variant) && isrow(variant)) || (isstring(variant) && isscalar(variant) && ~ismissing(variant)))
    error('gcConfigBaseline:bad_arg', 'gcConfigBaseline: variant must be ''main'' or ''rep''');
end
variant = char(variant);
if ~any(strcmp(variant, {'main', 'rep'}))
    error('gcConfigBaseline:bad_arg', 'gcConfigBaseline: variant must be ''main'' or ''rep''; got ''%s''', variant);
end

if nargin < 3
    ctxCacheDir = '';
else
    if ~((ischar(ctxCacheDir) && (isempty(ctxCacheDir) || isrow(ctxCacheDir))) || ...
            (isstring(ctxCacheDir) && isscalar(ctxCacheDir) && ~ismissing(ctxCacheDir)))
        error('gcConfigBaseline:bad_arg', 'gcConfigBaseline: ctxCacheDir must be a string (empty = <runDir>/cache)');
    end
    ctxCacheDir = char(ctxCacheDir);
end

cfg = struct();
cfg.alpha_a    = 5;                                   % artificial damping coefficient
cfg.dampField  = 'xi_tilde';                          % damping uses the filtered field
cfg.betaSched  = [8 16 32];                           % tanh projection steepness per stage
cfg.betaIters  = [49 46 45];                          % iterations per stage (140 in total)
cfg.maxIters   = 140;
cfg.stop       = struct('effective', {{'maxIters', 'manual'}}); % |dFOM| criterion logged only
cfg.gpuList    = [1 2];
cfg.nCPU       = 0;
cfg.production = true;
cfg.sceneKind  = 'prod';
cfg.obj        = struct('sim', struct('core', 'mex', 'prec', 'single')); % progressDir unset
cfg.params     = struct('sub_enable', true, 'sub_spec', true);
if ~isempty(ctxCacheDir)
    cfg.ctxCacheDir = ctxCacheDir;                    % shared Ctx cache; omitted -> <runDir>/cache
end
switch variant
    case 'main'
        cfg.xi0spec = struct('kind', 'uniform');      % uniform 0.5
    case 'rep'
        cfg.xi0spec = struct('kind', 'perturb', 'seed', 1, 'amp', 1e-3); % 0.5 + small perturbation
end
end
