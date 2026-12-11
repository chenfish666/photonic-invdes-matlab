function cfg = gcConfigContinuation(runDir, alpha_a, maxIters, xi0Path, xi0Sha, ctxCacheDir, sceneOpt)
%GCCONFIGCONTINUATION  Config for one continuation stage at fixed damping alpha_a and beta = 32.
%   CFG = GCCONFIGCONTINUATION(RUNDIR, ALPHA_A, MAXITERS, XI0PATH, XI0SHA) returns the config for
%   one stage of a continuation that lowers the artificial damping coefficient alpha_a stage by
%   stage, starting from the continuous design xi stored in XI0PATH. CFG is
%   frozen by fd3_optMainResume('init', RUNDIR, CFG).
%   CFG = GCCONFIGCONTINUATION(..., CTXCACHEDIR)
%   CFG = GCCONFIGCONTINUATION(..., CTXCACHEDIR, SCENEOPT)
%
%   Inputs
%     RUNDIR       stage run directory, absolute path (checked only; not stored in CFG)
%     ALPHA_A      artificial damping coefficient, finite real scalar >= 0
%     MAXITERS     iterations in this stage, integer >= 1; betaIters = MAXITERS
%     XI0PATH      .mat file with variable xi0 of size S.nPix
%     XI0SHA       fd3_hash(xi0), 64 lowercase hex characters (SHA-256)
%     CTXCACHEDIR  shared Ctx cache directory (default '' = <runDir>/cache)
%     SCENEOPT     overrides; a nonempty struct must set .production = false; allowed fields:
%                  production, sceneKind, gpuList, nCPU, sim, params
%   Output
%     CFG          scalar struct without function handles (hashable by fd3_hash)
%
%   alpha_a is part of the frozen config identity; resuming a run directory with a different
%   alpha_a raises fd3_optRun:cfg_mismatch.
%   At maxIters the optimizer measures the binarized CE of all three robust variants.
%
%   See also FD3_OPTMAINRESUME, FD3_HASH, GCCONFIGBASELINE.
narginchk(5, 7);
isTxtRow = @(s) (ischar(s) && isrow(s)) || (isstring(s) && isscalar(s) && ~ismissing(s));

if ~isTxtRow(runDir)
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: runDir must be a nonempty string');
end
runDir = char(runDir);
if isempty(runDir) || runDir(1) ~= '/'
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: runDir must be an absolute path, got ''%s''', runDir);
end

if ~(isnumeric(alpha_a) && isscalar(alpha_a) && isreal(alpha_a) && isfinite(alpha_a) && alpha_a >= 0)
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: alpha_a must be a finite real scalar >= 0');
end

if ~(isnumeric(maxIters) && isscalar(maxIters) && isreal(maxIters) && isfinite(maxIters) ...
        && maxIters >= 1 && maxIters == round(maxIters))
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: maxIters must be an integer scalar >= 1');
end

if ~isTxtRow(xi0Path)
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: xi0Path must be a nonempty path string');
end
xi0Path = char(xi0Path);

if ~isTxtRow(xi0Sha)
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: xi0Sha must be a 64-character hex string');
end
xi0Sha = char(xi0Sha);
if isempty(regexp(xi0Sha, '^[0-9a-f]{64}$', 'once'))
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: xi0Sha must be a lowercase 64-character hex SHA-256, got ''%s''', xi0Sha);
end

if nargin < 6 || isempty(ctxCacheDir)
    ctxCacheDir = '';
else
    if ~((ischar(ctxCacheDir) && isrow(ctxCacheDir)) || (isstring(ctxCacheDir) && isscalar(ctxCacheDir) && ~ismissing(ctxCacheDir)))
        error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: ctxCacheDir must be a string (empty = <runDir>/cache)');
    end
    ctxCacheDir = char(ctxCacheDir);
end

if nargin < 7 || isempty(sceneOpt)
    sceneOpt = struct();
elseif ~(isstruct(sceneOpt) && isscalar(sceneOpt))
    error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: sceneOpt must be a scalar struct');
end

cfg = struct();
cfg.alpha_a    = double(alpha_a);                     % artificial damping coefficient of this stage
cfg.dampField  = 'xi_tilde';                          % damping uses the filtered field before projection
cfg.betaSched  = 32;                                  % fixed tanh projection steepness
cfg.betaIters  = double(maxIters);
cfg.maxIters   = double(maxIters);                    % final hard-threshold CE is measured at maxIters
cfg.stop       = struct('effective', {{'maxIters', 'manual'}}); % |dFOM| is logged only; STOP file stops manually
cfg.gpuList    = [1 2];
cfg.nCPU       = 0;
cfg.production = true;
cfg.sceneKind  = 'prod';
cfg.obj        = struct('sim', struct('core', 'mex', 'prec', 'single'));
cfg.params     = struct('sub_enable', true, 'sub_spec', true);           % adjoint for worst variant only, speculative adjoint
if ~isempty(ctxCacheDir)
    cfg.ctxCacheDir = ctxCacheDir;
end
cfg.xi0spec    = struct('kind', 'file', 'path', xi0Path, 'sha', xi0Sha); % continuous xi from the previous stage, SHA-checked

fn = fieldnames(sceneOpt);
if ~isempty(fn)
    allowed = {'production', 'sceneKind', 'gpuList', 'nCPU', 'sim', 'params'};
    extra = setdiff(fn, allowed);
    if ~isempty(extra)
        error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: sceneOpt has unsupported fields: %s', strjoin(extra(:)', ', '));
    end
    if ~isfield(sceneOpt, 'production') || ~((islogical(sceneOpt.production) || isnumeric(sceneOpt.production)) ...
            && isscalar(sceneOpt.production) && ~logical(sceneOpt.production))
        error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: a nonempty sceneOpt must set sceneOpt.production = false');
    end
    cfg.production = false;
    if isfield(sceneOpt, 'sceneKind')
        if ~isTxtRow(sceneOpt.sceneKind)
            error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: sceneOpt.sceneKind must be a nonempty string');
        end
        cfg.sceneKind = char(sceneOpt.sceneKind);
    end
    if isfield(sceneOpt, 'gpuList'), cfg.gpuList = sceneOpt.gpuList; end
    if isfield(sceneOpt, 'nCPU'), cfg.nCPU = sceneOpt.nCPU; end
    if isfield(sceneOpt, 'sim')
        if ~(isstruct(sceneOpt.sim) && isscalar(sceneOpt.sim))
            error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: sceneOpt.sim must be a scalar struct');
        end
        cfg.obj = struct('sim', sceneOpt.sim);
    end
    if isfield(sceneOpt, 'params')
        if ~(isstruct(sceneOpt.params) && isscalar(sceneOpt.params))
            error('gcConfigContinuation:bad_arg', 'gcConfigContinuation: sceneOpt.params must be a scalar struct');
        end
        pf = fieldnames(sceneOpt.params);
        for q = 1:numel(pf)
            cfg.params.(pf{q}) = sceneOpt.params.(pf{q});
        end
    end
end
end
