function varargout = fd3_optMainResume(a, b, c)
%FD3_OPTMAINRESUME  Entry point of a supervised, resumable 3D optimization run.
%   FD3_OPTMAINRESUME('init', RUNDIR, CFG) validates CFG, fills defaults and freezes it in RUNDIR.
%   FD3_OPTMAINRESUME(RUNDIR) starts or restarts the run (the form run_supervised.sh uses).
%   H = FD3_OPTMAINRESUME(RUNDIR, TESTOPT) same, called from the current session for testing; TESTOPT.hook is a
%   function handle passed to fd3_optRun as opt.hook (not stored or hashed).
%   FD3_OPTMAINRESUME('retune', RUNDIR, TUNE) changes tunable keys; takes effect at the next start.
%
%   RUNDIR must exist (created by startRun); relative paths are made absolute. Settings come only from
%   run_config.mat (written by init) and run_tune.mat (written by retune).
%
%   CFG fields (scalar struct; unknown fields and function handles at any level are errors)
%     alpha_a      required, real non-NaN scalar
%     dampField, betaSched, betaIters, maxIters   optional; omitted = fd3_optRun default
%     loopCorners  optional subset of the robust variants 1:3 evaluated in the loop (2 = nominal)
%     stop         struct with only .effective (cellstr from maxIters, manual, literal, rel)
%     P            overrides of gcParams(). Must not contain the derived fields eta_xi, R_filter, w0,
%                  eps_si, eps_sio2, eps_air, nor mfd, n_si, n_sio2, n_air
%     obj          struct with only .sim (production needs core, prec); tol, maxSteps go in params
%     params       opt.params of fd3_optRun; tunable keys given here are initial values
%     gpuList      MATLAB GPU indices, default [1 2]
%     nCPU         CPU workers, default 0
%     ctxCacheDir  default '' = <runDir>/cache, resolved at each start
%     xi0spec      start design, read only for a fresh start (no ckpt/ckpt_0000.mat):
%                    'uniform'  P.init_value everywhere (default)
%                    'perturb'  .seed, .amp: clip(P.init_value + amp*U(-1, 1), 0, 1), rng 'twister'
%                    'file'     .path (.mat, variable xi0 of size S.nPix), .sha = fd3_hash(xi0),
%                               checked on load
%     sceneKind    'prod' (20 nm production grid, default), 'A44' (coarse 44 nm grid); suffix 'Wide' =
%                  output waveguide as wide as the design region, '_full' = full domain (requires
%                  P.half_domain_y = false); 'half', 'half_wide', 'half_wide_full', 'coarse_test_*' =
%                  small test scenes
%     production   default true; requires a prod* or A44* sceneKind and a nonempty gpuList
%   An empty gpuList requires production = false if nCPU < 1, and obj.sim must not use the GPU.
%
%   init requires RUNDIR/RUN_NOTES.md and fails if run_config.sha256 exists. It creates cache, jobs,
%   ckpt, mid and the GPU lock directory if missing, then writes atomically run_config.mat (cfg with
%   defaults), supervisor.conf (MAX_RESTARTS, BACKOFF; read by run_supervised.sh) and last run_config.sha256
%   (= fd3_hash(cfg), the completion marker), and logs an INIT event.
%
%   Run mode: checks run_config.mat against run_config.sha256 and applies run_tune.mat (its maxIters
%   and stop_effective replace cfg.maxIters and cfg.stop.effective, the other keys override
%   cfg.params). It appends to <runDir>/log.txt, creates the pool (fd3_poolInit) before building the
%   scene, sets P = gcParams() + cfg.P with R_filter = filter_R and eta_xi = 1 - eta_solid, and
%   uses obj.sim = cfg.obj.sim (production) or the test scene's sim overridden by cfg.obj.sim.
%   It then calls fd3_optRun with resumeFrom = 'auto'. DONE (time, stopReason, k) is written only
%   when fd3_optRun returns with stopReason maxIters, literal, rel or manual. The pool is always
%   closed on exit.
%   Errors are classified at the top level, on the error itself and then recursively on e.cause:
%     fd3_worker:busy -> ALERT gpu_busy; fd3_objectiveSub:oom or out of memory -> ALERT oom;
%     fd3_optRun:{ckpt_missing, cfg_mismatch, unknown_param, param_conflict, hard_constraint,
%       production_config} -> ALERT of the same name;
%     ids in deterministicRules, also inside fd3_objectiveSub:worker_lost -> ALERT deterministic.
%   These return normally. Other errors (I/O, lost workers)
%   are logged as ERR and rethrown. A missing config hash
%   (init_incomplete), a changed config (config_changed) or missing GPUs (no_gpu, pool_degraded)
%   also raise an ALERT and return. H is the fd3_optRun result, or [] if an ALERT is raised here
%   (ALERTs raised inside fd3_optRun return H with stopReason 'alert').
%   ALERT.txt and DONE are checked by run_supervised.sh, not here.
%
%   TUNE is a flat scalar struct with keys from fd3_optCkpt('tuneKeys'): maxIters (integer >= 1),
%   fd3_resid_tol_opt, fd3_resid_tol_opt_adj, fd3_max_steps_loop, opt_badRerunFactor,
%   opt_diskStopGB, stop_effective. retune merges TUNE into run_tune.mat, keeps the previous file as
%   run_tune.<UTC>.bak.mat and logs a RETUNE event. It does not remove DONE or STOP.
%
%   Events written here: INIT, POOL, RETUNE, DONE, ERR. ALERTs go through fd3_optLog('alert').
%
%   See also FD3_OPTRUN, FD3_OPTCKPT, FD3_OPTLOG, FD3_POOLINIT.
narginchk(1, 3);
isTxt = @(s) (ischar(s) && isrow(s)) || (isstring(s) && isscalar(s));
if nargin == 3
    if ~isTxt(a), error('fd3_optMainResume:bad_args', 'fd3_optMainResume: with three arguments the first must be ''init'' or ''retune'''); end
    switch char(a)
        case 'init'
            doInit(b, c);
        case 'retune'
            doRetune(b, c);
        otherwise
            error('fd3_optMainResume:bad_args', 'fd3_optMainResume: unknown subcommand %s (expected ''init'' or ''retune'')', char(a));
    end
    return
end
if nargin == 2 && isTxt(a) && any(strcmp(char(a), {'init', 'retune'})) && ~isstruct(b)
    error('fd3_optMainResume:bad_args', 'fd3_optMainResume(''%s'', runDir, cfg): missing third argument', char(a));
end
testOpt = struct();
if nargin == 2, testOpt = b; end
H = doRun(a, testOpt);
if nargout > 0, varargout{1} = H; end
end

% ==================================================================== init

function doInit(runDir, cfg)
runDir = absRunDir(runDir);
fCfg = fullfile(runDir, 'run_config.mat');
fSha = fullfile(runDir, 'run_config.sha256');
if isfile(fSha)
    error('fd3_optMainResume:init_done', ['fd3_optMainResume: %s exists, init already done; ' ...
        'not overwriting'], fSha);
end
cfg = checkCfg(cfg);                               % validation and defaults

fNotes = fullfile(runDir, 'RUN_NOTES.md');
if ~isfile(fNotes)
    error('fd3_optMainResume:no_run_notes', 'fd3_optMainResume: %s not found; init requires the run notes file', fNotes);
end
% hashes of the run notes and of cfg
notesHash = fd3_hash('raw', readBytes(fNotes));
cfgHash = fd3_hash(cfg);
% subdirectories and the GPU lock directory, created only if missing
sub = {'cache', 'jobs', 'ckpt', 'mid'};
for q = 1:numel(sub)
    d = fullfile(runDir, sub{q});
    if ~isfolder(d), mustMkdir(d); end
end
lockDir = fullfile(getenv('HOME'), '.fd3_gpulocks');      % default lock directory of fd3_poolInit
if ~isfolder(lockDir), mustMkdir(lockDir); end
% run_config.sha256 is written last and marks a complete init
tmp = fullfile(runDir, sprintf('tmp_%d_run_config.mat', matlabProcessID));
try
    save(tmp, 'cfg', '-v7');
    L = load(tmp, 'cfg');
    if ~(isfield(L, 'cfg') && strcmp(fd3_hash(L.cfg), cfgHash))
        error('fd3_optMainResume:io', 'fd3_optMainResume: cfg hash read back from run_config.mat does not match');
    end
    [ok, msg] = movefile(tmp, fCfg, 'f');
    if ~ok, error('fd3_optMainResume:io', 'fd3_optMainResume: movefile to %s failed: %s', fCfg, msg); end
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
writeTextAtomic(fullfile(runDir, 'supervisor.conf'), sprintf('MAX_RESTARTS=3\nBACKOFF="60 300 900"\n'));
writeTextAtomic(fSha, sprintf('%s\n', cfgHash));
fd3_optLog('event', runDir, 'INIT', struct('notesHash', notesHash, 'cfgHash', cfgHash, 'host', hostName(), 'utc', fd3_optLog('utc')));
fprintf('fd3_optMainResume init: %s frozen (cfg hash %s), runDir %s\n', fCfg, cfgHash, runDir);
end

function cfg = checkCfg(cfg)
% Validate cfg and return it with defaults filled in (the frozen copy).
bad = @(varargin) error('fd3_optMainResume:bad_cfg', ['fd3_optMainResume init: ', varargin{1}], varargin{2:end});
if ~(isstruct(cfg) && isscalar(cfg)), bad('cfg must be a scalar struct'); end
known = {'alpha_a', 'dampField', 'betaSched', 'betaIters', 'maxIters', 'stop', 'P', 'obj', 'params', 'gpuList', 'nCPU', ...
    'ctxCacheDir', 'xi0spec', 'sceneKind', 'production', 'loopCorners'};
extra = setdiff(fieldnames(cfg), known);
if ~isempty(extra), bad('unknown cfg fields: %s (allowed: %s)', strjoin(extra(:)', ', '), strjoin(known, ' ')); end
where = findFunctionHandle(cfg, 'cfg');
if ~isempty(where), bad('%s is a function_handle; not allowed anywhere in cfg', where); end

% ---- defaults
if ~isfield(cfg, 'gpuList'), cfg.gpuList = [1 2]; end
if ~isfield(cfg, 'nCPU'), cfg.nCPU = 0; end
if ~isfield(cfg, 'ctxCacheDir'), cfg.ctxCacheDir = ''; end
if ~isfield(cfg, 'xi0spec'), cfg.xi0spec = struct('kind', 'uniform'); end
if ~isfield(cfg, 'sceneKind'), cfg.sceneKind = 'prod'; end
if ~isfield(cfg, 'production'), cfg.production = true; end

% ---- checks
if ~isfield(cfg, 'alpha_a') || ~(isnumeric(cfg.alpha_a) && isscalar(cfg.alpha_a) && isreal(cfg.alpha_a)) || isnan(cfg.alpha_a)
    bad('cfg.alpha_a is required (real non-NaN scalar, no default)');
end
if ~((islogical(cfg.production) || isnumeric(cfg.production)) && isscalar(cfg.production))
    bad('cfg.production must be a logical scalar');
end
cfg.production = logical(cfg.production);
allScenes = {'prod', 'prodWide', 'prodWide_full', 'A44', 'A44Wide', 'A44_full', 'half', 'half_wide', 'half_wide_full', 'coarse_test_half', 'coarse_test_full', 'coarse_test_wide'};
prodScenes = {'prod', 'prodWide', 'prodWide_full', 'A44', 'A44Wide', 'A44_full'};
fullScenes = {'A44_full', 'coarse_test_full', 'prodWide_full', 'half_wide_full'};
if ~(ischar(cfg.sceneKind) && any(strcmp(cfg.sceneKind, allScenes)))
    bad('cfg.sceneKind must be one of %s (got ''%s'')', strjoin(allScenes, ' / '), char(string(cfg.sceneKind)));
end
g = cfg.gpuList;
if ~(isnumeric(g) && (isempty(g) || (isvector(g) && all(isfinite(g(:))) && all(g(:) >= 1) && all(g(:) == round(g(:))) ...
        && numel(unique(g)) == numel(g))))
    bad('cfg.gpuList must be empty or a vector of distinct positive integers (MATLAB GPU indices)');
end
if ~(isnumeric(cfg.nCPU) && isscalar(cfg.nCPU) && isfinite(cfg.nCPU) && cfg.nCPU >= 0 && cfg.nCPU == round(cfg.nCPU))
    bad('cfg.nCPU must be a nonnegative integer');
end
if cfg.production && ~(any(strcmp(cfg.sceneKind, prodScenes)) && ~isempty(g))
    bad('production = true requires sceneKind in {%s} and a nonempty gpuList (got sceneKind = ''%s'', gpuList = %s)', ...
        strjoin(prodScenes, ', '), cfg.sceneKind, mat2str(g));
end
if isfield(cfg, 'loopCorners')
    lc = cfg.loopCorners;
    if ~(isnumeric(lc) && isvector(lc) && ~isempty(lc) && all(ismember(lc(:), 1:3)) && numel(unique(lc(:))) == numel(lc))
        bad('cfg.loopCorners must be a subset of 1..3 without repeats');
    end
    cfg.loopCorners = reshape(double(lc), 1, []);
end
if isempty(g) && cfg.nCPU < 1 && cfg.production
    bad('empty gpuList with nCPU < 1 requires production = false');
end
if ~(ischar(cfg.ctxCacheDir) && (isrow(cfg.ctxCacheDir) || isempty(cfg.ctxCacheDir)))
    bad('cfg.ctxCacheDir must be a char row (empty = <runDir>/cache)');
end
if isfield(cfg, 'dampField') && ~(ischar(cfg.dampField) && isrow(cfg.dampField)), bad('cfg.dampField must be a char row'); end
if isfield(cfg, 'betaSched') && ~(isnumeric(cfg.betaSched) && ~isempty(cfg.betaSched)), bad('cfg.betaSched must be a nonempty numeric vector'); end
if isfield(cfg, 'betaIters') && ~(isnumeric(cfg.betaIters) && ~isempty(cfg.betaIters) && all(cfg.betaIters(:) >= 1) ...
        && all(cfg.betaIters(:) == round(cfg.betaIters(:))))
    bad('cfg.betaIters must be a vector of positive integers');
end
if isfield(cfg, 'maxIters') && ~(isnumeric(cfg.maxIters) && isscalar(cfg.maxIters) && cfg.maxIters >= 0 && cfg.maxIters == round(cfg.maxIters))
    bad('cfg.maxIters must be a nonnegative integer');
end
if isfield(cfg, 'stop')
    s = cfg.stop;
    if ~(isstruct(s) && isscalar(s)) || ~isempty(setdiff(fieldnames(s), {'effective'}))
        bad('cfg.stop may only have the field .effective');
    end
    if isfield(s, 'effective') && ~okEffective(s.effective)
        bad('cfg.stop.effective must be a cellstr with elements from maxIters, manual, literal, rel');
    end
end
simCfg = struct();
if isfield(cfg, 'obj')
    o = cfg.obj;
    if ~(isstruct(o) && isscalar(o)) || ~isempty(setdiff(fieldnames(o), {'sim'}))
        bad('cfg.obj may only have the field .sim');
    end
    if isfield(o, 'sim')
        if ~(isstruct(o.sim) && isscalar(o.sim)), bad('cfg.obj.sim must be a scalar struct'); end
        simCfg = o.sim;
    end
end
if isempty(g) && ((isfield(simCfg, 'core') && isequal(simCfg.core, 'mex')) || (isfield(simCfg, 'useGPU') && isequal(logical(simCfg.useGPU), true)))
    bad('with an empty gpuList, cfg.obj.sim must not use core = ''mex'' or useGPU = true');
end
if isfield(cfg, 'params') && ~(isstruct(cfg.params) && isscalar(cfg.params)), bad('cfg.params must be a scalar struct'); end
if isfield(cfg, 'P')
    Pc = cfg.P;
    if ~(isstruct(Pc) && isscalar(Pc)), bad('cfg.P must be a scalar struct (overrides of gcParams())'); end
    fn = fieldnames(Pc);
    der = intersect(fn, {'eta_xi', 'R_filter', 'w0', 'eps_si', 'eps_sio2', 'eps_air'});
    if ~isempty(der)
        bad('cfg.P must not contain the derived fields %s', strjoin(der(:)', ', '));
    end
    src = intersect(fn, {'mfd', 'n_si', 'n_sio2', 'n_air'});
    if ~isempty(src)
        bad('cfg.P must not override %s', strjoin(src(:)', ', '));
    end
    unk = setdiff(fn, fieldnames(gcParams()));
    if ~isempty(unk), bad('cfg.P has fields not in gcParams(): %s', strjoin(unk(:)', ', ')); end
end
wantFull = any(strcmp(cfg.sceneKind, fullScenes));
hasHalfFalse = isfield(cfg, 'P') && isfield(cfg.P, 'half_domain_y') && isequal(logical(cfg.P.half_domain_y), false);
if wantFull && ~hasHalfFalse
    bad('sceneKind = ''%s'' (full domain) requires cfg.P.half_domain_y = false', cfg.sceneKind);
elseif ~wantFull && hasHalfFalse
    bad('cfg.P.half_domain_y = false requires a full-domain sceneKind (A44_full, coarse_test_full, prodWide_full, half_wide_full), got ''%s''', cfg.sceneKind);
end
x = cfg.xi0spec;
if ~(isstruct(x) && isscalar(x) && isfield(x, 'kind') && ischar(x.kind)), bad('cfg.xi0spec must be a scalar struct with .kind'); end
isNum1 = @(v) isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v);
switch x.kind
    case 'uniform'
        need = {};
    case 'perturb'
        need = {'seed', 'amp'};
        if ~(all(isfield(x, need)) && isNum1(x.seed) && x.seed >= 0 && x.seed == round(x.seed) && isNum1(x.amp))
            bad('xi0spec.kind = ''perturb'' requires .seed (nonnegative integer) and .amp (real)');
        end
    case 'file'
        need = {'path', 'sha'};
        if ~(all(isfield(x, need)) && ischar(x.path) && isrow(x.path) && ischar(x.sha) ...
                && ~isempty(regexp(x.sha, '^[0-9a-f]{64}$', 'once')))
            bad('xi0spec.kind = ''file'' requires .path (.mat file, variable xi0) and .sha (fd3_hash(xi0), 64 lowercase hex digits)');
        end
    otherwise
        bad('cfg.xi0spec.kind must be ''uniform'', ''perturb'' or ''file'' (got ''%s'')', x.kind);
end
extra = setdiff(fieldnames(x), [{'kind'}, need]);
if ~isempty(extra), bad('cfg.xi0spec (kind = ''%s'') has unknown fields: %s', x.kind, strjoin(extra(:)', ', ')); end
end

function where = findFunctionHandle(v, name)
% Path of the first function_handle found recursively in structs and cells ('' if none).
where = '';
if isa(v, 'function_handle')
    where = name;
elseif isstruct(v)
    fn = fieldnames(v);
    for i = 1:numel(v)
        for j = 1:numel(fn)
            if isscalar(v), nm = sprintf('%s.%s', name, fn{j}); else, nm = sprintf('%s(%d).%s', name, i, fn{j}); end
            where = findFunctionHandle(v(i).(fn{j}), nm);
            if ~isempty(where), return, end
        end
    end
elseif iscell(v)
    for i = 1:numel(v)
        where = findFunctionHandle(v{i}, sprintf('%s{%d}', name, i));
        if ~isempty(where), return, end
    end
end
end

% ==================================================================== retune

function doRetune(runDir, tune)
runDir = absRunDir(runDir);
badT = @(varargin) error('fd3_optMainResume:bad_tune', ['fd3_optMainResume retune: ', varargin{1}], varargin{2:end});
if ~isfile(fullfile(runDir, 'run_config.sha256'))
    badT('%s is not initialised (no run_config.sha256)', runDir);
end
checkTune(tune, true);
fn = fieldnames(tune);
if isempty(fn), badT('tune has no fields (nothing to change)'); end

fT = fullfile(runDir, 'run_tune.mat');
old = struct();
hadOld = isfile(fT);
if hadOld
    old = loadTune(fT);                            % throws on a corrupt file
end
new = old;
parts = cell(1, numel(fn));
for q = 1:numel(fn)
    key = fn{q};
    if isfield(old, key), ov = v2s(old.(key)); else, ov = '<unset>'; end
    new.(key) = tune.(key);
    parts{q} = sprintf('%s %s -> %s', key, ov, v2s(tune.(key)));
end
% back up the old file, then write via temp file + movefile
bak = '';
if hadOld
    stamp = char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyyMMdd''T''HHmmss''Z'''));
    bak = fullfile(runDir, sprintf('run_tune.%s.bak.mat', stamp));
    n = 1;
    while isfile(bak)                              % second retune within the same second
        n = n + 1;
        bak = fullfile(runDir, sprintf('run_tune.%s_%d.bak.mat', stamp, n));
    end
    [ok, msg] = copyfile(fT, bak);
    if ~ok, error('fd3_optMainResume:io', 'fd3_optMainResume retune: backup %s failed: %s', bak, msg); end
end
tune = new;                                        % saved variable is tune (merged content)
tmp = fullfile(runDir, sprintf('tmp_%d_run_tune.mat', matlabProcessID));
try
    save(tmp, 'tune', '-v7');
    L = load(tmp, 'tune');
    if ~(isfield(L, 'tune') && isequaln(L.tune, new))
        error('fd3_optMainResume:io', 'fd3_optMainResume retune: run_tune.mat read back does not match');
    end
    [ok, msg] = movefile(tmp, fT, 'f');
    if ~ok, error('fd3_optMainResume:io', 'fd3_optMainResume retune: movefile to %s failed: %s', fT, msg); end
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
txt = strjoin(parts, '; ');
if ~isempty(bak), [~, bn, be] = fileparts(bak); txt = sprintf('%s; bak=%s%s', txt, bn, be); end
fd3_optLog('event', runDir, 'RETUNE', txt);
fprintf('fd3_optMainResume retune: %s (takes effect at the next MATLAB start)\n', txt);
end

function checkTune(tune, strict)
% Validate tune keys and values. strict = true (retune input) requires maxIters >= 1.
badT = @(varargin) error('fd3_optMainResume:bad_tune', ['fd3_optMainResume: ', varargin{1}], varargin{2:end});
if ~(isstruct(tune) && isscalar(tune)), badT('tune must be a flat scalar struct'); end
keys = fd3_optCkpt('tuneKeys');
extra = setdiff(fieldnames(tune), keys);
if ~isempty(extra)
    badT('tune has fields outside the seven tunable keys: %s (tunable: %s)', strjoin(extra(:)', ', '), strjoin(keys(:)', ' '));
end
fn = fieldnames(tune);
for q = 1:numel(fn)
    v = tune.(fn{q});
    switch fn{q}
        case 'maxIters'
            lo = 0; if strict, lo = 1; end
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= lo && v == round(v))
                badT('tune.maxIters must be an integer >= %d', lo);
            end
        case 'stop_effective'
            if ~okEffective(v), badT('tune.stop_effective must be a cellstr with elements from maxIters, manual, literal, rel'); end
        case 'fd3_resid_tol_opt_adj'               % NaN = same as fd3_resid_tol_opt
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && (isnan(v) || (isfinite(v) && v > 0)))
                badT('tune.fd3_resid_tol_opt_adj must be a positive real scalar or NaN');
            end
        case {'fd3_resid_tol_opt', 'fd3_max_steps_loop'}
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v > 0)
                badT('tune.%s must be a positive real scalar', fn{q});
            end
        otherwise                                  % opt_badRerunFactor, opt_diskStopGB
            if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 0)
                badT('tune.%s must be a nonnegative real scalar', fn{q});
            end
    end
end
end

function tune = loadTune(fT)
% Load run_tune.mat. Load failure -> tune_io (restartable); missing or invalid tune -> bad_tune.
try
    L = load(fT, 'tune');
catch e
    error('fd3_optMainResume:tune_io', 'fd3_optMainResume: cannot load %s: %s', fT, e.message);
end
if ~isfield(L, 'tune')
    error('fd3_optMainResume:bad_tune', 'fd3_optMainResume: no variable tune in %s', fT);
end
tune = L.tune;
checkTune(tune, false);
end

function tf = okEffective(v)
tf = iscellstr(v) && ~isempty(v) && isempty(setdiff(v, {'maxIters', 'manual', 'literal', 'rel'})); %#ok<ISCLSTR>
end

% ==================================================================== run

function H = doRun(runDir, testOpt)
H = [];
runDir = absRunDir(runDir);
hook = [];
if ~(isstruct(testOpt) && isscalar(testOpt)) || ~isempty(setdiff(fieldnames(testOpt), {'hook'}))
    error('fd3_optMainResume:bad_args', 'fd3_optMainResume(runDir, testOpt): testOpt must be a scalar struct with only the field .hook');
end
if isfield(testOpt, 'hook') && ~isempty(testOpt.hook)
    if ~isa(testOpt.hook, 'function_handle')
        error('fd3_optMainResume:bad_args', 'fd3_optMainResume(runDir, testOpt): testOpt.hook must be a function handle');
    end
    hook = testOpt.hook;
end
closePool = onCleanup(@poolOff);
try
    % ---- frozen config
    fCfg = fullfile(runDir, 'run_config.mat');
    fSha = fullfile(runDir, 'run_config.sha256');
    if ~isfile(fSha)
        fd3_optLog('alert', runDir, 'init_incomplete', struct( ...
            'what', 'run_config.sha256 not found', ...
            'run_config_mat_exists', isfile(fCfg), ...
            'fix', 'init is accepted while run_config.sha256 is missing'));
        return
    end
    want = strtrim(fileread(fSha));
    [cfg, have, why] = loadCfg(fCfg);
    if ~isempty(cfg) && ~strcmp(have, want), why = 'run_config.mat loads, but fd3_hash(cfg) differs from run_config.sha256'; end
    if isempty(cfg) || ~strcmp(have, want)
        fd3_optLog('alert', runDir, 'config_changed', struct( ...
            'what', 'run_config.mat does not match the hash frozen at init', ...
            'sha256_file', want, 'sha256_now', have, 'detail', why));
        return
    end
    % ---- tunable keys
    tune = struct();
    fT = fullfile(runDir, 'run_tune.mat');
    if isfile(fT), tune = loadTune(fT); end
    prm = struct();
    if isfield(cfg, 'params') && ~isempty(cfg.params), prm = cfg.params; end
    pKeys = setdiff(fd3_optCkpt('tuneKeys'), {'maxIters', 'stop_effective'}, 'stable');
    for q = 1:numel(pKeys)
        if isfield(tune, pKeys{q}), prm.(pKeys{q}) = tune.(pKeys{q}); end
    end
    opt = struct();
    opt.params = prm;
    if isfield(tune, 'maxIters'), opt.maxIters = tune.maxIters; elseif isfield(cfg, 'maxIters'), opt.maxIters = cfg.maxIters; end
    if isfield(tune, 'stop_effective')
        opt.stop = struct(); opt.stop.effective = tune.stop_effective;
    elseif isfield(cfg, 'stop') && isfield(cfg.stop, 'effective')
        opt.stop = struct(); opt.stop.effective = cfg.stop.effective;
    end
    % ---- diary (appends to an existing log)
    prevDiary = struct('on', strcmp(get(0, 'Diary'), 'on'), 'file', get(0, 'DiaryFile'));
    diary(fullfile(runDir, 'log.txt'));
    closeDiary = onCleanup(@() diaryRestore(prevDiary));
    fprintf('\n==== fd3_optMainResume %s  host %s  pid %d  runDir %s\n', fd3_optLog('utc'), hostName(), matlabProcessID, runDir);
    fprintf('     production %d  sceneKind %s  gpuList %s  nCPU %d  cfg hash %s  tune keys [%s]\n', cfg.production, cfg.sceneKind, ...
        mat2str(cfg.gpuList), cfg.nCPU, have, strjoin(fieldnames(tune)', ' '));
    % ---- pool before the scene; if GPUs are requested but missing, stop
    [pool, pinfo] = fd3_poolInit(cfg.gpuList, struct('nCPU', cfg.nCPU));
    ints = @(v) strjoin(arrayfun(@(x) sprintf('%d', x), reshape(v, 1, []), 'UniformOutput', false), ' ');
    fd3_optLog('event', runDir, 'POOL', sprintf('mode=%s gpu=[%s] workerPid=[%s] lockPid=[%s] coexist=%s note=%s', ...
        pinfo.mode, ints(pinfo.gpu), ints(pinfo.workerPid), ints(pinfo.lockPid), getenv('FD3_GPU_COEXIST'), strjoin(pinfo.note, ';')));
    if ~isempty(cfg.gpuList)
        ai = struct('gpuList', cfg.gpuList, 'gotGpu', pinfo.gpu, 'mode', pinfo.mode, 'note', strjoin(pinfo.note, ';'), ...
            'coexist', getenv('FD3_GPU_COEXIST'), 'production', cfg.production);
        if isempty(pool)
            fd3_optLog('alert', runDir, 'no_gpu', ai);
            return
        end
        if numel(pinfo.gpu) < numel(cfg.gpuList)
            fd3_optLog('alert', runDir, 'pool_degraded', ai);     % no retry, no run on fewer GPUs
            return
        end
    end
    % ---- scene, P, obj
    tOpt = struct();
    switch cfg.sceneKind
        case 'prod'
            S = fd3_scene();
        case 'prodWide_full'                       % prodWide, full domain
            wo = fd3_wideOpt(); wo.half = false;
            S = fd3_scene(wo);
        case 'prodWide'                            % 20 nm grid, output waveguide width = design region width
            S = fd3_scene(fd3_wideOpt());
        case 'A44'
            S = fd3_scene(fd3_coarseOpt([], 'A44', struct('half', true)));
        case 'A44_full'
            S = fd3_scene(fd3_coarseOpt([], 'A44', struct('half', false)));
        case 'A44Wide'                             % A44 grid, output waveguide width = design region width
            wo = fd3_coarseOpt([], 'A44', struct('half', true)); wo.wg_width = wo.W;
            S = fd3_scene(wo);
        case 'coarse_test_wide'                    % small CPU A44Wide, yb = 20 cells
            [S, tOpt] = coarseTestScene(true, true);
        case 'half'
            [S, tOpt] = fd3_testScene('half');
        case 'half_wide_full'                      % small CPU version of prodWide_full
            [S, tOpt] = fd3_testScene('wideFull');
        case 'half_wide'                           % small CPU version of prodWide
            [S, tOpt] = fd3_testScene('wide');
        case 'coarse_test_half'
            [S, tOpt] = coarseTestScene(true);
        case 'coarse_test_full'
            [S, tOpt] = coarseTestScene(false);
        otherwise
            error('fd3_optMainResume:bad_cfg', 'fd3_optMainResume: cfg.sceneKind = ''%s'' is not available', cfg.sceneKind);
    end
    P = gcParams();
    if isfield(cfg, 'P') && ~isempty(cfg.P)
        fn = fieldnames(cfg.P);
        for q = 1:numel(fn), P.(fn{q}) = cfg.P.(fn{q}); end
    end
    P.R_filter = P.filter_R;                       % derived as in gcParams
    P.eta_xi = 1 - P.eta_solid;
    simCfg = struct();
    if isfield(cfg, 'obj') && isfield(cfg.obj, 'sim') && ~isempty(cfg.obj.sim), simCfg = cfg.obj.sim; end
    cacheDir = fullfile(runDir, 'cache');
    if ~isempty(cfg.ctxCacheDir), cacheDir = cfg.ctxCacheDir; end
    ctx = struct();
    ctx.cacheDir = cacheDir;
    if cfg.production
        sim = simCfg;                              % fd3_optRun completes ctx.sim
    else
        sim = struct();
        if isfield(tOpt, 'sim'), sim = tOpt.sim; end
        fn = fieldnames(simCfg);
        for q = 1:numel(fn), sim.(fn{q}) = simCfg.(fn{q}); end
        ctx.sim = sim;                             % convention of fd3_testScene
    end
    if isempty(cfg.gpuList) && ((isfield(sim, 'core') && isequal(sim.core, 'mex')) || (isfield(sim, 'useGPU') && isequal(logical(sim.useGPU), true)))
        error('fd3_optMainResume:gpu_without_pool', ['fd3_optMainResume: cfg.gpuList is empty, ' ...
            'but the effective obj.sim uses the GPU (core = ''mex'' or useGPU = true)']);
    end
    obj = struct();
    obj.pool = pool; obj.S = S; obj.sim = sim; obj.ctx = ctx; obj.runDir = runDir;
    opt.obj = obj;
    opt.P = P;
    opt.alpha_a = cfg.alpha_a;
    pass = {'dampField', 'betaSched', 'betaIters', 'loopCorners'};
    for q = 1:numel(pass)
        if isfield(cfg, pass{q}), opt.(pass{q}) = cfg.(pass{q}); end
    end
    if ~isfile(fullfile(runDir, 'ckpt', 'ckpt_0000.mat'))
        opt.xi0 = buildXi0(cfg.xi0spec, P, S);     % fresh start only
    end
    opt.resumeFrom = 'auto';
    opt.production = cfg.production;
    opt.jobDir = fullfile(runDir, 'jobs');
    if ~isempty(hook), opt.hook = hook; end

    H = fd3_optRun(runDir, opt);

    % ---- DONE
    r = H.stopReason;
    if ischar(r) && any(strcmp(r, {'maxIters', 'literal', 'rel', 'manual'}))
        writeTextAtomic(fullfile(runDir, 'DONE'), sprintf('time: %s\nstopReason: %s\nk: %d\n', fd3_optLog('utc'), r, H.k));
        fd3_optLog('event', runDir, 'DONE', struct('stopReason', r, 'k', H.k));
        fprintf('fd3_optMainResume: DONE (stopReason %s, k %d)\n', r, H.k);
    else
        fprintf('fd3_optMainResume: fd3_optRun returned stopReason ''%s''; DONE not written\n', char(r));
    end
catch e
    H = [];
    [code, hit] = classify(e);
    if ~isempty(code)
        % listed or deterministic error: ALERT and return without rethrowing
        fprintf('fd3_optMainResume: %s -> ALERT %s\n%s\n', e.identifier, code, e.message);
        ai = struct('identifier', e.identifier, 'message', e.message, 'where', topFrame(e));
        if strcmp(code, 'deterministic')
            ai.stack = stackTop(e, 5);
        end
        if ~isempty(hit)                           % match is a wrapped cause
            fprintf('  original error (cause): %s\n  %s\n', hit.identifier, hit.message);
            ai.causeIdentifier = hit.identifier;
            ai.causeMessage = hit.message;
            if strcmp(code, 'deterministic')
                ai.causeStack = stackTop(hit, 5);
            end
        end
        fd3_optLog('alert', runDir, code, ai);
        return
    end
    % other errors: log ERR and rethrow
    try
        fd3_optLog('event', runDir, 'ERR', struct('src', 'fd3_optMainResume', 'identifier', e.identifier, ...
            'message', e.message, 'where', topFrame(e)));
        fprintf('fd3_optMainResume: error not in the ALERT table, logged ERR, rethrowing:\n%s\n', getReport(e, 'extended', 'hyperlinks', 'off'));
    catch
    end
    rethrow(e);
end
end

function [code, hit] = classify(e)
% ALERT code for an error ('' = restartable). Checks e, then e.cause{i} recursively in order.
% hit = the matching cause (MException), or [] if e itself matched or nothing matched.
hit = [];
code = classifyOne(e);
if ~isempty(code), return, end
c = e.cause;
for i = 1:numel(c)
    if ~isa(c{i}, 'MException'), continue, end
    [code, inner] = classify(c{i});
    if ~isempty(code)
        hit = inner;
        if isempty(hit), hit = c{i}; end
        return
    end
end
end

function code = classifyOne(e)
% ALERT code for a single MException, ignoring its causes ('' = not listed).
code = '';
id = e.identifier;
if strcmp(id, 'fd3_worker:busy')
    code = 'gpu_busy';
elseif strcmp(id, 'fd3_objectiveSub:oom') || contains(e.message, 'out of memory', 'IgnoreCase', true)
    code = 'oom';
else
    names = {'ckpt_missing', 'cfg_mismatch', 'unknown_param', 'param_conflict', 'hard_constraint', 'production_config'};
    tok = regexp(id, '^fd3_optRun:(\w+)$', 'tokens', 'once');
    if ~isempty(tok) && any(strcmp(tok{1}, names))
        code = tok{1};
        return
    end
    if isDeterministic(id, e.message)
        code = 'deterministic';
    elseif strcmp(id, 'fd3_objectiveSub:worker_lost')
        % fd3_objectiveSub and fd3_hardCE re-raise worker errors as worker_lost with the original
        % identifier in the message; apply the same rules.
        [okW, origId, origMsg] = unwrapWorkerLost(e.message);
        if okW && isDeterministic(origId, origMsg)
            code = 'deterministic';
        end
    end
end
end

function tf = isDeterministic(id, msg)
% True if id is listed, or if an assertion without custom id has a listed message prefix.
[detIds, detPrefixes] = deterministicRules();
if any(strcmp(id, detIds))
    tf = true;
    return
end
tf = false;
if isempty(id) || strcmp(id, 'MATLAB:assertion:failed')
    m = strtrim(msg);
    if any(cellfun(@(p) strncmp(m, p, numel(p)), detPrefixes))
        tf = true;
    end
end
end

function [ok, origId, origMsg] = unwrapWorkerLost(msg)
% Original id and message from fd3_objectiveSub ('original error [id]') or fd3_hardCE messages.
ok = false; origId = ''; origMsg = '';
tok = regexp(msg, '; original error \[([^\]]*)\]\s*([\s\S]*)$', 'tokens', 'once');
if ~isempty(tok)
    ok = true;
    origId = strtrim(tok{1});
    origMsg = strtrim(tok{2});
    return
end
tok = regexp(msg, '^fd3_hardCE:\s*([\s\S]*)\(original identifier:([^)]*)\)\s*$', 'tokens', 'once');
if ~isempty(tok)
    ok = true;
    origId = strtrim(tok{2});
    m = strtrim(tok{1});
    m = regexprep(m, '^(?:job \d+ failed|error submitting [^:]+|error fetching the output of job \d+):\s*', '', 'once');
    origMsg = strtrim(m);
end
end

function [ids, msgPrefixes] = deterministicRules()
% Errors that recur on restart with the same config, code and input. I/O errors and lost workers
% are not listed and stay restartable.
ids = { ...
    ... % configuration, parameters, start design and pool
    'fd3_optRun:bad_opt', ...
    'fd3_optMainResume:bad_cfg', ...
    'fd3_optMainResume:bad_tune', ...
    'fd3_optMainResume:gpu_without_pool', ...
    'fd3_optMainResume:xi0', ...
    'fd3_objectiveSub:bad_param', ...
    'fd3_objectiveSub:unsupported', ...
    ... % internal contracts and core settings
    'fd3_optRun:bad_grad', ...
    'fd3_optRun:hfields', ...
    'fd3_optCkpt:bad_ck', ...
    'fd3_optCkpt:bad_parts', ...
    'fd3_optCkpt:unknown_cmd', ...
    'fd3_optLog:bad_H', ...
    'fd3_optLog:no_runDir', ...
    'fd3_optLog:unknown_cmd', ...
    'fd3_jobStore:bad_cmd', ...
    'fd3_jobStore:bad_arg', ...
    'fd3_jobStore:bad_out', ...
    'fd3_hash:bad_args', ...
    'fd3_hash:unsupported_type', ...
    'fd3_core:cmd', ...
    'fd3_core:backend', ...
    'fd3_core:mexPeriodic', ...
    'fd3_core:mexType', ...
    'fd3_core:mexSize', ...
    'fd3_core:mexMasked', ...
    ... % MATLAB programming errors
    'MATLAB:UndefinedFunction', ...
    'MATLAB:badsubscript', ...
    'MATLAB:nonExistentField', ...
    'MATLAB:minrhs', ...
    'MATLAB:maxrhs', ...
    'MATLAB:TooManyInputs', ...
    'MATLAB:TooManyOutputs', ...
    'MATLAB:narginchk:notEnoughInputs', ...
    'MATLAB:narginchk:tooManyInputs', ...
    'MATLAB:sizeDimensionsMustMatch', ...
    'MATLAB:dimagree'};
% assertions without custom identifier, matched by message prefix
msgPrefixes = {'fd3_grad:'};
end

function [cfg, have, why] = loadCfg(fCfg)
% Load cfg from run_config.mat and hash it; on failure cfg = [], have = '' and why explains.
cfg = []; have = ''; why = '';
if ~isfile(fCfg), why = 'run_config.mat not found'; return, end
try
    L = load(fCfg, 'cfg');
catch e
    why = ['cannot load run_config.mat: ', e.message]; return
end
if ~isfield(L, 'cfg'), why = 'no variable cfg in run_config.mat'; return, end
try
    have = fd3_hash(L.cfg);
catch e
    if strcmp(e.identifier, 'fd3_hash:unsupported_type')
        why = ['cfg cannot be hashed: ', e.message]; return
    end
    rethrow(e);                                    % other fd3_hash errors
end
cfg = L.cfg;
end

function xi = buildXi0(spec, P, S)
% Start design from xi0spec.
switch spec.kind
    case 'uniform'
        xi = P.init_value * ones(S.nPix);
    case 'perturb'
        s0 = rng;                                  % restore the global RNG state afterwards
        rng(spec.seed, 'twister');
        xi = min(max(P.init_value + spec.amp * (2 * rand(S.nPix) - 1), 0), 1);
        rng(s0);
    case 'file'
        if ~isfile(spec.path)
            error('fd3_optMainResume:xi0', 'fd3_optMainResume: xi0spec.path not found: %s', spec.path);
        end
        L = load(spec.path, 'xi0');
        if ~isfield(L, 'xi0') || ~(isa(L.xi0, 'double') && isreal(L.xi0) && isequal(size(L.xi0), S.nPix))
            error('fd3_optMainResume:xi0', 'fd3_optMainResume: %s must contain xi0 (%d x %d real double, S.nPix)', spec.path, S.nPix(1), S.nPix(2));
        end
        h = fd3_hash(L.xi0);
        if ~strcmp(h, spec.sha)
            error('fd3_optMainResume:xi0', 'fd3_optMainResume: %s: xi0 hash %s differs from xi0spec.sha %s', spec.path, h, spec.sha);
        end
        xi = L.xi0;
    otherwise
        error('fd3_optMainResume:xi0', 'fd3_optMainResume: unknown xi0spec.kind %s', spec.kind);
end
end

function poolOff()
try
    p = gcp('nocreate');
    if ~isempty(p), delete(p); end
catch
end
end

function diaryRestore(prev)
% Reattach the caller's previous diary file, or turn diary off.
try
    diary off
    if prev.on && ~isempty(prev.file), diary(prev.file); end
catch
end
end

% ==================================================================== helpers

function runDir = absRunDir(runDir)
if ~((ischar(runDir) && isrow(runDir)) || (isstring(runDir) && isscalar(runDir))) || strlength(runDir) == 0
    error('fd3_optMainResume:bad_runDir', 'fd3_optMainResume: runDir must be a nonempty string');
end
runDir = char(runDir);
if ~isfolder(runDir)
    error('fd3_optMainResume:bad_runDir', 'fd3_optMainResume: runDir not found: %s', runDir);
end
d = dir(runDir);                                   % first entry is '.', whose folder is the absolute path
if ~isempty(d) && ~isempty(d(1).folder), runDir = d(1).folder; end
end

function b = readBytes(f)
fid = fopen(f, 'r');
if fid < 0, error('fd3_optMainResume:io', 'fd3_optMainResume: cannot open %s', f); end
b = fread(fid, Inf, '*uint8');
fclose(fid);
end

function mustMkdir(d)
[ok, msg] = mkdir(d);
if ~ok, error('fd3_optMainResume:io', 'fd3_optMainResume: mkdir %s failed: %s', d, msg); end
end

function writeTextAtomic(f, txt)
% Write via a temp file in the same directory + movefile.
[p, n, x] = fileparts(f);
tmp = fullfile(p, sprintf('tmp_%d_%s%s', matlabProcessID, n, x));
fid = fopen(tmp, 'w', 'n', 'UTF-8');
if fid < 0, error('fd3_optMainResume:io', 'fd3_optMainResume: cannot open %s', tmp); end
try
    fprintf(fid, '%s', txt);
catch e
    fclose(fid);
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
fclose(fid);
[ok, msg] = movefile(tmp, f, 'f');
if ~ok
    if isfile(tmp), delete(tmp); end
    error('fd3_optMainResume:io', 'fd3_optMainResume: movefile to %s failed: %s', f, msg);
end
end

function h = hostName()
[st, h] = system('hostname');
h = strtrim(h);
if st ~= 0 || isempty(h), h = strtrim(getenv('HOSTNAME')); end
if isempty(h), h = 'unknown'; end
h = regexprep(h, '\s+', ' ');
end

function s = topFrame(e)
s = '';
if ~isempty(e.stack), s = sprintf('%s:%d', e.stack(1).name, e.stack(1).line); end
end

function s = stackTop(e, nMax)
% First nMax stack frames as 'name:line' joined by ' <- '; '(none)' if empty.
s = '(none)';
if isempty(e.stack), return, end
n = min(numel(e.stack), nMax);
p = cell(1, n);
for i = 1:n
    p{i} = sprintf('%s:%d', e.stack(i).name, e.stack(i).line);
end
s = strjoin(p, ' <- ');
end

function s = v2s(v)
% tune value -> text
if iscellstr(v) %#ok<ISCLSTR>
    s = ['{', strjoin(reshape(v, 1, []), ','), '}'];
elseif ischar(v)
    s = v;
elseif (isnumeric(v) || islogical(v)) && ismatrix(v)
    s = mat2str(v, 17);
else
    s = strtrim(regexprep(evalc('disp(v)'), '\s+', ' '));
end
end

function [S, opt] = coarseTestScene(isHalf, isWide)
if nargin < 2, isWide = false; end
% Small CPU scene on the 44 nm A44 grid (t_si = 5 cells, wg_width = 10 cells), reduced geometry.
h = 0.044;
g = struct( ...
    'half',        logical(isHalf), ...
    'd',           [h h h], ...
    'npml',        8, ...
    'L',           20 * h, ...
    'W',           20 * h, ...
    'wg_side',     13 * h, ...
    'right',       6 * h, ...
    'yb',          14 * h, ...
    't_sub',       4 * h, ...
    't_box',       8 * h, ...
    't_si',        5 * h, ...
    'air',         10 * h, ...
    'wg_width',    0.440, ...
    'z_src',       4 * h, ...
    'z_refl',      7 * h, ...
    'z_sub',       2 * h, ...
    'x_mon',       -12 * h, ...
    'x_monscan',   [-12, -14] * h, ...
    'x_wgref',     -16 * h, ...
    'x_fluxL',     -19 * h, ...
    'x_fluxR',     13 * h, ...
    'y_fluxS',     11 * h, ...
    'w0',          0.30, ...
    'mode_margin', 6 * h);
if isWide, g.wg_width = g.W; g.yb = 20 * h; end
S = fd3_scene(g);
opt = struct();
opt.S = S;
opt.sim = struct('tau', 2, 'tol', 1e-3, 'every', 50, 'maxSteps', 18000);
opt.ctx = struct('sim', opt.sim);
end
