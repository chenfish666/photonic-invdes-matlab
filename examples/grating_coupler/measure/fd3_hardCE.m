function r = fd3_hardCE(pool, S, xi, c, opt)
%FD3_HARDCE  Coupling efficiency of the binarized design (forward run only, lam0).
%   R = FD3_HARDCE(POOL, S, XI, C, OPT) mirrors XI to the full y range, applies the conic filter,
%   binarizes it for each robust variant in C (damping sigma = 0), runs the forward (fiber-excited)
%   simulation at lam0 and returns CE.
%   No adjoint run, no spectrum, no files written. FD3_MEASUREFINAL uses the same design mapping.
%
%   Inputs
%     POOL  pool from FD3_POOLINIT, or [] to run serially on the client (non-production only)
%     S     scene from FD3_SCENE / FD3_TESTSCENE; thin-slice scenes are not supported
%     XI    design variable on the y > 0 half: S.nPix (half domain) or S.nPix(1) x S.nPix(2)/2
%     C     variant indices (1 eroded, 2 nominal, 3 dilated); a vector returns a struct array
%     OPT   options:
%       .P           fields overriding gcParams() (default gcParams()); R_filter is then reset to
%                    filter_R. Uses R_filter, pixel, eta_xi, eps_si, eps_air
%       .ctx         FD3_CONTEXT options, used as given. .cacheDir is required with a pool;
%                    .sim defaults to OPT.sim before tol/maxSteps are applied. Without .lams the
%                    context holds lam0 only.
%       .sim         forward simulation options (core, prec, tau, every, ...)
%       .params      overrides of fd3_params(); only the names in allowedParams are accepted
%                    (else fd3_optRun:unknown_param). Uses fd3_resid_tol_opt, fd3_max_steps_loop.
%       .production  default false. true requires OPT.sim.core = 'mex', OPT.sim.prec = 'single'
%                    and a non-empty POOL (fd3_optRun:production_config).
%
%   With production = true the forward run uses tol = fd3_resid_tol_opt and
%   maxSteps = fd3_max_steps_loop; otherwise each is applied only if given in OPT.params, and a
%   missing tol defaults to fd3_params().fd3_resid_tol.
%
%   Outputs, R(i) for variant C(i)
%     .CE        coupling efficiency at lam0 (modal overlap / Pin)
%     .resid     forward-run residual sqrt(U_end/U_max); .steps time steps
%     .seconds   forward-run wall time on the worker (includes material setup and Ctx load,
%                excludes queueing)
%     .xbin      binary design on the scene pixels (1 = air), as M.xbin(:,:,c) of FD3_MEASUREFINAL
%     .c         variant index
%     .ctxKey    Ctx.key
%     .tol       residual tolerance in effect
%     .residBad  true if resid > tol or resid is NaN (recorded only, no error)
%
%   Errors on the pool path: a job error, a closed pool or a submission error cancels the
%   remaining jobs, waits for them and raises
%     fd3_objectiveSub:oom          message contains 'out of memory' (case-insensitive)
%     fd3_worker:busy               job failed with this identifier (message passed through)
%     fd3_objectiveSub:worker_lost  any other failure, including a closed pool
%   Failures are read from F.Error.
%   On the serial path errors propagate unchanged.
%
%   See also FD3_MEASUREFINAL, FD3_MEASONE, FD3_OBJECTIVESUB, FD3_OPTRUN.
if nargin < 5 || isempty(opt), opt = struct(); end

% ---- parameters
prm = struct(); if isfield(opt, 'params') && ~isempty(opt.params), prm = opt.params; end
if ~(isstruct(prm) && isscalar(prm))
    error('fd3_optRun:unknown_param', 'fd3_hardCE: opt.params must be a scalar struct');
end
fp = fieldnames(prm);
bad = setdiff(fp, allowedParams());
if ~isempty(bad)
    error('fd3_optRun:unknown_param', 'fd3_hardCE: unknown fields in opt.params: %s', strjoin(bad(:)', ', '));
end
Qe = fd3_params();
for q = 1:numel(fp), Qe.(fp{q}) = prm.(fp{q}); end
production = false; if isfield(opt, 'production') && ~isempty(opt.production), production = logical(opt.production); end
P = gcParams();
if isfield(opt, 'P') && ~isempty(opt.P), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
so = struct(); if isfield(opt, 'sim') && ~isempty(opt.sim), so = opt.sim; end
co = struct(); if isfield(opt, 'ctx') && ~isempty(opt.ctx), co = opt.ctx; end
if ~isfield(co, 'sim'), co.sim = so; end                 % OPT.sim before tol/maxSteps are applied
if production
    if ~(strcmp(getf(so, 'core', ''), 'mex') && strcmp(getf(so, 'prec', ''), 'single'))
        error('fd3_optRun:production_config', 'fd3_hardCE: production = true requires opt.sim.core = ''mex'' and opt.sim.prec = ''single''');
    end
    if isempty(pool)
        error('fd3_optRun:production_config', 'fd3_hardCE: production = true requires a non-empty pool');
    end
    so.tol = Qe.fd3_resid_tol_opt; so.maxSteps = Qe.fd3_max_steps_loop;
else
    if isfield(prm, 'fd3_resid_tol_opt'), so.tol = prm.fd3_resid_tol_opt; end
    if isfield(prm, 'fd3_max_steps_loop'), so.maxSteps = prm.fd3_max_steps_loop; end
end
tol = getf(so, 'tol', fd3_params().fd3_resid_tol);       % default applied by fd3_buildSim

% ---- client (CPU): mirror, filter, binarize, map to eps on the scene pixels
assert(~S.per(2), 'fd3_hardCE: thin-slice scenes are not supported');
if S.half, mode = 'half'; nh = S.nPix(2); else, mode = 'full'; nh = S.nPix(2) / 2; end
assert(isequal(size(xi), [S.nPix(1) nh]), 'fd3_hardCE: xi must be %d x %d (y > 0 half only)', S.nPix(1), nh);
c = c(:)';
assert(~isempty(c) && all(ismember(c, 1:numel(P.eta_xi))), 'fd3_hardCE: c must contain variant indices 1..%d', numel(P.eta_xi));
n = numel(c);
xiF = [fliplr(xi), xi];
xt = conicFilter(xiF, P.R_filter, P.pixel);
epsPix = cell(1, n); xbin = cell(1, n);
for i = 1:n
    xb = binarize(xt, P.eta_xi(c(i)));
    epsF = epsInterp(xb, P.eps_si, P.eps_air);
    epsPix{i} = fd3_halfMap('pick', epsF, mode);
    xbin{i} = fd3_halfMap('pick', xb, mode);
end
r = repmat(struct('CE', NaN, 'resid', NaN, 'steps', NaN, 'seconds', NaN, 'xbin', [], 'c', NaN, 'ctxKey', '', 'tol', tol, 'residBad', true), 1, n);

if isempty(pool)
    % ---- serial path on the client
    Ctx = fd3_context(S, co);
    for i = 1:n
        fwd = fd3_worker(S.g, epsPix{i}, zeros(size(epsPix{i})), 'fwd', co, so);
        r(i) = pack(r(i), Ctx, fwd, xbin{i}, c(i));
        clear fwd
    end
    return
end

% ---- pool path
assert(isfield(co, 'cacheDir') && ~isempty(co.cacheDir), 'fd3_hardCE: opt.ctx.cacheDir is required');
F = parallel.FevalFuture.empty(1, 0);
if poolDead(pool), fail(F, [], 'pool is closed (before submitting ctx)'); end
% 1. Ctx: one worker computes or loads it
try
    F(end + 1) = parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, so);
catch E
    fail(F, E, 'error submitting the ctx job');
end
waitAll(F, pool);
Ctx = fetchOne(F, 1);
assert(strncmp(Ctx.key, S.key, numel(S.key)), 'fd3_hardCE: scene rebuilt on the worker differs from the client scene (Ctx.key does not start with S.key)');
% 2. queue one forward run per variant
F = parallel.FevalFuture.empty(1, 0);
for i = 1:n
    try
        F(end + 1) = parfeval(pool, @fd3_worker, 1, S.g, epsPix{i}, zeros(size(epsPix{i})), 'fwd', co, so); %#ok<AGROW>
    catch E
        fail(F, E, sprintf('error submitting fwd (c = %d)', c(i)));
    end
end
% 3. wait for all, then collect in the order of c
waitAll(F, pool);
for i = 1:n
    fwd = fetchOne(F, i);
    r(i) = pack(r(i), Ctx, fwd, xbin{i}, c(i));
    clear fwd
end
end

function ri = pack(ri, Ctx, fwd, xbin, c)
% adj = [] skips the adjoint-dependent metrics
m = fd3_measOne(Ctx, fwd, [], 1);
ri.CE = m.CE; ri.resid = fwd.R.resid; ri.steps = fwd.R.steps; ri.seconds = fwd.worker.seconds;
ri.xbin = xbin; ri.c = c; ri.ctxKey = Ctx.key;
ri.residBad = isnan(ri.resid) || ri.resid > ri.tol;
end

function names = allowedParams()
% Accepted OPT.params fields (same list as fd3_optRun and fd3_objectiveSub).
names = {'fd3_resid_tol_opt', 'fd3_resid_tol_opt_adj', 'fd3_max_steps_loop', 'sub_enable', 'sub_spec', ...
    'sub_lastCorner', 'opt_badRerunFactor', 'opt_ckptKeep', 'opt_histEvery', 'opt_diskStopGB', 'opt_stopWin', ...
    'opt_stopRel', 'fd3_resid_tol', 'fd3_max_steps'};
end

function tf = poolDead(pool)
tf = ~isvalid(pool) || pool.NumWorkers == 0;
end

function waitAll(F, pool)
% Wait for all futures, polling every 5 s; a job error or a closed pool calls fail.
while true
    done = wait(F, 'finished', 5);
    ib = find(arrayfun(@(f) ~isempty(f.Error), F), 1);
    if ~isempty(ib), fail(F, F(ib).Error, sprintf('job %d failed', ib)); end
    if done, return; end
    if poolDead(pool), fail(F, [], 'pool is closed (while waiting for jobs)'); end
end
end

function out = fetchOne(F, i)
% F(i).Error is checked before fetchOutputs.
if ~isempty(F(i).Error), fail(F, F(i).Error, sprintf('job %d failed', i)); end
try
    out = fetchOutputs(F(i));
catch E
    fail(F, E, sprintf('error fetching the output of job %d', i));
end
end

function fail(F, E, what)
% Single failure exit: cancel the remaining futures, wait up to 60 s, then raise the classified
% error. The pool itself is left untouched.
for q = 1:numel(F)
    try
        cancel(F(q));
    catch
    end
end
if ~isempty(F)
    try
        wait(F, 'finished', 60);
    catch
    end
end
id = ''; msg = what;
if ~isempty(E)
    id = E.identifier; msg = sprintf('%s:%s', what, E.message);
end
if contains(lower(msg), 'out of memory')
    error('fd3_objectiveSub:oom', 'fd3_hardCE: %s', msg);
elseif strcmp(id, 'fd3_worker:busy')
    error('fd3_worker:busy', '%s', E.message);
else
    error('fd3_objectiveSub:worker_lost', 'fd3_hardCE: %s (original identifier: %s)', msg, id);
end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
