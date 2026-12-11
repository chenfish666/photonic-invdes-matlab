function out = fd3_objectivePar(xi, beta, alpha_a, opt)
%FD3_OBJECTIVEPAR  FD3_OBJECTIVE with the simulations dispatched to a parallel pool.
%   OUT = FD3_OBJECTIVEPAR(XI, BETA, ALPHA_A, OPT) has the same interface and outputs as
%   FD3_OBJECTIVE, but the forward and adjoint runs of each variant are submitted with parfeval
%   to the workers of OPT.pool.
%     .pool   pool from fd3_poolInit; if empty or absent, FD3_OBJECTIVE is called directly
%     .ctx    context options; .ctx.cacheDir is required
%     other fields as in FD3_OBJECTIVE (.S .sim .dampField .wantGrad .corners .P .keep)
%
%   One worker builds (or loads) the context before any simulation is submitted. Workers rebuild
%   the scene from S.g and receive only the scene-pixel eps and sigma. Results are fetched in
%   variant order and assembled on the client exactly as in FD3_OBJECTIVE; the client does not
%   use the GPU.
%   Extra output OUT.par:
%     .jobs        per job: c kind pid uuid steps simSeconds workerSeconds start finish (parfeval)
%     .rounds      largest number of jobs run on one worker
%     .ctxSeconds, .wall (first submission to last finish, s), .nWorkers
%
%   See also FD3_OBJECTIVE, FD3_POOLINIT, FD3_WORKER.
if nargin < 4, opt = struct(); end
if ~isfield(opt, 'pool') || isempty(opt.pool)
    if isfield(opt, 'pool'), opt = rmfield(opt, 'pool'); end
    out = fd3_objective(xi, beta, alpha_a, opt);
    return
end
t0 = tic;
pool = opt.pool;
P = gcParams();
if isfield(opt, 'P'), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
if isfield(opt, 'S'), S = opt.S; else, S = fd3_scene(); end
assert(~S.per(2), 'fd3_objectivePar: thin-slice scenes are not supported');
co = struct(); if isfield(opt, 'ctx'), co = opt.ctx; end
so = struct(); if isfield(opt, 'sim'), so = opt.sim; end
if ~isfield(co, 'sim'), co.sim = so; end
assert(isfield(co, 'cacheDir') && ~isempty(co.cacheDir), 'fd3_objectivePar: opt.ctx.cacheDir is required');
dampField = P.damp_field; if isfield(opt, 'dampField'), dampField = opt.dampField; end
wantGrad = true; if isfield(opt, 'wantGrad'), wantGrad = opt.wantGrad; end
corners = 1:3; if isfield(opt, 'corners'), corners = opt.corners; end
keep = false; if isfield(opt, 'keep'), keep = opt.keep; end
w0 = 2 * pi / S.lam0;

% ---- 1. Context (built or loaded by one worker)
tc = tic;
F0 = parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, so);
Ctx = fetchOutputs(F0);
ctxSeconds = toc(tc);
assert(strncmp(Ctx.key, S.key, numel(S.key)), 'fd3_objectivePar: worker scene differs from client scene (Ctx.key does not start with S.key)');

% ---- 2. Half-domain design -> full-width material
if S.half
    mode = 'half'; nh = S.nPix(2); assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d', S.nPix(1), nh);
else
    mode = 'full'; nh = S.nPix(2) / 2; assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d (only the y > 0 half)', S.nPix(1), nh);
end
xiF = [fliplr(xi), xi];
toScene = @(A) fd3_halfMap('pick', A, mode);
mats = cell(1, 3); caches = cell(1, 3);
for c = corners
    [mats{c}, caches{c}] = designToMaterial(xiF, P, c, beta, alpha_a, w0, 1, dampField);
end

% ---- 3. Submit jobs in order (c, fwd), (c, adj)
jobs = struct('c', {}, 'kind', {}, 'F', {});
for c = corners
    eH = toScene(mats{c}.eps_r); sH = toScene(mats{c}.sigma);
    jobs(end + 1) = struct('c', c, 'kind', 'fwd', 'F', parfeval(pool, @fd3_worker, 1, S.g, eH, sH, 'fwd', co, so)); %#ok<AGROW>
    if wantGrad
        jobs(end + 1) = struct('c', c, 'kind', 'adj', 'F', parfeval(pool, @fd3_worker, 1, S.g, eH, sH, 'adj', co, so)); %#ok<AGROW>
    end
end
tSubmit = jobs(1).F.CreateDateTime;

% ---- 4. Fetch in variant order and assemble (same as fd3_objective)
out.CE = nan(1, 3); out.R_wg = nan(1, 3); out.R_fib = nan(1, 3); out.CE_wf = nan(1, 3);
out.a = nan(1, 3); out.resid = nan(3, 2); out.steps = nan(3, 2);
out.gradAll = zeros(numel(xi), 3);
out.grayBar = nan(3, 2); out.xi_bar = [];
par = struct('c', {}, 'kind', {}, 'pid', {}, 'uuid', {}, 'steps', {}, 'simSeconds', {}, 'workerSeconds', {}, ...
    'start', {}, 'finish', {});
for c = corners
    jf = find([jobs.c] == c & strcmp({jobs.kind}, 'fwd'));
    fwd = fetchOutputs(jobs(jf).F); par(end + 1) = jobInfo(jobs(jf), fwd); %#ok<AGROW>
    out.resid(c, 1) = fwd.R.resid; out.steps(c, 1) = fwd.R.steps;
    if keep, out.fwd{c} = fwd; end
    adj = [];
    if wantGrad
        ja = find([jobs.c] == c & strcmp({jobs.kind}, 'adj'));
        adj = fetchOutputs(jobs(ja).F); par(end + 1) = jobInfo(jobs(ja), adj); %#ok<AGROW>
        out.resid(c, 2) = adj.R.resid; out.steps(c, 2) = adj.R.steps;
        if keep, out.adj{c} = adj; end
    end
    ms = fd3_measOne(Ctx, fwd, adj, 1);
    out.CE(c) = ms.CE; out.a(c) = ms.a; out.R_fib(c) = ms.R_fib;
    out.R_wg(c) = ms.R_wg; out.CE_wf(c) = ms.CE_wf;
    if wantGrad
        mg = struct('epsRule', fwd.epsRule); if isfield(fwd, 'epsCb'), mg.epsCb = fwd.epsCb; end
        [gE, gS, info] = fd3_grad(S, fwd, adj, ms.a, ms.Pm, Ctx.Pin(1), mg);
        out.gradInfo{c} = info;
        gEF = fd3_halfMap('fromScene', gE, mode); gSF = fd3_halfMap('fromScene', gS, mode);
        gxF = materialToDesignGrad(gEF, gSF, caches{c});
        out.gradAll(:, c) = reshape(fd3_halfMap('fold', gxF, mode), [], 1);
    end
    clear fwd adj
    [g1, g2] = grayFraction(mats{c}.xi_bar);
    out.grayBar(c, :) = [g1 g2];
    out.xi_bar(:, :, c) = mats{c}.xi_bar;
    out.xi_tilde = mats{c}.xi_tilde;
end
[out.CEworst, out.worst] = min(out.CE(corners)); out.worst = corners(out.worst);
out.grad = reshape(out.gradAll(:, out.worst), size(xi));
[g1, g2] = grayFraction(out.xi_tilde); out.grayTilde = [g1 g2];
tol = getf(so, 'tol', fd3_params().fd3_resid_tol);
out.residBad = any(out.resid(:) > tol);
out.residKind = 'decay';
out.Pin = Ctx.Pin(1); out.PinAll = Ctx.PinAll(1); out.Pm = Ctx.Pm(1);
out.ctxResid = Ctx.resid;
out.par.jobs = par;
out.par.ctxSeconds = ctxSeconds;
out.par.wall = seconds(max([par.finish]) - tSubmit);
out.par.rounds = countRounds(par);
out.par.nWorkers = pool.NumWorkers;
out.seconds = toc(t0);
end

function p = jobInfo(j, r)
p = struct('c', j.c, 'kind', j.kind, 'pid', r.worker.pid, 'uuid', r.worker.uuid, 'steps', r.R.steps, ...
    'simSeconds', r.worker.simSeconds, 'workerSeconds', r.worker.seconds, ...
    'start', j.F.StartDateTime, 'finish', j.F.FinishDateTime);
end

function n = countRounds(par)
% Maximum number of jobs run on a single worker.
[~, ~, w] = unique([par.pid]);
n = max(accumarray(w(:), 1));
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
