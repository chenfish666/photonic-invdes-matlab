function out = fd3_objectiveSub(xi, beta, alpha_a, opt)
%FD3_OBJECTIVESUB  Robust 3D objective with a subgradient (adjoint for the worst variant only).
%   OUT = FD3_OBJECTIVESUB(XI, BETA, ALPHA_A, OPT) runs the forward simulations of the eroded,
%   nominal and dilated variants (corner = 1, 2, 3) and the adjoint of the variant with the
%   lowest coupling efficiency (CE); OUT.grad is a subgradient of min(CE). XI, BETA, ALPHA_A are
%   as in FD3_OBJECTIVE (XI is the y > 0 half; the full S.nPix design for a full-domain scene with
%   P.half_domain_y = false).
%
%   Options
%     .pool        pool from fd3_poolInit; empty = sequential on the client
%     .S .sim .ctx .dampField .P   as in FD3_OBJECTIVEPAR; .ctx.cacheDir is required with a pool;
%                  .ctx.sim defaults to .sim without the .params overrides
%     .params      overrides of fd3_params(); allowed fields (else fd3_optRun:unknown_param):
%                    fd3_resid_tol_opt fd3_resid_tol_opt_adj fd3_max_steps_loop sub_enable sub_spec
%                    sub_lastCorner opt_badRerunFactor opt_ckptKeep opt_histEvery opt_diskStopGB
%                    opt_stopWin opt_stopRel fd3_resid_tol fd3_max_steps
%     .production  default false; true requires sim.core = 'mex', sim.prec = 'single', a pool and
%                  an explicit .ctx.sim (else fd3_optRun:production_config)
%     .loopCorners subset of 1:3 to evaluate, default 1:3
%     .jobDir      job-store directory for this iteration; empty = none
%     .runDir      existing directory for events.log (fd3_optLog); empty = no events
%     .iterTag     label written into events
%     .hook        test hook hook(name, info), default []:
%                    so = hook('simOpt', struct('c',c,'kind',kind,'simOpt',so))  before each
%                         non-rerun job; the returned options are the effective ones
%                    hook('beforeSubmit', struct('c',c,'kind',kind))  before an actual submission
%                    hook('afterSubmit', struct('stage','fwd'|'adj'))  after the forward batch /
%                         each adjoint submission (also for job-store hits)
%   With sub_enable = true, .corners, .wantGrad and .keep = true raise fd3_objectiveSub:unsupported.
%
%   Simulation options: tolF = fd3_resid_tol_opt, tolA = fd3_resid_tol_opt_adj (NaN -> tolF).
%   In production mode forward/adjoint use tol = tolF/tolA and maxSteps = fd3_max_steps_loop;
%   otherwise only fields given explicitly in .params override .sim. A job is bad if its residual
%   exceeds the tol of its effective options (fd3_params().fd3_resid_tol if absent).
%
%   sub_enable = false delegates to FD3_OBJECTIVEPAR with the forward options as .sim (gradients
%   of all variants, single tolerance; .corners, .wantGrad, .keep passed through; no job store,
%   hook or .sched). It requires opt_badRerunFactor = 0 and fd3_resid_tol_opt_adj = NaN (else
%   fd3_optRun:param_conflict); extra fields: .gradKind = 'all3', .rerun = 0, .gap, .specHit,
%   .wall_fwd, .wall_adj = NaN, .residBadJobs against the single tolerance.
%
%   Schedule (sub_enable = true): forward runs are queued with variant sub_lastCorner last. With
%   sub_spec and >= 2 workers, when exactly two forward runs have finished the adjoint of the one
%   with lower CE is submitted speculatively. Once all forward runs are done, worst = argmin CE
%   (ties -> lower index) and its adjoint is used or submitted. With .jobDir, every job is first
%   looked up in the job store. All jobs are awaited before returning.
%   With opt_badRerunFactor > 0, each bad forward run and the worst adjoint are rerun once with
%   maxSteps scaled by the factor; jobs still bad set OUT.residBad. An unused speculative
%   adjoint is not counted (WARN spec_resid only).
%
%   Errors: on a failed job, a dead pool, or an error while submitting (hooks, job-store load),
%   the remaining futures are cancelled, an ERR event is written and fd3_objectiveSub:oom
%   ('out of memory' in the message), fd3_worker:busy or fd3_objectiveSub:worker_lost is raised.
%   Other errors are rethrown unchanged after cancelling.
%
%   Outputs: the fields of FD3_OBJECTIVEPAR; .gradAll, .R_wg, .CE_wf and column 2 of .resid and
%   .steps are set for the worst variant only (NaN or zero elsewhere). Additional fields:
%     .gradKind      'subgradient'
%     .gap           (second-lowest CE - lowest CE) / lowest CE
%     .specHit       speculative adjoint hit the worst variant (NaN if none)
%     .rerun         number of rerun jobs
%     .residBadJobs  struct array (c, kind, r, tol)
%     .wall_fwd      first forward submission to last forward finish, s
%     .wall_adj      start to finish of the adjoint used, s
%     .ctxSeconds, .ctxKey
%     .sched         per job: c kind pid uuid start finish (UTC) steps seconds role resid tol
%                    maxSteps key, source = 'run' | 'jobStore' | 'rerun' | 'spec'; for job-store
%                    hits pid/uuid/steps/seconds are those of the original run, start = finish =
%                    load time
%   Events: WARN (jobstore_reject, spec_resid), SPECHIT, SPECMISS, JOBSTORE, ERR.
%
%   See also FD3_OBJECTIVEPAR, FD3_OBJECTIVE, FD3_JOBSTORE, FD3_WORKER.
t0 = tic;
if nargin < 4, opt = struct(); end

% ---- (1) opt.params -> Qe
[Qe, prm] = mergeParams(opt);
production = logical(getf(opt, 'production', false));
pool = getf(opt, 'pool', []);
sim0 = getf(opt, 'sim', struct());
runDir = getf(opt, 'runDir', '');
tag = getf(opt, 'iterTag', ''); if isnumeric(tag) || islogical(tag), tag = mat2str(tag); end
if ~isempty(runDir) && ~isfolder(runDir)
    error('fd3_objectiveSub:bad_param', 'fd3_objectiveSub: opt.runDir does not exist: %s', char(runDir));
end

% ---- (2) Production checks
if production
    if ~(isfield(sim0, 'core') && strcmp(sim0.core, 'mex') && isfield(sim0, 'prec') && strcmp(sim0.prec, 'single'))
        error('fd3_optRun:production_config', 'fd3_objectiveSub: production = true requires opt.sim.core = ''mex'' and opt.sim.prec = ''single''');
    end
    if isempty(pool)
        error('fd3_optRun:production_config', 'fd3_objectiveSub: production = true requires opt.pool');
    end
    if ~(isfield(opt, 'ctx') && isfield(opt.ctx, 'sim'))
        error('fd3_optRun:production_config', 'fd3_objectiveSub: production = true requires an explicit opt.ctx.sim');
    end
end

% ---- Effective simulation options (forward and adjoint)
tolF = Qe.fd3_resid_tol_opt;
tolA = Qe.fd3_resid_tol_opt_adj; if isnan(tolA), tolA = tolF; end
soF = sim0; soA = sim0;
if production
    soF.tol = tolF; soF.maxSteps = Qe.fd3_max_steps_loop;
    soA.tol = tolA; soA.maxSteps = Qe.fd3_max_steps_loop;
else
    if isfield(prm, 'fd3_resid_tol_opt'), soF.tol = prm.fd3_resid_tol_opt; soA.tol = prm.fd3_resid_tol_opt; end
    if isfield(prm, 'fd3_resid_tol_opt_adj') && ~isnan(prm.fd3_resid_tol_opt_adj), soA.tol = prm.fd3_resid_tol_opt_adj; end
    if isfield(prm, 'fd3_max_steps_loop'), soF.maxSteps = prm.fd3_max_steps_loop; soA.maxSteps = prm.fd3_max_steps_loop; end
end

% ---- (3) loopCorners (default 1:3)
lc = 1:3;
if isfield(opt, 'loopCorners') && ~isempty(opt.loopCorners)
    lc = opt.loopCorners;
    if ~(isnumeric(lc) && isvector(lc) && all(ismember(lc(:), 1:3)) && numel(unique(lc(:))) == numel(lc))
        error('fd3_objectiveSub:bad_param', 'fd3_objectiveSub: opt.loopCorners must be a subset of 1..3 without repeats');
    end
    lc = reshape(double(lc), 1, []);
end

% ---- (4) sub_enable = false: delegate to fd3_objectivePar (single tol)
if ~Qe.sub_enable
    if Qe.opt_badRerunFactor ~= 0 || ~isnan(Qe.fd3_resid_tol_opt_adj)
        error('fd3_optRun:param_conflict', ['fd3_objectiveSub: with sub_enable = false, ' ...
            'opt_badRerunFactor must be 0 and fd3_resid_tol_opt_adj must be NaN (now %g, %g)'], Qe.opt_badRerunFactor, Qe.fd3_resid_tol_opt_adj);
    end
    o2 = struct();
    pass = {'pool', 'S', 'ctx', 'dampField', 'P', 'wantGrad', 'corners', 'keep'};
    for q = 1:numel(pass), if isfield(opt, pass{q}), o2.(pass{q}) = opt.(pass{q}); end, end
    if ~isequal(lc, 1:3) && ~isfield(o2, 'corners'), o2.corners = lc; end
    if ~isfield(o2, 'ctx'), o2.ctx = struct(); end
    if ~isfield(o2.ctx, 'sim'), o2.ctx.sim = sim0; end          % context ignores the .params overrides
    o2.sim = soF;
    out = fd3_objectivePar(xi, beta, alpha_a, o2);
    out.gradKind = 'all3';
    out.gap = NaN; out.specHit = NaN; out.rerun = 0; out.wall_fwd = NaN; out.wall_adj = NaN;
    out.ctxSeconds = NaN; if isfield(out, 'par'), out.ctxSeconds = out.par.ctxSeconds; end
    tol1 = getf(soF, 'tol', fd3_params().fd3_resid_tol);
    out.residBadJobs = emptyBad(); kinds = {'fwd', 'adj'};
    for c = 1:3
        for k = 1:2
            if out.resid(c, k) > tol1
                out.residBadJobs(end + 1) = struct('c', c, 'kind', kinds{k}, 'r', out.resid(c, k), 'tol', tol1);
            end
        end
    end
    return
end

% ==================================================================== sub_enable = true
if isfield(opt, 'corners') || isfield(opt, 'wantGrad') || (isfield(opt, 'keep') && ~isequal(opt.keep, false))
    error('fd3_objectiveSub:unsupported', 'fd3_objectiveSub: sub_enable = true does not support opt.corners, opt.wantGrad or opt.keep');
end
lastC = Qe.sub_lastCorner;
if ~(isnumeric(lastC) && isscalar(lastC) && any(lastC == 1:3))
    error('fd3_objectiveSub:bad_param', 'fd3_objectiveSub: sub_lastCorner must be 1, 2 or 3');
end
factor = Qe.opt_badRerunFactor;
if ~(isnumeric(factor) && isscalar(factor) && isfinite(factor) && factor >= 0)
    error('fd3_objectiveSub:bad_param', 'fd3_objectiveSub: opt_badRerunFactor must be finite and >= 0');
end
P = gcParams();
if isfield(opt, 'P'), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
if isfield(opt, 'S'), S = opt.S; else, S = fd3_scene(); end
assert(~S.per(2), 'fd3_objectiveSub: thin-slice scenes are not supported');
co = getf(opt, 'ctx', struct());
if ~isfield(co, 'sim'), co.sim = sim0; end
if ~isempty(pool)
    assert(isfield(co, 'cacheDir') && ~isempty(co.cacheDir), 'fd3_objectiveSub: opt.ctx.cacheDir is required');
end
dampField = P.damp_field; if isfield(opt, 'dampField'), dampField = opt.dampField; end
hook = getf(opt, 'hook', []);
jobDir = getf(opt, 'jobDir', '');
w0 = 2 * pi / S.lam0;
pollSec = 0.25;                                   % polling interval, s
tagTxt = ''; if ~isempty(tag), tagTxt = sprintf('iter=%s; ', tag); end

J = repmat(blankJob(0, '', ''), 1, 0);            % one record per job, in submission order
OUT = {};                                         % fd3_worker output per job (cleared after use)

% ---- 1. Context (built or loaded by one worker, or on the client)
tc = tic;
if isempty(pool)
    Ctx = fd3_context(S, co);
else
    Ctx = [];
    try
        F0 = parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, sim0);
    catch err
        fail(0, 'ctx', err.identifier, err.message);
    end
    while true
        if ~isempty(F0.Error), fail(0, 'ctx', F0.Error.identifier, F0.Error.message); end
        if strcmp(F0.State, 'finished')
            try
                Ctx = fetchOutputs(F0);
            catch err
                fail(0, 'ctx', err.identifier, err.message);
            end
            break
        end
        if poolDead()
            try, cancel(F0); catch, end %#ok<NOCOM>
            fail(0, 'ctx', '', 'pool is dead (~isvalid(pool) or NumWorkers == 0)');
        end
        pause(pollSec);
    end
end
ctxSeconds = toc(tc);
assert(strncmp(Ctx.key, S.key, numel(S.key)), 'fd3_objectiveSub: worker scene differs from client scene (Ctx.key does not start with S.key)');

% ---- 2. Design -> full-width material per variant ('full_asym': full domain, no mirror symmetry)
if S.half
    assert(~isfield(P, 'half_domain_y') || logical(P.half_domain_y), ...
        'fd3_objectiveSub: P.half_domain_y must not be false when S.half = true');
    mode = 'half'; nh = S.nPix(2); assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
elseif isfield(P, 'half_domain_y') && ~logical(P.half_domain_y)
    mode = 'full_asym'; assert(isequal(size(xi), S.nPix), 'xi must be %d x %d (full width, S.nPix)', S.nPix(1), S.nPix(2));
    xiF = xi;
else
    mode = 'full'; nh = S.nPix(2) / 2; assert(isequal(size(xi), [S.nPix(1) nh]), 'xi must be %d x %d (only the y > 0 half)', S.nPix(1), nh);
    xiF = [fliplr(xi), xi];
end
mats = cell(1, 3); caches = cell(1, 3); eH = cell(1, 3); sH = cell(1, 3);
for c = lc
    [mats{c}, caches{c}] = designToMaterial(xiF, P, c, beta, alpha_a, w0, 1, dampField);
    eH{c} = fd3_halfMap('pick', mats{c}.eps_r, mode); sH{c} = fd3_halfMap('pick', mats{c}.sigma, mode);
end

% Steps 3-8: on any error, cancel unfinished futures and rethrow unchanged.
try
    % ---- 3. Queue forward runs: other variants in index order, then sub_lastCorner
    order = [sort(setdiff(lc, lastC)), intersect(lc, lastC)];
    fwdIdx = zeros(1, 3); adjIdx = zeros(1, 3);       % index into J of the current fwd / adj job per variant (0 = none)
    for c = order
        fwdIdx(c) = launch(c, 'fwd', 'run', soF);
    end
    callAfter('fwd');

    % Single variant with >= 2 workers: submit its adjoint with the forward run
    if isscalar(lc) && ~isempty(pool) && pool.NumWorkers >= 2
        adjIdx(lc) = launch(lc, 'adj', 'run', soA);
        callAfter('adj');
    end

    % ---- 4. Wait for forward runs; speculative adjoint when exactly two of three have finished
    canSpec = (numel(lc) == 3) && logical(Qe.sub_spec) && ~isempty(pool) && pool.NumWorkers >= 2;
    specC = NaN;
    while true
        poll();
        d = [J(fwdIdx(lc)).done];                     % in lc order
        if all(d), break; end
        if canSpec && isnan(specC) && nnz(d) == 2
            cc = lc(d);
            [~, i2] = min([J(fwdIdx(cc)).CE]);        % lower CE; ties -> lower index
            specC = cc(i2);
            adjIdx(specC) = launch(specC, 'adj', 'spec', soA);
            callAfter('adj');
        end
        pause(pollSec);
    end

    % ---- 5. Rerun bad forward runs (at most once each)
    if factor > 0
        for c = order
            q = fwdIdx(c);
            if J(q).resid > J(q).tol
                so2 = J(q).so; so2.maxSteps = round(factor * J(q).maxSteps);
                OUT{q} = []; %#ok<AGROW>
                fwdIdx(c) = launch(c, 'fwd', 'rerun', so2);
            end
        end
        waitDone(fwdIdx(lc));
    end
    if isequal(lc, 1:3)
        CE = [J(fwdIdx).CE];
        [~, worst] = min(CE);   % ties -> lower index, as worstCaseMin
    else
        [~, iw] = min([J(fwdIdx(lc)).CE]);
        worst = lc(iw);
    end
    for c = setdiff(lc, worst), OUT{fwdIdx(c)} = []; end %#ok<AGROW>

    % ---- 6. Adjoint of the worst variant (reuse if already submitted); rerun once if bad
    if adjIdx(worst) == 0
        adjIdx(worst) = launch(worst, 'adj', 'run', soA);
        callAfter('adj');
    end
    waitDone(adjIdx(worst));
    q = adjIdx(worst);
    if factor > 0 && J(q).resid > J(q).tol
        so2 = J(q).so; so2.maxSteps = round(factor * J(q).maxSteps);
        OUT{q} = [];
        adjIdx(worst) = launch(worst, 'adj', 'rerun', so2);
        callAfter('adj');
        waitDone(adjIdx(worst));
    end

    % ---- 7. Assemble outputs (gradient for the worst variant only)
    out.CE = nan(1, 3); out.R_wg = nan(1, 3); out.R_fib = nan(1, 3); out.CE_wf = nan(1, 3);
    out.a = nan(1, 3); out.resid = nan(3, 2); out.steps = nan(3, 2);
    out.gradAll = zeros(numel(xi), 3);
    out.grayBar = nan(3, 2);
    if isequal(lc, 1:3), out.xi_bar = []; else, out.xi_bar = nan([size(xiF), 3]); end
    out.gradInfo = cell(1, 3);
    for c = lc
        q = fwdIdx(c);
        out.resid(c, 1) = J(q).resid; out.steps(c, 1) = J(q).steps;
        out.CE(c) = J(q).CE; out.a(c) = J(q).a; out.R_fib(c) = J(q).R_fib;
        if c == worst
            qa = adjIdx(c);
            fwd = OUT{q}; adj = OUT{qa};
            out.resid(c, 2) = J(qa).resid; out.steps(c, 2) = J(qa).steps;
            ms = fd3_measOne(Ctx, fwd, adj, 1);
            out.CE(c) = ms.CE; out.a(c) = ms.a; out.R_fib(c) = ms.R_fib;
            out.R_wg(c) = ms.R_wg; out.CE_wf(c) = ms.CE_wf;
            mg = struct('epsRule', fwd.epsRule); if isfield(fwd, 'epsCb'), mg.epsCb = fwd.epsCb; end
            [gE, gS, info] = fd3_grad(S, fwd, adj, ms.a, ms.Pm, Ctx.Pin(1), mg);
            out.gradInfo{c} = info;
            if strcmp(mode, 'full_asym')
                gxF = materialToDesignGrad(gE, gS, caches{c});
                out.gradAll(:, c) = reshape(gxF, [], 1);
            else
                gEF = fd3_halfMap('fromScene', gE, mode); gSF = fd3_halfMap('fromScene', gS, mode);
                gxF = materialToDesignGrad(gEF, gSF, caches{c});
                out.gradAll(:, c) = reshape(fd3_halfMap('fold', gxF, mode), [], 1);
            end
            fwd = []; adj = []; %#ok<NASGU> release large arrays
            OUT{q} = []; OUT{qa} = []; %#ok<AGROW>
        end
        [g1, g2] = grayFraction(mats{c}.xi_bar);
        out.grayBar(c, :) = [g1 g2];
        out.xi_bar(:, :, c) = mats{c}.xi_bar;
        out.xi_tilde = mats{c}.xi_tilde;
    end
    out.CEworst = out.CE(worst); out.worst = worst;
    out.grad = reshape(out.gradAll(:, worst), size(xi));
    out.gradKind = 'subgradient';
    [g1, g2] = grayFraction(out.xi_tilde); out.grayTilde = [g1 g2];
    out.residKind = 'decay';
    out.Pin = Ctx.Pin(1); out.PinAll = Ctx.PinAll(1); out.Pm = Ctx.Pm(1);
    out.ctxResid = Ctx.resid;

    % ---- 8. Wait for all jobs, including an unused speculative adjoint (stored and logged)
    waitDone(1:numel(J));
    OUT = {};
catch errM
    abortFutures();
    rethrow(errM);
end

% ---- 9. Residual check: forward runs and the worst adjoint, each against its own tol
counted = [fwdIdx(lc), adjIdx(worst)];
out.residBadJobs = emptyBad();
for q = counted
    if J(q).resid > J(q).tol
        out.residBadJobs(end + 1) = struct('c', J(q).c, 'kind', J(q).kind, 'r', J(q).resid, 'tol', J(q).tol);
    end
end
out.residBad = ~isempty(out.residBadJobs);
out.rerun = nnz(strcmp({J.role}, 'rerun'));
if numel(lc) >= 2
    sCE = sort(out.CE(lc));
    out.gap = (sCE(2) - sCE(1)) / sCE(1);
else
    out.gap = NaN;
end
if isnan(specC)
    out.specHit = NaN;
else
    out.specHit = (specC == worst);
    if out.specHit
        ev('SPECHIT', sprintf('%sg=%d; worst=%d', tagTxt, specC, worst));
    else
        ev('SPECMISS', sprintf('%sg=%d; worst=%d', tagTxt, specC, worst));
        q = adjIdx(specC);
        if J(q).resid > J(q).tol               % unused speculative adjoint: log only
            ev('WARN', sprintf('spec_resid %sc=%d; kind=adj; r=%.6g; tol=%.6g (unused speculative adjoint, not counted)', tagTxt, specC, J(q).resid, J(q).tol));
        end
    end
end
nHit = nnz(strcmp({J.source}, 'jobStore'));
if nHit > 0, ev('JOBSTORE', sprintf('%shits=%d; jobs=%d', tagTxt, nHit, numel(J))); end

% ---- 10. Schedule record and wall times
out.sched = struct('c', {J.c}, 'kind', {J.kind}, 'pid', {J.pid}, 'uuid', {J.uuid}, 'start', {J.start}, 'finish', {J.finish}, ...
    'steps', {J.steps}, 'seconds', {J.seconds}, 'source', {J.source}, 'role', {J.role}, 'resid', {J.resid}, 'tol', {J.tol}, ...
    'maxSteps', {J.maxSteps}, 'key', {J.key});
isF = strcmp({J.kind}, 'fwd');
out.wall_fwd = seconds(max([J(isF).finish]) - min([J(isF).submit]));
qa = adjIdx(worst);
out.wall_adj = seconds(J(qa).finish - J(qa).start);
out.ctxSeconds = ctxSeconds;
out.ctxKey = Ctx.key;
out.seconds = toc(t0);

    % ======================================== nested functions (share J, OUT, pool, Ctx, ...)
    function q = launch(c, kind, role, so)
        % hook('simOpt') -> key -> job store -> hook('beforeSubmit') -> submit (or run on client).
        % Errors from hooks, job-store loads, parfeval and fd3_worker go through fail().
        q = numel(J) + 1;
        j = blankJob(c, kind, role);
        hit = []; o = [];
        try
            if ~isempty(hook) && ~strcmp(role, 'rerun')
                so = hook('simOpt', struct('c', c, 'kind', kind, 'simOpt', so));
            end
            sm = fd3_jobStore('simM', so, S);
            j.so = so; j.tol = sm.tol; j.maxSteps = sm.maxSteps;
            j.key = fd3_jobStore('key', S, eH{c}, sH{c}, kind, so, Ctx.key);
            why = '';
            if ~isempty(jobDir), [hit, why] = fd3_jobStore('load', jobDir, j.key, kind); end
            if isempty(hit)
                if ~isempty(why) && ~strcmp(why, 'missing')
                    ev('WARN', sprintf('jobstore_reject %sc=%d; kind=%s; key=%s; why=%s', tagTxt, c, kind, j.key, why));
                end
                if ~isempty(hook), hook('beforeSubmit', struct('c', c, 'kind', kind)); end
                j.submit = utcTime();
                if isempty(pool)
                    o = fd3_worker(S.g, eH{c}, sH{c}, kind, co, so);
                    j.start = j.submit; j.finish = utcTime();
                else
                    j.F = parfeval(pool, @fd3_worker, 1, S.g, eH{c}, sH{c}, kind, co, so);
                end
            end
        catch errL
            fail(c, kind, errL.identifier, errL.message);
        end
        J(q) = j;
        if ~isempty(hit)
            J(q).source = 'jobStore';
            J(q).submit = utcTime(); J(q).start = J(q).submit; J(q).finish = J(q).submit;
            finishJob(q, hit, false);
        elseif isempty(pool)
            finishJob(q, o, true);
        end
    end

    function finishJob(q, o, doSave)
        % Store the result and schedule info; forward runs also get CE.
        if ~isfield(o, 'simM'), o.simM = fd3_jobStore('simM', J(q).so, S); end
        if doSave && ~isempty(jobDir)
            try
                fd3_jobStore('save', jobDir, J(q).key, o);
            catch errS
                abortFutures();
                rethrow(errS);
            end
        end
        J(q).pid = o.worker.pid; J(q).uuid = o.worker.uuid; J(q).seconds = o.worker.seconds;
        J(q).steps = o.R.steps; J(q).resid = o.R.resid;
        if strcmp(J(q).kind, 'fwd')
            m1 = fd3_measOne(Ctx, o, [], 1);
            J(q).CE = m1.CE; J(q).a = m1.a; J(q).R_fib = m1.R_fib;
        end
        OUT{q} = o;
        J(q).done = true;
    end

    function poll()
        % Check unfinished futures: non-empty Error -> failed; State 'finished' -> fetch.
        % Finished jobs of this pass are fetched and stored before the first failure is raised.
        bad = 0;
        for qp = find(~[J.done])
            Fp = J(qp).F;
            if ~isempty(Fp.Error)
                if bad == 0, bad = qp; end
                continue
            end
            if strcmp(Fp.State, 'finished')
                try
                    op = fetchOutputs(Fp);
                catch errP
                    fail(J(qp).c, J(qp).kind, errP.identifier, errP.message);
                end
                J(qp).start = utcTime(Fp.StartDateTime); J(qp).finish = utcTime(Fp.FinishDateTime);
                finishJob(qp, op, true);
            end
        end
        if bad > 0
            eb = J(bad).F.Error;
            fail(J(bad).c, J(bad).kind, eb.identifier, eb.message);
        end
        rest = find(~[J.done], 1);
        if ~isempty(rest) && poolDead()
            fail(J(rest).c, J(rest).kind, '', 'pool is dead (~isvalid(pool) or NumWorkers == 0)');
        end
    end

    function waitDone(idx)
        while true
            poll();
            if all([J(idx).done]), break; end
            pause(pollSec);
        end
    end

    function tf = poolDead()
        tf = false;
        if isempty(pool), return; end
        try
            tf = ~isvalid(pool) || pool.NumWorkers == 0;
        catch
            tf = true;
        end
    end

    function abortFutures()
        for qq = find(~[J.done])
            try
                if ~isempty(J(qq).F), cancel(J(qq).F); end
            catch
            end
        end
    end

    function callAfter(stage)
        % Errors from hook('afterSubmit') are rethrown unchanged after cancelling and logging.
        if isempty(hook), return; end
        try
            hook('afterSubmit', struct('stage', stage));
        catch errH
            abortFutures();
            try
                ev('ERR', sprintf('%sc=0; kind=afterSubmit_%s; code=%s; msg=%s', tagTxt, stage, errH.identifier, oneLine(errH.message)));
            catch
            end
            rethrow(errH);
        end
    end

    function fail(c, kind, id, msg)
        % Cancel remaining futures, log ERR and raise a classified error (pool left untouched).
        abortFutures();
        msg = oneLine(msg);
        if contains(lower(msg), 'out of memory')
            code = 'fd3_objectiveSub:oom';
        elseif strcmp(id, 'fd3_worker:busy')
            code = 'fd3_worker:busy';
        else
            code = 'fd3_objectiveSub:worker_lost';
        end
        try
            ev('ERR', sprintf('%sc=%d; kind=%s; code=%s; id=%s; msg=%s', tagTxt, c, kind, code, id, msg));
        catch
        end
        error(code, 'fd3_objectiveSub: job (c = %d, %s) failed; original error [%s] %s', c, kind, id, msg);
    end

    function ev(name, content)
        if ~isempty(runDir), fd3_optLog('event', runDir, name, content); end
    end
end

% ======================================================================== local functions
function [Qe, prm] = mergeParams(opt)
% Validate opt.params and merge it into fd3_params().
allowed = {'fd3_resid_tol_opt', 'fd3_resid_tol_opt_adj', 'fd3_max_steps_loop', 'sub_enable', 'sub_spec', 'sub_lastCorner', ...
    'opt_badRerunFactor', 'opt_ckptKeep', 'opt_histEvery', 'opt_diskStopGB', 'opt_stopWin', 'opt_stopRel', ...
    'fd3_resid_tol', 'fd3_max_steps'};
prm = struct();
if isfield(opt, 'params') && ~isempty(opt.params), prm = opt.params; end
if ~(isstruct(prm) && isscalar(prm))
    error('fd3_optRun:unknown_param', 'fd3_objectiveSub: opt.params must be a scalar struct');
end
fn = fieldnames(prm);
bad = setdiff(fn, allowed);
if ~isempty(bad)
    error('fd3_optRun:unknown_param', 'fd3_objectiveSub: unknown opt.params fields: %s (allowed: %s)', ...
        strjoin(bad(:)', ', '), strjoin(allowed, ' '));
end
Qe = fd3_params();
for q = 1:numel(fn), Qe.(fn{q}) = prm.(fn{q}); end
end

function j = blankJob(c, kind, role)
% role = 'run' | 'rerun' | 'spec'; source = role, or 'jobStore' for job-store hits
nat = NaT('TimeZone', 'UTC');
j = struct('c', c, 'kind', kind, 'role', role, 'source', role, 'so', struct(), 'key', '', 'tol', NaN, 'maxSteps', NaN, ...
    'F', [], 'done', false, 'pid', NaN, 'uuid', '', 'steps', NaN, 'resid', NaN, 'seconds', NaN, ...
    'submit', nat, 'start', nat, 'finish', nat, 'CE', NaN, 'a', NaN, 'R_fib', NaN);
end

function b = emptyBad()
b = struct('c', {}, 'kind', {}, 'r', {}, 'tol', {});
end

function d = utcTime(d)
% Current time, or the given datetime converted to UTC.
if nargin < 1
    d = datetime('now', 'TimeZone', 'UTC');
    return
end
if isempty(d.TimeZone), d.TimeZone = 'local'; end
d.TimeZone = 'UTC';
end

function s = oneLine(s)
s = strrep(strrep(char(s), newline, ' '), char(13), ' ');
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end
