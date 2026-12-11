function H = fd3_optRun(runDir, opt)
%FD3_OPTRUN  3D topology-optimisation loop with checkpointing and resume.
%   H = FD3_OPTRUN(RUNDIR, OPT) optimises the grating coupler. Each iteration takes beta from the
%   tanh-projection schedule, evaluates the worst-case CE and its gradient with fd3_objectiveSub
%   and updates xi with adamUpdate. Every committed iteration is checkpointed.
%   When a stop rule holds, the binarized CE of the final design is measured for
%   the eroded / nominal / dilated variants and saved to RUNDIR/mid/mid_final_k####.mat.
%   RUNDIR (created if missing) holds ckpt/, jobs/, mid/, iter_log.tsv, events.log, ALERT.txt, STOP.
%
%   Options (fields of OPT)
%     .obj          options for fd3_objectiveSub (.pool .S .sim .ctx; .ctx.cacheDir is required
%                   with a pool). .pool and .S are not checkpointed and must be passed again on
%                   resume; the scene is matched by S.key. .P .params .jobDir .iterTag
%                   .production .hook .runDir .ctx .dampField are set here.
%     .params       overrides of fd3_params(), only these fields:
%                     fd3_resid_tol_opt fd3_resid_tol_opt_adj fd3_max_steps_loop sub_enable
%                     sub_spec sub_lastCorner opt_badRerunFactor opt_ckptKeep opt_histEvery
%                     opt_diskStopGB opt_stopWin opt_stopRel fd3_resid_tol fd3_max_steps
%                   Qe = fd3_params() with these overrides; opt.params itself is passed on to
%                   fd3_objectiveSub and fd3_hardCE. With sub_enable = false, opt_badRerunFactor
%                   must be 0 and fd3_resid_tol_opt_adj NaN.
%     .alpha_a      artificial-damping coefficient; required, not NaN
%     .dampField    default P.damp_field
%     .betaSched    beta per stage (default P.beta_schedule); the last value holds beyond
%                   sum(betaIters)
%     .betaIters    iterations per stage (default P.beta_iters)
%     .maxIters     default P.iters_explore
%     .xi0          initial design, S.nPix (default P.init_value * ones(S.nPix)); fresh start only
%     .stopAfter    return after this many committed iterations, without the final measurement
%                   and with H.stopReason = '' (default Inf)
%     .P            full parameter struct (default gcParams()); used for Adam, the hard
%                   constraints and the defaults, and passed as obj.P. Without opt.P, an
%                   opt.obj.P that differs from gcParams() is an error.
%     .resumeFrom   '' (default) fresh start, an error if RUNDIR/ckpt holds checkpoints;
%                   a checkpoint file; or 'auto' = fd3_optCkpt('latest', RUNDIR). With 'auto' and
%                   no usable checkpoint, the run starts fresh only if ckpt/ holds no checkpoint and
%                   events.log has no START line, else error fd3_optRun:ckpt_missing.
%     .jobDir       job-store root (default RUNDIR/jobs); iteration k uses subdirectory k####
%     .loopCorners  variants evaluated in the loop, subset of 1:3 (default 1:3)
%     .stop         stop rules, see below
%     .production   default false; true requires obj.sim.core = 'mex', obj.sim.prec = 'single',
%                   a pool and no obj.ctx.lams, and fixes ctx.sim to the measurement settings
%                   (Qe.fd3_resid_tol, Qe.fd3_max_steps, 'mex', 'single')
%     .hook         test hook hook(name, info), default []; names 'ce' (nonempty result replaces
%                   out.CE), 'grad' (returns the gradient), 'afterRound', 'beforeFinal'. Also
%                   passed to fd3_objectiveSub.
%
%   Stop rules (OPT.stop)
%     .effective    default {'maxIters','manual'}; 'literal' and 'rel' may be added
%     .win, .relTol         defaults Qe.opt_stopWin, Qe.opt_stopRel
%     .fomTol, .consecN     defaults P.fom_tol, P.stop_consecutive
%     .stopFile             default 'STOP' (in RUNDIR)
%   FOM = worst-case CE. 'maxIters': k >= maxIters. 'literal': |FOM(k) - FOM(k-1)| < fomTol for
%   consecN consecutive iterations. 'rel': mean of the last win values of
%   |dFOM| / max(FOM(k-1), 1e-12) < relTol.
%   'manual': the STOP file exists (checked at the end of an iteration only). All quantities are
%   recorded in H whether or not the rule is effective. Precedence: maxIters, literal, rel, manual.
%
%   Iteration k:
%     0. Free disk space below Qe.opt_diskStopGB (or unreadable): ALERT disk, return.
%     1. out = fd3_objectiveSub(xi_k, beta, alpha_a, obj).
%     2. Nonfinite CE, out.residBad or nonfinite gradient: ALERT nan_ce / resid_bad / nan_grad,
%        return with H.stopReason = 'alert'; the iteration is not committed.
%     3. [xi_{k+1}, st] = adamUpdate(xi_k, grad, st, P).
%     4-7. Update H, save the checkpoint and prune old ones, append to iter_log.tsv, purge jobs.
%     8. Stop after stopAfter iterations, or do the final measurement if a stop rule holds.
%
%   Checkpoints (see fd3_optCkpt) store xi_{k+1}, the Adam state, H, k, cfgId and tune. On resume,
%   a different cfgId (numerical setup: alpha_a, dampField, beta schedule, xi0, P, scene, solver
%   settings, Qe except the tune keys) is an error fd3_optRun:cfg_mismatch; a different tune
%   (maxIters, loop tolerances and step limits, opt_badRerunFactor, opt_diskStopGB,
%   stop.effective) is accepted and logged as CFGCHANGE. Checkpoints 0, 1 and the end of each
%   beta stage are kept, plus the latest opt_ckptKeep.
%
%   Final measurement: an existing mid_final file for the same k, design, tol, maxSteps and ctxKey
%   is reused; otherwise fd3_hardCE is run and the result is written atomically, to
%   mid_final_k####_<UTC>.mat if mid_final_k####.mat already exists. mid/mid_final_k####.latest
%   and the last FINAL event name the current file. Saved fields: k, xi, xiHash, corners, CE,
%   resid, tol, maxSteps, residBad, steps, seconds (each 1 x 3), wall, ctxKey, utc. Variants that
%   did not decay print a warning but no error; a failed measurement is an error. The pool is not
%   closed here.
%
%   Output H (also stored in every checkpoint)
%     history fields of fd3_optLog('hfields'), each (1 or 3) x k, column j = iteration j;
%                   .seconds is the client wall time of the iteration up to step 4, and .Rwg
%                   has a value for the worst variant only
%     .xi, .grad    cell(1, k): design and gradient per iteration; kept for k == 1, multiples of
%                   opt_histEvery, ends of beta stages and the latest opt_ckptKeep, else []
%     .xi0, .xiFinal (= xi_{k+1}), .k (committed iterations), .hostHistory, .cfgHistory
%     .stopReason   '' | 'maxIters' | 'literal' | 'rel' | 'manual' | 'alert' ('' in checkpoints)
%   Events START, RESUME, FALLBACK, CFGCHANGE, FINAL go through fd3_optLog('event'), alerts
%   (disk, nan_ce, resid_bad, nan_grad) through fd3_optLog('alert'). Times are UTC.
%
%   See also FD3_OBJECTIVESUB, ADAMUPDATE, FD3_OPTCKPT, FD3_OPTLOG, FD3_HARDCE, FD3_OPTMAINRESUME.
if nargin < 2 || isempty(opt), opt = struct(); end
if ~((ischar(runDir) && isrow(runDir)) || (isstring(runDir) && isscalar(runDir))) || strlength(runDir) == 0
    error('fd3_optRun:bad_opt', 'fd3_optRun: runDir must be a nonempty string');
end
runDir = char(runDir);
if ~isstruct(opt) || ~isscalar(opt), error('fd3_optRun:bad_opt', 'fd3_optRun: opt must be a scalar struct'); end
d = @(f, v) getf(opt, f, v);

% ---- (1) opt.params -> Qe
prm = struct(); if isfield(opt, 'params') && ~isempty(opt.params), prm = opt.params; end
if ~(isstruct(prm) && isscalar(prm))
    error('fd3_optRun:unknown_param', 'fd3_optRun: opt.params must be a scalar struct');
end
fp = fieldnames(prm);
bad = setdiff(fp, allowedParams());
if ~isempty(bad)
    error('fd3_optRun:unknown_param', 'fd3_optRun: unknown field(s) in opt.params: %s', strjoin(bad(:)', ', '));
end
Qe = fd3_params();
for q = 1:numel(fp), Qe.(fp{q}) = prm.(fp{q}); end
if ~Qe.sub_enable && (Qe.opt_badRerunFactor ~= 0 || ~isnan(Qe.fd3_resid_tol_opt_adj))
    error('fd3_optRun:param_conflict', ['fd3_optRun: with sub_enable = false, ' ...
        'opt_badRerunFactor must be 0 and fd3_resid_tol_opt_adj must be NaN (now %g, %g)'], Qe.opt_badRerunFactor, Qe.fd3_resid_tol_opt_adj);
end

% ---- (2) alpha_a: no default
if ~isfield(opt, 'alpha_a') || ~(isnumeric(opt.alpha_a) && isscalar(opt.alpha_a) && isreal(opt.alpha_a)) || isnan(opt.alpha_a)
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.alpha_a has no default and must be a real scalar that is not NaN');
end
alpha = opt.alpha_a;

% ---- (3) P, obj, S
hasP = isfield(opt, 'P') && ~isempty(opt.P);
if hasP, P = opt.P; else, P = gcParams(); end
needP = {'theta_deg', 'polarization', 'etch_depth', 't_si', 'outside_material', 'damp_field', 'beta_schedule', 'beta_iters', ...
    'iters_explore', 'init_value', 'fom_tol', 'stop_consecutive', 'adam_lr', 'adam_beta1', 'adam_beta2', 'adam_eps'};
if ~(isstruct(P) && isscalar(P)) || ~all(isfield(P, needP))
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.P must be a complete parameter struct (gcParams() with overrides); missing: %s', ...
        strjoin(needP(~isfield(P, needP)), ', '));
end
obj = d('obj', struct());
if ~(isstruct(obj) && isscalar(obj)), error('fd3_optRun:bad_opt', 'fd3_optRun: opt.obj must be a scalar struct'); end
if ~hasP && isfield(obj, 'P') && ~isequaln(obj.P, P)
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.obj.P differs from gcParams() and opt.P is not set');
end
obj.P = P;
if isfield(obj, 'S'), S = obj.S; else, S = fd3_scene(); obj.S = S; end
pool = getf(obj, 'pool', []);
sim0 = struct(); if isfield(obj, 'sim') && ~isempty(obj.sim), sim0 = obj.sim; end
production = logical(d('production', false));

% ---- (4) Hard constraints (half domain unless P.half_domain_y = false, then S.half = false)
hc = {};
if ~isequal(P.theta_deg, 0), hc{end + 1} = 'P.theta_deg must be 0 (normal incidence)'; end
if ~strcmp(P.polarization, 'TE'), hc{end + 1} = 'P.polarization must be TE'; end
if ~isequal(P.etch_depth, P.t_si), hc{end + 1} = 'P.etch_depth must equal P.t_si (full etch)'; end
% Output waveguide 0.44 um, or as wide as the design region S.g.W (wide-output scene 'prodWide')
if ~(isfield(S, 'g') && isfield(S.g, 'wg_width') && (abs(S.g.wg_width - 0.44) < 1e-12 || (isfield(S.g, 'W') && abs(S.g.wg_width - S.g.W) < 1e-12)))
    hc{end + 1} = 'S.g.wg_width must be 0.44 um (440 nm waveguide) or equal the design-region width S.g.W (prodWide)';
end
if ~strcmp(P.outside_material, 'air'), hc{end + 1} = 'P.outside_material must be air'; end
wantHalf = true;
if isfield(P, 'half_domain_y')
    if ~((islogical(P.half_domain_y) || isnumeric(P.half_domain_y)) && isscalar(P.half_domain_y))
        hc{end + 1} = 'P.half_domain_y must be a logical scalar';
    else
        wantHalf = logical(P.half_domain_y);
    end
end
if wantHalf
    if ~(isfield(S, 'half') && isequal(logical(S.half), true)), hc{end + 1} = 'S.half must be true (half domain)'; end
else
    if ~(isfield(S, 'half') && isequal(logical(S.half), false)), hc{end + 1} = 'S.half must be false (full domain) when P.half_domain_y = false'; end
end
if isfield(S, 'd') && numel(S.d) >= 2 && abs(S.d(1) - S.d(2)) < 1e-12 && isfield(P, 'pixel') && abs(P.pixel - S.d(1)) > 1e-12
    hc{end + 1} = sprintf('P.pixel (%g) must equal S.d(1) (%g)', P.pixel, S.d(1));
end
if ~isempty(hc)
    error('fd3_optRun:hard_constraint', 'fd3_optRun: hard constraints violated: %s', strjoin(hc, ';'));
end

% ---- (5) Production checks and Ctx options
ctxOpt = struct(); if isfield(obj, 'ctx') && ~isempty(obj.ctx), ctxOpt = obj.ctx; end
if production
    if ~(isfield(sim0, 'core') && strcmp(sim0.core, 'mex') && isfield(sim0, 'prec') && strcmp(sim0.prec, 'single'))
        error('fd3_optRun:production_config', 'fd3_optRun: production = true requires opt.obj.sim.core = ''mex'' and opt.obj.sim.prec = ''single''');
    end
    if isempty(pool)
        error('fd3_optRun:production_config', 'fd3_optRun: production = true requires opt.obj.pool');
    end
    if isfield(ctxOpt, 'lams')
        error('fd3_optRun:production_config', 'fd3_optRun: production = true does not allow opt.obj.ctx.lams');
    end
    ctxOpt.sim = struct('tol', Qe.fd3_resid_tol, 'maxSteps', Qe.fd3_max_steps, 'core', 'mex', 'prec', 'single');   % measurement accuracy
    if isfield(sim0, 'every'), ctxOpt.sim.every = sim0.every; end
elseif ~isfield(ctxOpt, 'sim')
    ctxOpt.sim = sim0;
end
if ~isempty(pool) && ~(isfield(ctxOpt, 'cacheDir') && ~isempty(ctxOpt.cacheDir))
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.obj.ctx.cacheDir is required with a pool');
end

% ---- (6) Remaining options
dampField = d('dampField', P.damp_field);
bS = d('betaSched', P.beta_schedule); bI = d('betaIters', P.beta_iters);
maxIt = d('maxIters', P.iters_explore);
stopAfter = d('stopAfter', Inf);
resumeFrom = d('resumeFrom', '');
if isstring(resumeFrom) && isscalar(resumeFrom), resumeFrom = char(resumeFrom); end
jobDir = char(d('jobDir', fullfile(runDir, 'jobs')));
hook = d('hook', []);
if ~(isnumeric(bS) && ~isempty(bS) && isnumeric(bI) && ~isempty(bI) && all(bI(:) >= 1) && all(bI(:) == round(bI(:))))
    error('fd3_optRun:bad_opt', 'fd3_optRun: betaSched / betaIters must be nonempty numeric vectors (betaIters positive integers)');
end
if ~(isnumeric(maxIt) && isscalar(maxIt) && maxIt >= 0 && maxIt == round(maxIt))
    error('fd3_optRun:bad_opt', 'fd3_optRun: maxIters must be a nonnegative integer');
end
loopCorners = d('loopCorners', 1:3);
if ~(isnumeric(loopCorners) && isvector(loopCorners) && ~isempty(loopCorners) && all(ismember(loopCorners(:), 1:3)) ...
        && numel(unique(loopCorners(:))) == numel(loopCorners))
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.loopCorners must be a subset of 1..3 without repeats');
end
loopCorners = reshape(double(loopCorners), 1, []);
stop = parseStop(d('stop', struct()), Qe, P);
edges = cumsum(bI(:)');
permK = unique([0 1 edges]);                     % kept permanently: initial, iteration 1, end of each beta stage

tune = struct();                                 % current tune values
tune.maxIters = maxIt;
tune.fd3_resid_tol_opt = Qe.fd3_resid_tol_opt;
tune.fd3_resid_tol_opt_adj = Qe.fd3_resid_tol_opt_adj;
tune.fd3_max_steps_loop = Qe.fd3_max_steps_loop;
tune.opt_badRerunFactor = Qe.opt_badRerunFactor;
tune.opt_diskStopGB = Qe.opt_diskStopGB;
tune.stop_effective = stop.effective;
tKeys = fd3_optCkpt('tuneKeys');
assert(isempty(setxor(tKeys, fieldnames(tune))), 'fd3_optRun: tune keys do not match fd3_optCkpt(''tuneKeys'')');

F = fd3_optLog('hfields');
host = hostName();
simM = fd3_jobStore('simM', sim0, S);
parts = struct();
parts.alpha_a = alpha; parts.dampField = dampField; parts.betaSched = bS; parts.betaIters = bI;
parts.xi0Hash = ''; parts.P = P; parts.sceneKey = S.key; parts.simM = simM; parts.Qe = Qe;
if ~isequal(loopCorners, 1:3), parts.Qe.loopCorners = loopCorners; end

% ---- (7) Fresh start or resume
if ~isfolder(runDir), mkdir(runDir); end
ck = []; ckFile = '';
if isempty(resumeFrom)
    L = [dir(fullfile(runDir, 'ckpt', 'ckpt_*.mat')); dir(fullfile(runDir, 'ckpt', 'latest.mat'))];
    if ~isempty(L)
        error('fd3_optRun:bad_opt', ['fd3_optRun: opt.resumeFrom is empty (fresh start) but %s already holds %d ' ...
            'checkpoint file(s)'], fullfile(runDir, 'ckpt'), numel(L));
    end
elseif strcmp(resumeFrom, 'auto')
    [ck, li] = fd3_optCkpt('latest', runDir);
    for q = 1:numel(li.rejected)
        fd3_optLog('event', runDir, 'FALLBACK', sprintf('rejected=%s; why=%s; used=%s', li.rejected{q}, li.why{q}, li.file));
    end
    if isempty(ck)
        if ~(li.nFiles == 0 && ~hasStartEvent(runDir))
            error('fd3_optRun:ckpt_missing', ['fd3_optRun: resumeFrom = ''auto'' found no loadable checkpoint (%s has %d checkpoint file(s), ' ...
                'events.log %s START); not starting from scratch'], fullfile(runDir, 'ckpt'), li.nFiles, tern(hasStartEvent(runDir), 'has', 'has no'));
        end
    else
        ckFile = li.file;
    end
else
    ck = fd3_optCkpt('load', resumeFrom);        % bad file -> fd3_optCkpt:bad_file
    ckFile = resumeFrom;
end

if isempty(ck)
    % ---- Fresh start: ckpt_0000 first, then START
    xi = d('xi0', P.init_value * ones(S.nPix));
    if ~(isa(xi, 'double') && isreal(xi) && isequal(size(xi), S.nPix))
        error('fd3_optRun:bad_opt', 'fd3_optRun: opt.xi0 must be a %d x %d real double (S.nPix)', S.nPix(1), S.nPix(2));
    end
    st = []; k = 0;
    H = newHist(F, xi);
    parts.xi0Hash = fd3_hash(xi);
    id = fd3_optCkpt('cfgId', parts);
    cfgHash = fd3_hash(id);
    saveCkpt(runDir, xi, st, H, 0, S.key, id, cfgHash, tune, 'init', host, cell(1, 0));
    fd3_optLog('event', runDir, 'START', struct('host', host, 'cfgHash', cfgHash, 'alpha_a', alpha, 'maxIters', maxIt, 'production', production));
else
    % ---- Resume: RESUME, scene, cfgId, tune
    fd3_optLog('event', runDir, 'RESUME', struct('host', host, 'k', ck.k, 'file', ckFile, 'ckptHost', ck.host));
    if ~isequal(ck.sceneKey, S.key)
        error('fd3_optRun:cfg_mismatch', 'fd3_optRun: scene differs from the checkpoint (sceneKey: checkpoint %s, now %s)', ...
            oneLine(ck.sceneKey), oneLine(S.key));
    end
    if isstruct(ck.cfgId) && isfield(ck.cfgId, 'xi0Hash'), parts.xi0Hash = ck.cfgId.xi0Hash; end    % keep the xi0 hash of the checkpoint
    id = fd3_optCkpt('cfgId', parts);
    cfgHash = fd3_hash(id);
    names = fd3_optCkpt('cfgId', ck.cfgId, id);
    if ~isempty(names)
        error('fd3_optRun:cfg_mismatch', 'fd3_optRun: configuration differs from checkpoint %s (cfgId); differing fields: %s', ...
            ckFile, strjoin(names, ', '));
    end
    xi = ck.xi; st = ck.st; H = ck.H; k = double(ck.k);
    H.stopReason = '';
    for q = 1:numel(tKeys)
        key = tKeys{q};
        if isstruct(ck.tune) && isfield(ck.tune, key), old = ck.tune.(key); else, old = '<none>'; end
        if ~isequaln(old, tune.(key))
            fd3_optLog('event', runDir, 'CFGCHANGE', sprintf('%s %s -> %s', key, v2s(old), v2s(tune.(key))));
            H.cfgHistory(end + 1, :) = {k, key, old, tune.(key)};
        end
    end
end
fd3_optLog('rebuild', runDir, H);                % rebuild iter_log.tsv from H (header only on a fresh start)

% ---- (8) Stop check before the loop (STOP file not checked)
reason = stopCheck(k, H, maxIt, stop, runDir, false);
if ~isempty(reason)
    finalHardCE(runDir, k, H, pool, S, P, ctxOpt, sim0, prm, Qe, production, hook);
    H.stopReason = reason;
    return
end

% ---- (9) Loop
obj.params = prm; obj.production = production; obj.hook = hook; obj.runDir = runDir; obj.ctx = ctxOpt; obj.dampField = dampField;
if ~isequal(loopCorners, 1:3), obj.loopCorners = loopCorners; end
while true
    kk = k + 1;                                   % iteration index; xi = xi_kk
    tRound = tic;
    % 0. Disk space
    [okDf, availGB, dfTxt] = diskFreeGB(runDir);
    if ~okDf || availGB < Qe.opt_diskStopGB
        fd3_optLog('alert', runDir, 'disk', struct('round', kk, 'availGB', availGB, 'opt_diskStopGB', Qe.opt_diskStopGB, ...
            'readable', okDf, 'df', dfTxt));
        H.stopReason = 'alert';
        return
    end
    % 1. beta and objective
    [beta, seg] = betaOf(kk, bS, edges);
    obj.jobDir = fullfile(jobDir, sprintf('k%04d', kk)); obj.iterTag = kk;
    out = fd3_objectiveSub(xi, beta, alpha, obj);
    if ~isempty(hook)
        ceH = hook('ce', struct('k', kk, 'CE', out.CE));
        if ~isempty(ceH), out.CE = ceH; end
    end
    ceChk = out.CE(:);
    if ~isequal(loopCorners, 1:3) && numel(out.CE) >= max(loopCorners), ceChk = out.CE(loopCorners); end
    if ~(isnumeric(out.CE) && numel(out.CE) == 3 && all(isfinite(ceChk(:))))
        ai = struct();
        ai.k = kk; ai.CE = out.CE; ai.resid = out.resid; ai.steps = out.steps;
        ai.beta = beta; ai.worst = out.worst; ai.nonfiniteCE = nnz(~isfinite(out.CE(:)));
        ai.residBadJobs = badJobsText(out);
        ai.hint = 'The job store does not reuse nonfinite results';
        fd3_optLog('alert', runDir, 'nan_ce', ai);
        H.stopReason = 'alert';
        return
    end
    grad = out.grad;
    if ~isempty(hook), grad = hook('grad', struct('k', kk, 'grad', grad)); end
    if ~(isnumeric(grad) && isequal(size(grad), size(xi)))
        error('fd3_optRun:bad_grad', 'fd3_optRun: gradient size %s differs from xi size %s', mat2str(size(grad)), mat2str(size(xi)));
    end
    % 2. Alerts: the iteration is not committed
    isBad = any(logical(out.residBad(:)));
    nBadG = nnz(~isfinite(grad(:)));
    if isBad || nBadG > 0
        ai = struct();
        ai.residBadJobs = badJobsText(out);
        ai.resid = out.resid; ai.steps = out.steps;
        ai.round = kk; ai.beta = beta; ai.CE = out.CE; ai.worst = out.worst;
        ai.rerun = getf(out, 'rerun', NaN); ai.nonfiniteGrad = nBadG;
        ai.fd3_resid_tol_opt = Qe.fd3_resid_tol_opt; ai.fd3_resid_tol_opt_adj = Qe.fd3_resid_tol_opt_adj;
        ai.fd3_max_steps_loop = Qe.fd3_max_steps_loop; ai.opt_badRerunFactor = Qe.opt_badRerunFactor;
        fd3_optLog('alert', runDir, tern(isBad, 'resid_bad', 'nan_grad'), ai);
        H.stopReason = 'alert';
        return
    end
    % 3. Adam
    [xiNew, st] = adamUpdate(xi, grad, st, P);
    % 4. H
    H = histAdd(H, F, kk, out, grad, xi, xiNew, beta, alpha, seg, betaOfSeg(kk - 1, edges, numel(bS)), stop, toc(tRound), host);
    H = histSparse(H, kk, Qe.opt_ckptKeep, Qe.opt_histEvery, edges);
    % 5. Checkpoint (ckpt_k, then latest, both by rename) and pruning
    saveCkpt(runDir, xiNew, st, H, kk, S.key, id, cfgHash, tune, 'done', host, gpuUUIDs(out));
    fd3_optCkpt('prune', runDir, kk, Qe.opt_ckptKeep, permK);
    % 6. iter_log
    fd3_optLog('append', runDir, H, kk);
    % 7. Purge the job store up to the previous iteration
    fd3_jobStore('purge', jobDir, kk);
    fprintf('k %3d  beta %4g  CE [%.6f %.6f %.6f] worst=%d  |dFOM| %.2e  resid %.1e  %.1f s\n', ...
        kk, beta, out.CE, out.worst, H.abs_dFOM(kk), H.resid_max(kk), H.seconds(kk));
    if ~isempty(hook), hook('afterRound', struct('k', kk)); end
    xi = xiNew; k = kk;
    % 8. Stop
    if k >= stopAfter, H.stopReason = ''; return, end
    reason = stopCheck(k, H, maxIt, stop, runDir, true);
    if ~isempty(reason)
        finalHardCE(runDir, k, H, pool, S, P, ctxOpt, sim0, prm, Qe, production, hook);
        H.stopReason = reason;
        return
    end
end
end

% ==================================================================== parameters and options

function names = allowedParams()
% Allowed opt.params fields (same list as fd3_objectiveSub and fd3_hardCE)
names = {'fd3_resid_tol_opt', 'fd3_resid_tol_opt_adj', 'fd3_max_steps_loop', 'sub_enable', 'sub_spec', ...
    'sub_lastCorner', 'opt_badRerunFactor', 'opt_ckptKeep', 'opt_histEvery', 'opt_diskStopGB', 'opt_stopWin', ...
    'opt_stopRel', 'fd3_resid_tol', 'fd3_max_steps'};
end

function stop = parseStop(s, Qe, P)
if ~(isstruct(s) && isscalar(s)), error('fd3_optRun:bad_opt', 'fd3_optRun: opt.stop must be a scalar struct'); end
stop = struct();
stop.effective = {'maxIters', 'manual'};
stop.win = Qe.opt_stopWin; stop.relTol = Qe.opt_stopRel; stop.stopFile = 'STOP';
stop.fomTol = P.fom_tol; stop.consecN = P.stop_consecutive;
fn = fieldnames(s);
bad = setdiff(fn, fieldnames(stop));
if ~isempty(bad)
    error('fd3_optRun:bad_opt', 'fd3_optRun: unknown field(s) in opt.stop: %s', strjoin(bad(:)', ', '));
end
for q = 1:numel(fn), stop.(fn{q}) = s.(fn{q}); end
if ischar(stop.effective), stop.effective = {stop.effective}; end
if ~iscellstr(stop.effective) || ~isempty(setdiff(stop.effective, {'maxIters', 'manual', 'literal', 'rel'}))
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.stop.effective must be a cellstr of maxIters, manual, literal, rel');
end
stop.effective = reshape(stop.effective, 1, []);
if ~(isnumeric(stop.win) && isscalar(stop.win) && stop.win >= 1 && stop.win == round(stop.win))
    error('fd3_optRun:bad_opt', 'fd3_optRun: window of the relative rule (opt_stopWin / opt.stop.win) must be a positive integer');
end
if ~(ischar(stop.stopFile) && isrow(stop.stopFile))
    error('fd3_optRun:bad_opt', 'fd3_optRun: opt.stop.stopFile must be a file name string');
end
end

function reason = stopCheck(k, H, maxIt, stop, runDir, lookFile)
% Stop reason, or ''. If several rules hold: first of maxIters, literal, rel, manual.
reason = '';
on = @(name) any(strcmp(stop.effective, name));
if on('maxIters') && k >= maxIt
    reason = 'maxIters';
elseif on('literal') && k >= 1 && H.consec(k) >= stop.consecN
    reason = 'literal';
elseif on('rel') && k >= 1 && H.relWin(k) < stop.relTol
    reason = 'rel';
elseif lookFile && on('manual') && isfile(fullfile(runDir, stop.stopFile))
    reason = 'manual';
end
end

function [beta, seg] = betaOf(k, bS, edges)
% beta of iteration k; the last stage continues beyond sum(betaIters)
seg = betaOfSeg(k, edges, numel(bS));
beta = bS(seg);
end

function seg = betaOfSeg(k, edges, nS)
seg = find(k <= edges, 1); if isempty(seg), seg = nS; end
seg = min(seg, nS);
end

% ==================================================================== H

function H = newHist(F, xi0)
H = struct();
for q = 1:size(F, 1), H.(F{q, 1}) = zeros(F{q, 2}, 0); end
H.xi = cell(1, 0); H.grad = cell(1, 0);
H.hostHistory = cell(1, 0); H.cfgHistory = cell(0, 4);
H.stopReason = '';
H.xi0 = xi0; H.xiFinal = xi0; H.k = 0;
end

function H = histAdd(H, F, k, out, grad, xi, xiNew, beta, alpha, seg, segPrev, stop, secs, host)
% Append iteration k to the history (fields = fd3_optLog('hfields')).
FOM = out.CEworst;
r = struct();
r.beta = beta;
r.alpha_a = alpha;
r.CE = out.CE(:);
r.worst = out.worst;
r.FOM = FOM;
if k == 1
    r.abs_dFOM = NaN; r.literal = 0; r.rel_dFOM = NaN; r.consec = 0; r.firstLiteral = NaN;
    r.segStart = 0; r.worstSwitch = 0;
else
    Fp = H.FOM(k - 1);
    r.abs_dFOM = abs(FOM - Fp);
    r.literal = double(r.abs_dFOM < stop.fomTol);
    r.rel_dFOM = r.abs_dFOM / max(Fp, 1e-12);
    if r.literal, r.consec = H.consec(k - 1) + 1; else, r.consec = 0; end
    r.firstLiteral = H.firstLiteral(k - 1);
    if r.literal && isnan(r.firstLiteral), r.firstLiteral = k; end
    r.segStart = double(seg ~= segPrev);
    r.worstSwitch = double(out.worst ~= H.worst(k - 1));
end
relAll = [H.rel_dFOM(1:k - 1), r.rel_dFOM];
if k >= stop.win && ~any(isnan(relAll(k - stop.win + 1:k)))
    r.relWin = mean(relAll(k - stop.win + 1:k));
else
    r.relWin = NaN;
end
r.gray_xit = out.grayTilde(1);
r.mnd_xit = out.grayTilde(2);
r.gray_xb = out.grayBar(:, 1);
r.Rwg = out.R_wg(:);
r.Rfib = out.R_fib(:);
r.resid_max = max(out.resid(:), [], 'omitnan');
r.seconds = secs;
r.CEwf_worst = out.CE_wf(out.worst);
r.resid_fwd = out.resid(:, 1);
r.resid_adj = out.resid(out.worst, 2);
r.steps_fwd = out.steps(:, 1);
r.steps_adj = out.steps(out.worst, 2);
r.rerun = out.rerun;
r.gap = out.gap;
r.specHit = double(out.specHit);
r.gradNorm = norm(grad(:), 2);
r.adamStep = norm(xiNew(:) - xi(:), 2);
r.wall_fwd = out.wall_fwd;
r.wall_adj = out.wall_adj;
r.ctxSeconds = out.ctxSeconds;
if ~isempty(setxor(fieldnames(r), F(:, 1)))
    error('fd3_optRun:hfields', 'fd3_optRun: H fields do not match fd3_optLog(''hfields''): %s', ...
        strjoin(setxor(fieldnames(r), F(:, 1))', ', '));
end
for q = 1:size(F, 1)
    v = double(r.(F{q, 1}));
    if numel(v) ~= F{q, 2}
        error('fd3_optRun:hfields', 'fd3_optRun: H.%s needs %d value(s) per iteration, got %d', F{q, 1}, F{q, 2}, numel(v));
    end
    H.(F{q, 1})(:, k) = v(:);
end
H.xi{k} = xi;                                    % xi_k, the design that gives FOM(k) and CE(:, k)
H.grad{k} = grad;
H.hostHistory{k} = host;
H.xiFinal = xiNew;                               % xi_{k+1}
H.k = k;
end

function H = histSparse(H, k, nKeep, every, edges)
% On committing iteration k, clear xi/grad of iteration k - nKeep unless kept permanently.
j = k - nKeep;
if j >= 1 && j == round(j) && ~(j == 1 || mod(j, every) == 0 || any(j == edges))
    H.xi{j} = [];
    H.grad{j} = [];
end
end

% ==================================================================== checkpoints and final CE

function saveCkpt(runDir, xi, st, H, k, sceneKey, id, cfgHash, tune, stage, host, uuids)
ck = struct();
ck.xi = xi; ck.st = st; ck.H = H; ck.k = k;
ck.sceneKey = sceneKey; ck.cfgId = id; ck.cfgHash = cfgHash; ck.tune = tune;
ck.stage = stage; ck.matlabVer = version; ck.host = host; ck.gpuUUIDs = uuids;
ck.utc = fd3_optLog('utc');
fd3_optCkpt('save', runDir, ck);
end

function u = gpuUUIDs(out)
% GPUs used in this iteration (unique; empty on CPU); .par.jobs when sub_enable = false.
u = cell(1, 0);
if isfield(out, 'sched') && ~isempty(out.sched) && isfield(out.sched, 'uuid')
    u = {out.sched.uuid};
elseif isfield(out, 'par') && isfield(out.par, 'jobs') && ~isempty(out.par.jobs) && isfield(out.par.jobs, 'uuid')
    u = {out.par.jobs.uuid};
end
u = u(cellfun(@(s) ischar(s) && ~isempty(s), u));
u = reshape(unique(u), 1, []);
if isempty(u), u = cell(1, 0); end
end

function finalHardCE(runDir, K, H, pool, S, P, ctxOpt, sim0, prm, Qe, production, hook)
% Binarized CE of H.xiFinal (xi_{K+1}) for variants 1:3. The current result
% is the file named in the last FINAL event and in mid/mid_final_k####.latest.
if ~isempty(hook), hook('beforeFinal', struct('k', K)); end
midDir = fullfile(runDir, 'mid');
xiHash = fd3_hash(H.xiFinal);
[wantTol, wantMaxSteps, wantCtxKey] = hardCESettings(S, ctxOpt, sim0, prm, Qe, production);
[M, fHit] = findReusableFinal(midDir, K, xiHash, wantTol, wantMaxSteps, wantCtxKey);
if ~isempty(M)
    resid = reshape(M.resid, 1, []);
    tol = reshape(M.tol, 1, []);
    if isfield(M, 'residBad') && (islogical(M.residBad) || (isnumeric(M.residBad) && all(isfinite(M.residBad(:))))) && numel(M.residBad) == numel(resid)
        residBad = reshape(logical(M.residBad), 1, []);
    else
        residBad = isnan(resid) | (resid > tol);
    end
    writeLatestFinal(midDir, K, fHit);
    fd3_optLog('event', runDir, 'FINAL', struct('k', K, 'reused', true, 'CE', M.CE, 'resid', resid, 'residBad', double(residBad), 'file', fHit));
    warnHardCEResid(K, M.corners, resid, tol, residBad);
    return
end
tW = tic;
if ~S.half && isfield(P, 'half_domain_y') && ~logical(P.half_domain_y)
    r = hardCEFullAsym(pool, S, H.xiFinal, 1:3, struct('P', P, 'ctx', ctxOpt, 'sim', sim0, 'params', prm, 'production', production));
else
    r = fd3_hardCE(pool, S, H.xiFinal, 1:3, struct('P', P, 'ctx', ctxOpt, 'sim', sim0, 'params', prm, 'production', production));
end
wall = toc(tW);
M = struct();
M.k = K; M.xi = H.xiFinal; M.xiHash = xiHash;
M.corners = [r.c]; M.CE = [r.CE]; M.resid = [r.resid];
M.tol = r(1).tol; M.maxSteps = wantMaxSteps; M.residBad = logical([r.residBad]);
M.steps = [r.steps]; M.seconds = [r.seconds];
M.wall = wall; M.ctxKey = r(1).ctxKey; M.utc = fd3_optLog('utc');
if ~isfolder(midDir), mkdir(midDir); end
[f, name] = nextFinalFile(midDir, K);
tmp = fullfile(midDir, sprintf('tmp_%d_%s', matlabProcessID, name));       % does not match mid_final_k*.mat
try
    save(tmp, '-struct', 'M', '-v7');
    w = whos('-file', tmp);
    lost = setdiff(fieldnames(M), {w.name});
    if ~isempty(lost), error('fd3_optRun:io', 'fd3_optRun: temporary file for %s is missing variable(s) %s', name, strjoin(lost(:)', ' ')); end
    [ok, msg] = movefile(tmp, f, 'f');
    if ~ok, error('fd3_optRun:io', 'fd3_optRun: movefile to %s failed: %s', f, msg); end
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
writeLatestFinal(midDir, K, f);
fd3_optLog('event', runDir, 'FINAL', struct('k', K, 'reused', false, 'CE', M.CE, 'resid', M.resid, 'residBad', double(M.residBad), 'wall', wall, 'file', f));
warnHardCEResid(K, M.corners, M.resid, M.tol, M.residBad);
end

function writeLatestFinal(midDir, K, fTarget)
% Atomically write mid/mid_final_k####.latest: one line, the name of the current mid_final file.
if ~isfolder(midDir), mkdir(midDir); end
[~, bn, be] = fileparts(fTarget);
targetName = [bn, be];
latestName = sprintf('mid_final_k%04d.latest', K);
fLatest = fullfile(midDir, latestName);
tmp = fullfile(midDir, sprintf('tmp_%d_%s', matlabProcessID, latestName));
fid = fopen(tmp, 'w', 'n', 'UTF-8');
if fid < 0, error('fd3_optRun:io', 'fd3_optRun: cannot open %s', tmp); end
try
    fprintf(fid, '%s\n', targetName);
catch e
    fclose(fid);
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
fclose(fid);
[ok, msg] = movefile(tmp, fLatest, 'f');
if ~ok
    if isfile(tmp), delete(tmp); end
    error('fd3_optRun:io', 'fd3_optRun: movefile to %s failed: %s', fLatest, msg);
end
end

function [tol, maxSteps, ctxKey] = hardCESettings(S, ctxOpt, sim0, prm, Qe, production)
% Effective tol, maxSteps and ctxKey of fd3_hardCE, for matching and saving mid_final.
so = sim0;
if production
    so.tol = Qe.fd3_resid_tol_opt;
    so.maxSteps = Qe.fd3_max_steps_loop;
else
    if isfield(prm, 'fd3_resid_tol_opt'), so.tol = prm.fd3_resid_tol_opt; end
    if isfield(prm, 'fd3_max_steps_loop'), so.maxSteps = prm.fd3_max_steps_loop; end
end
sm = fd3_jobStore('simM', so, S);
tol = double(sm.tol);
maxSteps = double(sm.maxSteps);
ctxKey = expectedCtxKey(S, ctxOpt, sim0);
end

function key = expectedCtxKey(S, ctxOpt, sim0)
% Ctx.key as fd3_context computes it, without simulating, using the GPU or reading the cache.
co = ctxOpt;
if ~isfield(co, 'sim'), co.sim = sim0; end
lams = S.lam0; if isfield(co, 'lams'), lams = co.lams; end
so = struct(); if isfield(co, 'sim') && isstruct(co.sim), so = co.sim; end
Q = fd3_params();
se = struct('tau', Q.fd3_src_tau, 't0f', Q.fd3_src_t0f, 'tol', Q.fd3_resid_tol, 'every', Q.fd3_resid_every, ...
    'maxSteps', Q.fd3_max_steps, 'core', Q.fd3_core);
fs = fieldnames(so); for q = 1:numel(fs), se.(fs{q}) = so.(fs{q}); end
key = sprintf('%s_l%s_%s_er%s_op%d_v%d', S.key, sprintf('%.17g,', lams), ctxStruct2key(se), Q.fd3_eps_rule, ...
    Q.fd3_omega_prime, Q.fd3_cacheVersion);
if isfield(co, 'tag'), key = [key '_' co.tag]; end
end

function k = ctxStruct2key(s)
% Same as struct2key in fd3_context.m.
k = '';
f = sort(fieldnames(s));
for q = 1:numel(f)
    v = s.(f{q});
    if isnumeric(v) || islogical(v), v = mat2str(v, 17); end
    k = [k f{q} '=' char(string(v)) ';']; %#ok<AGROW>
end
end

function [M, fHit] = findReusableFinal(midDir, K, xiHash, wantTol, wantMaxSteps, wantCtxKey)
% Reusable mid_final_k####[_<UTC>[_n]].mat for iteration K: loads cleanly, has all fields,
% and k, xiHash, tol, maxSteps and ctxKey all match.
M = []; fHit = '';
if ~isfolder(midDir), return, end
base = sprintf('mid_final_k%04d', K);
L = dir(fullfile(midDir, [base '*.mat']));
L = L(~[L.isdir]);
if isempty(L), return, end
pat = sprintf('^%s(?:_\\d{8}T\\d{6}Z(?:_\\d+)?)?\\.mat$', base);
keep = cellfun(@(s) ~isempty(regexp(s, pat, 'once')), {L.name});
L = L(keep);
if isempty(L), return, end
[~, ord] = sort({L.name});
L = L(fliplr(ord));
[~, oTime] = sort([L.datenum], 'descend');
L = L(oTime);
for q = 1:numel(L)
    fc = fullfile(midDir, L(q).name);
    c = loadFinal(fc);
    if ~isempty(c) && isequal(double(c.k), K) && ischar(c.xiHash) && strcmp(c.xiHash, xiHash) ...
            && isnumeric(c.tol) && isscalar(c.tol) && isfinite(c.tol) && isequal(double(c.tol), wantTol) ...
            && isnumeric(c.maxSteps) && isscalar(c.maxSteps) && isfinite(c.maxSteps) && isequal(double(c.maxSteps), wantMaxSteps) ...
            && ischar(c.ctxKey) && isrow(c.ctxKey) && strcmp(c.ctxKey, wantCtxKey)
        M = c; fHit = fc;
        return
    end
end
end

function [f, name] = nextFinalFile(midDir, K)
% mid_final_k####.mat if it does not exist yet, else a UTC-stamped name.
name = sprintf('mid_final_k%04d.mat', K);
f = fullfile(midDir, name);
if ~isfile(f), return, end
stamp = char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyyMMdd''T''HHmmss''Z'''));
name = sprintf('mid_final_k%04d_%s.mat', K, stamp);
f = fullfile(midDir, name);
n = 1;
while isfile(f)
    n = n + 1;
    name = sprintf('mid_final_k%04d_%s_%d.mat', K, stamp, n);
    f = fullfile(midDir, name);
end
end

function warnHardCEResid(K, corners, resid, tol, residBad)
% Print a warning if any variant of the final measurement did not decay; no error.
if ~any(residBad), return, end
cNames = {'eroded', 'nominal', 'dilated'};
idx = find(residBad);
parts = cell(1, numel(idx));
for q = 1:numel(idx)
    i = idx(q);
    if i <= numel(corners), ci = corners(i); else, ci = i; end
    if ci >= 1 && ci <= numel(cNames)
        lbl = sprintf('c=%d(%s)', ci, cNames{ci});
    else
        lbl = sprintf('c=%d', ci);
    end
    if isscalar(tol), ti = tol; else, ti = tol(i); end
    parts{q} = sprintf('%s r=%.3e (tol=%.3e)', lbl, resid(i), ti);
end
fprintf('[warning] fd3_optRun: final binarized CE (k=%d), variants not decayed: %s\n', K, strjoin(parts, ', '));
end

function M = loadFinal(f)
% Load a mid_final file; [] on a load warning (truncated MAT v7 file) or missing fields.
M = [];
if ~isfile(f), return, end
need = {'k', 'xi', 'xiHash', 'corners', 'CE', 'resid', 'tol', 'maxSteps', 'steps', 'seconds', 'wall', 'ctxKey', 'utc'};
[m0, id0] = lastwarn;
lastwarn('');
try
    c = load(f, '-mat');
catch
    lastwarn(m0, id0);
    return
end
wmsg = lastwarn;
lastwarn(m0, id0);
if ~isempty(wmsg) || ~all(isfield(c, need)) || ~(isnumeric(c.k) && isscalar(c.k)), return, end
M = c;
end

% ==================================================================== miscellaneous

function [ok, gb, txt] = diskFreeGB(runDir)
% Available column of df -Pk (1 KiB blocks) / 1024^2 -> GB; ok = false, gb = NaN if unreadable.
ok = false; gb = NaN;
[st, txt] = system(sprintf('df -Pk %s 2>&1', shQuote(runDir)));
txt = strtrim(txt);
if st ~= 0, return, end
L = regexp(txt, '[\r\n]+', 'split');
L = L(~cellfun(@isempty, L));
if numel(L) < 2, return, end
tok = regexp(L{end}, '\s(\d+)\s+(\d+)\s+(\d+)\s+\d+%', 'tokens', 'once');
if isempty(tok), return, end
kb = str2double(tok{3});
if ~isfinite(kb), return, end
gb = kb / 1024^2;
ok = true;
end

function s = shQuote(s)
s = ['''', strrep(s, '''', '''\'''''), ''''];
end

function tf = hasStartEvent(runDir)
% True if events.log has a START line (lines are "time \t event \t text").
tf = false;
f = fullfile(runDir, 'events.log');
if ~isfile(f), return, end
txt = fileread(f);
tf = ~isempty(regexp(txt, '(^|\n)[^\t\n]*\tSTART(\t|\r|\n|$)', 'once'));
end

function h = hostName()
[st, h] = system('hostname');
h = strtrim(h);
if st ~= 0 || isempty(h), h = strtrim(getenv('HOSTNAME')); end
if isempty(h), h = 'unknown'; end
h = regexprep(h, '\s+', ' ');
end

function t = badJobsText(out)
% residBadJobs (struct array: c kind r tol) -> one line "c=2 kind=adj r=3.1e-03 tol=1e-04; ...".
t = '(none)';
if ~isfield(out, 'residBadJobs') || isempty(out.residBadJobs), return, end
b = out.residBadJobs;
p = cell(1, numel(b));
for q = 1:numel(b)
    p{q} = sprintf('c=%d kind=%s r=%.6g tol=%.6g', b(q).c, b(q).kind, b(q).r, b(q).tol);
end
t = strjoin(p, '; ');
end

function s = v2s(v)
% tune value -> text (for CFGCHANGE)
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

function s = oneLine(s)
if ~ischar(s), s = '<not a string>'; return, end
s = strtrim(regexprep(s, '\s+', ' '));
if numel(s) > 120, s = [s(1:117), '...']; end
end

function v = tern(c, a, b)
if c, v = a; else, v = b; end
end

function v = getf(s, f, v)
% s.(f) if the field exists and is nonempty, else v
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end

function r = hardCEFullAsym(pool, S, xi, c, opt)
% Binarized CE of variants c for a full-domain asymmetric design (S.half = false,
% P.half_domain_y = false, xi of full size S.nPix); same algorithm and outputs as fd3_hardCE.
prm = struct(); if isfield(opt, 'params') && ~isempty(opt.params), prm = opt.params; end
Qe = fd3_params();
fp = fieldnames(prm); for q = 1:numel(fp), Qe.(fp{q}) = prm.(fp{q}); end
production = logical(getf(opt, 'production', false));
P = gcParams();
if isfield(opt, 'P') && ~isempty(opt.P), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
so = getf(opt, 'sim', struct());
co = getf(opt, 'ctx', struct());
if ~isfield(co, 'sim'), co.sim = so; end
if production
    so.tol = Qe.fd3_resid_tol_opt; so.maxSteps = Qe.fd3_max_steps_loop;
else
    if isfield(prm, 'fd3_resid_tol_opt'), so.tol = prm.fd3_resid_tol_opt; end
    if isfield(prm, 'fd3_max_steps_loop'), so.maxSteps = prm.fd3_max_steps_loop; end
end
tol = getf(so, 'tol', fd3_params().fd3_resid_tol);

assert(~S.per(2) && ~S.half && isequal(size(xi), S.nPix), ...
    'fd3_optRun:hardCEFullAsym: xi size %s must equal the full-domain S.nPix %s', mat2str(size(xi)), mat2str(S.nPix));
c = c(:)';
n = numel(c);
xt = conicFilter(xi, P.R_filter, P.pixel);
epsPix = cell(1, n); xbin = cell(1, n);
for i = 1:n
    xb = binarize(xt, P.eta_xi(c(i)));
    epsPix{i} = epsInterp(xb, P.eps_si, P.eps_air);
    xbin{i} = xb;
end
r = repmat(struct('CE', NaN, 'resid', NaN, 'steps', NaN, 'seconds', NaN, 'xbin', [], 'c', NaN, ...
    'ctxKey', '', 'tol', tol, 'residBad', true), 1, n);

if isempty(pool)
    Ctx = fd3_context(S, co);
    for i = 1:n
        fwd = fd3_worker(S.g, epsPix{i}, zeros(size(epsPix{i})), 'fwd', co, so);
        m = fd3_measOne(Ctx, fwd, [], 1);
        r(i).CE = m.CE; r(i).resid = fwd.R.resid; r(i).steps = fwd.R.steps; r(i).seconds = fwd.worker.seconds;
        r(i).xbin = xbin{i}; r(i).c = c(i); r(i).ctxKey = Ctx.key;
        r(i).residBad = isnan(r(i).resid) || r(i).resid > r(i).tol;
        clear fwd
    end
    return
end

assert(isfield(co, 'cacheDir') && ~isempty(co.cacheDir), 'fd3_hardCE: opt.ctx.cacheDir is required');
F = parallel.FevalFuture.empty(1, 0);
if ~isvalid(pool) || pool.NumWorkers == 0, hardFail(F, [], 'pool is closed (before submitting ctx)'); end
try
    F(end + 1) = parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, so);
catch E
    hardFail(F, E, 'error submitting the ctx job');
end
hardWaitAll(F, pool);
Ctx = hardFetchOne(F, 1);
assert(strncmp(Ctx.key, S.key, numel(S.key)), 'fd3_hardCE: scene rebuilt on the worker differs from the client scene');
F = parallel.FevalFuture.empty(1, 0);
for i = 1:n
    try
        F(end + 1) = parfeval(pool, @fd3_worker, 1, S.g, epsPix{i}, zeros(size(epsPix{i})), 'fwd', co, so); %#ok<AGROW>
    catch E
        hardFail(F, E, sprintf('error submitting fwd (c = %d)', c(i)));
    end
end
hardWaitAll(F, pool);
for i = 1:n
    fwd = hardFetchOne(F, i);
    m = fd3_measOne(Ctx, fwd, [], 1);
    r(i).CE = m.CE; r(i).resid = fwd.R.resid; r(i).steps = fwd.R.steps; r(i).seconds = fwd.worker.seconds;
    r(i).xbin = xbin{i}; r(i).c = c(i); r(i).ctxKey = Ctx.key;
    r(i).residBad = isnan(r(i).resid) || r(i).resid > r(i).tol;
    clear fwd
end
end

function hardWaitAll(F, pool)
while true
    done = wait(F, 'finished', 5);
    ib = find(arrayfun(@(f) ~isempty(f.Error), F), 1);
    if ~isempty(ib), hardFail(F, F(ib).Error, sprintf('job %d failed', ib)); end
    if done, return; end
    if ~isvalid(pool) || pool.NumWorkers == 0, hardFail(F, [], 'pool is closed (while waiting for jobs)'); end
end
end

function out = hardFetchOne(F, i)
if ~isempty(F(i).Error), hardFail(F, F(i).Error, sprintf('job %d failed', i)); end
try
    out = fetchOutputs(F(i));
catch E
    hardFail(F, E, sprintf('error fetching the output of job %d', i));
end
end

function hardFail(F, E, what)
for q = 1:numel(F), try, cancel(F(q)); catch, end, end %#ok<NOCOM>
if ~isempty(F), try, wait(F, 'finished', 60); catch, end, end %#ok<NOCOM>
id = ''; msg = what;
if ~isempty(E), id = E.identifier; msg = sprintf('%s:%s', what, E.message); end
if contains(lower(msg), 'out of memory')
    error('fd3_objectiveSub:oom', 'fd3_hardCE: %s', msg);
elseif strcmp(id, 'fd3_worker:busy')
    error('fd3_worker:busy', '%s', E.message);
else
    error('fd3_objectiveSub:worker_lost', 'fd3_hardCE: %s (original identifier: %s)', msg, id);
end
end
