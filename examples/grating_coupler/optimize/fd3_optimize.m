function H = fd3_optimize(runDir, opt)
%FD3_OPTIMIZE  Minimal 3D optimization loop with checkpoint and resume.
%   H = FD3_OPTIMIZE(RUNDIR, OPT) runs fd3_objectivePar -> adamUpdate up to OPT.maxIters
%   times with the beta schedule, Adam settings and checkpoint format of gc2dOptimize.
%   Iterations with residual above tolerance do not update xi (H.skipped).
%
%   Options (all optional except .obj):
%     .obj         options passed to fd3_objectivePar (.pool .S .sim .ctx .corners ...).
%                  pool and S are not saved in the checkpoint; on resume the scene is
%                  checked against S.key.
%     .alpha_a     artificial damping coefficient (default 0)
%     .betaSched   beta value per stage (default gcParams beta_schedule)
%     .betaIters   iterations per stage (default gcParams beta_iters)
%     .maxIters    maximum number of iterations (default 3)
%     .xi0         initial design (default uniform gcParams init_value, size S.nPix)
%     .resumeFrom  checkpoint file to resume from (continues at iteration k+1)
%     .stopAfter   return after this iteration (simulates an interruption)
%     .P           parameter struct override (Adam settings; also passed to the objective)
%     .tol         residual tolerance for the loop (default fd3_params().fd3_resid_tol_opt).
%                  Precedence: opt.tol > opt.obj.sim.tol > default. The context keeps the sim
%                  options as given.
%
%   H is the per-iteration history (FOM = worst-case CE, CE, R_wg, R_fib, resid, beta, xi,
%   grad, skipped, ...). H.xiFinal is set only when the loop reaches maxIters.
%
%   Checkpoints: RUNDIR/ckpt/ckpt_####.mat and latest.mat with fields
%   xi (for the next iteration), st (Adam state), H, k, sceneKey.
%
%   See also GC2DOPTIMIZE, FD3_OBJECTIVEPAR, ADAMUPDATE.
if nargin < 2, opt = struct(); end
if isfield(opt, 'P'), P = opt.P; else, P = gcParams(); end
d = @(f, v) getf(opt, f, v);
obj = d('obj', struct());
if isfield(opt, 'P'), obj.P = opt.P; end
if isfield(obj, 'S'), S = obj.S; else, S = fd3_scene(); obj.S = S; end
% Context uses the sim options before the loop tolerance is injected.
so0 = struct(); if isfield(obj, 'sim'), so0 = obj.sim; end
if ~isfield(obj, 'ctx'), obj.ctx = struct(); end
if ~isfield(obj.ctx, 'sim'), obj.ctx.sim = so0; end
tolLoop = fd3_params().fd3_resid_tol_opt;
if isfield(so0, 'tol') && ~isempty(so0.tol), tolLoop = so0.tol; end
if isfield(opt, 'tol') && ~isempty(opt.tol), tolLoop = opt.tol; end
obj.sim = so0; obj.sim.tol = tolLoop;
alpha = d('alpha_a', 0);
bS = d('betaSched', P.beta_schedule); bI = d('betaIters', P.beta_iters);
maxIt = d('maxIters', 3);
stopAfter = d('stopAfter', Inf);
ck = fullfile(runDir, 'ckpt'); if ~exist(ck, 'dir'), mkdir(ck); end

if isfield(opt, 'resumeFrom') && ~isempty(opt.resumeFrom)
    L = load(opt.resumeFrom);
    assert(strcmp(L.sceneKey, S.key), 'fd3_optimize: scene does not match checkpoint');
    xi = L.xi; st = L.st; H = L.H; k0 = L.k;
    fprintf('resuming from %s (%d iterations done)\n', opt.resumeFrom, k0);
else
    xi = d('xi0', P.init_value * ones(S.nPix));
    st = []; k0 = 0;
    H = struct('FOM', [], 'CE', zeros(0, 3), 'worst', [], 'R_wg', zeros(0, 3), 'R_fib', zeros(0, 3), ...
        'CE_wf', zeros(0, 3), 'resid', zeros(3, 2, 0), 'steps', zeros(3, 2, 0), 'residBad', false(0), ...
        'skipped', false(0), 'beta', [], 'seconds', [], 'xi', [], 'grad', [], 'k', 0);
    H.xi0 = xi; H.tol = tolLoop; H.alpha_a = alpha; H.betaSched = bS; H.betaIters = bI; H.maxIters = maxIt;
end
edges = cumsum(bI(:)');
for k = k0 + 1:maxIt
    seg = find(k <= edges, 1); if isempty(seg), seg = numel(bS); end
    beta = bS(min(seg, numel(bS)));
    o = fd3_objectivePar(xi, beta, alpha, obj);
    H.FOM(k) = o.CEworst; H.CE(k, :) = o.CE; H.worst(k) = o.worst;
    H.R_wg(k, :) = o.R_wg; H.R_fib(k, :) = o.R_fib; H.CE_wf(k, :) = o.CE_wf;
    H.resid(:, :, k) = o.resid; H.steps(:, :, k) = o.steps; H.residBad(k) = o.residBad;
    H.beta(k) = beta; H.seconds(k) = o.seconds;
    H.xi(:, k) = xi(:); H.grad(:, k) = o.grad(:);
    H.skipped(k) = o.residBad;
    if ~o.residBad
        [xi, st] = adamUpdate(xi, o.grad, st, P);
    end
    H.k = k;
    fprintf('k %3d  beta %4.0f  CE [%.6f %.6f %.6f] worst=%d  resid %.1e  %.1f s\n', k, beta, o.CE, o.worst, max(o.resid(:)), o.seconds);
    sv = struct('xi', xi, 'st', st, 'H', H, 'k', k, 'sceneKey', S.key); %#ok<NASGU>
    save(fullfile(ck, sprintf('ckpt_%04d.mat', k)), '-struct', 'sv');
    copyfile(fullfile(ck, sprintf('ckpt_%04d.mat', k)), fullfile(ck, 'latest.mat'));
    if k >= stopAfter, return, end
end
H.xiFinal = xi;
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
