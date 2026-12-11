function H = gc2dOptimize(runDir, opt)
%GC2DOPTIMIZE  2D grating-coupler optimization loop with Adam.
%   H = GC2DOPTIMIZE(RUNDIR) maximizes the worst-case coupling efficiency over the eroded /
%   nominal / dilated variants. Each iteration calls gc2dObjective (conic filter, tanh
%   projection, permittivity and damping, direct solve, modal overlap, adjoint gradient of the
%   worst variant), then takes an Adam step and writes a checkpoint.
%   H = GC2DOPTIMIZE(RUNDIR, OPT) with options (all optional, defaults from gcParams):
%     .alpha_a     artificial damping coefficient (default 0)
%     .dampField   field used for damping, 'xi_bar' or 'xi_tilde' (default P.damp_field)
%     .betaSched   beta per segment (default P.beta_schedule)
%     .betaIters   iterations per segment (default P.beta_iters); the last segment runs to maxIters
%     .maxIters    iteration limit (default P.iters_explore)
%     .xi0         start design (default uniform P.init_value)
%     .resumeFrom  checkpoint file to resume from
%     .stopAfter   return after this iteration (simulated interruption, for tests)
%     .quiet       suppress per-iteration output
%     .P           parameter struct used instead of gcParams()
%
%   Output H holds one row per iteration (see newHist) plus .stopReason, .firstLiteral, .xiFinal.
%
%   Stopping: FOM is the worst-case CE and dFOM = |FOM(k) - FOM(k-1)| (NaN at k = 1). The loop
%   stops after P.stop_consecutive consecutive iterations with dFOM < P.fom_tol, or at maxIters.
%   H.firstLiteral is the first iteration with dFOM < fom_tol.
%
%   Checkpoints: RUNDIR/ckpt/ckpt_####.mat and latest.mat hold the next xi, the Adam state, the
%   completed iteration count k, H and opt. Resuming from ckpt k continues at k+1 and reproduces
%   an uninterrupted run. On resume, alpha_a, the beta schedule and maxIters come from OPT, not
%   from the checkpoint. A per-iteration log is appended to RUNDIR/iter_log.tsv. Iterations whose
%   residual check fails are recorded but skip the Adam step (H.skipped).
%
%   See also GC2DOBJECTIVE, ADAMUPDATE, GCPARAMS.
if nargin < 2, opt = struct(); end
if isfield(opt, 'P'), P = opt.P; else, P = gcParams(); end
d = @(f, v) getf(opt, f, v);
alpha = d('alpha_a', 0); dampField = d('dampField', P.damp_field);
bS = d('betaSched', P.beta_schedule); bI = d('betaIters', P.beta_iters);
maxIt = d('maxIters', P.iters_explore);
stopAfter = d('stopAfter', Inf); quiet = d('quiet', false);
ck = fullfile(runDir, 'ckpt'); if ~exist(ck, 'dir'), mkdir(ck); end
assert(P.theta_deg == 0 && strcmp(P.polarization, 'TE') && P.etch_depth == P.t_si, 'requires theta = 0 deg, TE and full etch');

if isfield(opt, 'resumeFrom') && ~isempty(opt.resumeFrom)
    L = load(opt.resumeFrom);
    xi = L.xi; st = L.st; H = L.H; k0 = L.k;
    if ~quiet, fprintf('resuming from %s (%d iterations done)\n', opt.resumeFrom, k0); end
else
    S = fd2_scene();
    xi = d('xi0', P.init_value * ones(S.nDes, 1));
    st = []; k0 = 0;
    H = newHist();
    H.opt = opt; H.alpha_a = alpha; H.dampField = dampField; H.betaSched = bS; H.betaIters = bI; H.maxIters = maxIt;
    H.xi0 = xi;
end
edges = cumsum(bI(:)');
for k = k0 + 1:maxIt
    seg = find(k <= edges, 1); if isempty(seg), seg = numel(bS); end
    beta = bS(min(seg, numel(bS)));
    o = gc2dObjective(xi, beta, alpha, struct('dampField', dampField, 'P', P));
    F = o.CEworst;
    if k == 1, dF = NaN; else, dF = abs(F - H.FOM(k - 1)); end
    H.FOM(k) = F; H.dFOM(k) = dF; H.CE(k, :) = o.CE; H.worst(k) = o.worst;
    H.grayTilde(k, :) = o.grayTilde; H.grayBar(:, :, k) = o.grayBar;
    H.R_wg(k, :) = o.R_wg; H.R_fib(k, :) = o.R_fib; H.resid(:, :, k) = o.resid; H.residBad(k) = o.residBad;
    H.beta(k) = beta; H.alpha(k) = alpha; H.seconds(k) = o.seconds;
    H.xi(:, k) = xi; H.xiTilde(:, k) = o.xi_tilde;
    lit = ~isnan(dF) && dF < P.fom_tol;
    H.literal(k) = lit;
    if lit, H.consec = H.consec + 1; else, H.consec = 0; end
    if lit && isnan(H.firstLiteral), H.firstLiteral = k; end
    % Adam step on the worst-case gradient; skipped if the residual check failed
    H.skipped(k) = o.residBad;
    if ~o.residBad
        [xi, st] = adamUpdate(xi, o.grad, st, P);
    end
    H.k = k;
    if ~quiet
        fprintf('k %3d  beta %4.0f  CE [%.5f %.5f %.5f] worst=%d  |dFOM| %.2e  gray xi~ %.3f / xb %.3f  R_wg %.3f R_fib %.3f  resid %.0e  %.1f s\n', ...
            k, beta, o.CE, o.worst, dF, o.grayTilde(1), o.grayBar(2, 1), o.R_wg(o.worst), o.R_fib(o.worst), max(o.resid(:)), o.seconds);
    end
    if H.consec >= P.stop_consecutive
        H.stopReason = sprintf('%d consecutive iterations with |dFOM| < %g (iteration %d)', P.stop_consecutive, P.fom_tol, k);
    elseif k == maxIt
        H.stopReason = sprintf('reached iteration limit %d', maxIt);
    end
    H.xiNext = xi;
    sv = struct('xi', xi, 'st', st, 'H', H, 'k', k, 'opt', opt); %#ok<NASGU>
    save(fullfile(ck, sprintf('ckpt_%04d.mat', k)), '-struct', 'sv');
    copyfile(fullfile(ck, sprintf('ckpt_%04d.mat', k)), fullfile(ck, 'latest.mat'));
    appendLog(runDir, H, k);
    if ~isempty(H.stopReason), break, end
    if k >= stopAfter, H.stopReason = ''; return, end
end
H.xiFinal = xi;
end

function H = newHist()
H = struct('FOM', [], 'dFOM', [], 'CE', zeros(0, 3), 'worst', [], 'grayTilde', zeros(0, 2), ...
    'grayBar', zeros(3, 2, 0), 'R_wg', zeros(0, 3), 'R_fib', zeros(0, 3), 'resid', zeros(3, 4, 0), ...
    'residBad', false(0), 'beta', [], 'alpha', [], 'seconds', [], 'xi', [], 'xiTilde', [], ...
    'literal', false(0), 'skipped', false(0), 'consec', 0, 'firstLiteral', NaN, 'stopReason', '', 'k', 0);
end

function appendLog(runDir, H, k)
f = fullfile(runDir, 'iter_log.tsv');
if ~exist(f, 'file') || k == 1
    fid = fopen(f, 'w');
    fprintf(fid, 'k\tbeta\talpha_a\tCE_ero\tCE_nom\tCE_dil\tworst\tFOM\tabs_dFOM\tliteral\tgray_xit\tmnd_xit\tgray_xb_ero\tgray_xb_nom\tgray_xb_dil\tRwg_ero\tRwg_nom\tRwg_dil\tRfib_ero\tRfib_nom\tRfib_dil\tresid_max\tseconds\n');
else
    fid = fopen(f, 'a');
end
fprintf(fid, '%d\t%g\t%g\t%.10g\t%.10g\t%.10g\t%d\t%.10g\t%.4g\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.2g\t%.2f\n', ...
    k, H.beta(k), H.alpha(k), H.CE(k, :), H.worst(k), H.FOM(k), H.dFOM(k), H.literal(k), H.grayTilde(k, :), ...
    H.grayBar(:, 1, k), H.R_wg(k, :), H.R_fib(k, :), max(max(H.resid(:, :, k))), H.seconds(k));
fclose(fid);
end

function v = getf(s, f, v)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
