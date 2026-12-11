function R = fd3_t14_prod(what, runDir, arg)
%FD3_T14_PROD  Production-size measurements on two GPUs.
%   Production scene fd3_scene() (half domain), 'mex' single, lam0 only. All modes share one
%   context cache (ARG.cacheDir) computed with the fixed settings ctxSim below.
%
%   R = FD3_T14_PROD('gi', RUNDIR)         ms/step and memory per GPU, alone and concurrently;
%                                          worker 1 then allocates the full-domain scene
%   R = FD3_T14_PROD('ctx', RUNDIR, ARG)   compute and cache the production context (E0, W0) on
%                                          the client GPU
%   R = FD3_T14_PROD('rel', RUNDIR, ARG)   small scene: gradient error vs residual threshold against the
%                                          reference in ARG.baseFile (variables xi and base, e.g.
%                                          fd3_t5_D1_i.mat written by fd3_t5_grad('D1i'))
%   R = FD3_T14_PROD('base', RUNDIR, ARG)  variant 2 fwd + adj: r(n), snapshot gradient errors,
%                                          monitor-plane scan, adjoint directional derivative
%   R = FD3_T14_PROD('gg', RUNDIR, ARG)    central finite-difference check (xi +/- h v) of that
%                                          derivative; needs ARG.baseDir of a 'base' run
%   R = FD3_T14_PROD('iter', RUNDIR, ARG)  wall time of one full iteration (3 variants x fwd/adj)
%   ARG: .cacheDir, .tol, .maxSteps, .snapR, .baseDir, .baseFile; .small = true is a dry run on the
%   small scene. Results are appended to RUNDIR/RESULTS.txt.
if nargin < 3, arg = struct(); end
cd(runDir);
ctxSim = struct('core', 'mex', 'prec', 'single', 'tol', 1e-6, 'maxSteps', 32000);
switch what
    case 'gi'
        maxNumCompThreads(8);
        t0 = tic; [pool, info] = fd3_poolInit([1 2]);
        assert(~isempty(pool) && pool.NumWorkers == 2, 'gi: two GPUs required (%s)', strjoin(info.note, ';'));
        rec(runDir, 'pool', NaN, poolTxt(info), t0);
        smiDir = runDir; small = isfield(arg, 'small') && arg.small;   % small: dry run on the small scene
        spmd
            G = giWorker(spmdIndex, smiDir, small);
        end
        G = [G{1}, G{2}];
        for w = 1:2
            x = G(w);
            rec(runDir, sprintf('Single GPU (worker %d, %s)', w, x.uuid), NaN, sprintf(['production half domain %s nodes, %d monitors (fd3_runOne fwd, lam0): ' ...
                'ms/step median %.2f (%.2f-%.2f), %s; resident %.3f GB (AvailableMemory diff), bytes/node %.1f (nodes %d); cudaMemGetInfo diff %.3f GB; ' ...
                'scene+material+mode build %.1f s (1 thread); %s'], ...
                mat2str(x.N), x.nmon, median(x.msSolo), min(x.msSolo), max(x.msSolo), mat2str(x.msSolo, 4), x.res / 1e9, x.res / prod(x.N), prod(x.N), ...
                x.resMex / 1e9, x.tBuild, mtag()), t0);
        end
        for w = 1:2
            x = G(w);
            rec(runDir, sprintf('Both GPUs concurrently (worker %d)', w), NaN, sprintf('ms/step median %.2f (%.2f-%.2f), %s; concurrent/alone = %.4f; batch start-end %s-%s', ...
                median(x.msBoth), min(x.msBoth), max(x.msBoth), mat2str(x.msBoth, 4), median(x.msBoth) / median(x.msSolo), x.tBoth{1}, x.tBoth{2}), t0);
        end
        x = G(1);
        rec(runDir, 'Full domain (half = false): allocation test', NaN, x.fullTxt, t0);
        save(fullfile(runDir, 'GI.mat'), 'G', 'info');
        delete(pool);
        R = G;
    case 'ctx'
        maxNumCompThreads(8);
        t0 = tic;
        S = fd3_scene();
        co = struct('lams', S.lam0, 'sim', ctxSim, 'cacheDir', arg.cacheDir);
        Ctx = fd3_context(S, co);
        rec(runDir, 'Production context (E0, W0)', NaN, sprintf('steps [E0 W0] %s, residual %s, %.0f s; Pin %.6e, PinAll %.6e, Pm %.6e, Pinj %.6e, b0r/|b0| %.8f, Prad/(2 PinAll) %.6f; file %s', ...
            mat2str(Ctx.steps), mat2str(Ctx.resid, 3), Ctx.seconds, Ctx.Pin(1), Ctx.PinAll(1), Ctx.Pm(1), Ctx.Pinj(1), ...
            Ctx.b0r(1) / abs(Ctx.b0(1)), Ctx.Prad(1) / (2 * Ctx.PinAll(1)), Ctx.file), t0);
        R = Ctx;
    case 'rel'
        maxNumCompThreads(8);
        t0 = tic;
        L = load(arg.baseFile);
        [S, opt] = fd3_testScene('half');
        so = opt.sim; so.core = 'mex'; so.prec = 'single'; so.tol = 3e-7; so.maxSteps = 20000;
        co = struct('sim', rmfield(so, 'tol'), 'cacheDir', fullfile(runDir, 'cache')); co.sim.tol = 1e-6;
        so.snapR = [1e-2 1e-3 1e-4 1e-5 1e-6];
        [res, fwd, adj] = corner2(S, opt, L.xi, so, co, []);
        gRef = L.base.gradAll(:, 2); CEref = L.base.CE(2);
        T = snapTable(res, gRef, CEref);
        rec(runDir, 'Gradient error vs residual (small scene, mex single vs CPU double tol 1e-10 reference)', NaN, T, t0);
        rec(runDir, 'Small scene r(n)', NaN, sprintf('fwd %s;adj %s', decay(fwd.R.rHist), decay(adj.R.rHist)), t0);
        save(fullfile(runDir, 'rel.mat'), 'res');
        R = res;
    case {'base', 'gg', 'iter'}
        maxNumCompThreads(8);
        so = struct('core', 'mex', 'prec', 'single', 'tol', arg.tol, 'maxSteps', arg.maxSteps, 'progressDir', runDir);
        if isfield(arg, 'small') && arg.small          % dry run on the small scene
            [S, ot] = fd3_testScene('half'); ctxSim.tau = ot.sim.tau; so.tau = ot.sim.tau;
        else
            S = fd3_scene();
        end
        co = struct('lams', S.lam0, 'sim', ctxSim, 'cacheDir', arg.cacheDir);
        t0 = tic; [pool, info] = fd3_poolInit([1 2]);
        assert(~isempty(pool) && pool.NumWorkers == 2, '%s: two GPUs required (%s)', what, strjoin(info.note, ';'));
        rec(runDir, [what ' pool'], NaN, poolTxt(info), t0);
        rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
        opt = struct('S', S, 'sim', so, 'ctx', co, 'pool', pool);
        switch what
            case 'base'
                opt.sim.snapR = arg.snapR; opt.corners = 2; opt.keep = true;
                t0 = tic;
                [res, fwd, adj, out] = corner2(S, opt, xi, opt.sim, co, pool);
                rec(runDir, 'base: variant 2 fwd + adj (two GPUs, one round)', NaN, parTxt(out), t0);
                rec(runDir, 'Production r(n)', NaN, sprintf('fwd %s;adj %s', decay(fwd.R.rHist), decay(adj.R.rHist)), t0);
                T = snapTable(res, res.g, res.CE);
                rec(runDir, 'Production gradient error vs residual (snapshots vs final state)', NaN, T, t0);
                rng(7); v = randn(size(xi)); v = v / max(abs(v(:)));
                Dadj = [res.snap.g]' * v(:);
                res.v = v; res.Dadj = Dadj; res.DadjFinal = res.g' * v(:);
                rec(runDir, 'Adjoint directional derivative (snapshots and final state)', NaN, sprintf('thresholds %s: D_adj %s; final %.10e', ...
                    mat2str([res.snap.thr], 3), mat2str(Dadj', 10), res.DadjFinal), t0);
                % monitor-plane scan
                Ctx = out.Ctx;
                xs = S.x(S.iMonScan(:))'; ce = zeros(size(xs));
                for k = 1:numel(fwd.M.scan)
                    o = fd3_planeMon('overlap', fd3_planeMon('fields', fwd.M.scan(k), fwd.R.A, 1), Ctx.Mo(1).mon(1), -1);
                    ce(k) = o{1} / Ctx.Pin(1);
                end
                res.scan = struct('x', xs, 'CE', ce, 'CEmon', res.CE, 'xmon', S.x(S.iMon));
                dsg = -S.g.L / 2 - xs;                       % distance to the left edge of the design region
                [~, ifar] = max(dsg); rel = abs(ce - ce(ifar)) / ce(ifar);
                st3 = stableFrom(dsg, rel, 1e-3); st2 = stableFrom(dsg, rel, 1e-2);
                rec(runDir, 'Monitor-plane scan (variant 2, lam0, eta/Pin)', NaN, sprintf(['x %s; distance to design region %s um; CE %s; rel. diff vs farthest plane %s; ' ...
                    'main monitor x = %.2f: CE %.8e; stable (all farther planes <= 1e-3) from %.2f um, (<= 1e-2) from %.2f um'], ...
                    mat2str(xs, 4), mat2str(dsg, 3), mat2str(ce, 8), mat2str(rel, 3), res.scan.xmon, res.CE, st3, st2), t0);
                res.tol = so.tol; res.rHist = {fwd.R.rHist, adj.R.rHist}; res.par = out.par; res.resid = [fwd.R.resid adj.R.resid]; res.steps = [fwd.R.steps adj.R.steps];
                save(fullfile(runDir, 'base.mat'), 'res', 'xi');
                R = res;
            case 'gg'
                B = load(fullfile(arg.baseDir, 'base.mat'));
                ks = find(abs([B.res.snap.thr] - arg.tol) < 1e-15 * arg.tol + eps);
                if ~isempty(ks), Dadj = B.res.Dadj(ks); CE0 = B.res.snap(ks).CE;
                else                                         % base stopped at this tol: use its final state
                    assert(abs(B.res.tol - arg.tol) <= 1e-15, 'gg: base has no state for tol = %g', arg.tol);
                    Dadj = B.res.DadjFinal; CE0 = B.res.CE;
                end
                v = B.res.v; h = 1e-3;
                t0 = tic;
                P = gcParams(); w0 = 2 * pi / S.lam0;
                Ctx = fetchOutputs(parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, so));
                F = parallel.FevalFuture.empty;
                for sgn = [1 -1]
                    x2 = xi + sgn * h * v;
                    [m, ~] = designToMaterial([fliplr(x2) x2], P, 2, 8, 0, w0, 1, P.damp_field);
                    F(end + 1) = parfeval(pool, @fd3_worker, 1, S.g, fd3_halfMap('pick', m.eps_r, 'half'), ...
                        fd3_halfMap('pick', m.sigma, 'half'), 'fwd', co, so); %#ok<AGROW>
                end
                ce = zeros(1, 2); st = zeros(1, 2); rs = zeros(1, 2); sec = zeros(1, 2);
                for q = 1:2
                    f = fetchOutputs(F(q)); ms = fd3_measOne(Ctx, f, [], 1);
                    ce(q) = ms.CE; st(q) = f.R.steps; rs(q) = f.R.resid; sec(q) = f.worker.simSeconds;
                end
                Dfd = (ce(1) - ce(2)) / (2 * h);
                rel = abs(Dadj - Dfd) / abs(Dfd);
                rec(runDir, 'Production-size random directional derivative (variant 2, h = 1e-3, same tol)', rel <= 1e-3, sprintf(['pass if rel. diff <= 1e-3; D_adj %.10e (base snapshot tol %g), ' ...
                    'D_fd %.10e; rel. diff %.3e; CE(xi+/-hv) %s, CE(xi) %.10e; steps %s, residual %s, %s s'], Dadj, arg.tol, Dfd, rel, mat2str(ce, 12), ...
                    CE0, mat2str(st), mat2str(rs, 3), mat2str(sec, 4)), t0);
                save(fullfile(runDir, 'gg.mat'), 'ce', 'Dfd', 'Dadj', 'rel', 'st', 'rs');
                R = struct('Dadj', Dadj, 'Dfd', Dfd, 'rel', rel);
            case 'iter'
                t0 = tic;
                out = fd3_objectivePar(xi, 8, 0, opt);
                rec(runDir, 'Time per iteration (3 variants x fwd/adj, two GPUs)', NaN, parTxt(out), t0);
                j = out.par.jobs;
                msps = 1e3 * [j.simSeconds] ./ [j.steps];
                rec(runDir, 'Per-iteration INFO', NaN, sprintf(['CE %s; residual %s; ms/step per simulation (incl. init and accumulator readback) %s; ' ...
                    'iteration %.1f s, context load %.1f s, wall time of 6 jobs %.1f s; %s'], ...
                    mat2str(out.CE, 8), mat2str(out.resid, 3), mat2str(msps, 4), out.seconds, out.par.ctxSeconds, out.par.wall, mtag()), t0);
                out = rmfield(out, {'xi_bar'});
                save(fullfile(runDir, 'iter.mat'), 'out');
                R = out;
        end
        delete(pool);
end
end

% ---------------------------------------------------------------- variant 2 fwd + adj with snapshots
function [res, fwd, adj, out] = corner2(S, opt, xi, so, co, pool)
P = gcParams();
if isfield(opt, 'P'), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, P.R_filter = P.filter_R; end
w0 = 2 * pi / S.lam0;
[mat, cache] = designToMaterial([fliplr(xi) xi], P, 2, 8, 0, w0, 1, P.damp_field);
eH = fd3_halfMap('pick', mat.eps_r, 'half'); sH = fd3_halfMap('pick', mat.sigma, 'half');
out = struct();
if isempty(pool)
    Ctx = fd3_context(S, co);
    m = fd3_material(S, eH, sH, struct('prec', so.prec));
    fwd = fd3_runOne(S, m, 'fwd', Ctx, so); adj = fd3_runOne(S, m, 'adj', Ctx, so);
    mg = struct('epsRule', m.epsRule); clear m
else
    tc = tic;
    Ctx = fetchOutputs(parfeval(pool, @fd3_worker, 1, S.g, [], [], 'ctx', co, so));
    ctxSec = toc(tc);
    Ff = parfeval(pool, @fd3_worker, 1, S.g, eH, sH, 'fwd', co, so);
    Fa = parfeval(pool, @fd3_worker, 1, S.g, eH, sH, 'adj', co, so);
    fwd = fetchOutputs(Ff); adj = fetchOutputs(Fa);
    mg = struct('epsRule', fwd.epsRule);
    j = [jobI(Ff, fwd, 'fwd'), jobI(Fa, adj, 'adj')];
    out.par = struct('jobs', j, 'ctxSeconds', ctxSec, 'wall', seconds(max([j.finish]) - Ff.CreateDateTime), 'rounds', 1);
    out.seconds = toc(tc); out.CE = NaN; out.Ctx = Ctx;
end
% save raw run data
raw = struct('rHist', {{fwd.R.rHist, adj.R.rHist}}, 'steps', [fwd.R.steps adj.R.steps], 'resid', [fwd.R.resid adj.R.resid], ...
    'snapF', [[fwd.R.snap.thr]; [fwd.R.snap.n]; [fwd.R.snap.r]], 'snapA', [[adj.R.snap.thr]; [adj.R.snap.n]; [adj.R.snap.r]]);
save(fullfile(pwd, 'raw.mat'), 'raw');
fprintf('raw: steps %s, residual %s, fwd snapshots %s, adj snapshots %s\n', mat2str(raw.steps), mat2str(raw.resid, 3), mat2str(raw.snapF, 4), mat2str(raw.snapA, 4));
if ~isempty(pool), save(fullfile(pwd, 'last_fwdadj.mat'), 'fwd', 'adj', 'xi', '-v7.3'); end   % full fwd/adj results in the run directory
[res.CE, res.g, res.a] = evalAt(S, Ctx, fwd, adj, cache, mg);
res.n = [fwd.R.steps adj.R.steps]; res.r = [fwd.R.resid adj.R.resid];
thr = reshape(intersect([fwd.R.snap.thr], [adj.R.snap.thr]), 1, []);
res.snap = struct('thr', {}, 'n', {}, 'r', {}, 'CE', {}, 'g', {});
for t = sort(thr, 'descend')
    kf = find([fwd.R.snap.thr] == t, 1); ka = find([adj.R.snap.thr] == t, 1);
    f2 = withSnap(fwd, fwd.R.snap(kf)); a2 = withSnap(adj, adj.R.snap(ka));
    [ce, g] = evalAt(S, Ctx, f2, a2, cache, mg);
    res.snap(end + 1) = struct('thr', t, 'n', [fwd.R.snap(kf).n adj.R.snap(ka).n], 'r', [fwd.R.snap(kf).r adj.R.snap(ka).r], 'CE', ce, 'g', g);
end
if isfield(out, 'par'), out.CE = res.CE; end
end

function x = withSnap(x, s)
x.R.A = s.A; x.R.sJ = s.sJ; x.R.sM = s.sM;
end

function [CE, g, a] = evalAt(S, Ctx, fwd, adj, cache, mg)
ms = fd3_measOne(Ctx, fwd, adj, 1);
[gE, gS] = fd3_grad(S, fwd, adj, ms.a, ms.Pm, Ctx.Pin(1), mg);
gxF = materialToDesignGrad(fd3_halfMap('fromScene', gE, 'half'), fd3_halfMap('fromScene', gS, 'half'), cache);
g = reshape(fd3_halfMap('fold', gxF, 'half'), [], 1);
CE = ms.CE; a = ms.a;
end

function T = snapTable(res, gRef, CEref)
p = {};
for k = 1:numel(res.snap)
    s = res.snap(k);
    p{end + 1} = sprintf('threshold %.0e: steps [fwd adj] %s, r %s, CE rel. diff %.2e, gradient rel. diff %.2e, cos %.10f', s.thr, mat2str(s.n), ...
        mat2str(s.r, 3), abs(s.CE - CEref) / abs(CEref), norm(s.g - gRef) / norm(gRef), (s.g' * gRef) / norm(s.g) / norm(gRef)); %#ok<AGROW>
end
p{end + 1} = sprintf('final: steps %s, r %s, CE rel. diff %.2e, gradient rel. diff %.2e', mat2str(res.n), mat2str(res.r, 3), ...
    abs(res.CE - CEref) / abs(CEref), norm(res.g - gRef) / norm(gRef));
T = strjoin(p, ';');
end

function t = decay(H)
% r(n): first step with r <= 10^-k; min and max of r over the last 2000 steps
n = H(:, 1); r = H(:, 2);
s = {};
for k = 1:7
    i = find(r <= 10^-k, 1);
    if isempty(i), break; end
    s{end + 1} = sprintf('1e-%d@%d', k, n(i)); %#ok<AGROW>
end
tail = r(n >= n(end) - 2000);
t = sprintf('%s; stopped at step %d r = %.3e; last 2000 steps r in [%.3e, %.3e]', strjoin(s, ' '), n(end), r(end), min(tail), max(tail));
end

function d = stableFrom(dsg, rel, tol)
% smallest d such that every plane with dsg >= d has rel <= tol
[ds, o] = sort(dsg); rr = rel(o);
d = NaN;
for q = 1:numel(ds)
    if all(rr(q:end) <= tol), d = ds(q); return; end
end
end

function p = jobI(F, r, kind)
p = struct('c', 2, 'kind', kind, 'pid', r.worker.pid, 'uuid', r.worker.uuid, 'steps', r.R.steps, ...
    'simSeconds', r.worker.simSeconds, 'workerSeconds', r.worker.seconds, 'start', F.StartDateTime, 'finish', F.FinishDateTime);
end

% ---------------------------------------------------------------- worker side of mode 'gi'
function G = giWorker(w, smiDir, small)
t0 = tic;
if small, S = fd3_testScene('half'); else, S = fd3_scene(); end
P = gcParams();
xi = 0.5 * ones(S.nPix);
[m, ~] = designToMaterial([fliplr(xi) xi], P, 2, 8, 0, 2 * pi / S.lam0, 1, 'xi_bar');
mat = fd3_material(S, m.eps_r(:, end/2+1:end), m.sigma(:, end/2+1:end), struct('prec', 'single'));
Mo = fd3_mode(S, mat.epsE, S.iMon, S.lam0);
mat.epsE = []; mat.sigE = [];
src = fd3_src('fiber', S);
M = fd3_monSet(S, S.lam0, Mo.win);
M.srcE = struct('comp', 2, 'box', src.box, 'omega', M.w, 'slot', 0);
mons = fwdMons(M, mat);
sim = fd3_buildSim(S, mat, src, mons, struct('core', 'mex', 'prec', 'single'));
G.tBuild = toc(t0); G.N = S.N; G.nmon = numel(mons);
g = gpuDevice(); G.uuid = g.UUID;
try, g.CachePolicy = 'minimum'; catch, end
smiF = fullfile(smiDir, sprintf('smi_w%d.csv', w));
[~, pid] = system(sprintf('nvidia-smi -i %s --query-gpu=timestamp,memory.used,clocks.sm,temperature.gpu,utilization.gpu --format=csv -lms 200 > "%s" 2>&1 & echo $!', g.UUID, smiF));
pid = strtrim(pid);
wait(g); fd3_core_mex('free'); a0 = g.AvailableMemory; mm0 = fd3_core_mex('mem');
K = fd3_core('mex', 'init', [], sim); fd3_core_mex('sync'); wait(g);
G.res = a0 - g.AvailableMemory; mm1 = fd3_core_mex('mem'); G.resMex = mm0(1) - mm1(1);
K = fd3_core('mex', 'run', K, 20); fd3_core_mex('sync'); wait(g);
G.msSolo = []; G.msBoth = [];
for phase = 1:3
    spmdBarrier;
    if phase == w || phase == 3
        tw0 = char(datetime('now', 'TimeZone', 'local', 'Format', 'HH:mm:ss.SSS'));
        ms = zeros(1, 5);
        for b = 1:5
            wait(g); fd3_core_mex('sync'); tt = tic;
            K = fd3_core('mex', 'run', K, 100);
            fd3_core_mex('sync'); wait(g); ms(b) = toc(tt) / 100 * 1e3;
        end
        tw1 = char(datetime('now', 'TimeZone', 'local', 'Format', 'HH:mm:ss.SSS'));
        if phase == 3, G.msBoth = ms; G.tBoth = {tw0, tw1}; else, G.msSolo = ms; G.tSolo = {tw0, tw1}; end
    end
end
spmdBarrier;
fd3_core('mex', 'free', K);
clear sim mat m
G.fullTxt = '';
if w == 1
    t1 = tic;
    try
        if small, Sf = fd3_testScene('full'); else, Sf = fd3_scene(struct('half', false)); end
        xf = 0.5 * ones(Sf.nPix);
        [mf, ~] = designToMaterial(xf, P, 2, 8, 0, 2 * pi / Sf.lam0, 1, 'xi_bar');
        matf = fd3_material(Sf, mf.eps_r, mf.sigma, struct('prec', 'single'));
        Mof = fd3_mode(Sf, matf.epsE, Sf.iMon, Sf.lam0);
        matf.epsE = []; matf.sigE = [];
        srcf = fd3_src('fiber', Sf);
        Mf = fd3_monSet(Sf, Sf.lam0, Mof.win);
        Mf.srcE = struct('comp', 2, 'box', srcf.box, 'omega', Mf.w, 'slot', 0);
        monsf = fwdMons(Mf, matf);
        simf = fd3_buildSim(Sf, matf, srcf, monsf, struct('core', 'mex', 'prec', 'single'));
        tb = toc(t1);
        wait(g); fd3_core_mex('free'); b0 = g.AvailableMemory;
        ok = true; msg = '';
        try
            Kf = fd3_core('mex', 'init', [], simf); fd3_core_mex('sync'); wait(g);
        catch e
            ok = false; msg = e.message;
        end
        b1 = g.AvailableMemory;
        if ok
            Kf = fd3_core('mex', 'run', Kf, 10); fd3_core_mex('sync'); %#ok<NASGU>
            fd3_core_mex('free');
        end
        G.fullTxt = sprintf(['full domain %s nodes, %d monitors: init %s; resident %.3f GB (AvailableMemory diff), bytes/node %.1f; available before %.3f GB, ' ...
            'after %.3f GB; %s; scene+material+mode build %.0f s; %s'], mat2str(Sf.N), numel(monsf), ...
            tern(ok, 'ok (ran 10 steps)', ['failed: ' msg]), (b0 - b1) / 1e9, (b0 - b1) / prod(Sf.N), b0 / 1e9, b1 / 1e9, ...
            tern(ok, 'fits', 'does not fit'), tb, mtag());
    catch e
        G.fullTxt = ['full-domain allocation test failed: ' e.message];
    end
end
system(['kill ' pid]);
end

function mons = fwdMons(M, mat)
% Monitor list of fd3_runOne 'fwd', same order: mon top pin bot, srcE, scan, sides, 3 design boxes
mons = [];
for nm = {'mon', 'top', 'pin', 'bot'}, mons = fd3_addMon(mons, M.(nm{1})); end
mons = fd3_addMon(mons, M.srcE);
for q = 1:numel(M.scan), mons = fd3_addMon(mons, M.scan(q)); end
for q = 1:numel(M.sides), mons = fd3_addMon(mons, M.sides(q).pm); end
for c = 1:3, mons = fd3_addMon(mons, struct('comp', c, 'box', mat.edgeBox{c}, 'omega', M.w0)); end
end

function s = tern(c, a, b)
if c, s = a; else, s = b; end
end

function t = poolTxt(info)
t = sprintf('%s: gpuDevice %s, UUID %s, nvidia-smi index %s, lock %s, lock-holder PID %s, worker PID %s', info.mode, mat2str(info.gpu), ...
    strjoin(info.uuid, ' '), mat2str(info.smiIndex), strjoin(info.lockFile, ' '), mat2str(info.lockPid), mat2str(info.workerPid));
if ~isempty(info.note), t = [t ';' strjoin(info.note, ';')]; end
end

function t = parTxt(o)
j = o.par.jobs;
s = arrayfun(@(x) sprintf('c%d %s pid %d %s %d steps %.1f s (%.2f ms/step)', x.c, x.kind, x.pid, x.uuid(5:12), x.steps, x.simSeconds, ...
    1e3 * x.simSeconds / x.steps), j, 'uni', 0);
t = sprintf('total %.1f s, Ctx %.1f s, job wall time %.1f s, rounds %d; %s', o.seconds, o.par.ctxSeconds, o.par.wall, o.par.rounds, strjoin(s, ';'));
end

function rec(runDir, name, pass, txt, t0)
if isnan(pass), s = 'INFO'; elseif pass, s = 'PASS'; else, s = 'FAIL'; end
fid = fopen(fullfile(runDir, 'RESULTS.txt'), 'a');
l = sprintf('%s  %s | %s  (%.1f s,%s)\n', s, name, txt, toc(t0), char(datetime('now', 'TimeZone', 'local')));
fprintf(fid, '%s', l); fclose(fid); fprintf('%s', l);
end

function s = mtag()
% measurement tag with the host name
[~, h] = system('hostname'); s = sprintf('measured on %s', strtrim(h));
end
