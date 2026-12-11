function [r, D] = fd3_t11_recipSlice(opt)
%FD3_T11_RECIPSLICE  Reciprocity check on the thin-slice scene, run in resumable stages.
%   [R, D] = FD3_T11_RECIPSLICE(OPT) compares the fiber-to-waveguide CE with the reverse
%   waveguide-to-fiber CE (CE_wf_proj) for both fiber-port normalizations (PinAll and Prad/2). Scene, material and source are those of the 'E' case of
%   fd3_t8_slice (2D eps placed on Ey, 2D Jfib). Reference core, double precision; the long fwd
%   and adj runs (up to 80000 steps) proceed in time-limited chunks with checkpoints.
%     .stage   'prep'   build scene, material and overrides; save <work>/slice_setup.mat (CPU)
%              'run'    context (E0, W0), then fwd and adj; checkpoints and returns once
%                       opt.budgetSec seconds have passed since opt.deadline (a tic value); the next 'run' call resumes
%              'judge'  evaluate the checks from the context and both runs (CPU)
%              'time'   time opt.nsteps forward steps
%     .work    working directory (setup, checkpoints, results)
%     .useGPU  for 'run' / 'time'; part of the context cache key in 'run' and 'judge'
%   fwd records only monitors mon, top, srcE; adj only ref, top, srcE.
if nargin < 1, opt = struct(); end
work = opt.work; if ~isfolder(work), mkdir(work); end
so = struct('tau', 4, 'tol', 1e-8, 'every', 200, 'maxSteps', 80000);
useG = isfield(opt, 'useGPU') && opt.useGPU;
if useG, so.useGPU = true; end
r = {}; D = struct();
setupFile = fullfile(work, 'slice_setup.mat');
switch opt.stage
    case 'prep'
        [S, m, ov] = buildSlice();
        save(setupFile, 'S', 'm', 'ov', '-v7.3');
        r = {'prep', NaN, sprintf('N = %s', mat2str(S.N))};
        return
    case 'time'
        L = load(setupFile);
        o2 = so; o2.maxSteps = opt.nsteps; o2.every = opt.nsteps; o2.tol = 0;
        src = L.ov.srcFib; t0 = tic;
        R = fd3_simulate(L.S, L.m, src, struct('comp', 2, 'box', src.box, 'omega', 2 * pi / L.S.lam0), o2);
        r = {'time', NaN, sprintf('%d steps, %.4f s/step (incl. init)', R.steps, toc(t0) / R.steps)};
        return
end
L = load(setupFile); S = L.S; m = L.m; ov = L.ov;
cx = struct('sim', so, 'override', ov, 'tag', 'slice2d', 'cacheDir', fullfile(work, 'ctx'));
switch opt.stage
    case 'run'
        t0 = tic;
        Ctx = fd3_context(S, cx);
        D.ctxSeconds = toc(t0); D.done = false;
        for kind = {'fwd', 'adj'}
            fres = fullfile(work, [kind{1} '_R.mat']);
            if isfile(fres), continue; end
            [src, mons, M] = monsFor(S, Ctx, kind{1});
            left = opt.budgetSec - toc(opt.deadline);
            if left < 60, D.stopped = kind{1}; return; end
            R = simChunk(S, m, src, mons, so, fullfile(work, [kind{1} '_ck.mat']), left);
            if isempty(R), D.stopped = kind{1}; return; end
            save(fres, 'R', 'M', '-v7.3');
        end
        D.done = true;
    case 'judge'
        Ctx = fd3_context(S, cx);
        F = load(fullfile(work, 'fwd_R.mat')); A = load(fullfile(work, 'adj_R.mat'));
        fwd = struct('R', F.R, 'M', F.M); adj = struct('R', A.R, 'M', A.M);
        x = fd3_measOne(Ctx, fwd, adj, 1, 'proj');
        D.x = x; D.resid = [fwd.R.resid adj.R.resid Ctx.resid]; D.steps = [fwd.R.steps adj.R.steps Ctx.steps];
        D.b0 = Ctx.b0; D.b0r = Ctx.b0r; D.Prad = Ctx.Prad; D.Pin = Ctx.Pin; D.PinAll = Ctx.PinAll; D.Pinj = Ctx.Pinj;
        eta = x.CE_all * Ctx.PinAll(1); Ph = Ctx.Prad(1) / 2;
        CEr = eta / Ph; CEwr = abs(x.b_adj)^2 / Ctx.b0r(1)^2 * Ph / Ctx.Pinj(1);
        gp = abs(x.CE_all - x.CE_wf_proj) / x.CE_all;
        gR = abs(CEr - CEwr) / CEr;
        gpb = abs(x.CE - x.CE_wf_proj) / x.CE;
        D.g = struct('p', gp, 'R', gR, 'pBox', gpb);
        r(end + 1, :) = {'Thin slice: |CE_all - CE_wf_proj|/CE_all <= 1e-4 (PinAll on both sides)', gp <= 1e-4, ...
            sprintf('CE_all %.10e CE_wf_proj %.10e (%.3e); CE(box) %.10e, vs CE_wf_proj %.3e; Pin/PinAll %.8f', ...
            x.CE_all, x.CE_wf_proj, gp, x.CE, gpb, Ctx.Pin(1) / Ctx.PinAll(1))};
        r(end + 1, :) = {'Thin slice: |CE_react - CE_wf_projReact|/CE_react <= 1e-4 (Prad/2 on both sides)', gR <= 1e-4, ...
            sprintf('%.10e / %.10e(%.3e)', CEr, CEwr, gR)};
        r(end + 1, :) = {'INFO thin slice: [plane] and [proj-Abs], kappa, R_fib', NaN, sprintf(['CE_wf_plane %.10e: vs CE %+.3e, vs CE_all %+.3e; ' ...
            'CE_wf_projAbs %.10e vs CE_all %+.3e; kappa = Prad/(2 PinAll) %.8f; b0r/|b0| %.10f; ' ...
            'R_fib proj %.6e plane %.6e projAbs %.6e; |CE - CE_wf_proj|/CE = %.3e'], ...
            x.CE_wf_plane, (x.CE_wf_plane - x.CE) / x.CE, (x.CE_wf_plane - x.CE_all) / x.CE_all, x.CE_wf_projAbs, ...
            (x.CE_wf_projAbs - x.CE_all) / x.CE_all, Ctx.Prad(1) / (2 * Ctx.PinAll(1)), Ctx.b0r(1) / abs(Ctx.b0(1)), ...
            x.R_fib_proj, x.R_fib_plane, x.R_fib_projAbs, gpb)};
        r(end + 1, :) = {'INFO values for comparison with fd3_t8_slice E (CE 8.76112500e-03, R_wg 4.197999e-01, R_fib 1.486826e-01, CE_wf 8.703357e-03)', NaN, ...
            sprintf('CE %.8e R_wg %.6e R_fib_plane %.6e CE_wf_plane %.6e; residual [fwd adj E0 W0] %s steps %s', ...
            x.CE, x.R_wg, x.R_fib_plane, x.CE_wf_plane, mat2str(D.resid, 3), mat2str(D.steps))};
    otherwise
        error('fd3_t11_recipSlice: unknown stage %s', opt.stage);
end
end

function [S, m, ov] = buildSlice()
% Same as the 'E' case of fd3_t8_slice
P = fd3_params();
S2 = fd2_scene();
Dz = fd2_testDesigns(S2);
d = S2.dx;
g = struct('periodicY', true, 'half', false, 'd', [d d d], 'npml', S2.nP, 'L', P.L_design, 'W', P.W_design, ...
    'wg_side', S2.nWg * d + d, 'right', S2.nR * d, 'air', P.air_above + d, ...
    'x_mon', -7.0, 'x_monscan', -7.0, 'x_wgref', -9.0, 'x_fluxL', -9.2, 'x_fluxR', 6.9, 'y_fluxS', 1, ...
    'z_src', P.src_height, 'z_refl', P.fd3_z_refl, 'z_sub', 0.2);
S = fd3_scene(g);
assert(S.N(1) == S2.Nx + 2 && S.N(3) == S2.Nz + 2, 'fd3_t11: grid mismatch');
S.iMon = S2.iMon + 1; S.iMonScan = S.iMon; S.iWgref = S2.iRef + 1;
S.iFluxL = S2.inX(1) + 1; S.iFluxR = S2.inX(end) + 1;
S.kSrc = S2.kSrc + 1; S.kPin = S.kSrc - 1; S.kRefl = S2.kRef + 1; S.kSub = S2.cutB + 1;
S.inX = [S2.inX(1) + 1, S2.inX(end) + 1];
S.key = [S.key '_slice2d'];
epsDev = fd2_epsMap(S2, Dz.epsGrating, zeros(S2.nDes, 1), 2 * pi / S.lam0); epsDev = real(epsDev);
epsWg = S2.eps_bg; epsWg(:, S2.kSi) = P.eps_si;
mk = @(e2) fd3_material(S, [], [], struct('epsE', {map2d(e2, S.N)}));
ov.matBg = mk(S2.eps_bg); ov.matE0 = mk(ones(S2.Nx, S2.Nz)); ov.matW0 = mk(epsWg);
ov.srcFib = struct('type', 'J', 'comp', 2, 'box', [S.inX 1 1 S.kSrc S.kSrc], 'prof', S2.Jfib(S2.inX));
m = mk(epsDev);
end

function [src, mons, M] = monsFor(~, Ctx, kind)
M = Ctx.M; mons = [];
switch kind
    case 'fwd', src = Ctx.srcFib; names = {'mon', 'top', 'srcE'};
    case 'adj', src = Ctx.srcAdj; names = {'ref', 'top', 'srcE'};
end
for q = 1:numel(names)
    [mons, M.(names{q})] = fd3_addMon(mons, M.(names{q}));
end
end

function R = simChunk(S, mat, srcs, mons, opt, ckFile, budget)
% fd3_simulate loop with checkpoint/resume; 'ref' core, run in calls of opt.every steps.
t1 = tic;
[sim, info] = fd3_buildSim(S, mat, srcs, mons, opt);
o = info.o; ampJ = info.ampJ; ampM = info.ampM; tOff = info.tOff; dt = sim.dt;
assert(strcmp(o.core, 'ref'), 'simChunk supports only the ref core');
K = fd3_core('ref', 'init', [], sim);
st = struct('Umax', 0, 'U', 0, 'rHist', zeros(0, 2), 'seconds', 0);
if isfile(ckFile)
    C = load(ckFile);
    K.n = C.Ks.n;
    K.F = cellfun(@(x) like(x, K.F{1}), C.Ks.F, 'UniformOutput', false);
    fn = fieldnames(C.Ks.P); for q = 1:numel(fn), K.P.(fn{q}) = like(C.Ks.P.(fn{q}), K.F{1}); end
    K.acc = cellfun(@(x) like(x, K.F{1}), C.Ks.acc, 'UniformOutput', false);
    st = C.st;
end
done = false;
while ~done
    K = fd3_core('ref', 'run', K, o.every);
    st.U = fd3_core('ref', 'energy', K);
    st.Umax = max(st.Umax, st.U);
    rr = sqrt(st.U / max(st.Umax, realmin));
    st.rHist(end + 1, :) = [K.n, rr];
    if (K.n * dt > tOff && K.n >= o.minSteps && rr <= o.tol) || K.n + o.every > o.maxSteps
        done = true;
    elseif toc(t1) > budget
        Ks.n = K.n; Ks.F = cellfun(@gather, K.F, 'UniformOutput', false);
        fn = fieldnames(K.P); for q = 1:numel(fn), Ks.P.(fn{q}) = gather(K.P.(fn{q})); end
        Ks.acc = cellfun(@gather, K.acc, 'UniformOutput', false);
        st.seconds = st.seconds + toc(t1);
        save(ckFile, 'Ks', 'st', '-v7.3');
        fprintf('  simChunk: checkpoint at step %d (r = %.3e)\n', K.n, rr);
        R = [];
        return
    end
end
R.A = fd3_core('ref', 'acc', K);
R.steps = K.n; R.resid = sqrt(st.U / max(st.Umax, realmin)); R.Umax = st.Umax;
R.rHist = st.rHist; R.residBad = R.resid > o.tol;
nn = (0:K.n - 1);
R.sJ = cell(1, numel(mons)); R.sM = cell(1, numel(mons));
for mm = 1:numel(mons)
    om = mons(mm).omega(:)';
    R.sJ{mm} = (ampJ(1:K.n) * exp(1i * ((nn' + 0.5) * dt) * om)) * dt;
    R.sM{mm} = (ampM(1:K.n) * exp(1i * (nn' * dt) * om)) * dt;
end
R.opt = o; R.seconds = st.seconds + toc(t1);
end

function y = like(x, proto)
if isa(proto, 'gpuArray'), y = gpuArray(x); else, y = x; end
end

function E = map2d(e2, N)
% As in fd3_t8_slice: 2D cell (i,k) -> 3D node (i+1, 1, k+1); outer ring copies its neighbour
e = zeros(N(1), 1, N(3));
e(2:end - 1, 1, 2:end - 1) = reshape(e2, N(1) - 2, 1, N(3) - 2);
e(1, :, :) = e(2, :, :); e(end, :, :) = e(end - 1, :, :);
e(:, :, 1) = e(:, :, 2); e(:, :, end) = e(:, :, end - 1);
E = {e, e, e};
end
