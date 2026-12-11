function [r, D] = fd3_t10_measure(opt)
%FD3_T10_MEASURE  Checks of the measurement chain (fd3_measure, fd3_measureFinal).
%   [R, D] = FD3_T10_MEASURE(OPT) runs on the small 'half' scene with the reference core, CPU double
%   (opt.sim of fd3_testScene, tol 1e-10): fd3_measure vs fd3_objective, independence of one
%   wavelength column from the others, power-budget identities, R_wg normalization by injecting a
%   known amplitude into the adjoint accumulators (with positive control), reciprocity by
%   source-plane projection, and a smoke run of fd3_measureFinal.
%     .cacheDir   context cache directory (required)
%     .tol        overrides opt.sim.tol (default 1e-10)
%     .skipFinal  true: skip fd3_measureFinal
%     .onlyFinal  true: run only fd3_measureFinal
%   R: rows {name, pass (true/false/NaN = info), details}; D: numeric results.
if nargin < 1, opt = struct(); end
[S, to] = fd3_testScene('half');
so = to.sim; if isfield(opt, 'tol'), so.tol = opt.tol; end
cacheDir = opt.cacheDir; if ~isfolder(cacheDir), mkdir(cacheDir); end
rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
P = gcParams();
[m, ~] = designToMaterial([fliplr(xi) xi], P, 2, 8, 0, 2 * pi / S.lam0, 1, P.damp_field);
epsPix = m.eps_r(:, end / 2 + 1:end); sigPix = m.sigma(:, end / 2 + 1:end);
assert(all(sigPix(:) == 0), 'sigma must be 0 for alpha 0');
r = {}; D = struct();
onlyFinal = isfield(opt, 'onlyFinal') && opt.onlyFinal;
if ~onlyFinal
mo = struct('sim', so, 'ctx', struct('sim', so, 'cacheDir', cacheDir), 'keep', true);
% ---- fd3_measure vs fd3_objective
t0 = tic;
R3 = fd3_measure(S, epsPix, sigPix, [1.31 1.26 1.36], mo);
D.R3 = rmfield(R3, 'keep'); D.t_measure3 = toc(t0);
oo = to; oo.sim = so; oo.ctx = struct('sim', so, 'cacheDir', cacheDir); oo.corners = 2; oo.keep = true;
o = fd3_objective(xi, 8, 0, oo);
Ctx1 = fd3_context(S, oo.ctx);
mp = fd3_measOne(Ctx1, o.fwd{2}, o.adj{2}, 1, 'plane');
pairs = {'CE', R3(1).CE, o.CE(2); 'R_wg', R3(1).R_wg, o.R_wg(2); 'R_fib', R3(1).R_fib, o.R_fib(2); ...
    'CE_wf', R3(1).CE_wf, o.CE_wf(2); 'R_fib_plane', R3(1).R_fib_plane, mp.R_fib_plane; 'CE_wf_plane', R3(1).CE_wf_plane, mp.CE_wf_plane};
d = cellfun(@(a, b) abs(a - b) / abs(b), pairs(:, 2), pairs(:, 3));
txt = strjoin(arrayfun(@(k) sprintf('%s %.15e / %.15e (%.1e)', pairs{k, 1}, pairs{k, 2}, pairs{k, 3}, d(k)), 1:numel(d), 'uni', 0), ';');
r(end + 1, :) = {'fd3_measure R(1) vs fd3_objective (nominal, alpha 0)', all(d <= 1e-12), sprintf('max %.2e;%s;fibDef=%s', max(d), txt, R3(1).fibDef)};
D.vsObjective = struct('pairs', {pairs}, 'd', d);
% ---- A wavelength column does not depend on the other wavelengths
R2 = fd3_measure(S, epsPix, sigPix, [1.31 1.36], rmfield(mo, 'keep'));
D.R2 = R2;
fl = {'CE', 'CE_all', 'R_wg', 'R_fib_proj', 'R_fib_plane', 'CE_wf_proj', 'CE_wf_plane', 'Pin', 'PinAll', 'Pmode', 'b0'};
same = cellfun(@(f) isequal(R3(3).(f), R2(2).(f)), fl);
txt = strjoin(arrayfun(@(k) sprintf('%s %s', fl{k}, tern(same(k), 'same', sprintf('differs %.3e/%.3e', abs(R3(3).(fl{k})), abs(R2(2).(fl{k}))))), 1:numel(fl), 'uni', 0), ';');
r(end + 1, :) = {'1360 nm column: lams [1.31 1.26 1.36] vs [1.31 1.36] bitwise identical', all(same), txt};
% ---- Power-budget identities
B = R3(1).budget;
r(end + 1, :) = {'R(1).budget: both identities <= 1e-8', abs(B.idLo) <= 1e-8 && abs(B.idUp) <= 1e-8, ...
    sprintf('idLo %.2e idUp %.2e; waveguide %.4f%% up %.4f%% down %.4f%% side %.4f%% absorbed %.1e closure %.2e', ...
    B.idLo, B.idUp, 100 * [B.wg B.up B.down B.side], B.abs, B.closure)};
% ---- R_wg normalization: write the W0 reference field + gam * mode into the adjoint ref-plane
%      accumulators; expected R_wg = |gam|^2 Pm_q / Pinj(q)
K = R3(1).keep; Ctx = K.Ctx; q = 2; gam = 0.3 + 0.2i;
adj2 = K.adj; pm = adj2.M.ref; Mo = Ctx.Mo(q).mon(1); W = Ctx.W0ref{q};
val = {W.Eb + gam * Mo.Eb(:), W.Ec + gam * Mo.Ec(:), W.Hc + gam * Mo.Hc(:), W.Hb + gam * Mo.Hb(:)};
for k = 1:4
    na = 1 + (k >= 3);
    adj2.R.A{pm.mon(k).slot}(:, q) = backToBox(pm, k, val{k}, na);
end
% readback: fd3_planeMon('fields') vs the written values
Fchk = fd3_planeMon('fields', pm, adj2.R.A, q);
chk = max([max(abs(Fchk.Eb - val{1})), max(abs(Fchk.Ec - val{2})), max(abs(Fchk.Hc - val{3})), max(abs(Fchk.Hb - val{4}))]);
md = fd3_measOne(Ctx, K.fwd, adj2, q);
o2 = fd3_planeMon('overlap', fd3_planeMon('fields', pm, adj2.R.A, q), Mo, -1);
Pm_q = o2{3};
expv = abs(gam)^2 * Pm_q / Ctx.Pinj(q);
dd = abs(md.R_wg - expv) / expv;
r(end + 1, :) = {'R_wg normalization at q = 2 (injected known amplitude, algebraic)', dd <= 1e-10, ...
    sprintf('R_wg %.15e expected %.15e rel. diff %.2e; readback max|diff| %.1e; Pm_q/Pm_1 = %.6f', md.R_wg, expv, dd, chk, Pm_q / Ctx.Pm(1))};
expw = abs(gam)^2 * Ctx.Pm(1) / Ctx.Pinj(q);
dw = abs(md.R_wg - expw) / expw;
r(end + 1, :) = {'Positive control: rel. diff from the expectation with Ctx.Pm(1) > 1e-10', dw > 1e-10, sprintf('rel. diff %.3e', dw)};
% ---- Reciprocity by source-plane projection (small scene, first fd3_measure run)
for qq = 1:3
    x = R3(qq);
    eta = x.CE_all * x.PinAll;
    Ph = x.Prad / 2;
    CEr = eta / Ph;
    CEwr = abs(x.b_adj)^2 / x.b0r^2 * Ph / x.Pmode;
    g.p = abs(x.CE_all - x.CE_wf_proj) / x.CE_all;
    g.R = abs(CEr - CEwr) / CEr;
    g.abs = (x.CE_wf_projAbs - x.CE_all) / x.CE_all;
    g.planeBox = (x.CE_wf_plane - x.CE) / x.CE;
    g.planeAll = (x.CE_wf_plane - x.CE_all) / x.CE_all;
    g.kappa = x.Prad / (2 * x.PinAll);
    g.b0ratio = x.b0r / abs(x.b0);
    D.recip(qq) = g;
    info = sprintf(['lam %.2f:CE_all %.10e CE_wf_proj %.10e(%.2e)| react %.10e / %.10e(%.2e)| ' ...
        'projAbs vs CE_all %+.3e (1 - b0r^2/|b0|^2 = %.3e) | plane: CE %.6e CE_wf_plane %.6e (vs CE %+.3e, vs CE_all %+.3e) | ' ...
        'kappa = Prad/(2 PinAll) = %.8f | b0r/|b0| = %.6f | R_fib proj %.6e plane %.6e projAbs %.6e | Pin/PinAll %.6f'], ...
        x.lam, x.CE_all, x.CE_wf_proj, g.p, CEr, CEwr, g.R, g.abs, 1 - g.b0ratio^2, x.CE, x.CE_wf_plane, g.planeBox, g.planeAll, ...
        g.kappa, g.b0ratio, x.R_fib_proj, x.R_fib_plane, x.R_fib_projAbs, x.Pin / x.PinAll);
    if qq == 1
        r(end + 1, :) = {'Reciprocity: |CE_all - CE_wf_proj|/CE_all <= 1e-4 (PinAll on both sides)', g.p <= 1e-4, info}; %#ok<AGROW>
        r(end + 1, :) = {'Reciprocity: |CE_react - CE_wf_projReact|/CE_react <= 1e-5 (Prad/2 on both sides)', g.R <= 1e-5, sprintf('%.3e', g.R)}; %#ok<AGROW>
    else
        r(end + 1, :) = {sprintf('reciprocity INFO %.2f um', x.lam), NaN, info}; %#ok<AGROW>
    end
end
r(end + 1, :) = {'INFO residuals [fwd adj E0 W0] and steps', NaN, sprintf('%s;%s', mat2str(R3(1).resid, 3), mat2str(R3(1).steps))};
end
% ---- fd3_measureFinal smoke run
if ~(isfield(opt, 'skipFinal') && opt.skipFinal)
    t1 = tic;
    MF = fd3_measureFinal(xi, [1.31 1.26 1.36], struct('S', S, 'sim', so, 'ctx', struct('sim', so, 'cacheDir', cacheDir)));
    xb = MF.xbin(:);
    ok = all(xb == 0 | xb == 1) && all(isfinite(MF.CE0));
    D.MF = MF;
    r(end + 1, :) = {'fd3_measureFinal smoke run (three variants)', NaN, sprintf(['done=%d; xbin only 0/1 and CE0 finite=%d; CE0 %s; R_wg0 %s; R_fib0 %s; CE_wf0 %s; ' ...
        'bw3dB %s(%s);fibDef %s;%.0f s'], true, ok, mat2str(MF.CE0, 6), mat2str(MF.R_wg0, 6), mat2str(MF.R_fib0, 6), mat2str(MF.CE_wf0, 6), ...
        mat2str(MF.bw3dB, 4), strjoin(MF.bwNote, ' / '), MF.fibDef, toc(t1))};
end
end

function x = backToBox(pm, k, v, na)
% Inverse of the fd3_planeMon reorder: (b, c)-ordered vector -> accumulator column in monitor-box
% (x, y, z) order. Both H layers get the same values.
box = pm.mon(k).box;
n = [box(2) - box(1), box(4) - box(3), box(6) - box(5)] + 1;
ord = [pm.b, pm.c, pm.a];
nb = n(ord);
V = reshape(v, nb(1), nb(2));
if na == 2, V = cat(3, V, V); end
X = ipermute(V, ord);
x = reshape(X, [], 1);
end

function s = tern(c, a, b)
if c, s = a; else, s = b; end
end
