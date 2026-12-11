function out = fd3_t12_mexRerun(cmd, varargin)
%FD3_T12_MEXRERUN  Power-budget and half/full-domain checks with the CUDA core (MEX, single).
%   Repeats the checks of fd3_t7_budget and fd3_t6_halfFull (same design, scene, beta, corners)
%   with the CUDA core and compares against the reference core in double precision.
%
%   D = FD3_T12_MEXRERUN('run', BACKEND, CACHEDIR) runs one backend and returns a struct of results:
%       'mex'   CUDA core, single, tol 1e-6
%       'refS'  reference core on gpuArray, single, tol 1e-6
%       'refD'  reference core on CPU, double, tol 1e-10 (half domain only)
%   'mex' and 'refS' use the currently selected gpuDevice.
%   R = FD3_T12_MEXRERUN('judge', DMEX, DREFD) returns rows {name, pass, details}; tolerance 1e-5.
switch cmd
    case 'run',   out = runOne(varargin{:});
    case 'judge', out = judge(varargin{:});
    otherwise, error('fd3_t12_mexRerun: unknown command %s', cmd);
end
end

function D = runOne(backend, cacheDir)
[Sh, oh] = fd3_testScene('half'); [Sf, of] = fd3_testScene('full');
so = oh.sim;
switch backend
    case 'mex',  so.core = 'mex'; so.prec = 'single'; so.useGPU = false; so.tol = 1e-6;
    case 'refS', so.core = 'ref'; so.prec = 'single'; so.useGPU = true;  so.tol = 1e-6;
    case 'refD'   % defaults (ref, double, CPU)
    otherwise, error('backend %s', backend);
end
for c = {'oh', 'of'}
    eval([c{1} '.sim = so; ' c{1} '.ctx = struct(''sim'', so, ''cacheDir'', cacheDir); ' c{1} '.corners = 2; ' c{1} '.keep = true;']);
end
rng(3); xi = 0.3 + 0.4 * rand(Sh.nPix);
t0 = tic;
D.backend = backend; D.sim = so;
CtxH = fd3_context(Sh, oh.ctx);
H5 = fd3_objective(xi, 8, 0.5, oh);
D.B5 = fd3_budget(Sh, CtxH, H5.fwd{2}, H5.mat{2});
H0 = fd3_objective(xi, 8, 0, oh);
D.B0 = fd3_budget(Sh, CtxH, H0.fwd{2}, H0.mat{2});
D.H = scal(H5, CtxH); D.gH = H5.gradAll(:, 2);
if strcmp(backend, 'refD')
    % refD: half domain only
    D.F = []; D.gF = [];
    D.resid = struct('H5', H5.resid(2, :), 'H0', H0.resid(2, :), 'ctxH', CtxH.resid);
    D.steps = struct('H5', H5.steps(2, :), 'H0', H0.steps(2, :), 'ctxH', CtxH.steps);
else
    F5 = fd3_objective(xi, 8, 0.5, of);
    CtxF = fd3_context(Sf, of.ctx);
    D.F = scal(F5, CtxF); D.gF = F5.gradAll(:, 2);
    D.resid = struct('H5', H5.resid(2, :), 'H0', H0.resid(2, :), 'F5', F5.resid(2, :), 'ctxH', CtxH.resid, 'ctxF', CtxF.resid);
    D.steps = struct('H5', H5.steps(2, :), 'H0', H0.steps(2, :), 'F5', F5.steps(2, :), 'ctxH', CtxH.steps, 'ctxF', CtxF.steps);
end
D.seconds = toc(t0);
end

function s = scal(o, Ctx)
mp = fd3_measOne(Ctx, o.fwd{2}, o.adj{2}, 1, 'proj');
s = struct('CE', mp.CE, 'R_wg', mp.R_wg, 'R_fib_proj', mp.R_fib_proj, 'R_fib_plane', mp.R_fib_plane, ...
    'CE_wf_proj', mp.CE_wf_proj, 'CE_wf_plane', mp.CE_wf_plane);
assert(abs(mp.CE - o.CE(2)) <= 1e-14 * abs(o.CE(2)), 'CE from fd3_measOne differs from fd3_objective');
end

function r = judge(M, Dd)
% Fixed tolerance tl = 1e-5 (the absorption checks use their own bounds).
r = {}; tl = 1e-5;
sh = {'wg', 'up', 'down', 'side', 'abs', 'closure'};
for al = {'B5', 'B0'}
    a = al{1}; Bm = M.(a); Bd = Dd.(a);
    lab = tern(strcmp(a, 'B5'), 'alpha 0.5', 'alpha 0');
    for idn = {'idLo', 'idUp'}
        v = abs(Bm.(idn{1}));
        r(end + 1, :) = {sprintf('budget identity %s %s: mex <= 1e-5', lab, idn{1}), v <= tl, ...
            sprintf('mex %.3e(refD %.3e)', v, abs(Bd.(idn{1})))}; %#ok<AGROW>
    end
    if strcmp(a, 'B5')
        r(end + 1, :) = {'absorption alpha 0.5: abs >= 0', Bm.abs >= 0, sprintf('abs %.6e', Bm.abs)}; %#ok<AGROW>
    else
        r(end + 1, :) = {'absorption alpha 0: |abs| <= 1e-14', abs(Bm.abs) <= 1e-14, sprintf('abs %.3e', Bm.abs)}; %#ok<AGROW>
    end
    ok = true; txt = '';
    for k = 1:numel(sh)
        dm = abs(Bm.(sh{k}) - Bd.(sh{k}));
        ok = ok && dm <= tl;
        txt = [txt sprintf('%s refD %.8f mex %.8f |diff| %.2e; ', sh{k}, Bd.(sh{k}), Bm.(sh{k}), dm)]; %#ok<AGROW>
    end
    r(end + 1, :) = {sprintf('Budget shares %s: |mex - refD| <= 1e-5 (absolute, power ratios)', lab), ok, txt}; %#ok<AGROW>
end
fl = fieldnames(M.H);
ok = true; txt = '';
for k = 1:numel(fl)
    f = fl{k};
    dm = abs(M.H.(f) - M.F.(f)) / abs(M.F.(f));
    ok = ok && dm <= tl;
    txt = [txt sprintf('%s half %.12e full %.12e (%.2e); ', f, M.H.(f), M.F.(f), dm)]; %#ok<AGROW>
end
r(end + 1, :) = {'Half vs full domain (mex, alpha 0.5): scalar rel. diff <= 1e-5', ok, txt};
gm = max(abs(M.gH - M.gF)) / max(abs(M.gF));
r(end + 1, :) = {'Half vs full domain gradient max|diff|/max|g| (mex) <= 1e-5', gm <= tl, sprintf('mex %.3e', gm)};
txt = '';
for k = 1:numel(fl)
    f = fl{k};
    txt = [txt sprintf('%s mex %.10e refD %.10e(%.2e);', f, M.H.(f), Dd.H.(f), abs(M.H.(f) - Dd.H.(f)) / abs(Dd.H.(f)))]; %#ok<AGROW>
end
gmd = max(abs(M.gH - Dd.gH)) / max(abs(Dd.gH));
r(end + 1, :) = {'INFO mex vs refD (half domain, alpha 0.5)', NaN, sprintf('%s gradient max|diff|/max|g| %.3e', txt, gmd)};
r(end + 1, :) = {'INFO residuals and steps (mex)', NaN, sprintf('H5 %s H0 %s F5 %s ctxH %s ctxF %s; steps H5 %s H0 %s F5 %s ctxH %s ctxF %s; %.0f s (refD %.0f s; refD steps H5 %s H0 %s)', ...
    mat2str(M.resid.H5, 2), mat2str(M.resid.H0, 2), mat2str(M.resid.F5, 2), mat2str(M.resid.ctxH, 2), mat2str(M.resid.ctxF, 2), ...
    mat2str(M.steps.H5), mat2str(M.steps.H0), mat2str(M.steps.F5), mat2str(M.steps.ctxH), mat2str(M.steps.ctxF), M.seconds, Dd.seconds, ...
    mat2str(Dd.steps.H5), mat2str(Dd.steps.H0))};
end

function s = tern(c, a, b)
if c, s = a; else, s = b; end
end
