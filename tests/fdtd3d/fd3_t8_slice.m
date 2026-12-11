function r = fd3_t8_slice(which)
%FD3_T8_SLICE  3D engine as a thin slice vs the 2D frequency-domain direct solve (fd2_measure).
%   R = FD3_T8_SLICE(WHICH), WHICH in {'E', 'Eprime'}: y-periodic one-node slice, y-invariant
%   uniform test grating of fd2_testDesigns (binary, alpha 0). CPU, double precision.
%   'E'       2D eps placed directly on Ey (2D cell (i,k) -> node (i+1, 1, k+1)) and 2D Jfib as
%             source; 2D solved at lam' = 2*pi/Omega, Omega = (2/dt) sin(omega0*dt/2).
%             3D: CPML; R_wg from the adjoint-source run minus the W0 amplitude Ctx.aLeak; fiber
%             mode for R_fib = E0 field on the reflection plane. 2D: SC-PML; R_wg from the TF/SF
%             port excitation; Gaussian fiber mode. Pass: CE, R_wg within 2e-3 (relative).
%   'Eprime'  3D material rule and scene for the same grating (info only).
%   Rows are also appended to fd3_t8_progress.txt in the current folder.
if nargin < 1, which = {'E', 'Eprime'}; end
if ischar(which), which = {which}; end
P = fd3_params();
S2 = fd2_scene();
D = fd2_testDesigns(S2);
so = struct('tau', 4, 'tol', 1e-8, 'every', 200, 'maxSteps', 80000);
d = S2.dx;
r = {};
% ---- Thin-slice 3D scene: nodes = 2D cells + 2, 2D (i,k) <-> 3D node (i+1, k+1)
g = struct('periodicY', true, 'half', false, 'd', [d d d], 'npml', S2.nP, 'L', P.L_design, 'W', P.W_design, ...
    'wg_side', S2.nWg * d + d, 'right', S2.nR * d, 'air', P.air_above + d, ...
    'x_mon', -7.0, 'x_monscan', -7.0, 'x_wgref', -9.0, 'x_fluxL', -9.2, 'x_fluxR', 6.9, 'y_fluxS', 1, ...
    'z_src', P.src_height, 'z_refl', P.fd3_z_refl, 'z_sub', 0.2);
S = fd3_scene(g);
assert(S.N(1) == S2.Nx + 2 && S.N(3) == S2.Nz + 2, 'fd3_t8_slice: grid mismatch %s vs %d %d', mat2str(S.N), S2.Nx, S2.Nz);
S.iMon = S2.iMon + 1; S.iMonScan = S.iMon; S.iWgref = S2.iRef + 1;
S.iFluxL = S2.inX(1) + 1; S.iFluxR = S2.inX(end) + 1;
S.kSrc = S2.kSrc + 1; S.kPin = S.kSrc - 1; S.kRefl = S2.kRef + 1; S.kSub = S2.cutB + 1;
S.inX = [S2.inX(1) + 1, S2.inX(end) + 1];
S.key = [S.key '_slice2d'];
w0 = 2 * pi / S.lam0;
Om = (2 / S.dt) * sin(w0 * S.dt / 2);
lamEff = 2 * pi / Om;
if any(strcmp(which, 'E'))
    t0 = tic;
    epsDev = fd2_epsMap(S2, D.epsGrating, zeros(S2.nDes, 1), w0); epsDev = real(epsDev);
    epsWg = S2.eps_bg; epsWg(:, S2.kSi) = P.eps_si;               % W0: slab runs through
    mk = @(e2) fd3_material(S, [], [], struct('epsE', {map2d(e2, S.N)}));
    ov.matBg = mk(S2.eps_bg); ov.matE0 = mk(ones(S2.Nx, S2.Nz)); ov.matW0 = mk(epsWg);
    ov.srcFib = struct('type', 'J', 'comp', 2, 'box', [S.inX 1 1 S.kSrc S.kSrc], 'prof', S2.Jfib(S2.inX));
    Ctx = fd3_context(S, struct('sim', so, 'override', ov, 'tag', 'slice2d'));
    m = mk(epsDev);
    fwd = fd3_runOne(S, m, 'fwd', Ctx, setf(so, 'wantDesign', false));
    adj = fd3_runOne(S, m, 'adj', Ctx, setf(so, 'wantDesign', false));
    q3 = meas(Ctx, fwd, adj);
    R2 = fd2_measure(S2, D.epsGrating, zeros(S2.nDes, 1), lamEff);
    dCE = abs(q3.CE - R2.CE) / R2.CE; dR = abs(q3.R_wg - R2.R_wg) / R2.R_wg;
    r(end + 1, :) = {'Thin slice (2D eps on Ey) vs 2D direct solve at lam'' = 2pi/Omega: CE, R_wg', dCE <= 2e-3 && dR <= 2e-3, ...
        sprintf('CE %.8e / %.8e (%.1e); R_wg %.6e / %.6e (%.1e); residual 3D [%s] 2D %s; lam'' = %.6f um; %.0f s', ...
        q3.CE, R2.CE, dCE, q3.R_wg, R2.R_wg, dR, num2str([fwd.R.resid adj.R.resid Ctx.resid], '%.1e '), ...
        mat2str(R2.resid, 2), lamEff, toc(t0))};
    r(end + 1, :) = {'Thin slice (info): R_fib, CE_wf, neff', NaN, sprintf('R_fib %.6e / %.6e; CE_wf %.6e / %.6e; neff 3D %.6f 2D %.6f', ...
        q3.R_fib, R2.R_fib, q3.CE_wf, R2.CE_wf, Ctx.Mo(1).neff, R2.neff)};
    writeLog(r(end - 1:end, :));
end
if any(strcmp(which, 'Eprime'))
    % fd3 material rule: same grating on fd3 pixels (pixel boundaries on node planes)
    t0 = tic;
    g2 = g; g2.wg_side = S2.nWg * d; g2.air = P.air_above;
    g2.x_mon = -7.0; g2.x_wgref = -9.0;
    Sp = fd3_scene(g2);
    Ctx2 = fd3_context(Sp, struct('sim', so, 'tag', 'sliceOwn'));
    m2 = fd3_material(Sp, D.epsGrating(:), zeros(S2.nDes, 1));
    fwd = fd3_runOne(Sp, m2, 'fwd', Ctx2, setf(so, 'wantDesign', false));
    adj = fd3_runOne(Sp, m2, 'adj', Ctx2, setf(so, 'wantDesign', false));
    q3 = meas(Ctx2, fwd, adj);
    r(end + 1, :) = {'Thin slice with fd3 material rule and fiber source vs 2D (info)', NaN, ...
        sprintf('CE %.6e (2D values appended); R_wg %.6e; R_fib %.6e; neff %.6f; %.0f s', q3.CE, q3.R_wg, q3.R_fib, Ctx2.Mo(1).neff, toc(t0))};
    R2 = fd2_measure(S2, D.epsGrating, zeros(S2.nDes, 1), lamEff);
    r(end, 3) = {[r{end, 3} sprintf('; 2D CE %.6e R_wg %.6e', R2.CE, R2.R_wg)]};
    writeLog(r(end, :));
end
end

function q = meas(Ctx, fwd, adj)
o = fd3_planeMon('overlap', fd3_planeMon('fields', fwd.M.mon, fwd.R.A, 1), Ctx.Mo(1).mon(1), -1);
q.CE = o{1} / Ctx.Pin(1);
Ft = fd3_planeMon('fields', fwd.M.top, fwd.R.A, 1); F0 = Ctx.E0top{1};
Ft.Eb = Ft.Eb - F0.Eb; Ft.Ec = Ft.Ec - F0.Ec; Ft.Hb = Ft.Hb - F0.Hb; Ft.Hc = Ft.Hc - F0.Hc;
o = fd3_planeMon('overlap', Ft, Ctx.fib(1), +1); q.R_fib = o{1} / Ctx.Pin(1);
o = fd3_planeMon('overlap', fd3_planeMon('fields', adj.M.ref, adj.R.A, 1), Ctx.Mo(1).mon(1), -1);
q.R_wg = abs(o{2} - Ctx.aLeak(1))^2 / o{3} / Ctx.Pinj(1);
o = fd3_planeMon('overlap', fd3_planeMon('fields', adj.M.top, adj.R.A, 1), Ctx.fib(1), +1);
q.CE_wf = o{1} / Ctx.Pinj(1);
end

function E = map2d(e2, N)
% 2D cell (i,k) -> 3D node (i+1, 1, k+1); outer ring (PEC planes) copies its neighbour.
% Same map for all three components.
e = zeros(N(1), 1, N(3));
e(2:end - 1, 1, 2:end - 1) = reshape(e2, N(1) - 2, 1, N(3) - 2);
e(1, :, :) = e(2, :, :); e(end, :, :) = e(end - 1, :, :);
e(:, :, 1) = e(:, :, 2); e(:, :, end) = e(:, :, end - 1);
E = {e, e, e};
end

function s = setf(s, f, v)
s.(f) = v;
end

function writeLog(rows)
fid = fopen(fullfile(pwd, 'fd3_t8_progress.txt'), 'a');
for j = 1:size(rows, 1), fprintf(fid, '%s | %s | %s\n', rows{j, 1}, mat2str(rows{j, 2}), rows{j, 3}); end
fclose(fid);
end
