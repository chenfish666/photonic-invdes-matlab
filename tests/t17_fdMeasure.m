function res = t17_fdMeasure()
%T17_FDMEASURE  Discrete slab mode, overlap coefficients and final-measurement outputs (2D FDFD).
%   RES = T17_FDMEASURE() checks the discrete slab mode neff against the analytic value, that the
%   linear coefficient a = cvec.'*E equals modeOverlap, and that gc2dMeasureFinal returns CE,
%   both reflections, the power budget and a spectrum for the three robust variants of the
%   binarized uniform grating (alpha = 0).
res = {};
S = fd2_scene();
P = S.P;
D = fd2_testDesigns(S);

% ---- Discrete mode vs analytic slab; a = cvec.'*E vs modeOverlap ----
C = fd2_context(S, P.lam0);
reln = abs(C.M.neff - C.nSlabAnalytic) / C.nSlabAnalytic;
R1 = fd2_measure(S, D.epsGrating, zeros(S.nDes, 1));
A = fd2_operator(C.G, fd2_epsMap(S, D.epsGrating, zeros(S.nDes, 1), C.omega), C.omega);
E = fd2_solve(A, C.bFib);
[~, a5] = fd2_eta(C.monWg, E);
ac = C.monWg.cvec.' * E;
rela = abs(a5 - ac) / abs(a5);
res(end+1, :) = {'Discrete slab mode neff vs analytic (20 nm grid)', reln < 1e-2 && C.M.fracSi > 0.5, ...
    sprintf('discrete %.6f, analytic %.6f, rel. error %.1e; energy fraction in Si %.3f', real(C.M.neff), C.nSlabAnalytic, reln, C.M.fracSi)};
res(end+1, :) = {'Modal overlap: adjoint coefficient a = cvec.''E vs modeOverlap', rela < 1e-12, sprintf('relative difference %.1e', rela)};

% ---- Final measurement: binarized, alpha = 0, three variants, full spectrum ----
t0 = tic;
M = gc2dMeasureFinal(D.grating, P.spec_lam, struct('S', S));
tm = toc(t0);
lam = P.spec_lam;
nL = sum(lam < P.lam0 - 1e-9); nR = sum(lam > P.lam0 + 1e-9);
ok = nL >= 10 && nR >= 10;
fld = {'CE', 'R_wg', 'R_fib', 'budget', 'resid'};
names = {'eroded', 'nominal', 'dilated'};
for c = 1:3
    R = M.R{c};
    ok = ok && all(isfield(R, fld));
    v = [[R.CE]; [R.R_wg]; [R.R_fib]];
    ok = ok && all(v(:) >= 0 & v(:) <= 1) && all([R.resid] < P.fd2_resid_tol);
    ok = ok && (isfinite(M.bw3dB(c)) || contains(M.bwNote{c}, 'outside'));
end
% Spectrum CE at 1310 nm must match a single-wavelength measurement (nominal, binarized design).
Rs = fd2_measure(S, epsInterp(M.xbin(:, 2), P.eps_si, P.eps_air), zeros(S.nDes, 1));
[~, i0] = min(abs(lam - P.lam0));
relc = abs(M.R{2}(i0).CE - Rs.CE) / Rs.CE;
ok = ok && relc < 1e-10;
res(end+1, :) = {'Final measurement: reflections and spectrum (binarized uniform grating, alpha=0, 3 variants)', ok, ...
    sprintf('spectrum %d points (%d below 1310, %d above); spectrum vs single-wavelength CE rel. error %.1e; total %.0f s', numel(lam), nL, nR, relc, tm)};
for c = 1:3
    R = M.R{c};
    res(end+1, :) = {sprintf('Measurement (%s): CE / R_wg / R_fib at 1310 nm, 3 dB bandwidth', names{c}), NaN, ...
        sprintf('CE %.4f (%.2f dB) / R_wg %.4f / R_fib %.4f; 3 dB bandwidth %.1f nm (%s); max residual %.1e', ...
        M.CE0(c), 10 * log10(M.CE0(c)), R(i0).R_wg, R(i0).R_fib, M.bw3dB(c), M.bwNote{c}, max([R.resid]))}; %#ok<AGROW>
end
res(end+1, :) = {'Measurement (nominal) CE spectrum (lambda[nm]:CE)', NaN, ...
    sprintf('%s', sprintf('%.0f:%.4f ', [1000 * lam; [M.R{2}.CE]]))};
end
