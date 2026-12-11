function F = gc2dFinalize(runDir, H, opt)
%GC2DFINALIZE  Final measurement of a frozen 2D design after optimization.
%   F = GC2DFINALIZE(RUNDIR, H, OPT) re-measures H.xiFinal outside the optimization loop:
%   gc2dMeasureFinal (binarized eroded/nominal/dilated designs, alpha_a = 0; CE, R_wg, R_fib,
%   power budget and residual per wavelength), minFeature1d on each binarized design (solid and
%   void, three methods), then gc2dFigures. H is the history from gc2dOptimize (uses .xiFinal,
%   .stopReason, .firstLiteral, .FOM).
%   F.LS(c) is the minFeature1d result of variant c (1 eroded, 2 nominal, 3 dilated);
%   F.pass140 = F.LS(2).pass140 is the 140 nm minimum-feature check of the nominal design.
%   Options: .P parameter override, .lams wavelengths in um
%   (default P.spec_lam), .noFig true to skip figures. Writes RUNDIR/final.mat (F, H) and RUNDIR/FINAL.txt.
%
%   See also GC2DMEASUREFINAL, MINFEATURE1D, GC2DFIGURES.
if nargin < 3, opt = struct(); end
if isfield(opt, 'P'), P = opt.P; else, P = gcParams(); end
lams = P.spec_lam; if isfield(opt, 'lams'), lams = opt.lams; end
t0 = tic;
M = gc2dMeasureFinal(H.xiFinal, lams, struct('P', P));
for c = 1:3
    LS(c) = minFeature1d(M.xbin(:, c)); %#ok<AGROW>
end
F.M = M; F.LS = LS; F.secondsMeasure = toc(t0);
F.pass140 = LS(2).pass140;                      % nominal design only
[~, i0] = min(abs(lams - P.lam0));
names = {'eroded', 'nominal', 'dilated'};
fid = fopen(fullfile(runDir, 'FINAL.txt'), 'w');
fprintf(fid, 'Final measurement: frozen H.xiFinal, filtered then binarized (nominal 0.5, eroded/dilated eta_xi = %s), alpha_a = 0, %d wavelengths, 2D cross-section.\n', mat2str(P.eta_xi), numel(lams));
fprintf(fid, 'Optimization: %s; first iteration with |dFOM| < %g: %g; last FOM (in loop, gray design) %.6f\n', H.stopReason, P.fom_tol, H.firstLiteral, H.FOM(end));
for c = 1:3
    R = M.R{c}; B = R(i0).budget; L = LS(c);
    fprintf(fid, '\n[%s] 1310 nm: CE %.6f (%.2f dB)  R_wg %.4f  R_fib %.4f  3 dB bandwidth %.1f nm (%s)\n', names{c}, ...
        R(i0).CE, 10 * log10(R(i0).CE), R(i0).R_wg, R(i0).R_fib, M.bw3dB(c), M.bwNote{c});
    fprintf(fid, '  power budget: wg %.3f%% up %.3f%% down %.3f%% side %.3f%% abs %.3f%% sum %.4f%% closure %.1e\n', ...
        100 * [B.wg B.up B.down B.side B.abs B.sum], B.closure);
    if c == 2, tag = '140 nm pass (nominal design)'; else, tag = '>= 140 nm'; end
    fprintf(fid, '  min feature (nm): solid own %g / IPT %g / imageruler %g (strict %g); void %g / %g / %g (%g); Si islands %d (IPT %d); void runs %d; %s: %d; methods agree: %d %s\n', ...
        L.own_solid_nm, L.ipt_solid_nm, L.ruler_solid_nm, L.ruler_strict_solid_nm, L.own_void_nm, L.ipt_void_nm, L.ruler_void_nm, L.ruler_strict_void_nm, ...
        L.nIslandSi, L.ipt_nIslandSi, L.nVoid, tag, L.pass140, L.methodsAgree, L.ruler_note);
    fprintf(fid, '  max residual %.1e\n', max([R.resid]));
end
fprintf(fid, '\n140 nm pass (nominal design): %d\n', F.pass140);
fprintf(fid, '\nSpectrum (nm: CE eroded/nominal/dilated)\n');
for q = 1:numel(lams)
    fprintf(fid, '  %.0f: %.6f %.6f %.6f\n', 1000 * lams(q), M.R{1}(q).CE, M.R{2}(q).CE, M.R{3}(q).CE);
end
fprintf(fid, '\nMeasurement time %.0f s\n', F.secondsMeasure);
fclose(fid);
save(fullfile(runDir, 'final.mat'), 'F', 'H');
if ~isfield(opt, 'noFig') || ~opt.noFig, gc2dFigures(runDir, H, F); end
end
