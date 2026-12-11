function r = fd3_t3_modeInject(opt)
%FD3_T3_MODEINJECT  TE0 mode injection into a straight 440 x 220 nm waveguide.
%   R = FD3_T3_MODEINJECT(OPT) launches the discrete TE0 mode with the adjoint-type (overlap
%   coefficient) source and checks, on the simulated fields, modal-overlap power vs Poynting flux
%   at 3 downstream planes and the backward (-x) mode power upstream. OPT overrides scene fields;
%   OPT.sim overrides the simulation options. CPU, double precision.
if nargin < 1, opt = struct(); end
t0 = tic;
P = fd3_params();
g = struct('wgThrough', true, 'npml', 10, 'L', 0.2, 'W', 0.2, 'wg_side', 1.4, 'right', 1.4, 'yb', 0.9, ...
    't_sub', 0.06, 't_box', 0.8, 'air', 0.8, 'mode_margin', 0.6, 'z_src', 0.5, 'z_refl', 0.6, 'z_sub', 0.04, ...
    'x_mon', -1.0, 'x_monscan', [-0.2 0.4 1.0], 'x_wgref', -1.3, 'x_fluxL', -1.4, 'x_fluxR', 1.4, 'y_fluxS', 0.8);
fn = fieldnames(opt); for q = 1:numel(fn), g.(fn{q}) = opt.(fn{q}); end
S = fd3_scene(g);
mat = fd3_material(S, [], []);
lams = [1.26 P.lam0 1.36]; w = 2 * pi ./ lams;
for q = 1:3, Mo(q) = fd3_mode(S, mat.epsE, S.iMon, lams(q)); end %#ok<AGROW>
win = Mo(2).win;
% Source: adjoint of the -x overlap functional; emits the lam0 mode towards +x
pmS = fd3_planeMon('make', S, 1, S.iMon, win(1:2), win(3:4), w);
C = fd3_planeMon('coef', pmS, Mo(2).mon(1), -1);
src = fd3_src('coef', S, C);
% Monitors: upstream (mode window); 3 downstream planes (mode window + full non-PML section)
mons = [];
[mons, pmU] = fd3_addMon(mons, fd3_planeMon('make', S, 1, S.iWgref, win(1:2), win(3:4), w));
for q = 1:3
    [mons, pmD(q)] = fd3_addMon(mons, fd3_planeMon('make', S, 1, S.iMonScan(q), win(1:2), win(3:4), w)); %#ok<AGROW>
    [mons, pmF(q)] = fd3_addMon(mons, fd3_planeMon('make', S, 1, S.iMonScan(q), S.inY, S.inZ, w)); %#ok<AGROW>
end
so = struct('tau', 4, 'tol', 1e-8, 'every', 200);
if isfield(opt, 'sim'), so = opt.sim; end
R = fd3_simulate(S, mat, src, mons, so);
% Checks at lam0
iw = 2;
eta = zeros(1, 3); Pf = zeros(1, 3);
for q = 1:3
    F = fd3_planeMon('fields', pmD(q), R.A, iw);
    o = fd3_planeMon('overlap', F, Mo(iw).mon(2), +1); eta(q) = o{1};
    Pf(q) = fd3_planeMon('flux', fd3_planeMon('fields', pmF(q), R.A, iw), +1);
end
F = fd3_planeMon('fields', pmU, R.A, iw);
o = fd3_planeMon('overlap', F, Mo(iw).mon(1), -1); etaU = o{1};
dev = abs(1 - eta ./ Pf);
spread = max(abs(eta / eta(1) - 1));
r = {};
r(end + 1, :) = {'Mode launch: |1 - eta/P_flux| at 3 downstream planes (lam0)', all(dev <= 1e-3) && spread <= 1e-4, ...
    sprintf('x = %s um: %s; max rel. spread of eta %.1e; residual %.1e, %d steps', mat2str(S.x(S.iMonScan)', 3), ...
    sprintf('%.2e ', dev), spread, R.resid, R.steps)};
r(end + 1, :) = {'Unidirectionality: upstream -x TE0 / downstream TE0 (lam0, incl. CPML reflection)', etaU / eta(1) <= 1e-6, ...
    sprintf('%.2e(%.1f dB)', etaU / eta(1), 10 * log10(etaU / eta(1)))};
% Other wavelengths (each with its own mode): report only
txt = '';
for iw = [1 3]
    F = fd3_planeMon('fields', pmD(1), R.A, iw);
    o = fd3_planeMon('overlap', F, Mo(iw).mon(2), +1); e1 = o{1};
    p1 = fd3_planeMon('flux', fd3_planeMon('fields', pmF(1), R.A, iw), +1);
    F = fd3_planeMon('fields', pmU, R.A, iw);
    o = fd3_planeMon('overlap', F, Mo(iw).mon(1), -1); eU = o{1};
    txt = [txt sprintf('%g nm: up/down %.2e, downstream eta/P_flux = %.6f; ', lams(iw) * 1e3, eU / e1, e1 / p1)]; %#ok<AGROW>
end
r(end + 1, :) = {'Unidirectionality at other wavelengths (lam0 source profile)', NaN, txt};
r(end + 1, :) = {'Mode neff (20 nm, fd3_mode)', NaN, sprintf('%s @ %s nm; scene %s cells, %.0f s', ...
    mat2str([Mo.neff], 7), mat2str(lams * 1e3), mat2str(S.N), toc(t0))};
end
