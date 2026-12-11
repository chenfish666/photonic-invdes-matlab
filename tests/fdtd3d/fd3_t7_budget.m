function r = fd3_t7_budget()
%FD3_T7_BUDGET  Power budget identities and reciprocity on the small test scene.
%   R = FD3_T7_BUDGET() checks, in double precision on the half-domain test scene:
%     - fd3_budget: both power-budget identities <= 1e-8, absorption >= 0 (alpha_a 0.5)
%       and absorption <= 1e-14 without damping (alpha_a 0);
%     - reciprocity: CE (fiber -> waveguide) vs CE_wf (waveguide -> fiber), alpha_a 0,
%       relative difference <= 2e-3.
cacheDir = fullfile(tempdir, 'fd3ctx_cache'); if ~isfolder(cacheDir), mkdir(cacheDir); end
[S, opt] = fd3_testScene('half');
opt.corners = 2; opt.keep = true; opt.ctx.cacheDir = cacheDir;
rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
r = {};
o = fd3_objective(xi, 8, 0.5, opt);
Ctx = fd3_context(S, opt.ctx);
B = fd3_budget(S, Ctx, o.fwd{2}, o.mat{2});
r(end + 1, :) = {'Power budget (small scene, alpha 0.5, nominal): identities, abs >= 0', ...
    abs(B.idLo) <= 1e-8 && abs(B.idUp) <= 1e-8 && B.abs >= 0, ...
    sprintf('waveguide %.4f%% | up %.4f%% | down %.4f%% | side %.4f%% (left non-guided %.4f%%) | absorbed %.4f%% | total %.4f%%, closure %.2e; identities lower %.1e upper %.1e', ...
    100 * [B.wg B.up B.down B.side B.sideLeftNonGuided B.abs B.total], B.closure, B.idLo, B.idUp)};
o0 = fd3_objective(xi, 8, 0, opt);
B0 = fd3_budget(S, Ctx, o0.fwd{2}, o0.mat{2});
d = abs(o0.CE(2) - o0.CE_wf(2)) / o0.CE(2);
r(end + 1, :) = {'Reciprocity: CE (fiber->waveguide) vs CE_wf (waveguide->fiber), alpha 0', d <= 2e-3, ...
    sprintf('CE %.8e, CE_wf %.8e, rel. diff %.1e; R_wg %.4f R_fib %.4f', o0.CE(2), o0.CE_wf(2), d, o0.R_wg(2), o0.R_fib(2))};
r(end + 1, :) = {'Power budget (alpha 0)', abs(B0.idLo) <= 1e-8 && abs(B0.idUp) <= 1e-8 && abs(B0.abs) <= 1e-14, ...
    sprintf('waveguide %.4f%% | up %.4f%% | down %.4f%% | side %.4f%% | absorbed %.1e | total %.4f%%, closure %.2e; identities lower %.1e upper %.1e', ...
    100 * [B0.wg B0.up B0.down B0.side], B0.abs, 100 * B0.total, B0.closure, B0.idLo, B0.idUp)};
end
