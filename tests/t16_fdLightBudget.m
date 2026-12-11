function res = t16_fdLightBudget()
%T16_FDLIGHTBUDGET  Power budget of the 2D measurement sums to 100 %.
%   RES = T16_FDLIGHTBUDGET() checks closure and non-negative terms for the uniform grating and
%   the gray lossy design. Budget terms are defined in fd2_budget.
res = {};
S = fd2_scene();
D = fd2_testDesigns(S);
P = S.P; w = 2 * pi / P.lam0;
[mat, ~] = designToMaterial(D.gray, P, 2, 8, 0.5, w, 1);
cases = {sprintf('uniform grating (period %.2f um), alpha=0', D.period), D.epsGrating, zeros(S.nDes, 1);
         'gray test design (nominal), alpha=0.5', mat.eps_r, mat.sigma};
for q = 1:2
    R = fd2_measure(S, cases{q, 2}, cases{q, 3});
    B = R.budget;
    parts = [B.wg B.up B.down B.side B.abs];
    ok = abs(B.closure) < 1e-2 && all(parts >= -1e-6) && abs(B.identLow) < 1e-9 && abs(B.identUp) < 1e-9;
    res(end+1, :) = {['Power budget: ' cases{q, 1}], ok, ...
        sprintf(['waveguide %.4f%% | up %.4f%% | substrate %.4f%% | sides %.4f%% | absorbed %.4f%% | ' ...
        'sum %.4f%%, closure %.2e; identities low %.1e up %.1e'], 100 * parts, 100 * B.sum, B.closure, B.identLow, B.identUp)}; %#ok<AGROW>
end
end
