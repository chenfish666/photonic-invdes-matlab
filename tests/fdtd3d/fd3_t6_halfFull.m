function r = fd3_t6_halfFull()
%FD3_T6_HALFFULL  Half domain (PEC symmetry plane at y = 0) vs full domain.
%   R = FD3_T6_HALFFULL() runs the same symmetric design on the small test scene in both domains
%   and compares CE, R_wg, R_fib, CE_wf (pass <= 1e-10) and the gradient, with the full-domain
%   pixel gradient folded onto the symmetry plane (pass <= 1e-8).
cacheDir = fullfile(tempdir, 'fd3ctx_cache'); if ~isfolder(cacheDir), mkdir(cacheDir); end
[Sh, oh] = fd3_testScene('half'); [Sf, of] = fd3_testScene('full');
oh.corners = 2; of.corners = 2; oh.ctx.cacheDir = cacheDir; of.ctx.cacheDir = cacheDir;
rng(3); xi = 0.3 + 0.4 * rand(Sh.nPix);
H = fd3_objective(xi, 8, 0.5, oh);
F = fd3_objective(xi, 8, 0.5, of);
q = {'CE', 'R_wg', 'R_fib', 'CE_wf'};
d = zeros(1, 4); txt = '';
for k = 1:4
    d(k) = abs(H.(q{k})(2) - F.(q{k})(2)) / abs(F.(q{k})(2));
    txt = [txt sprintf('%s %.12e / %.12e(%.1e);', q{k}, H.(q{k})(2), F.(q{k})(2), d(k))]; %#ok<AGROW>
end
gh = H.gradAll(:, 2); gf = F.gradAll(:, 2);
dg = max(abs(gh - gf)) / max(abs(gf));
r = {'Half vs full domain: CE, R_wg, R_fib, CE_wf (alpha 0.5, beta 8, nominal)', all(d <= 1e-10), ...
        sprintf('%s residual half %s full %s', txt, mat2str(H.resid(2, :), 2), mat2str(F.resid(2, :), 2));
     'Half vs full domain: gradient (full folded), max|diff| / max|g|', dg <= 1e-8, sprintf('%.1e (%d pixels)', dg, numel(gh))};
end
