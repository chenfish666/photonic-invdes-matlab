function r = fd3_t9_epsRule(hs)
%FD3_T9_EPSRULE  Convergence of TE0 n_eff for the 'edge4avg' and 'edge4harm' material rules.
%   R = FD3_T9_EPSRULE(HS) solves the cross-section of fd3_t2_mode (440 x 220 nm silicon on SiO2,
%   air elsewhere, window 1.5 um beyond the waveguide, PEC symmetry plane at y = 0) with both
%   cell-to-edge rules at grid steps HS (um, default [0.020 0.010 0.005]) and reports n_eff, the
%   convergence ratio (n(1) - n(2)) / (n(2) - n(3)) and the order log2(ratio). Report only
%   (no pass/fail). CPU.
if nargin < 1, hs = [0.020 0.010 0.005]; end
P = fd3_params();
m = 1.5; w = P.wg_width; t = P.t_si; lam = P.lam0;
rules = {'edge4avg', 'edge4harm'};
nm = zeros(numel(rules), numel(hs)); tm = nm;
for q = 1:numel(hs)
    h = hs(q);
    ny = round((w / 2 + m) / h); nz = round((t + 2 * m) / h);
    yc = ((1:ny) - 0.5) * h; zc = -m + ((1:nz) - 0.5) * h;
    [Y, Z] = ndgrid(yc, zc);
    E = P.eps_air * ones(ny, nz);
    E(Z < 0) = P.eps_sio2;
    E(Z > 0 & Z < t & Y < w / 2) = P.eps_si;
    C = reshape(E, 1, ny, nz);
    S.d = [h h h]; S.dt = P.courant * h / sqrt(3); S.per = [true false false];
    for u = 1:numel(rules)
        t1 = tic;
        epsE = fd3_cellToEdge(C, [true false false], 'fwd', rules{u});
        Mo = fd3_mode(S, epsE, 1, lam, [1 ny + 1 1 nz + 1]);
        tm(u, q) = toc(t1); nm(u, q) = Mo.neff;
    end
end
r = {};
for u = 1:numel(rules)
    ratio = (nm(u, 1) - nm(u, 2)) / (nm(u, 2) - nm(u, 3));
    r(end + 1, :) = {sprintf('eps rule %s', rules{u}), NaN, sprintf('h = %s nm: neff = %s, ratio %.4g, order %.4g; time [s] %s', ...
        mat2str(hs * 1e3), mat2str(nm(u, :), 7), ratio, log2(ratio), mat2str(tm(u, :), 3))}; %#ok<AGROW>
end
r(end + 1, :) = {'Relative difference of the rules |harm - avg| / avg', NaN, mat2str(abs(nm(2, :) - nm(1, :)) ./ nm(1, :), 3)};
end
