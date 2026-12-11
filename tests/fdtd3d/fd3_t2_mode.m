function r = fd3_t2_mode(hs)
%FD3_T2_MODE  TE0 n_eff of a 440 x 220 nm silicon wire: fd3_mode vs WGMODES.
%   R = FD3_T2_MODE(HS) solves the same cross-section with fd3_mode and with the independent
%   solver WGMODES (Fallahkhair, Li, Murphy, JLT 2008; path read from WGMODES_DIR) at grid steps HS (um,
%   default [0.020 0.010 0.005]). Silicon on SiO2, air above and at the sides; the window extends
%   1.5 um beyond the waveguide, with zero boundary values. y = 0 is a symmetry plane (PEC in
%   fd3_mode; 'A' = Hx antisymmetric, Hy symmetric in WGMODES).
%   Pass: relative difference <= 2e-3 at h = 5 nm. CPU.
if nargin < 1, hs = [0.020 0.010 0.005]; end
P = fd3_params();
if ~isempty(getenv('WGMODES_DIR')), addpath(getenv('WGMODES_DIR')); end
m = 1.5; w = P.wg_width; t = P.t_si; lam = P.lam0;
nm = zeros(size(hs)); nw = zeros(size(hs)); tm = zeros(size(hs)); tw = zeros(size(hs));
for q = 1:numel(hs)
    h = hs(q);
    ny = round((w / 2 + m) / h); nz = round((t + 2 * m) / h);
    yc = ((1:ny) - 0.5) * h; zc = -m + ((1:nz) - 0.5) * h;
    [Y, Z] = ndgrid(yc, zc);
    E = P.eps_air * ones(ny, nz);
    E(Z < 0) = P.eps_sio2;
    E(Z > 0 & Z < t & Y < w / 2) = P.eps_si;
    % fd3_mode: x periodic with one cell (straight guide), edge4avg material rule
    C = reshape(E, 1, ny, nz);
    epsE = fd3_cellToEdge(C, [true false false]);
    S.d = [h h h]; S.dt = P.courant * h / sqrt(3); S.per = [true false false];
    t1 = tic;
    Mo = fd3_mode(S, epsE, 1, lam, [1 ny + 1 1 nz + 1]);
    tm(q) = toc(t1); nm(q) = Mo.neff;
    % WGMODES: cell-centred eps (WGMODES x = scene y, WGMODES y = scene z); west boundary is the symmetry plane
    t1 = tic;
    [~, ~, ne] = wgmodes(lam, 3.0, 1, h, h, E, '000A');
    tw(q) = toc(t1); nw(q) = ne;
end
i5 = find(abs(hs - 0.005) < 1e-12, 1);
r = {};
if ~isempty(i5)
    d5 = abs(nm(i5) - nw(i5)) / nw(i5);
    r(end + 1, :) = {'TE0 n_eff: fd3_mode vs WGMODES (both 5 nm)', d5 <= 2e-3, ...
        sprintf('%.6f vs %.6f, rel. diff %.1e', nm(i5), nw(i5), d5)};
    i20 = find(abs(hs - 0.02) < 1e-12, 1);
    if ~isempty(i20)
        r(end + 1, :) = {'fd3_mode at 20 nm (simulation grid) vs WGMODES at 5 nm', NaN, ...
            sprintf('%.6f vs %.6f, rel. diff %.1e', nm(i20), nw(i5), (nm(i20) - nw(i5)) / nw(i5))};
    end
end
r(end + 1, :) = {'n_eff vs grid step (fd3_mode / WGMODES)', NaN, sprintf('h = %s nm: %s / %s; time [s] %s / %s', ...
    mat2str(hs * 1e3), mat2str(nm, 7), mat2str(nw, 7), mat2str(tm, 2), mat2str(tw, 2))};
end
