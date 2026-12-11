function Mo = fd3_mode(S, epsE, p, lam, win)
%FD3_MODE  Discrete vector mode of a waveguide cross-section propagating along +x.
%   MO = FD3_MODE(S, EPSE, P, LAM) solves the same discrete Yee operator as the simulator on
%   x node plane P (in a straight waveguide) at wavelength LAM. EPSE = {ex, ey, ez} are the edge
%   permittivity arrays (fd3_cellToEdge).
%   MO = FD3_MODE(S, EPSE, P, LAM, WIN) uses window WIN = [j0 j1 k0 k1] (default [S.modeY S.modeZ]).
%
%   Outputs on the window, ordered like an x-normal fd3_planeMon plane (b = y, c = z):
%     MO.Ey (nyh x nz), MO.Ez (ny x nzh), MO.Hy (as Ez), MO.Hz (as Ey); max|Ey| = 1 and positive
%       there; H phase referenced to its own half-cell x position
%     MO.K, .beta, .neff = beta/omega, .Omega, .cosb = cos(beta*dx/2)
%     MO.mon(2) / MO.mon(1)  +x / -x mode for fd3_planeMon 'overlap'/'coef', H times +/-cosb
%     MO.sel  wide output waveguide only: candidate modes and the chosen index
%
%   Fields ~ exp(i*beta*x - i*omega*t). With K = (2/dx)*sin(beta*dx/2) and
%   Omega = (2/dt)*sin(omega*dt/2), eliminating Ex, Hx gives P*Q*e = K^2*e, e = [Ey; Ez].
%   See docs/theory.md. The window edge is PEC (also the half-domain symmetry plane at y = 0);
%   on a y-periodic thin slice (one node in y) the y differences are zero.
%   Picks the largest K^2; for a wide multimode output waveguide (S.g.wg_width >= S.g.W), the
%   largest-K^2 mode with a nodeless y profile and Ey dominant (TE0).
%
%   See also FD3_PLANEMON, FD3_CELLTOEDGE.
if nargin < 5 || isempty(win), win = [S.modeY S.modeZ]; end
j0 = win(1); j1 = win(2); k0 = win(3); k1 = win(4);
w = 2 * pi / lam;
Om = (2 / S.dt) * sin(w * S.dt / 2);
dx = S.d(1); dy = S.d(2); dz = S.d(3);
perY = S.per(2);
% 1D differences: interior nodes (Dirichlet ends removed) -> half cells
[Dyp, nyn, nyh, jn, jh] = diff1(j0, j1, dy, perY);
[Dzp, nzn, nzh, kn, kh] = diff1(k0, k1, dz, false);
Dym = -Dyp'; Dzm = -Dzp';
I = @(n) speye(n);
ex = sl(epsE{1}, p, jn, kn); ey = sl(epsE{2}, p, jh, kn); ez = sl(epsE{3}, p, jn, kh);
iEx = spdiags(1 ./ ex(:), 0, nyn * nzn, nyn * nzn);
Dyp_zn = kron(I(nzn), Dyp); Dym_zn = kron(I(nzn), Dym);
Dzp_yn = kron(Dzp, I(nyn)); Dzm_yn = kron(Dzm, I(nyn));
Dyp_zh = kron(I(nzh), Dyp); Dym_zh = kron(I(nzh), Dym);
Dzp_yh = kron(Dzp, I(nyh)); Dzm_yh = kron(Dzm, I(nyh));
nE1 = nyh * nzn; nE2 = nyn * nzh;          % unknowns in Ey (= Hz) and Ez (= Hy)
P = [-(1/Om) * Dyp_zn * iEx * Dzm_yn,           Om * I(nE1) + (1/Om) * Dyp_zn * iEx * Dym_zn; ...
     -(1/Om) * Dzp_yn * iEx * Dzm_yn - Om * I(nE2),  (1/Om) * Dzp_yn * iEx * Dym_zn];
Q = [(1/Om) * Dym_zh * Dzp_yh,                    -Om * spdiags(ez(:), 0, nE2, nE2) - (1/Om) * Dym_zh * Dyp_zh; ...
     Om * spdiags(ey(:), 0, nE1, nE1) + (1/Om) * Dzm_yh * Dzp_yh,  -(1/Om) * Dzm_yh * Dyp_zh];
A = P * Q;
nmax = sqrt(max([ex(:); ey(:); ez(:)]));
opts.tol = 1e-13; opts.maxit = 3000;
wideOut = ~perY && isfield(S, 'g') && isfield(S.g, 'wg_width') && isfield(S.g, 'W') && S.g.wg_width >= S.g.W - 1e-9;
if ~wideOut
    [V, L] = eigs(A, 1, (Om * nmax)^2, opts);
    K2 = real(L);
else
    % TE0 among the 8 largest K^2
    nev = min(8, size(A, 1) - 2);
    [Vc, Lc] = eigs(A, nev, (Om * nmax)^2, opts);
    kc = real(diag(Lc));
    [kc, oc] = sort(kc, 'descend'); Vc = Vc(:, oc);
    nE1c = nyh * nzn;
    cand = struct('neff', cell(nev, 1), 'nodesY', [], 'EyFrac', []);
    pick = 0;
    for q = 1:nev
        eq = real(Vc(:, q));
        Eyq = reshape(eq(1:nE1c), nyh, nzn);
        prof = sum(Eyq, 2);                                    % y profile of Ey summed over z
        big = abs(prof) > 1e-3 * max(abs(prof));
        sg = sign(prof(big));
        cand(q).nodesY = sum(sg(1:end - 1) .* sg(2:end) < 0);    % node count (sign changes)
        cand(q).EyFrac = sum(eq(1:nE1c).^2) / sum(eq.^2);        % Ey share of |e|^2
        Kq = sqrt(max(kc(q), 0));
        cand(q).neff = (2 / dx) * asin(min(Kq * dx / 2, 1)) / w;
        if pick == 0 && cand(q).nodesY == 0 && cand(q).EyFrac > 0.5, pick = q; end
    end
    assert(pick > 0, 'fd3_mode: no nodeless Ey-dominant TE0 among the first %d modes', nev);
    V = Vc(:, pick); K2 = kc(pick);
    selInfo = struct('cand', cand, 'pick', pick);
end
assert(K2 > 0, 'fd3_mode: no propagating mode found');
K = sqrt(K2);
e = real(V(:, 1));
h = (Q * e) / K;
Ey = reshape(e(1:nE1), nyh, nzn); Ez = reshape(e(nE1 + 1:end), nyn, nzh);
Hy = reshape(h(1:nE2), nyn, nzh); Hz = reshape(h(nE2 + 1:end), nyh, nzn);
% Normalise: max|Ey| = 1, positive there
[~, im] = max(abs(Ey(:))); sc = 1 / Ey(im);
Ey = Ey * sc; Ez = Ez * sc; Hy = Hy * sc; Hz = Hz * sc;
% Restore the zero boundary entries; (b = y, c = z) order as in fd3_planeMon
Mo.Ey = padZ(Ey, perY, true, false);  Mo.Hz = padZ(Hz, perY, true, false);
Mo.Ez = padZ(Ez, perY, false, true);  Mo.Hy = padZ(Hy, perY, false, true);
Mo.K = K; Mo.beta = (2 / dx) * asin(K * dx / 2); Mo.omega = w; Mo.Omega = Om;
Mo.neff = Mo.beta / w; Mo.lam = lam; Mo.win = win; Mo.p = p;
Mo.cosb = cos(Mo.beta * dx / 2);
if wideOut, Mo.sel = selInfo; end
for s = [1 -1]
    m.Eb = Mo.Ey(:); m.Ec = Mo.Ez(:);
    m.Hc = s * Mo.cosb * Mo.Hz(:); m.Hb = s * Mo.cosb * Mo.Hy(:);
    Mo.mon((s + 3) / 2) = m;            % Mo.mon(1): -x, Mo.mon(2): +x
end
Mo.ex = ex; Mo.ey = ey; Mo.ez = ez;
end

function [Dp, nn, nh, jn, jh] = diff1(j0, j1, d, per)
% Window of nodes j0..j1. Non-periodic: node unknowns j0+1..j1-1 (Dirichlet ends), half cells
% j0..j1-1 (at j+1/2). Periodic (thin slice, one node): one node, one half cell, zero difference.
if per
    assert(j0 == j1, 'fd3_mode: window on a periodic axis is not exactly 1 node');
    Dp = sparse(1, 1, 0); nn = 1; nh = 1; jn = j0; jh = j0;
    return
end
M = j1 - j0;
nn = M - 1; nh = M;
jn = (j0 + 1:j1 - 1)'; jh = (j0:j1 - 1)';
r = [(1:M - 1)'; (2:M)'];
c = [(1:M - 1)'; (1:M - 1)'];
v = [ones(M - 1, 1); -ones(M - 1, 1)] / d;
Dp = sparse(r, c, v, nh, nn);
end

function v = sl(E, p, j, k)
v = double(squeeze(E(p, j, k)));
v = reshape(v, numel(j), numel(k));
end

function X = padZ(Y, perY, yHalf, zHalf)
% Pad interior arrays to the full window with zeros at both node-direction ends
if ~yHalf && ~perY, Y = [zeros(1, size(Y, 2)); Y; zeros(1, size(Y, 2))]; end
if ~zHalf, Y = [zeros(size(Y, 1), 1), Y, zeros(size(Y, 1), 1)]; end
X = Y;
end
