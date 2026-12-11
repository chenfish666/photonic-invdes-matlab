function res = t11_fdSlabAiry()
%T11_FDSLABAIRY  1D FDFD slab transmission / reflection / absorption vs analytic Airy.
%   RES = T11_FDSLABAIRY() solves a normally incident plane wave on a 220 nm Si slab in air at
%   1310 nm (x-periodic, Nx = 1) on 20 / 10 / 5 nm grids and checks the convergence order.
%   Lossless: eps = eps_si. Lossy: artificial damping as conductivity, xi = 0.5, alpha = 1:
%     eps_c = epsInterp(0.5) + i sigma/omega,  sigma = dampingSigma(0.5, 1, omega, 1),
%   with analytic index n = sqrt(eps_c) (Im n > 0 is loss for exp(-i omega t)).
%   T = downward flux of E below the slab / Pin; R = upward flux of (E - E0) above the source / Pin;
%   A = 1 - T - R.
res = {};
P = gcParams();
lam = P.lam0; w = 2 * pi / lam;
ds = [0.020 0.010 0.005];
alpha = 1.0; xi = 0.5;
cases = {'lossless', P.eps_si; 'lossy (damping, xi=0.5, alpha=1)', ...
         epsInterp(xi, P.eps_si, P.eps_air) + 1i * dampingSigma(xi, alpha, w, 1) / w};
for q = 1:2
    ec = cases{q, 2};
    [Ta, Ra] = airy(sqrt(ec), P.t_si, w);
    errT = zeros(size(ds)); errR = errT; errA = errT; A = errT;
    for m = 1:numel(ds)
        [T, R] = slab1d(ds(m), ec, P.t_si, w);
        errT(m) = abs(T - Ta); errR(m) = abs(R - Ra);
        A(m) = 1 - T - R; errA(m) = abs(A(m) - (1 - Ta - Ra));
    end
    p = log2(errT(2) / errT(3));
    if q == 1
        ok = errT(3) < 2e-3 && p >= 1.5 && p <= 2.5;
        res(end+1, :) = {'Lossless slab: T vs Airy', ok, ...
            sprintf('T_Airy = %.6f; |dT| @20/10/5 nm = %.2e / %.2e / %.2e; order (10/5 nm) %.2f', Ta, errT, p)}; %#ok<AGROW>
    else
        e = max([errT; errR; errA]);
        ok = all(e(1) < 2e-2) && e(3) < 2e-3 && all(A > 0);
        res(end+1, :) = {'Lossy slab (damping as sigma): T, R, A vs Airy, A > 0', ok, ...
            sprintf('Airy T %.6f R %.6f A %.6f;max|d| @20/10/5 nm = %.2e / %.2e / %.2e;A(5 nm) = %.6f', ...
            Ta, Ra, 1 - Ta - Ra, e, A(3))}; %#ok<AGROW>
    end
end
end

function [T, R] = slab1d(d, ec, t, w)
S = fd2_scene1d(d, t, 1.5, 1.5);
G = fd2_grid(S, w, true);
eps = ones(1, S.Nz); eps(S.kSlab) = ec;
J = zeros(1, S.Nz); J(S.kSrc) = 1;
b = 1i * w * kron(G.szI(:), G.sxI(:)) .* J(:);
E = fd2_solve(fd2_operator(G, eps, w), b);
E0 = fd2_solve(fd2_operator(G, ones(1, S.Nz), w), b);
Pin = -fd2_flux(E0, S, w, 'z', S.kSrc - 1, 1);
T = -fd2_flux(E, S, w, 'z', S.kBelow, 1) / Pin;
R = fd2_flux(E - E0, S, w, 'z', S.kAbove, 1) / Pin;
end

function [T, R] = airy(n, d, k0)
r12 = (1 - n) / (1 + n); t12 = 2 / (1 + n);
r23 = (n - 1) / (n + 1); t23 = 2 * n / (n + 1);
ph = exp(1i * k0 * n * d);
den = 1 + r12 * r23 * ph^2;
T = abs(t12 * t23 * ph / den)^2;
R = abs((r12 + r23 * ph^2) / den)^2;
end
