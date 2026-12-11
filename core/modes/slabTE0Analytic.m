function [neff, phi] = slabTE0Analytic(lam0, d, nf, ns, nc)
%SLABTE0ANALYTIC  Analytic TE0 mode of an asymmetric three-layer slab waveguide.
%   [NEFF, PHI] = SLABTE0ANALYTIC(LAM0, D, NF, NS, NC) for substrate NS (z < 0), film NF
%   (0 <= z <= D) and cladding NC (z > D). NEFF solves the TE0 dispersion relation by bisection:
%     kappa*d = atan(gs/kappa) + atan(gc/kappa)
%     kappa = k0*sqrt(nf^2 - neff^2), gs = k0*sqrt(neff^2 - ns^2), gc = k0*sqrt(neff^2 - nc^2)
%   PHI is a function handle; PHI(z) is the transverse E-field profile (z from the film bottom).
%
%   See also FD2_SLABMODE.
k0 = 2 * pi / lam0;
lo = max(ns, nc) + 1e-9;
hi = nf - 1e-9;
for it = 1:200
    mid = 0.5 * (lo + hi);
    if slabResid(mid, k0, d, nf, ns, nc) > 0
        lo = mid;
    else
        hi = mid;
    end
end
neff = 0.5 * (lo + hi);
kap = k0 * sqrt(nf^2 - neff^2);
gs = k0 * sqrt(neff^2 - ns^2);
gc = k0 * sqrt(neff^2 - nc^2);
ps = atan(gs / kap);
phi = @(z) (z < 0) .* cos(ps) .* exp(gs * min(z, 0)) ...
         + (z >= 0 & z <= d) .* cos(kap * z - ps) ...
         + (z > d) .* cos(kap * d - ps) .* exp(-gc * max(z - d, 0));
end

function r = slabResid(n, k0, d, nf, ns, nc)
ka = k0 * sqrt(nf^2 - n^2);
r = ka * d - atan(k0 * sqrt(n^2 - ns^2) / ka) - atan(k0 * sqrt(n^2 - nc^2) / ka);
end
