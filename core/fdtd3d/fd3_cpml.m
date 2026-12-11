function pml = fd3_cpml(N, d, dt, npml, w0, m, kappaMax, alphaFrac)
%FD3_CPML  CPML coefficient profiles on the three axes (Roden and Gedney 2000).
%   PML = FD3_CPML(N, D, DT, NPML, W0, M, KAPPAMAX, ALPHAFRAC)
%     N          1x3 number of nodes
%     D          1x3 grid step
%     DT         time step
%     NPML       1x6 CPML cells per side [xLo xHi yLo yHi zLo zHi] (0 = no absorber)
%     W0         center angular frequency (alpha maximum = ALPHAFRAC * W0)
%     M          conductivity grading exponent
%     KAPPAMAX   kappa maximum
%   PML(a) has .bE .cE .kE on integer points (E update) and .bH .cH .kH on half points
%   (H update), plus .npLo .npHi; kE and kH hold 1/kappa.
%   sigma maximum = 0.8 (m + 1) / d(a).
for a = 1:3
    n = N(a); lo = npml(2 * a - 1); hi = npml(2 * a);
    sigmaMax = 0.8 * (m + 1) / d(a);
    for w = 'EH'
        p = (1:n)' + (w == 'H') * 0.5;
        dd = zeros(n, 1);
        if lo > 0, dd = max(dd, (lo + 1 - p) / lo); end
        if hi > 0, dd = max(dd, (p - (n - hi)) / hi); end
        dd = min(max(dd, 0), 1);
        sig = sigmaMax * dd.^m;
        kap = 1 + (kappaMax - 1) * dd.^m;
        alp = alphaFrac * w0 * (1 - dd) .* (dd > 0);
        bb = exp(-(sig ./ kap + alp) * dt);
        cc = zeros(n, 1); nz = sig > 0;
        cc(nz) = sig(nz) ./ (sig(nz) .* kap(nz) + kap(nz).^2 .* alp(nz)) .* (bb(nz) - 1);
        pml(a).(['b' w]) = bb; pml(a).(['c' w]) = cc; pml(a).(['k' w]) = 1 ./ kap; %#ok<AGROW>
    end
    pml(a).npLo = lo; pml(a).npHi = hi; %#ok<AGROW>
end
end
