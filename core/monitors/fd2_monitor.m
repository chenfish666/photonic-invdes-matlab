function mon = fd2_monitor(S, omega, dir, c, dirSign, span, Em, Hmb)
%FD2_MONITOR  Modal-overlap monitor plane for the 2D TE FDFD solver.
%   MON = FD2_MONITOR(S, OMEGA, DIR, C, DIRSIGN, SPAN, EM, HMB) defines a plane at column C
%   (DIR = 'x') or row C (DIR = 'z') with normal DIRSIGN * DIR. EM, HMB are the target-mode Ey
%   and tangential H (Hb = DIRSIGN*Hz for 'x', -DIRSIGN*Hx for 'z') on the points SPAN.
%   MON has .Em .Hmb .dA .Pm, .cvec (sparse N-by-1) with overlap a = cvec.' * E(:) (cvec is also
%   the adjoint source), and .extract(E) -> [Ey, Hb] for MODEOVERLAP.
%
%   Hb on the Ey plane is the mean of the two adjacent half-cell values; for DIR = 'x'
%     Hz(c) = -(i/omega) (E_{c+1} - E_{c-1}) / (2 dx)
%   For a one-directional discrete mode eta equals its power; for the counter-propagating mode
%   eta is zero. See docs/theory.md.
%
%   See also MODEOVERLAP, FD2_ETA, FDFDGRADTE.
Nx = S.Nx; Nz = S.Nz; N = Nx * Nz;
Em = Em(:); Hmb = Hmb(:); span = span(:);
if dir == 'x'
    dA = S.dz;
    idx0 = sub2ind([Nx Nz], c * ones(size(span)), span);
    idxP = sub2ind([Nx Nz], (c + 1) * ones(size(span)), span);
    idxM = sub2ind([Nx Nz], (c - 1) * ones(size(span)), span);
    g = dirSign * (-1i / omega) / (2 * S.dx);      % Hb = g * (E_{c+1} - E_{c-1})
else
    dA = S.dx;
    idx0 = sub2ind([Nx Nz], span, c * ones(size(span)));
    idxP = sub2ind([Nx Nz], span, (c + 1) * ones(size(span)));
    idxM = sub2ind([Nx Nz], span, (c - 1) * ones(size(span)));
    g = -dirSign * (1i / omega) / (2 * S.dz);
end
mon.Em = Em; mon.Hmb = Hmb; mon.dA = dA;
mon.Pm = 0.5 * real(sum(Em .* conj(Hmb))) * dA;
cv = 0.25 * conj(Hmb) * dA;
ce = 0.25 * conj(Em) * g * dA;
mon.cvec = sparse([idx0; idxP; idxM], 1, [cv; ce; -ce], N, 1);
mon.extract = @(E) deal(E(idx0), g * (E(idxP) - E(idxM)));
end
