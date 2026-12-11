function [sI, sH] = fd2_pml(n, nPml, d, omega, m, R0, periodic)
%FD2_PML  Stretch factors of a one-axis stretched-coordinate PML.
%   [SI, SH] = FD2_PML(N, NPML, D, OMEGA, M, R0, PERIODIC) returns s on integer points 1..N
%   (Ey locations) and on half points.
%
%     s(u) = 1 + i * sigma(u) / omega,   sigma(u) = sigma_max * (u / L)^m
%     sigma_max = (m + 1) * ln(1/R0) / (2 * L),   L = nPml * d
%   Time convention exp(-i*omega*t); normal-incidence reflection in a medium of index n_b is
%   R0^(n_b), independent of frequency (c = 1). u is measured outward from the inner PML face
%   (between cells nPml and nPml+1), where s = 1.
%
%   NPML is the PML thickness per side in cells (0 = none), D the step [um], OMEGA in 1/um,
%   M the grading order and R0 the theoretical reflection.
%   SI is N-by-1; SH is (N+1)-by-1 on points j+1/2, j = 0..N. PERIODIC = true returns all ones
%   with N half points (the last wraps to point 1).
%
%   See also FD2_GRID.
if nargin < 7, periodic = false; end
if periodic
    sI = ones(n, 1);
    sH = ones(n, 1);
    return
end
posI = (1:n)';
posH = (0:n)' + 0.5;
sI = sfun(posI);
sH = sfun(posH);

    function s = sfun(pos)
        s = ones(size(pos));
        if nPml <= 0, return; end
        L = nPml * d;
        smax = (m + 1) * log(1 / R0) / (2 * L);
        uL = max(0, (nPml + 0.5) - pos) * d;           % low side
        uR = max(0, pos - (n - nPml + 0.5)) * d;       % high side
        u = max(uL, uR);
        s = 1 + 1i * smax * (u / L).^m / omega;
    end
end
