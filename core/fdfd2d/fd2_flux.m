function F = fd2_flux(E, S, omega, dir, c, span)
%FD2_FLUX  Discrete Poynting flux (per unit length in y) through a half-cell plane.
%   F = FD2_FLUX(E, S, OMEGA, DIR, C, SPAN) returns the flux toward +x through the plane between
%   columns C and C+1 (DIR = 'x'), or toward +z between rows C and C+1 (DIR = 'z'), summed over
%   the rows or columns SPAN. The plane and SPAN lie outside the PML.
%
%   With exp(-i*omega*t), Hz = -(i/omega) dEy/dx and Sx = (1/2) Re(Ey conj(Hz)), discretized as
%     Sx(c+1/2) = (1/(2 omega)) Im( conj(E_c) (E_{c+1} - E_c) / dx )
%   For a solution of the FD2_OPERATOR system and any source-free box, the outgoing flux plus
%   (omega/2) sum eps'' |E|^2 dA is zero. See docs/theory.md.
%
%   E is Nx-by-Nz or a vector of length Nx*Nz.
%
%   See also FD2_MONITOR.
E = reshape(E, S.Nx, S.Nz);
if dir == 'x'
    e0 = E(c, span); e1 = E(c + 1, span);
    F = sum(imag(conj(e0) .* (e1 - e0))) / S.dx * S.dz / (2 * omega);
else
    e0 = E(span, c); e1 = E(span, c + 1);
    F = sum(imag(conj(e0) .* (e1 - e0))) / S.dz * S.dx / (2 * omega);
end
end
