function [gEps, gSig] = fdfdGradTE(a, Ef, Lam, omega, Pm, Pin)
%FDFDGRADTE  Adjoint gradient of the coupling efficiency for the 2D FDFD direct solve.
%   [GEPS, GSIG] = FDFDGRADTE(A, EF, LAM, OMEGA, PM, PIN) returns dCE/d(eps') and dCE/d(sigma)
%   per design cell (sigma in units eps0 = 1, c = 1) for CE = |a|^2 / (Pm * Pin), a = c.' * E.
%   EF and LAM are the forward field and the adjoint field Lam = A^-1 c (c = cvec of
%   FD2_MONITOR) on the design cells. A system diagonal of -omega^2 * (eps' + i*sigma/omega)
%   gives da/d(eps'_j) = omega^2 * Lam_j * E_j and da/d(sigma_j) = i*omega * Lam_j * E_j.
%   See docs/theory.md.
%
%   See also FD2_MONITOR, FD2_SOLVE.
pr = Lam .* Ef;
gEps = 2 * real(conj(a) * (omega^2) * pr) / (Pm * Pin);
gSig = 2 * real(conj(a) * (1i * omega) * pr) / (Pm * Pin);
end
