function G = fd2_grid(S, omega, periodicX)
%FD2_GRID  Grid struct for FD2_OPERATOR, including the frequency-dependent PML stretch factors.
%   G = FD2_GRID(S, OMEGA, PERIODICX) uses S.Nx .Nz .dx .dz .nP and the PML parameters in S.P.
%   PERIODICX = true makes x periodic without PML.
if nargin < 3, periodicX = false; end
P = S.P;
G.Nx = S.Nx; G.Nz = S.Nz; G.dx = S.dx; G.dz = S.dz; G.periodicX = periodicX;
nPx = S.nP; if periodicX, nPx = 0; end
[G.sxI, G.sxH] = fd2_pml(S.Nx, nPx, S.dx, omega, P.fd2_pml_m, P.fd2_pml_R0, periodicX);
[G.szI, G.szH] = fd2_pml(S.Nz, S.nP, S.dz, omega, P.fd2_pml_m, P.fd2_pml_R0, false);
end
