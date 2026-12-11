function [A, W] = fd2_operator(G, epsc, omega)
%FD2_OPERATOR  Sparse 2D TE (Ey, xz cross-section) FDFD matrix with SC-PML; complex symmetric.
%   [A, W] = FD2_OPERATOR(G, EPSC, OMEGA) returns A with A*Ey = i*omega*W.*Jy.
%
%   Inputs
%     G      grid from fd2_grid: .Nx .Nz .dx .dz .sxI .sxH .szI .szH .periodicX
%     EPSC   Nx-by-Nz complex relative permittivity at the Ey points
%     OMEGA  angular frequency, 2*pi/lambda in 1/um
%   Outputs
%     A      (Nx*Nz)-by-(Nx*Nz) sparse, A = A.'; vectorisation x fastest (E(:) of Nx x Nz)
%     W      sx*sz at the Ey points (1 outside the PML)
%
%   Time convention exp(-i*omega*t); units um, c = eps0 = mu0 = 1, mu = 1. Loss means
%   Im(eps) > 0; eps_c = eps_r + i*sigma/omega.
%   Symmetrised SC-PML form (Shin & Fan, J. Comput. Phys. 231, 3406 (2012)):
%     A = Dx.'*diag(sz/sx_h)*Dx + Dz.'*diag(sx/sz_h)*Dz - omega^2*diag(sx*sz*eps_c)
%   Dx maps Ey to (i+1/2, k) (Hz points), Dz maps Ey to (i, k+1/2) (Hx points).
%   Hx = (i/omega)*dEy/dz, Hz = -(i/omega)*dEy/dx. See docs/theory.md.
%
%   See also FD2_GRID, FD2_SOLVE.
Nx = G.Nx; Nz = G.Nz; N = Nx * Nz;
dxm = diffMat(Nx, G.dx, G.periodicX);
dzm = diffMat(Nz, G.dz, false);
Dx = kron(speye(Nz), dxm);
Dz = kron(dzm, speye(Nx));
wx = kron(G.szI(:), 1 ./ G.sxH(:));          % at (i+1/2, k)
wz = kron(1 ./ G.szH(:), G.sxI(:));          % at (i, k+1/2)
W = kron(G.szI(:), G.sxI(:));
A = Dx.' * spdiags(wx, 0, numel(wx), numel(wx)) * Dx ...
  + Dz.' * spdiags(wz, 0, numel(wz), numel(wz)) * Dz ...
  - omega^2 * spdiags(W .* epsc(:), 0, N, N);
end

function D = diffMat(n, d, periodic)
% Forward difference. Dirichlet: (n+1) x n, Ey = 0 outside the grid; periodic: n x n, wrapped.
if periodic
    if n == 1
        D = sparse(1, 1, 0);
    else
        D = spdiags([-ones(n, 1) ones(n, 1)], [0 1], n, n);
        D(n, 1) = 1;
        D = D / d;
    end
else
    % row r at half cell r-1/2: (E_r - E_{r-1})/d
    D = spdiags([-ones(n + 1, 1) ones(n + 1, 1)], [-1 0], n + 1, n) / d;
end
end
