function M = fd2_slabMode(S, G, omega, epsCol, nGuess)
%FD2_SLABMODE  Slab TE mode of one grid column from the discrete 2D FDFD operator.
%   M = FD2_SLABMODE(S, G, OMEGA, EPSCOL, NGUESS) solves, for a column without x-PML and the
%   ansatz E(i,k) = phi_k * exp(i*beta*x_i), the generalized eigenproblem
%     [Dz.' diag(1/sz_h) Dz - omega^2 diag(sz eps)] phi = -kappa diag(sz) phi,
%     kappa = (2 - 2 cos(beta dx)) / dx^2
%   The result is an exact solution of the discrete equations in a straight waveguide.
%   See docs/theory.md.
%
%   EPSCOL is the real Nz-by-1 permittivity of the column; NGUESS (effective-index guess)
%   selects the eigenvalue. M has .phi (scaled so its peak is real and 1), .beta,
%   .neff = beta/omega, .kappa and .fracSi (fraction of |phi|^2 in the silicon rows S.kSi).
%
%   See also FD2_PORTSOURCE, FD2_MONITOR, SLABTE0ANALYTIC.
Nz = S.Nz; dz = S.dz;
dzm = spdiags([-ones(Nz + 1, 1) ones(Nz + 1, 1)], [-1 0], Nz + 1, Nz) / dz;
K = dzm.' * spdiags(1 ./ G.szH(:), 0, Nz + 1, Nz + 1) * dzm ...
  - omega^2 * spdiags(G.szI(:) .* epsCol(:), 0, Nz, Nz);
Mm = spdiags(G.szI(:), 0, Nz, Nz);
[V, L] = eig(full(K), full(Mm));
kap = -diag(L);
kapGuess = (2 - 2 * cos(omega * nGuess * S.dx)) / S.dx^2;
[~, j] = min(abs(kap - kapGuess));
phi = V(:, j);
[~, im] = max(abs(phi));
phi = phi * conj(phi(im)) / abs(phi(im));
phi = phi / max(abs(phi));
M.phi = phi;
M.kappa = kap(j);
M.beta = (2 / S.dx) * asin(sqrt(M.kappa) * S.dx / 2);
if real(M.beta) < 0, M.beta = -M.beta; end
M.neff = M.beta / omega;
% Fraction of |phi|^2 in the silicon rows S.kSi
fr = sum(abs(phi(S.kSi)).^2) / sum(abs(phi).^2);
M.fracSi = fr;
end
