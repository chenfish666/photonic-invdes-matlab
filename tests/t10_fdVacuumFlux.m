function res = t10_fdVacuumFlux()
%T10_FDVACUUMFLUX  Discrete Poynting identity in an all-air 2D FDFD box.
%   RES = T10_FDVACUUMFLUX() uses the full-size scene with the fiber source and checks that, for a
%   box outside the PML,
%     outgoing flux + (omega/2) sum eps'' |E|^2 dA = -(1/2) Re sum conj(E) J dA,
%   which holds exactly for fd2_operator with fd2_flux (see docs/theory.md).
res = {};
S = fd2_scene();
C = fd2_context(S, S.lam0);
w = C.omega;
E0 = C.E0;
J = reshape(C.J, S.Nx, S.Nz);
Eg = reshape(E0, S.Nx, S.Nz);
Psrc = -0.5 * real(sum(sum(conj(Eg) .* J))) * S.dx * S.dz;
cols = S.inX;
rows = (S.kSrc - 5:S.kSrc + 5)';
cL = cols(1) - 1; cR = cols(end);
out = -fd2_flux(E0, S, w, 'x', cL, rows) + fd2_flux(E0, S, w, 'x', cR, rows) ...
      - fd2_flux(E0, S, w, 'z', rows(1) - 1, cols) + fd2_flux(E0, S, w, 'z', rows(end), cols);
rel = abs(Psrc - out) / abs(Psrc);
res(end+1, :) = {'Vacuum: source work vs flux out of a box around the source', rel < 1e-9, ...
    sprintf('source %.10e, out %.10e, rel. error %.1e (residual %.1e)', Psrc, out, rel, C.resE0)};
% INFO: downward flux vs depth across the non-PML width.
kk = S.kSrc - [1 50 200];
fl = arrayfun(@(k) -fd2_flux(E0, S, w, 'z', k, cols), kk);
up = fd2_flux(E0, S, w, 'z', S.kSrc, cols);
res(end+1, :) = {'Vacuum: downward flux 0.02 / 1.0 / 4.0 um below source (full non-PML width)', NaN, ...
    sprintf('%.8e / %.8e / %.8e; upward %.8e', fl(1), fl(2), fl(3), up)};
end
