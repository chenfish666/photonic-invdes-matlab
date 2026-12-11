function C = fd2_context(S, lam)
%FD2_CONTEXT  Design-independent 2D data for one wavelength.
%   C = FD2_CONTEXT(S, LAM) builds the grid, mode, source, monitors and vacuum solve for scene S
%   at wavelength LAM. Results are cached per (scene, wavelength).
%
%   C.omega, C.G   angular frequency and grid (fd2_grid, PML stretch factors at omega)
%   C.M            discrete slab TE0 mode (fd2_slabMode, solved on the monitor column)
%   C.bFib         fiber source right-hand side b = i*omega*W*J
%   C.monWg        modal-overlap plane x = fd2_x_mon (-x mode)
%   C.monRef       reflection-into-waveguide plane x = fd2_x_wgref (-x mode)
%   C.monG         reflection-into-fiber plane fd2_z_refl above the silicon top (+z Gaussian mode)
%   C.E0           vacuum reference solve (all air, same source, grid and PML)
%   C.Pin          incident power: downward E0 flux just below the source, integrated over the
%                  flux box (cutL..cutR); denominator of CE (norm_by_Pin)
%   C.resE0        residual of the vacuum solve
persistent cache
if isempty(cache), cache = containers.Map(); end
key = sprintf('%s_lam%.6f_mon%d', S.key, lam, S.iMon);
if isKey(cache, key)
    C = cache(key);
    return
end
P = S.P;
C.lam = lam;
C.omega = 2 * pi / lam;
w = C.omega;
C.G = fd2_grid(S, w);

% Waveguide mode from the background material of the monitor column (straight waveguide)
[nA, ~] = slabTE0Analytic(lam, P.t_si, P.n_si, P.n_sio2, P.n_air);
C.nSlabAnalytic = nA;
C.M = fd2_slabMode(S, C.G, w, S.eps_bg(S.iMon, :).', nA);
sb = sin(C.M.beta * S.dx) / (w * S.dx);
span = S.inZ;
C.monWg = fd2_monitor(S, w, 'x', S.iMon, -1, span, C.M.phi(span), sb * C.M.phi(span));
C.monRef = fd2_monitor(S, w, 'x', S.iRef, -1, span, C.M.phi(span), sb * C.M.phi(span));
C.Pmode = C.monWg.Pm;        % power injected by the waveguide port (same phi, beta)

% Fiber source
W = kron(C.G.szI(:), C.G.sxI(:));
J = zeros(S.Nx, S.Nz); J(:, S.kSrc) = S.Jfib;
C.J = J(:);
C.bFib = 1i * w * W .* C.J;
kd = acos(1 - (w * S.dz)^2 / 2) / S.dz;              % discrete wavenumber, normal incidence in air
gH = sin(kd * S.dz) / (w * S.dz);
cols = S.inX;
C.monG = fd2_monitor(S, w, 'z', S.kRef, +1, cols, S.Jfib(cols), gH * S.Jfib(cols));

% Vacuum reference
A0 = fd2_operator(C.G, ones(S.Nx, S.Nz), w);
[C.E0, C.resE0] = fd2_solve(A0, C.bFib);
C.boxCols = (S.cutL + 1:S.cutR)';
C.Pin = -fd2_flux(C.E0, S, w, 'z', S.kSrc - 1, C.boxCols);
cache(key) = C;
end
