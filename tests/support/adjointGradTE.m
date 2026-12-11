function [g_eps, g_sig, da_deps, da_dsig] = adjointGradTE(a, Pm, Ef, Ea, sHat, omega, dt)
%ADJOINTGRADTE  Adjoint gradient for the 2D TE FDTD reference engine (fdtd2dTE).
%   [G_EPS, G_SIG, DA_DEPS, DA_DSIG] = ADJOINTGRADTE(A, PM, EF, EA, SHAT, OMEGA, DT) returns,
%   per design cell, the derivatives of the overlap A and of F = |A|^2 / PM with respect to
%   eps and sigma (engine units).
%
%   Inputs
%     A      overlap a = sum_j cE_j Ey_j + sum_j cH_j Hz_j on the monitor plane
%     PM     normalization in F = |A|^2 / PM
%     EF     forward frequency-domain Ey on the design cells
%     EA     adjoint Ey on the design cells; the adjoint run uses sources
%            Jy = -cE * s(t) and Mz = cH * s(t) on the monitor plane
%     SHAT   discrete spectrum of the adjoint source time function (fdtd2dTE .sInt)
%
%   Formulas (exact for the discrete-time update):
%     da/d(eps_i)   =  (i * Omega / sHat) * Ea_i * Ef_i
%     da/d(sigma_i) = -(C / sHat) * Ea_i * Ef_i
%     dF/dp         = 2 * Re[conj(a) / Pm * da/dp]
%     Omega = (2/dt) * sin(omega*dt/2),  C = cos(omega*dt/2)
%   See docs/theory.md.
Om = (2 / dt) * sin(omega * dt / 2);
C = cos(omega * dt / 2);
prod = Ea .* Ef;
da_deps = (1i * Om / sHat) * prod;
da_dsig = -(C / sHat) * prod;
g_eps = 2 * real(conj(a) / Pm * da_deps);
g_sig = 2 * real(conj(a) / Pm * da_dsig);
end
