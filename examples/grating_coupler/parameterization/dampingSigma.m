function [sig, dsig] = dampingSigma(xi, alpha_a, omega0, eps0)
%DAMPINGSIGMA  Artificial damping of gray pixels as a conductivity.
%   [SIG, DSIG] = DAMPINGSIGMA(XI, ALPHA_A, OMEGA0, EPS0) returns
%     sigma = eps0 * omega0 * alpha_a * xi .* (1 - xi),   DSIG = d(sigma)/d(xi),
%   the time-domain equivalent at OMEGA0 of the imaginary permittivity eps'' = alpha_a*xi*(1 - xi)
%   (maximum 0.25*alpha_a at xi = 0.5).
%
%   XI       field in [0, 1]
%   ALPHA_A  damping coefficient
%   OMEGA0   center angular frequency
%   EPS0     vacuum permittivity (8.854e-12 in SI; 1 for engines in units with eps0 = 1)
%
%   See also EPSINTERP, DESIGNTOMATERIAL.
sig = eps0 * omega0 * alpha_a .* xi .* (1 - xi);
dsig = eps0 * omega0 * alpha_a .* (1 - 2 * xi);
end
