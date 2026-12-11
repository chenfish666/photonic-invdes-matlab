function [eps_r, deps] = epsInterp(xi, eps_si, eps_air)
%EPSINTERP  Linear permittivity interpolation.
%   [EPS_R, DEPS] = EPSINTERP(XI, EPS_SI, EPS_AIR) returns the relative permittivity
%     eps_r = eps_si + xi * (eps_air - eps_si)
%   (xi = 0 silicon, xi = 1 air) and DEPS = d(eps_r)/d(xi), same size as XI.
%
%   See also DAMPINGSIGMA, DESIGNTOMATERIAL.
eps_r = eps_si + xi .* (eps_air - eps_si);
deps = (eps_air - eps_si) * ones(size(xi));
end
