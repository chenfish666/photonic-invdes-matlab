function [mat, cache] = designToMaterial(xi, P, corner, beta, alpha_a, omega0, eps0, dampField)
%DESIGNTOMATERIAL  Map design variables to per-pixel permittivity and damping conductivity.
%   [MAT, CACHE] = DESIGNTOMATERIAL(XI, P, CORNER, BETA, ALPHA_A, OMEGA0, EPS0) applies
%     xi -> conic filter -> xi_tilde -> tanh projection -> xi_bar -> eps_r (linear interpolation)
%                                                                \-> sigma (artificial damping)
%   [...] = DESIGNTOMATERIAL(..., DAMPFIELD) selects the field fed to the damping term.
%
%   Inputs
%     XI         design variable, N-by-1 vector or Nx-by-Ny array (xi = 0 silicon, xi = 1 air)
%     P          parameter struct from gcParams; uses .R_filter, .pixel, .eta_xi, .eps_si,
%                .eps_air, .damp_field
%     CORNER     robust variant: 1 eroded (less silicon), 2 nominal, 3 dilated (more silicon)
%     BETA       projection steepness
%     ALPHA_A    damping coefficient
%     OMEGA0     center angular frequency
%     EPS0       vacuum permittivity (1 for engines in units with eps0 = 1)
%     DAMPFIELD  'xi_bar' (projected field) or 'xi_tilde' (filtered field, before projection);
%                default P.damp_field. eps_r always uses xi_bar.
%   Outputs
%     MAT.eps_r, MAT.sigma        per-pixel material, same size as XI
%     MAT.xi_tilde, MAT.xi_bar    filtered and projected fields
%     CACHE                       derivatives for MATERIALTODESIGNGRAD
%
%   See also MATERIALTODESIGNGRAD, CONICFILTER, TANHPROJECTION, EPSINTERP, DAMPINGSIGMA.
[xt, op] = conicFilter(xi, P.R_filter, P.pixel);
[xb, dxb] = tanhProjection(xt, beta, P.eta_xi(corner));
[eps_r, deps] = epsInterp(xb, P.eps_si, P.eps_air);
if nargin < 8 || isempty(dampField), dampField = P.damp_field; end
switch dampField
    case 'xi_bar',   [sig, dsig] = dampingSigma(xb, alpha_a, omega0, eps0);
    case 'xi_tilde', [sig, dsig] = dampingSigma(xt, alpha_a, omega0, eps0);
    otherwise, error('dampField must be xi_bar or xi_tilde');
end

mat.xi_tilde = xt;
mat.xi_bar = xb;
mat.eps_r = eps_r;
mat.sigma = sig;

cache.op = op;
cache.dxb = dxb;
cache.deps = deps;
cache.dsig = dsig;
cache.dampField = dampField;
end
