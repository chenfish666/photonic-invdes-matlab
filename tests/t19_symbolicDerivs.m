function res = t19_symbolicDerivs()
%T19_SYMBOLICDERIVS  Hand-written derivatives vs Symbolic Math Toolbox.
%   RES = T19_SYMBOLICDERIVS() differentiates symbolically and compares, over a grid of
%   (xi, beta, eta, alpha), with the derivative outputs of
%     epsInterp       eps(xi) = eps_si + xi (eps_air - eps_si)
%     dampingSigma    sigma(xi) = eps0 omega0 alpha xi (1 - xi)   (conductivity form)
%     tanhProjection  xb = [tanh(b eta) + tanh(b (x - eta))] / [tanh(b eta) + tanh(b (1 - eta))]
%   Tolerance: max relative error 1e-12. Also checks that d Im(eps)/d xi of the complex-eps form
%   eps(xi) - i alpha xi (1 - xi) equals -(d sigma/d xi)/(eps0 omega0). Requires the Symbolic Math
%   Toolbox.
res = {};
if isempty(ver('symbolic')), res = {'Symbolic Math Toolbox not available', 'SKIP', ''}; return, end
P = gcParams();
syms xs bs es as ws real
eps3 = P.eps_si + xs * (P.eps_air - P.eps_si);
sig8 = ws * as * xs * (1 - xs);
thr = (tanh(bs * es) + tanh(bs * (xs - es))) / (tanh(bs * es) + tanh(bs * (1 - es)));
d3 = matlabFunction(diff(eps3, xs), 'Vars', xs);
d8 = matlabFunction(diff(sig8, xs), 'Vars', [xs as ws]);
dt = matlabFunction(diff(thr, xs), 'Vars', [xs bs es]);
xv = linspace(0, 1, 41)';
w0 = 2 * pi / P.lam0;
[~, de] = epsInterp(xv, P.eps_si, P.eps_air);
e3 = max(abs(de - d3(xv) .* ones(size(xv)))) / abs(P.eps_air - P.eps_si);
e8 = 0; et = 0;
for a = [0.1 0.5 1 5]
    [~, ds] = dampingSigma(xv, a, w0, 1);
    ref = d8(xv, a, w0);
    e8 = max(e8, max(abs(ds - ref)) / max(abs(ref)));
end
for b = [8 16 32]
    for eta = P.eta_xi
        [~, dx] = tanhProjection(xv, b, eta);
        ref = dt(xv, b, eta);
        et = max(et, max(abs(dx - ref)) / max(abs(ref)));
    end
end
% Complex-eps form: d Im/d xi = -alpha (1 - 2 xi); conductivity form / (eps0 omega0) = +alpha (1 - 2 xi).
imEpsForm = imag(sym(P.eps_si) + xs * (P.eps_air - P.eps_si) - 1i * as * xs * (1 - xs));
r = simplify(diff(imEpsForm, xs) + diff(sig8, xs) / ws);
res(end+1, :) = {'Symbolic: d(eps)/d(xi) vs epsInterp', e3 < 1e-12, sprintf('max rel. error %.1e', e3)};
res(end+1, :) = {'Symbolic: d(sigma)/d(xi) vs dampingSigma', e8 < 1e-12, sprintf('alpha = 0.1/0.5/1/5, max rel. error %.1e', e8)};
res(end+1, :) = {'Symbolic: tanh projection derivative vs tanhProjection', et < 1e-12, sprintf('beta = 8/16/32 x eta_xi, max rel. error %.1e', et)};
res(end+1, :) = {'Symbolic: d Im(eps_c)/d(xi) = -(d sigma/d xi)/(eps0 omega0) (time-convention sign)', isAlways(r == 0), ...
    sprintf('simplified difference = %s', char(r))};
end
