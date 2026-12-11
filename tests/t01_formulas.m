function res = t01_formulas()
%T01_FORMULAS  Unit checks of the grating-coupler example's design-to-material chain.
%   RES = T01_FORMULAS() returns rows {label, passed, details}; rows with NaN in the second column
%   are INFO (numbers only, not checks).
res = {};
P = gcParams();

% 1. Linear eps interpolation at xi = 0.5
e_lin = epsInterp(0.5, P.eps_si, P.eps_air);
res(end+1, :) = {'epsInterp: eps at xi=0.5 (linear interpolation)', ...
    abs(e_lin - 6.6355) < 1e-3, ...
    sprintf('eps = %.4f', e_lin)};

% 2. Polarity
res(end+1, :) = {'epsInterp: xi=0 is Si, xi=1 is air', ...
    epsInterp(0, P.eps_si, P.eps_air) == P.eps_si && epsInterp(1, P.eps_si, P.eps_air) == P.eps_air, ...
    sprintf('eps(0) = %.4f, eps(1) = %.4f', epsInterp(0, P.eps_si, P.eps_air), epsInterp(1, P.eps_si, P.eps_air))};

% 3. Conic filter preserves a constant field, including at the boundary
x = 0.37 * ones(40, 30);
xt = conicFilter(x, P.R_filter, P.pixel);
res(end+1, :) = {'conicFilter: constant field unchanged (incl. boundary)', max(abs(xt(:) - 0.37)) < 1e-12, ...
    sprintf('max deviation %.1e', max(abs(xt(:) - 0.37)))};

% 4. Conic filter adjoint (inner-product test), 1D and 2D
rng(7);
x2 = rand(40, 30); g2 = rand(40, 30);
[y2, op2] = conicFilter(x2, P.R_filter, P.pixel);
d2 = abs(sum(sum(y2 .* g2)) - sum(sum(x2 .* op2.adj(g2)))) / abs(sum(sum(y2 .* g2)));
x1 = rand(60, 1); g1 = rand(60, 1);
[y1, op1] = conicFilter(x1, P.R_filter, P.pixel);
d1 = abs(sum(y1 .* g1) - sum(x1 .* op1.adj(g1))) / abs(sum(y1 .* g1));
res(end+1, :) = {'conicFilter: adjoint (inner-product test)', d1 < 1e-12 && d2 < 1e-12, ...
    sprintf('1D %.1e, 2D %.1e', d1, d2)};

% 5. Robust variants: eroded has the least Si, dilated the most
beta = 16; alpha = 1; w0 = 2 * pi / P.lam0;
xi = rand(50, 50);
si = zeros(1, 3);
for c = 1:3
    m = designToMaterial(xi, P, c, beta, alpha, w0, 1);
    si(c) = mean(1 - m.xi_bar(:));            % Si fraction
end
res(end+1, :) = {'Robust variants: Si fraction eroded < nominal < dilated', si(1) < si(2) && si(2) < si(3), ...
    sprintf('%.3f < %.3f < %.3f', si(1), si(2), si(3))};

% 6. Chain gradient vs finite difference
xi = 0.2 + 0.6 * rand(24, 20);
ge = randn(24, 20); gs = randn(24, 20);
[m0, cache] = designToMaterial(xi, P, 2, beta, alpha, w0, 1);
g = materialToDesignGrad(ge, gs, cache);
v = randn(24, 20); h = 1e-6;
mp = designToMaterial(xi + h * v, P, 2, beta, alpha, w0, 1);
mm = designToMaterial(xi - h * v, P, 2, beta, alpha, w0, 1);
fd = (sum(sum(ge .* (mp.eps_r - mm.eps_r))) + sum(sum(gs .* (mp.sigma - mm.sigma)))) / (2 * h);
ad = sum(sum(g .* v));
res(end+1, :) = {'Chain (filter -> projection -> eps, sigma) gradient vs FD', abs(fd - ad) / abs(fd) < 1e-7, ...
    sprintf('relative difference %.1e', abs(fd - ad) / abs(fd))};


% 7. Nearest Bragg order at theta = 0, period 0.575 um
[neff, ~] = slabTE0Analytic(P.lam0, P.t_si, P.n_si, P.n_sio2, P.n_air);
tb = braggOrders(P.lam0, 0, neff, 0.575, -3:3);
[~, ib] = min(abs(tb(:, 2)));
res(end+1, :) = {'braggOrders: nearest order at theta=0, period 0.575 um', NaN, ...
    sprintf('m = %d, residual/k0 = %.3f', tb(ib, 1), tb(ib, 2))};
end
