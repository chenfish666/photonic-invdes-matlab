function tbl = braggOrders(lam0, theta_deg, neff, period, orders)
%BRAGGORDERS  Grating phase-matching (Bragg) diagnostic for a uniform grating.
%   TBL = BRAGGORDERS(LAM0, THETA_DEG, NEFF, PERIOD) tabulates diffraction orders -3:3.
%   TBL = BRAGGORDERS(LAM0, THETA_DEG, NEFF, PERIOD, ORDERS) uses the given orders.
%
%   Phase matching: k0*sin(theta) + m*G = beta, with k0 = 2*pi/lam0, G = 2*pi/period,
%   beta = k0*neff. Each row of TBL is
%     [m, (k0*sin(theta) + m*G - beta)/k0, |k0*sin(theta) + m*G - beta| <= k0]
%   (order, normalised mismatch, radiative-order flag). LAM0 and PERIOD in the same unit.
if nargin < 5, orders = -3:3; end
k0 = 2*pi / lam0;
G = 2*pi / period;
beta = k0 * neff;
kx = k0 * sind(theta_deg) + orders(:) * G;
tbl = [orders(:), (kx - beta) / k0, abs(kx - beta) <= k0];
end
