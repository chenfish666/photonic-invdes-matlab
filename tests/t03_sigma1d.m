function res = t03_sigma1d()
%T03_SIGMA1D  Time-domain conductivity form of the artificial damping vs analytic Airy.
%   RES = T03_SIGMA1D() runs a self-contained 1D FDTD of a 0.22 um slab with eps' = epsInterp(0.5)
%   and eps'' = alpha_a * 0.25, implemented as sigma = omega0 * eps'' (units eps0 = 1), and
%   compares T, R and the absorbed fraction with the complex-index Airy formulas.
res = {};
P = gcParams();
lam0 = P.lam0; w0 = 2 * pi / lam0;
alpha = 1.0; xi = 0.5; d = P.t_si;
ep = epsInterp(xi, P.eps_si, P.eps_air);
epp = alpha * xi * (1 - xi);
sig = dampingSigma(xi, alpha, w0, 1);

dz = 0.0025; dt = dz;                       % 1D, Courant = 1
N = 4000; nSteps = 32000;                 % total time 80
kSrc = 400; kR = 1200; kT = 3200;
k1 = 2000; nd = round(d / dz); k2 = k1 + nd;
tau = 6; t0 = 30;
sfun = @(t) exp(-((t - t0) / tau).^2) .* sin(w0 * (t - t0));

T = zeros(1, 2); Rf = zeros(1, 2);
for pass = 1:2
    eps_r = ones(N, 1); sg = zeros(N, 1);
    if pass == 2
        eps_r(k1 + 1:k2 - 1) = ep; sg(k1 + 1:k2 - 1) = sig;
        % interface nodes take the mean of both sides
        eps_r([k1 k2]) = (1 + ep) / 2; sg([k1 k2]) = sig / 2;
    end
    ca = (eps_r / dt - sg / 2) ./ (eps_r / dt + sg / 2);
    cb = 1 ./ (eps_r / dt + sg / 2);
    E = zeros(N, 1); H = zeros(N - 1, 1);
    FT = 0; FR = 0;
    for n = 0:nSteps - 1
        ph = exp(1i * w0 * n * dt);
        FT = FT + E(kT) * ph; FR = FR + E(kR) * ph;
        H = H + dt * (E(2:end) - E(1:end-1)) / dz;
        Eold2 = E(2); EoldN1 = E(N - 1);
        E(2:N-1) = ca(2:N-1) .* E(2:N-1) + cb(2:N-1) .* (H(2:end) - H(1:end-1)) / dz;
        E(kSrc) = E(kSrc) - cb(kSrc) * sfun((n + 0.5) * dt);
        E(1) = Eold2; E(N) = EoldN1;         % exact absorbing boundary for Courant = 1
    end
    T(pass) = FT; Rf(pass) = FR;
end
Tnum = abs(T(2) / T(1))^2;
Rnum = abs((Rf(2) - Rf(1)) / T(1))^2;

n = sqrt(ep + 1i * epp);                    % loss is +i for exp(-i omega t)
r12 = (1 - n) / (1 + n); del = n * w0 * d;
t = (1 - r12^2) * exp(1i * del) / (1 - r12^2 * exp(2i * del));
r = r12 * (1 - exp(2i * del)) / (1 - r12^2 * exp(2i * del));
Tan = abs(t)^2; Ran = abs(r)^2;

res(end+1, :) = {'Damping (sigma): simulated T vs analytic', abs(Tnum - Tan) < 5e-3, ...
    sprintf('simulated %.4f, analytic %.4f', Tnum, Tan)};
res(end+1, :) = {'Damping (sigma): simulated R vs analytic', abs(Rnum - Ran) < 5e-3, ...
    sprintf('simulated %.4f, analytic %.4f', Rnum, Ran)};
res(end+1, :) = {'Damping (sigma): absorbed fraction 1 - T - R', abs((1 - Tnum - Rnum) - (1 - Tan - Ran)) < 5e-3, ...
    sprintf('simulated %.4f, analytic %.4f', 1 - Tnum - Rnum, 1 - Tan - Ran)};
end
