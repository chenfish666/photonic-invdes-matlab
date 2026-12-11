function res = t06_fdfd2d()
%T06_FDFD2D  Running-DFT field of the 2D TE time-domain scheme vs a direct frequency-domain solve.
%   RES = T06_FDFD2D() assembles the frequency-domain operator equivalent to the 2D TE scheme,
%     A = diag(-i*Omega*eps + C*sigma) + Dx.' * Yz * Dx + Dz.' * Yx * Dz,
%   with discrete Omega = (2/dt) sin(omega dt/2) and C = cos(omega dt/2), checks that A is complex
%   symmetric and that a sparse direct solve reproduces the time-domain field in the design region.
res = {};
S = gc2dScene();
rng(3);
x = (1:S.nD)' * S.dx;
xi = 0.5 + 0.30 * sin(2 * pi * x / 0.56) + 0.10 * (rand(S.nD, 1) - 0.5);
mat = designToMaterial(xi, S.P, 2, S.beta, S.alpha, S.w0, 1);
sim = gc2dSim(S, mat);
sim.J.idx = S.srcIdx;  sim.J.amp = S.srcAmp;

tic; td = fdtd2dTE(sim); tTD = toc;

Nx = S.Nx; Nz = S.Nz; N = Nx * Nz;
Om = (2 / S.dt) * sin(S.w0 * S.dt / 2);
C = cos(S.w0 * S.dt / 2);
tic;
dxm = spdiags([-ones(Nx, 1) ones(Nx, 1)], [0 1], Nx - 1, Nx) / S.dx;
dzm = spdiags([-ones(Nz, 1) ones(Nz, 1)], [0 1], Nz - 1, Nz) / S.dx;
Dx = kron(speye(Nz), dxm);                 % Ey -> Hz locations
Dz = kron(dzm, speye(Nx));                 % Ey -> Hx locations
Yz = 1 ./ (-1i * Om + C * sim.smz(:));
Yx = 1 ./ (-1i * Om + C * sim.smx(:));
A = spdiags(-1i * Om * sim.eps_r(:) + C * sim.sigma(:), 0, N, N) ...
    + Dx.' * spdiags(Yz, 0, numel(Yz), numel(Yz)) * Dx ...
    + Dz.' * spdiags(Yx, 0, numel(Yx), numel(Yx)) * Dz;
rhs = zeros(N, 1);
rhs(sim.J.idx) = -sim.J.amp * td.sHalf;
inner = true(Nx, Nz); inner([1 Nx], :) = false; inner(:, [1 Nz]) = false;
in = find(inner(:));
E = zeros(N, 1);
E(in) = A(in, in) \ rhs(in);
tFD = toc;

d = norm(E(S.desIdx) - td.Ey(1:S.nDes)) / norm(td.Ey(1:S.nDes));
asym = norm(A - A.', 'fro') / norm(A, 'fro');

res(end+1, :) = {'Frequency-domain operator is complex symmetric', asym < 1e-12, sprintf('|A - A.''| / |A| = %.1e', full(asym))};
res(end+1, :) = {'Running-DFT field vs direct frequency-domain solve (design region)', d < 1e-4, sprintf('relative difference %.1e', d)};
res(end+1, :) = {'2D: wall time, direct solve vs time stepping', NaN, ...
    sprintf('direct %.1f s, time domain %.1f s', tFD, tTD)};
end
