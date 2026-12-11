function S = gc2dScene()
%GC2DSCENE  Small 2D TE grating-coupler test scene for fdtd2dTE.
%   S = GC2DSCENE() returns a 340 x 150 cell scene: 220 nm silicon slab on oxide with the
%   waveguide on the left and a 120-pixel design region on the right, air above, a Gaussian
%   current source at normal incidence from above, a graded lossy absorber, waveguide monitor
%   and reflection planes, and the analytic TE0 target mode with its overlap coefficients.
%   Pixel values are placed on the grid by gc2dSim.
P = gcParams();
S.P = P;
S.dx = P.dx;
S.dt = P.courant * S.dx / sqrt(2);
S.w0 = 2 * pi / P.lam0;
S.beta = 8;            % tanh projection steepness
S.alpha = 1.0;         % artificial damping coefficient

Nx = 340; Nz = 150; nAbs = 36;
S.Nx = Nx; S.Nz = Nz;
S.kSi0 = 61; S.nSi = round(P.t_si / S.dx);       % silicon layer, 11 cells
S.nD = 120; iD0 = 141; S.iD = (iD0:iD0 + S.nD - 1)';
iMon = 80; kSrc = 100;

% Background: oxide below, silicon waveguide left of the design region (air from there on),
% air above
eps_bg = P.eps_air * ones(Nx, Nz);
eps_bg(:, 1:S.kSi0 - 1) = P.eps_sio2;
eps_bg(1:iD0 - 1, S.kSi0:S.kSi0 + S.nSi - 1) = P.eps_si;
S.eps_bg = eps_bg;

% Absorber: matched electric and magnetic loss, cubic grading
smax = 20; L = nAbs * S.dx;
depth = @(c, n) max(0, max((nAbs + 1 - c), (c - (n - nAbs))) * S.dx) / L;
px = smax * depth((1:Nx)', Nx).^3;        pxh = smax * depth((1:Nx - 1)' + 0.5, Nx).^3;
pz = smax * depth(1:Nz, Nz).^3;           pzh = smax * depth((1:Nz - 1) + 0.5, Nz).^3;
S.absE = repmat(px, 1, Nz) + repmat(pz, Nx, 1);
S.absHx = repmat(px, 1, Nz - 1) + repmat(pzh, Nx, 1);
S.absHz = repmat(pxh, 1, Nz) + repmat(pz, Nx - 1, 1);

% Source time function and number of steps
tau = 4.0; t0 = 4.5 * tau;
S.sfun = @(t) exp(-((t - t0) / tau).^2) .* sin(S.w0 * (t - t0));
S.nSteps = round((2 * t0 + 100) / S.dt);

% Fiber source: one row of Gaussian current above the silicon, normal incidence
xc = (iD0 + (S.nD - 1) / 2 - 1) * S.dx;
xs = ((1:Nx)' - 1) * S.dx;
S.srcIdx = sub2ind([Nx Nz], (1:Nx)', kSrc * ones(Nx, 1));
S.srcAmp = exp(-((xs - xc) / 0.9).^2);

% Design-region and monitor-plane indices
[ii, kk] = ndgrid(S.iD, S.kSi0:S.kSi0 + S.nSi - 1);
S.desIdx = sub2ind([Nx Nz], ii(:), kk(:));
S.nDes = numel(S.desIdx);
S.monE = sub2ind([Nx Nz], iMon * ones(Nz, 1), (1:Nz)');
S.monH1 = sub2ind([Nx - 1 Nz], (iMon - 1) * ones(Nz, 1), (1:Nz)');
S.monH2 = sub2ind([Nx - 1 Nz], iMon * ones(Nz, 1), (1:Nz)');
% Reflection plane, nOff cells left of the waveguide monitor
S.nOff = 6; iRef = iMon - S.nOff;
S.refE = sub2ind([Nx Nz], iRef * ones(Nz, 1), (1:Nz)');
S.refH1 = sub2ind([Nx - 1 Nz], (iRef - 1) * ones(Nz, 1), (1:Nz)');
S.refH2 = sub2ind([Nx - 1 Nz], iRef * ones(Nz, 1), (1:Nz)');

% Target mode (TE0 travelling in -x): Ey = phi(z), Hz = -(beta/omega) * phi(z)
[neff, phi] = slabTE0Analytic(P.lam0, P.t_si, P.n_si, P.n_sio2, P.n_air);
zFilm = ((1:Nz)' - 1) * S.dx - ((S.kSi0 - 1) * S.dx - S.dx / 2);
S.phi = phi(zFilm);
S.beta0 = S.w0 * neff;
S.Pm = 0.5 * (S.beta0 / S.w0) * sum(S.phi.^2) * S.dx;
% Modal overlap as a linear functional: a = cE.'*Ey + cH.'*(Hz left + Hz right)
S.cE = 0.25 * (S.beta0 / S.w0) * S.phi * S.dx;
S.cH = -0.25 * S.phi * S.dx * 0.5;
end
