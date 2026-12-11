function res = run_straight_waveguide(opt)
%RUN_STRAIGHT_WAVEGUIDE  Straight silicon wire on the 3D core: TE0 mode source, modal power and flux.
%   RES = RUN_STRAIGHT_WAVEGUIDE() builds a straight silicon wire (440 x 220 nm on SiO2, air above), solves its
%   discrete TE0 mode, launches the mode with a one-way source and reports, at 1310 nm:
%     RES.etaOverFlux   modal power / Poynting flux on a downstream plane
%     RES.backward      power in the backward TE0 mode upstream of the source / forward modal power
%     RES.neff          effective index of the discrete mode
%   RES = RUN_STRAIGHT_WAVEGUIDE(OPT) overrides .d (cell size, um, default 0.02), .core ('ref' or 'mex'),
%   .prec ('double' or 'single'), .tol (decay criterion, default 1e-6).
%
%   The grid, the CPML profiles, the background permittivity and the scene struct S are built in this file.
%   Lengths in um, c = 1, eps0 = mu0 = 1. The domain is the half y >= 0 with a PEC symmetry plane at y = 0.
if nargin < 1, opt = struct(); end
o = struct('d', 0.02, 'core', 'ref', 'prec', 'double', 'tol', 1e-6);
f = fieldnames(opt); for q = 1:numel(f), o.(f{q}) = opt.(f{q}); end
t0 = tic;

% ---- geometry (um)
lam0 = 1.31; d = o.d; np = 10;               % wavelength, cell size, CPML cells per side
Lx = 2.0; yb = 0.8; zlo = -0.6; zhi = 0.8;   % domain inside the CPML
w = 0.44; t = 0.22;                          % wire width and thickness
nSi = 3.503; nOx = 1.447;

% ---- scene struct S
S.d = [d d d];
S.lam0 = lam0;
x = -Lx / 2 - np * d + (0:round(Lx / d) + 2 * np)' * d;
y = (0:round(yb / d) + np)' * d;             % node 1 is the PEC symmetry plane y = 0
z = zlo - np * d + (0:round((zhi - zlo) / d) + 2 * np)' * d;
S.N = [numel(x) numel(y) numel(z)];
S.per = [false false false];
S.npml = [np np 0 np np np];                 % [xLo xHi yLo yHi zLo zHi]
S.dt = 0.99 / sqrt(sum(1 ./ S.d.^2));
S.pml = fd3_cpml(S.N, S.d, S.dt, S.npml, 2 * pi / lam0, 3, 5, 0.1);
% background permittivity on cells (cell (i,j,k) spans node i..i+1 etc.)
[X, Y, Z] = ndgrid(x(1:end - 1) + d / 2, y(1:end - 1) + d / 2, z(1:end - 1) + d / 2); %#ok<ASGLU>
E = ones(size(Z));
E(Z < 0) = nOx^2;
E(Z > 0 & Z < t & Y < w / 2) = nSi^2;
S.epsBg = E;
% design box: one cell inside the wire, left at the background value
iC = round(numel(x) / 2); kC = find(z > t / 2, 1) - 1;
S.desBox = [iC iC 1 1 kC kC];
S.nPix = [1 1];

% ---- material, mode and source
mat = fd3_material(S, [], [], struct('prec', o.prec));
node = @(v, a) round((a - v(1)) / d) + 1;
win = [1, node(y, w / 2 + 0.5), node(z, -0.5), node(z, t + 0.5)];   % mode window [j0 j1 k0 k1], PEC edges
pSrc = node(x, -0.5); pDown = node(x, 0.6); pUp = node(x, -0.8);
w0 = 2 * pi / lam0;
Mo = fd3_mode(S, mat.epsE, pSrc, lam0, win);
pmS = fd3_planeMon('make', S, 1, pSrc, win(1:2), win(3:4), w0);
src = fd3_src('coef', S, fd3_planeMon('coef', pmS, Mo.mon(1), -1));   % one-way source launching toward +x

% ---- monitors: modal planes up- and downstream, and a full-cross-section flux plane downstream
inY = [1, S.N(2) - np]; inZ = [np + 1, S.N(3) - np];
mons = [];
[mons, pmD] = fd3_addMon(mons, fd3_planeMon('make', S, 1, pDown, win(1:2), win(3:4), w0));
[mons, pmF] = fd3_addMon(mons, fd3_planeMon('make', S, 1, pDown, inY, inZ, w0));
[mons, pmU] = fd3_addMon(mons, fd3_planeMon('make', S, 1, pUp, win(1:2), win(3:4), w0));

% ---- run and measure
R = fd3_simulate(S, mat, src, mons, struct('tau', 4, 'tol', o.tol, 'core', o.core, 'prec', o.prec));
oD = fd3_planeMon('overlap', fd3_planeMon('fields', pmD, R.A, 1), Mo.mon(2), +1);
oU = fd3_planeMon('overlap', fd3_planeMon('fields', pmU, R.A, 1), Mo.mon(1), -1);
flux = fd3_planeMon('flux', fd3_planeMon('fields', pmF, R.A, 1), +1);
res.etaOverFlux = oD{1} / flux;
res.backward = oU{1} / oD{1};
res.neff = Mo.neff;
res.steps = R.steps; res.resid = R.resid; res.N = S.N; res.seconds = toc(t0);
fprintf('straight waveguide: grid %s, %d steps (residual %.1e), %.0f s\n', mat2str(S.N), R.steps, R.resid, res.seconds);
fprintf('  neff = %.6f, modal power / flux = %.8f, backward / forward = %.2e (%.1f dB)\n', ...
    res.neff, res.etaOverFlux, res.backward, 10 * log10(res.backward));
end
