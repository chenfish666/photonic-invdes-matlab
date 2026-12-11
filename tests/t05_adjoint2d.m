function res = t05_adjoint2d(nPix)
%T05_ADJOINT2D  Adjoint gradient vs finite differences on a small 2D TE grating coupler.
%   RES = T05_ADJOINT2D(NPIX) runs the time-domain 2D TE scene from gc2dScene (220 nm Si slab on
%   oxide, design region on the right, normally incident Gaussian beam from above, objective =
%   coupling into the left-going TE0 mode) and compares the adjoint dF/dxi with central differences
%   at NPIX pixels (default 5; two forward runs each) and along one random direction. Also checks
%   the damping-only path via dF/d(alpha_a) and the gradient of the reflection term.
%
%   Chain: xi -> conic filter -> tanh projection -> eps / sigma -> simulation -> modal overlap -> F.
if nargin < 1, nPix = 5; end
res = {};
S = gc2dScene();

% ---- Gray, lossy design ----
rng(3);
x = (1:S.nD)' * S.dx;
xi = 0.5 + 0.30 * sin(2 * pi * x / 0.56) + 0.10 * (rand(S.nD, 1) - 0.5);

[F0, a0, fwd, cache] = evalF(xi, S);

% ---- Adjoint run: Jy = -cE*s(t), Mz = cH*s(t) on the monitor plane ----
sim = gc2dSim(S, cache.mat);
sim.J.idx = S.monE;  sim.J.amp = -S.cE;
sim.Mz.idx = [S.monH1; S.monH2];  sim.Mz.amp = [S.cH; S.cH];
adj = fdtd2dTE(sim);
EaD = adj.Ey(1:S.nDes);
EfD = fwd.Ey(1:S.nDes);

[gE, gS] = adjointGradTE(a0, S.Pm, EfD, EaD, adj.sInt, S.w0, S.dt);
gE = sum(reshape(gE, S.nD, S.nSi), 2);            % sum over the film thickness per pixel
gS = sum(reshape(gS, S.nD, S.nSi), 2);
g = materialToDesignGrad(gE, gS, cache.chain);

% ---- Per-pixel central differences ----
h = 2e-3;
pix = round(linspace(8, S.nD - 8, nPix));
fd = zeros(nPix, 1);
for q = 1:nPix
    e = zeros(S.nD, 1); e(pix(q)) = 1;
    fd(q) = (evalF(xi + h * e, S) - evalF(xi - h * e, S)) / (2 * h);
end
relPix = abs(g(pix) - fd) ./ max(abs(fd), 1e-30);

% ---- Directional derivative along a random direction ----
v = randn(S.nD, 1); v = v / norm(v);
fdv = (evalF(xi + h * v, S) - evalF(xi - h * v, S)) / (2 * h);
relDir = abs(g' * v - fdv) / abs(fdv);

% ---- Damping path only: dF/d(alpha_a) ----
xb = cache.mat.xi_bar;
dFda_adj = sum(gS .* (S.w0 * xb .* (1 - xb)));
ha = 1e-2;
Sp = S; Sp.alpha = S.alpha + ha;  Sm = S; Sm.alpha = S.alpha - ha;
dFda_fd = (evalF(xi, Sp) - evalF(xi, Sm)) / (2 * ha);
relA = abs(dFda_adj - dFda_fd) / abs(dFda_fd);

% ---- Reflection term Rr = |b|^2/Pm, b = TE0 amplitude reflected into the waveguide ----
%   b is measured nOff cells left of the port source. The waveguide-port run is the forward run
%   for this term; the adjoint field used is exp(i beta0 nOff dx) * Ea.
bR = S.cE.' * adj.Ey(S.nDes + S.Nz + 1:end) + S.cH.' * (adj.Hz(2 * S.Nz + 1:3 * S.Nz) + adj.Hz(3 * S.Nz + 1:end));
phase = exp(1i * S.beta0 * S.nOff * S.dx);
[gEr, gSr] = adjointGradTE(bR, S.Pm, EaD, phase * EaD, adj.sInt, S.w0, S.dt);
gEr = sum(reshape(gEr, S.nD, S.nSi), 2);
gSr = sum(reshape(gSr, S.nD, S.nSi), 2);
gR = materialToDesignGrad(gEr, gSr, cache.chain);
fdR = (evalR(xi + h * v, S) - evalR(xi - h * v, S)) / (2 * h);
%   Exact version: extra run with the source on the reflection plane.
simR = gc2dSim(S, cache.mat);
simR.J.idx = S.refE;  simR.J.amp = -S.cE;
simR.Mz.idx = [S.refH1; S.refH2];  simR.Mz.amp = [S.cH; S.cH];
adjR = fdtd2dTE(simR);
[gEx, gSx] = adjointGradTE(bR, S.Pm, EaD, adjR.Ey(1:S.nDes), adjR.sInt, S.w0, S.dt);
gEx = sum(reshape(gEx, S.nD, S.nSi), 2);
gSx = sum(reshape(gSx, S.nD, S.nSi), 2);
gRx = materialToDesignGrad(gEx, gSx, cache.chain);
relRx = abs(gRx' * v - fdR) / abs(fdR);
relReuse = norm(gR - gRx) / norm(gRx);
cosReuse = (gR' * gRx) / (norm(gR) * norm(gRx));

% ---- Discrete Omega vs continuous omega ----
Om = (2 / S.dt) * sin(S.w0 * S.dt / 2);

res(end+1, :) = {'Adjoint: runs decayed', fwd.decay < 1e-4 && adj.decay < 1e-4, ...
    sprintf('final field/peak: forward %.1e, adjoint %.1e', fwd.decay, adj.decay)};
res(end+1, :) = {'Adjoint: per-pixel gradient vs central difference', max(relPix) < 1e-2, ...
    sprintf('%d of %d pixels, rel. error max %.1e, median %.1e', nPix, S.nD, max(relPix), median(relPix))};
res(end+1, :) = {'Adjoint: directional derivative, random direction', relDir < 1e-2, ...
    sprintf('adjoint %.6e, FD %.6e, rel. error %.1e', g' * v, fdv, relDir)};
res(end+1, :) = {'Adjoint: share of the damping (sigma) path', NaN, ...
    sprintf('|eps-only grad| : |sigma-only grad| = %.2f : %.2f', ...
    norm(materialToDesignGrad(gE, 0 * gS, cache.chain)) / norm(g), ...
    norm(materialToDesignGrad(0 * gE, gS, cache.chain)) / norm(g))};
res(end+1, :) = {'Adjoint: damping-only derivative dF/d(alpha_a)', relA < 1e-2, ...
    sprintf('adjoint %.6e, FD %.6e, rel. error %.1e', dFda_adj, dFda_fd, relA)};
res(end+1, :) = {'Reflection gradient (exact, extra adjoint run) vs FD', relRx < 1e-3, ...
    sprintf('adjoint %.6e, FD %.6e, rel. error %.1e', gRx' * v, fdR, relRx)};
res(end+1, :) = {'Reflection gradient (reusing port run) vs exact', relReuse < 0.1, ...
    sprintf('rel. error of gradient vector %.1e, cosine %.6f', relReuse, cosReuse)};
res(end+1, :) = {'Adjoint: discrete Omega vs continuous omega', NaN, ...
    sprintf('Omega/omega - 1 = %.1e', Om / S.w0 - 1)};
res(end+1, :) = {'Adjoint: objective value of this scene', NaN, ...
    sprintf('F = |a|^2/Pm = %.4e', F0)};
end

% ======================================================================
function [F, a, out, cache] = evalF(xi, S)
% Forward run and objective F = |a|^2 / Pm (modal overlap).
P = S.P;
[mat, chain] = designToMaterial(xi, P, 2, S.beta, S.alpha, S.w0, 1);
sim = gc2dSim(S, mat);
sim.J.idx = S.srcIdx;  sim.J.amp = S.srcAmp;
out = fdtd2dTE(sim);
Ey = out.Ey(S.nDes + 1:S.nDes + S.Nz);
Hz = 0.5 * (out.Hz(1:S.Nz) + out.Hz(S.Nz + 1:2 * S.Nz));     % average onto the Ey plane
% Plane normal -x, tangential a = y, b = -z; Hb = -Hz.
[F, a] = modeOverlap(Ey, 0 * Ey, 0 * Ey, -Hz, S.phi, 0 * S.phi, 0 * S.phi, (S.beta0 / S.w0) * S.phi, S.dx);
cache.mat = mat;
cache.chain = chain;
end

function Rr = evalR(xi, S)
% Waveguide-port excitation (mode launched rightward into the design region); Rr = |b|^2 / Pm.
[mat, ~] = designToMaterial(xi, S.P, 2, S.beta, S.alpha, S.w0, 1);
sim = gc2dSim(S, mat);
sim.J.idx = S.monE;  sim.J.amp = -S.cE;
sim.Mz.idx = [S.monH1; S.monH2];  sim.Mz.amp = [S.cH; S.cH];
o = fdtd2dTE(sim);
b = S.cE.' * o.Ey(S.nDes + S.Nz + 1:end) + S.cH.' * (o.Hz(2 * S.Nz + 1:3 * S.Nz) + o.Hz(3 * S.Nz + 1:end));
Rr = abs(b)^2 / S.Pm;
end
