function sim = gc2dSim(S, mat)
%GC2DSIM  Build the fdtd2dTE input for the gc2dScene test scene.
%   SIM = GC2DSIM(S, MAT) places the per-pixel MAT.eps_r and MAT.sigma (constant through the
%   silicon thickness) into the grid of S, adds the absorber losses and sets the DFT points
%   (design cells, monitor and reflection planes). The caller sets the sources (.J, .Mz).
eps_r = S.eps_bg;
sig = zeros(S.Nx, S.Nz);
for k = 0:S.nSi - 1
    eps_r(S.iD, S.kSi0 + k) = mat.eps_r;
    sig(S.iD, S.kSi0 + k) = mat.sigma;
end
sim.dx = S.dx; sim.dt = S.dt; sim.nSteps = S.nSteps; sim.omega = S.w0;
sim.eps_r = eps_r;
sim.sigma = sig + eps_r .* S.absE;
sim.smx = S.absHx;
sim.smz = S.absHz;
sim.sfun = S.sfun;
sim.dftE = [S.desIdx; S.monE; S.refE];
sim.dftHz = [S.monH1; S.monH2; S.refH1; S.refH2];
end
