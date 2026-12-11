function out = fdtd2dTE(sim)
%FDTD2DTE  2D TE (Ey, Hx, Hz) FDTD reference engine in the xz plane, plain MATLAB on CPU.
%   OUT = FDTD2DTE(SIM) time-steps SIM.nSteps steps and returns running DFTs at SIM.omega.
%   Reference implementation for adjoint tests.
%   Units: length um, c = 1, eps0 = mu0 = 1 (time in um/c).
%
%   Grid: Ey(i,k) on integer nodes, Hz(i,k) at (i+1/2, k), Hx(i,k) at (i, k+1/2).
%   The outermost ring of Ey is held at zero. Updates (n = time step):
%     Hx^{n+1/2} = [(1/dt - smx/2) Hx^{n-1/2} + (Dz Ey)^n - Mx^n] / (1/dt + smx/2)
%     Hz^{n+1/2} = [(1/dt - smz/2) Hz^{n-1/2} - (Dx Ey)^n - Mz^n] / (1/dt + smz/2)
%     Ey^{n+1}   = [(eps/dt - sig/2) Ey^n + (Dz Hx - Dx Hz)^{n+1/2} - Jy^{n+1/2}] / (eps/dt + sig/2)
%   sig is a conductivity (artificial damping and absorber); smx, smz are absorber magnetic losses.
%
%   SIM fields
%     .dx .dt .nSteps .omega
%     .eps_r, .sigma        Nx x Nz, at Ey
%     .smx                  Nx x (Nz-1), at Hx
%     .smz                  (Nx-1) x Nz, at Hz
%     .sfun                 source time function s(t)
%     .J.idx, .J.amp        electric current: linear indices into Ey, amplitude (Jy = amp * s(t))
%     .Mz.idx, .Mz.amp      magnetic current: linear indices into Hz, amplitude (Mz = amp * s(t))
%     .dftE, .dftHz         linear indices (Ey, Hz arrays) of the running DFT accumulators
%
%   OUT fields (unnormalized discrete sums, kernel exp(+i*omega*t)):
%     .Ey      = sum_n Ey^n       exp(i omega n dt)          at .dftE
%     .Hz      = sum_n Hz^{n+1/2} exp(i omega (n+1/2) dt)    at .dftHz
%     .sInt    = sum_n s(n dt)       exp(i omega n dt)
%     .sHalf   = sum_n s((n+1/2) dt) exp(i omega (n+1/2) dt)
%     .decay   final max |Ey| / peak max |Ey| (peak sampled every 50 steps)
[Nx, Nz] = size(sim.eps_r);
dx = sim.dx; dt = sim.dt; w = sim.omega;

ca = (sim.eps_r / dt - sim.sigma / 2) ./ (sim.eps_r / dt + sim.sigma / 2);
cb = 1 ./ (sim.eps_r / dt + sim.sigma / 2);
dax = (1 / dt - sim.smx / 2) ./ (1 / dt + sim.smx / 2);
dbx = 1 ./ (1 / dt + sim.smx / 2);
daz = (1 / dt - sim.smz / 2) ./ (1 / dt + sim.smz / 2);
dbz = 1 ./ (1 / dt + sim.smz / 2);

Ey = zeros(Nx, Nz);
Hx = zeros(Nx, Nz - 1);
Hz = zeros(Nx - 1, Nz);
curl = zeros(Nx, Nz);

hasJ = isfield(sim, 'J') && ~isempty(sim.J.idx);
hasM = isfield(sim, 'Mz') && ~isempty(sim.Mz.idx);
if hasM, mzScale = dbz(sim.Mz.idx) .* sim.Mz.amp; end

EyF = zeros(numel(sim.dftE), 1);
HzF = zeros(numel(sim.dftHz), 1);
sInt = 0; sHalf = 0; peak = 0;

for n = 0:sim.nSteps - 1
    tn = n * dt;
    th = (n + 0.5) * dt;
    sn = sim.sfun(tn);
    sh = sim.sfun(th);

    pn = exp(1i * w * tn);
    EyF = EyF + Ey(sim.dftE) * pn;
    sInt = sInt + sn * pn;

    Hx = dax .* Hx + dbx .* ((Ey(:, 2:end) - Ey(:, 1:end-1)) / dx);
    Hz = daz .* Hz - dbz .* ((Ey(2:end, :) - Ey(1:end-1, :)) / dx);
    if hasM
        Hz(sim.Mz.idx) = Hz(sim.Mz.idx) - mzScale * sn;
    end

    phh = exp(1i * w * th);
    HzF = HzF + Hz(sim.dftHz) * phh;
    sHalf = sHalf + sh * phh;

    curl(2:end-1, 2:end-1) = (Hx(2:end-1, 2:end) - Hx(2:end-1, 1:end-1)) / dx ...
                           - (Hz(2:end, 2:end-1) - Hz(1:end-1, 2:end-1)) / dx;
    if hasJ
        Ey = ca .* Ey + cb .* curl;
        Ey(sim.J.idx) = Ey(sim.J.idx) - cb(sim.J.idx) .* sim.J.amp * sh;
    else
        Ey = ca .* Ey + cb .* curl;
    end

    if mod(n, 50) == 0
        peak = max(peak, max(abs(Ey(:))));
    end
end

out.Ey = EyF;
out.Hz = HzF;
out.sInt = sInt;
out.sHalf = sHalf;
out.decay = max(abs(Ey(:))) / max(peak, realmin);
end
