function [sim, info] = fd3_buildSim(S, mat, srcs, mons, opt)
%FD3_BUILDSIM  Assemble the input struct of the FDTD update kernel.
%   [SIM, INFO] = FD3_BUILDSIM(S, MAT, SRCS, MONS, OPT) combines the scene grid, the material
%   coefficients of FD3_MATERIAL, source profiles and monitors into SIM for FD3_CORE, and merges
%   OPT with the defaults (see FD3_SIMULATE). The 'mex' core requires prec = 'single'.
%   INFO has .ampJ, .ampM (source time sequences sampled at (n+1/2)dt and n dt), .tOff (end of
%   the source) and .o (merged options).
%
%   See also FD3_SIMULATE, FD3_DEFAULTS.
if nargin < 5 || isempty(opt), opt = struct(); end
Q = fd3_defaults();
o = struct('tau', Q.fd3_src_tau, 't0', [], 'lam0', S.lam0, 'tol', Q.fd3_resid_tol, ...
    'every', Q.fd3_resid_every, 'maxSteps', Q.fd3_max_steps, 'core', Q.fd3_core, ...
    'prec', 'double', 'useGPU', false, 'minSteps', 0, 'verbose', false);
fn = fieldnames(opt); for q = 1:numel(fn), o.(fn{q}) = opt.(fn{q}); end
if isempty(o.t0), o.t0 = Q.fd3_src_t0f * o.tau; end

if strcmp(o.core, 'mex')
    assert(strcmp(o.prec, 'single'), ...
        'fd3_buildSim: core=''mex'' supports only prec=''single'' (got ''%s'')', o.prec);
end

dt = S.dt; w0 = 2 * pi / o.lam0;
s = @(t) sin(w0 * (t - o.t0)) .* exp(-((t - o.t0) / o.tau).^2);
n = (0:o.maxSteps - 1);
ampJ = s((n + 0.5) * dt); ampM = s(n * dt);
tOff = o.t0 + 5 * o.tau;                         % source off (envelope < e^-25)

sim.N = S.N; sim.d = S.d; sim.dt = dt; sim.per = S.per; sim.pml = S.pml;
sim.cb = mat.cb; sim.ca = mat.ca; sim.caBox = mat.caBox;
if strcmp(o.core, 'mex')
    if isa(sim.cb{1}, 'gpuArray')
        sim.cb = cellfun(@gather, sim.cb, 'UniformOutput', false);
        sim.ca = cellfun(@gather, sim.ca, 'UniformOutput', false);
    end
elseif o.useGPU                                  % cb, ca as gpuArray
    sim.cb = cellfun(@gpuArray, sim.cb, 'UniformOutput', false);
    sim.ca = cellfun(@gpuArray, sim.ca, 'UniformOutput', false);
end
if ~strcmp(o.prec, class(gather(sim.cb{1}(1))))
    sim.cb = cellfun(@(x) cast(x, o.prec), sim.cb, 'UniformOutput', false);
    sim.ca = cellfun(@(x) cast(x, o.prec), sim.ca, 'UniformOutput', false);
end
sim.src = struct('type', {}, 'comp', {}, 'box', {}, 'prof', {}, 'amp', {});
proto = sim.cb{1}(1);
for q = 1:numel(srcs)
    x = srcs(q);
    if strcmp(o.core, 'mex')
        x.prof = single(gather(x.prof));
    else
        x.prof = cast(x.prof, 'like', proto);
    end
    if x.type == 'J', x.amp = ampJ; else, x.amp = ampM; end
    sim.src(q) = struct('type', x.type, 'comp', x.comp, 'box', x.box, 'prof', x.prof, 'amp', x.amp);
end
sim.mon = struct('comp', {}, 'box', {}, 'omega', {});
for m = 1:numel(mons)
    sim.mon(m).comp = mons(m).comp; sim.mon(m).box = mons(m).box; sim.mon(m).omega = mons(m).omega(:)';
end

info.ampJ = ampJ;
info.ampM = ampM;
info.tOff = tOff;
info.o = o;
end
