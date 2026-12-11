function out = fd3_core(backend, cmd, K, arg)
%FD3_CORE  Common interface to the 3D FDTD update kernels.
%   The kernel time-steps, accumulates Fourier fields and reports field energy; geometry,
%   materials, sources and monitors arrive assembled in SIM (fd3_buildSim).
%
%   K = fd3_core(backend, 'init', [], sim)
%   K = fd3_core(backend, 'run', K, nsteps)
%   U = fd3_core(backend, 'energy', K)
%   A = fd3_core(backend, 'acc', K)        A{m}: npts x Nw complex double host array, exp(-i*omega*t)
%   fd3_core(backend, 'free', K)           release kernel resources (no-op for 'ref')
%   F = fd3_core('mex', 'get', K, c)       field component c (1..6 = Ex Ey Ez Hx Hy Hz), single gpuArray
%   cfg = fd3_core('mex', 'cfg', [], sim)  build the fd3_core_mex cfg without uploading it
%
%   Backends
%     'ref'   fd3_coreRef: MATLAB reference core; CPU or GPU, single or double.
%     'mex'   fd3_core_mex: CUDA core. Single-precision host arrays only, no periodic axes.
%             K is a struct with .n (steps taken), .nmon, .backend. One 'mex' simulation per
%             MATLAB process (static GPU state), which 'free' releases.
%
%   See also FD3_COREREF, FD3_BUILDSIM.
if nargin < 3, K = []; end
if nargin < 4, arg = []; end
switch backend
    case 'ref'
        if strcmp(cmd, 'init'), out = fd3_coreRef('init', [], arg);
        elseif strcmp(cmd, 'free'), out = [];
        else, out = fd3_coreRef(cmd, K, arg);
        end
    case 'mex'
        switch cmd
            case 'cfg'
                out = mexCfg(arg);
            case 'init'
                cfg = mexCfg(arg);
                fd3_core_mex('init', cfg);
                out = struct('n', fd3_core_mex('n'), 'nmon', numel(cfg.mon), 'backend', 'mex');
            case 'run'
                fd3_core_mex('run', arg);
                K.n = fd3_core_mex('n');
                out = K;
            case 'energy'
                out = fd3_core_mex('energy');
            case 'acc'
                out = cell(1, K.nmon);
                for m = 1:K.nmon
                    [re, im] = fd3_core_mex('acc', m);
                    out{m} = gather(complex(re, im));
                end
            case 'get'
                out = fd3_core_mex('get', arg);
            case 'free'
                fd3_core_mex('free');
                out = [];
            otherwise
                error('fd3_core:cmd', 'unknown command %s', cmd);
        end
    otherwise
        error('fd3_core:backend', 'unknown backend %s', backend);
end
end

% ==========================================================================
function cfg = mexCfg(sim)
% sim (fd3_buildSim output) -> flat cfg struct for fd3_core_mex
assert(~any(sim.per), 'fd3_core:mexPeriodic', ...
    'fd3_core(''mex''): periodic axes are supported only by the ''ref'' backend. per = %s', mat2str(sim.per));
N = double(sim.N(:)');
cfg.N = N; cfg.d = double(sim.d(:)'); cfg.dt = double(sim.dt); cfg.per = double(sim.per(:)');
for c = 1:3
    x = sim.cb{c};
    assert(~isa(x, 'gpuArray') && isa(x, 'single') && isequal(size(x), N), 'fd3_core:mexType', ...
        'fd3_core(''mex''): cb{%d} must be a single host array of size %s (got %s %s)', c, mat2str(N), class(x), mat2str(size(x)));
    cfg.(sprintf('cb%d', c)) = x;
end
if isempty(sim.ca) || isempty(sim.caBox)
    cfg.caBox = zeros(1, 0);
    for c = 1:3, cfg.(sprintf('ca%d', c)) = single([]); end
else
    cfg.caBox = double(sim.caBox(:)');
    for c = 1:3
        x = sim.ca{c};
        assert(~isa(x, 'gpuArray') && isa(x, 'single'), 'fd3_core:mexType', 'fd3_core(''mex''): ca{%d} must be a single host array', c);
        cfg.(sprintf('ca%d', c)) = x;
    end
end
cfg.npLo = double([sim.pml.npLo]); cfg.npHi = double([sim.pml.npHi]);
for a = 1:3
    p = sim.pml(a);
    cfg.(sprintf('bE%d', a)) = single(p.bE(:));  cfg.(sprintf('cE%d', a)) = single(p.cE(:));
    cfg.(sprintf('pkE%d', a)) = single(p.kE(:) - 1);           % sim holds 1/kappa; the MEX expects 1/kappa - 1
    cfg.(sprintf('bH%d', a)) = single(p.bH(:));  cfg.(sprintf('cH%d', a)) = single(p.cH(:));
    cfg.(sprintf('pkH%d', a)) = single(p.kH(:) - 1);
end
src = struct('isH', {}, 'comp', {}, 'box', {}, 'prof', {}, 'amp', {});
for q = 1:numel(sim.src)
    s = sim.src(q);
    isH = double(s.type == 'M');
    b = double(s.box(:)');
    pr = s.prof;
    assert(~isa(pr, 'gpuArray') && isa(pr, 'single'), 'fd3_core:mexType', 'fd3_core(''mex''): src(%d).prof must be a single host array', q);
    % The MEX skips masked (always zero) entries; on them |prof| <= 1e-12 * max|prof| is asserted
    msk = maskedBox(s.comp + 3 * isH, b, N);
    assert(numel(msk) == numel(pr), 'fd3_core:mexSize', 'fd3_core(''mex''): src(%d).prof has %d elements, box has %d', q, numel(pr), numel(msk));
    mx = max(abs(pr(:)));
    if any(msk(:)) && mx > 0
        bad = max(abs(pr(msk(:))));
        assert(bad <= 1e-12 * mx, 'fd3_core:mexMasked', ...
            'fd3_core(''mex''): src(%d) (%s%d) has |prof| = %.3g on masked entries (max %.3g)', q, s.type, s.comp, bad, mx);
    end
    src(q) = struct('isH', isH, 'comp', double(s.comp), 'box', b, 'prof', pr, 'amp', double(s.amp(:)'));
end
cfg.src = src;
mon = struct('comp', {}, 'box', {}, 'omega', {});
for m = 1:numel(sim.mon)
    mon(m) = struct('comp', double(sim.mon(m).comp), 'box', double(sim.mon(m).box(:)'), 'omega', double(sim.mon(m).omega(:)'));
end
cfg.mon = mon;
end

function msk = maskedBox(c, b, N)
% Entries of component c (1..6 = Ex..Hz) in box b (1-based, inclusive) held at zero;
% same as maskE/maskH in fd3_coreRef (non-periodic)
[I, J, Kk] = ndgrid(b(1):b(2), b(3):b(4), b(5):b(6));
switch c
    case 1, msk = J == 1 | J == N(2) | Kk == 1 | Kk == N(3) | I == N(1);
    case 2, msk = I == 1 | I == N(1) | Kk == 1 | Kk == N(3) | J == N(2);
    case 3, msk = I == 1 | I == N(1) | J == 1 | J == N(2) | Kk == N(3);
    case 4, msk = J == N(2) | Kk == N(3);
    case 5, msk = I == N(1) | Kk == N(3);
    otherwise, msk = I == N(1) | J == N(2);
end
end
