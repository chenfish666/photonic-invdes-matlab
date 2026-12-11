function Ctx = fd3_context(S, opt)
%FD3_CONTEXT  Design-independent data of a scene, computed once.
%   CTX = FD3_CONTEXT(S, OPT) computes the waveguide modes per wavelength, the monitor set, the
%   adjoint source, the vacuum reference run E0 and the straight-waveguide reference run W0.
%   Results are cached in memory and, if OPT.cacheDir is given, on disk.
%
%   Options
%     .lams      wavelengths of the spectrum; lams(1) must be lam0 (default: lam0 only)
%     .sim       settings for fd3_simulate (tau, tol, ...), used for both E0 and W0
%     .cacheDir  if given, the result is stored as fd3ctx_<hash>.mat and reloaded next time
%     .tag       string appended to the cache key
%     .override  .matBg, .matE0, .matW0 materials and .srcFib fiber source replacing the defaults
%   Outputs
%     Ctx.Mo(q)      mode at the monitor cross-section for wavelength q (fd3_mode)
%     Ctx.M          monitor set (fd3_monSet), plus Ctx.M.srcE: Ey on the fiber-source box
%                    (spectrum; recorded in fwd, adj and E0)
%     Ctx.srcAdj     adjoint source: coefficients of the -x TE0 overlap on the monitor plane (lam0)
%     Ctx.Pm(q)      modal power on the monitor plane (Pm of the modal overlap)
%     Ctx.Pin(q)     incident power: downward E0 flux one cell below the source, over the
%                    power-budget box cross-section
%     Ctx.PinAll(q)  same plane over the whole non-PML area
%     Ctx.fib(q)     fiber mode for reflection back into the fiber (E0 field on reflection plane)
%     Ctx.E0top{q}   E0 field on the reflection plane (for subtracting the incident field)
%     Ctx.E0pin, Ctx.E0sides   E0 fields on the incident-power plane and upper side faces (lam0)
%     Ctx.aLeak(q)   W0: -x modal amplitude on the waveguide-reflection plane (adjoint-source
%                    leakage away from lam0)
%     Ctx.Pinj(q)    W0: +x modal power downstream = power injected by the waveguide-port source
%     Ctx.W0ref{q}   W0: field on the waveguide-reflection plane
%     Ctx.fibSrc     fiber source as used by fd3_runOne; .prof holds the weights p at the Ey nodes
%     Ctx.b0(q)      source-plane projection normalisation b0 = sum(p .* E0_y) (no conjugate;
%                    accumulator units, includes the source spectrum)
%     Ctx.sJfib(q)   current-source spectrum sJ of the E0 run (R.sJ of fd3_simulate)
%     Ctx.b0r(q)     radiative part of b0 = Re(b0 conj(sJ)) / |sJ|
%     Ctx.Prad(q)    total radiated source power from the reaction, -(V/2) Re(b0 conj(sJ)), in flux
%                    units
%     Ctx.file       cache file path ('' without opt.cacheDir)
%     Ctx.resid      residuals [E0, W0]
if nargin < 2, opt = struct(); end
lams = S.lam0; if isfield(opt, 'lams'), lams = opt.lams; end
so = struct(); if isfield(opt, 'sim'), so = opt.sim; end
assert(abs(lams(1) - S.lam0) < 1e-12, 'fd3_context: lams(1) must be lam0');
Q = fd3_params();
assert(~Q.fd3_omega_prime, 'fd3_context: fd3_omega_prime = true is not implemented');
persistent cache
if isempty(cache), cache = containers.Map(); end
% Cache key: scene (S.key covers S.g and dt), wavelengths, simulation settings (missing fields
% filled from fd3_params defaults), material rule, omega_prime switch, cache version.
% Same key formula and struct2key as expectedCtxKey / ctxStruct2key in fd3_optRun.m.
se = struct('tau', Q.fd3_src_tau, 't0f', Q.fd3_src_t0f, 'tol', Q.fd3_resid_tol, 'every', Q.fd3_resid_every, ...
    'maxSteps', Q.fd3_max_steps, 'core', Q.fd3_core);
fs = fieldnames(so); for q = 1:numel(fs), se.(fs{q}) = so.(fs{q}); end
key = sprintf('%s_l%s_%s_er%s_op%d_v%d', S.key, sprintf('%.17g,', lams), struct2key(se), Q.fd3_eps_rule, ...
    Q.fd3_omega_prime, Q.fd3_cacheVersion);
if isfield(opt, 'tag'), key = [key '_' opt.tag]; end
if isKey(cache, key)
    Ctx = cache(key);
    if isfield(opt, 'cacheDir') && ~isempty(opt.cacheDir)
        fcache = fullfile(opt.cacheDir, sprintf('fd3ctx_%s.mat', hashKey(key)));
        if ~isfile(fcache) || ~strcmp(Ctx.file, fcache)
            Ctx.file = fcache;
            cache(key) = Ctx;
            if ~isfolder(opt.cacheDir), mkdir(opt.cacheDir); end
            save(fcache, 'Ctx', '-v7.3');
        end
    end
    return;
end
fcache = '';
if isfield(opt, 'cacheDir') && ~isempty(opt.cacheDir)
    fcache = fullfile(opt.cacheDir, sprintf('fd3ctx_%s.mat', hashKey(key)));
    if isfile(fcache)
        L = load(fcache);
        if isfield(L, 'Ctx') && isfield(L.Ctx, 'key') && strcmp(L.Ctx.key, key)
            Ctx = L.Ctx;
            Ctx.file = fcache;
            cache(key) = Ctx;
            return;
        end
    end
end
t0 = tic;
ov = struct(); if isfield(opt, 'override'), ov = opt.override; end   % material and fiber-source overrides
if isfield(ov, 'matBg'), matBg = ov.matBg; else, matBg = fd3_material(S, [], []); end
for q = 1:numel(lams)
    Mo(q) = fd3_mode(S, matBg.epsE, S.iMon, lams(q)); %#ok<AGROW>
end
win = Mo(1).win;
Ctx.lams = lams; Ctx.Mo = Mo;
if isfield(ov, 'srcFib'), Ctx.srcFib = ov.srcFib; end
Ctx.M = fd3_monSet(S, lams, win);
% Source-plane projection monitor: Ey on the fiber-source box (same source as fd3_runOne)
if isfield(Ctx, 'srcFib'), Ctx.fibSrc = Ctx.srcFib; else, Ctx.fibSrc = fd3_src('fiber', S); end
Ctx.M.srcE = struct('comp', 2, 'box', Ctx.fibSrc.box, 'omega', Ctx.M.w, 'slot', 0);
Ctx.srcAdj = fd3_src('coef', S, fd3_planeMon('coef', Ctx.M.mon, Mo(1).mon(1), -1));
Ctx.Pm = zeros(1, numel(lams));
for q = 1:numel(lams)
    o = fd3_planeMon('overlap', zeroF(Ctx.M.mon), Mo(q).mon(1), -1);
    Ctx.Pm(q) = o{3};
end
% ---- E0: same grid, whole domain vacuum, same fiber source
if isfield(ov, 'matE0'), S0 = S; m0 = ov.matE0;
else, g0 = S.g; g0.vacuum = true; S0 = fd3_scene(g0); m0 = fd3_material(S0, [], []);
end
E0 = fd3_runOne(S0, m0, 'E0', Ctx, so);
for q = 1:numel(lams)
    Ctx.Pin(q) = fd3_planeMon('flux', fd3_planeMon('fields', E0.M.pin, E0.R.A, q), -1);
    Ctx.PinAll(q) = fd3_planeMon('flux', fd3_planeMon('fields', E0.M.pinAll, E0.R.A, q), -1);
    F = fd3_planeMon('fields', E0.M.top, E0.R.A, q);
    Ctx.E0top{q} = F;
    Ctx.fib(q) = struct('Eb', F.Eb, 'Ec', F.Ec, 'Hb', F.Hb, 'Hc', F.Hc);
end
% Source-plane reaction b0 of the vacuum field and its radiative part, per wavelength
V = prod(S.d); p = Ctx.fibSrc.prof(:);
for q = 1:numel(lams)
    sl = E0.M.srcE.slot;
    Ctx.b0(q) = sum(p .* E0.R.A{sl}(:, q));
    Ctx.sJfib(q) = E0.R.sJ{sl}(q);
    z = Ctx.b0(q) * conj(Ctx.sJfib(q));
    Ctx.b0r(q) = real(z) / abs(Ctx.sJfib(q));
    Ctx.Prad(q) = -(V / 2) * real(z);
end
Ctx.E0pin = fd3_planeMon('fields', E0.M.pin, E0.R.A, 1);
for q = 1:numel(E0.M.sides)
    if strcmp(E0.M.sides(q).part, 'hi')
        Ctx.E0sides{q} = fd3_planeMon('fields', E0.M.sides(q).pm, E0.R.A, 1);
    else
        Ctx.E0sides{q} = [];
    end
end
% ---- W0: same grid, output waveguide only (through the design region), adjoint source
if isfield(ov, 'matW0'), Sw = S; mw = ov.matW0;
else, gw = S.g; gw.wgThrough = true; Sw = fd3_scene(gw); mw = fd3_material(Sw, [], []);
end
W0 = fd3_runOne(Sw, mw, 'W0', Ctx, so);
Ctx.W0ref = cell(1, numel(lams));
for q = 1:numel(lams)
    Fw = fd3_planeMon('fields', W0.M.ref, W0.R.A, q);
    Ctx.W0ref{q} = Fw;
    o = fd3_planeMon('overlap', Fw, Mo(q).mon(1), -1);
    Ctx.aLeak(q) = o{2}; Ctx.etaLeak(q) = o{1};
    o = fd3_planeMon('overlap', fd3_planeMon('fields', W0.M.down, W0.R.A, q), Mo(q).mon(2), +1);
    Ctx.Pinj(q) = o{1};
end
Ctx.resid = [E0.R.resid W0.R.resid]; Ctx.steps = [E0.R.steps W0.R.steps];
Ctx.sim = so; Ctx.seconds = toc(t0); Ctx.key = key; Ctx.file = fcache;
cache(key) = Ctx;
if ~isempty(fcache)
    if ~isfolder(opt.cacheDir), mkdir(opt.cacheDir); end
    save(fcache, 'Ctx', '-v7.3');
end
end

function F = zeroF(pm)
% Zero field, used only to get the modal power Pm (third output of the overlap)
F.Eb = zeros(numel(pm.wb), 1); F.Ec = zeros(numel(pm.wc), 1); F.Hb = F.Ec; F.Hc = F.Eb;
F.wb = pm.wb; F.wc = pm.wc; F.dA = pm.dA;
end

function k = struct2key(s)
% Same as ctxStruct2key in fd3_optRun.m.
k = '';
f = sort(fieldnames(s));
for q = 1:numel(f)
    v = s.(f{q});
    if isnumeric(v) || islogical(v), v = mat2str(v, 17); end
    k = [k f{q} '=' char(string(v)) ';']; %#ok<AGROW>
end
end

function h = hashKey(s)
h = sprintf('%08x', mod(sum(double(s) .* (1:numel(s))), 2^32));
end
