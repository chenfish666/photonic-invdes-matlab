function K = fd3_coreRef(cmd, K, arg)
%FD3_COREREF  Reference 3D Yee FDTD kernel in MATLAB (backend 'ref').
%   Runs on CPU or gpuArray, in single or double; the array type follows SIM.
%
%   K = fd3_coreRef('init', [], sim)    allocate fields, CPML psi arrays and accumulators
%   K = fd3_coreRef('run', K, nsteps)   advance nsteps time steps
%   U = fd3_coreRef('energy', K)        field energy sum(|E|^2 dt/cb + |H|^2)
%   A = fd3_coreRef('acc', K)           A{m}: Fourier field of monitor m, npts x Nw complex double
%
%   Grid (index (i,j,k) -> position in cells):
%     Ex (i+1/2, j, k)    Hx (i, j+1/2, k+1/2)
%     Ey (i, j+1/2, k)    Hy (i+1/2, j, k+1/2)
%     Ez (i, j, k+1/2)    Hz (i+1/2, j+1/2, k)
%   Non-periodic axis: node planes 1 and N are PEC; components outside the domain are held at 0.
%   Periodic axis: node N+1 is node 1.
%
%   Units um, c = eps0 = mu0 = 1, mu = 1:
%     H^{n+1/2} = H^{n-1/2} - dt*(curl_e E^n + M^n)
%     E^{n+1}   = ca.*E^n + cb.*(curl_h H^{n+1/2} - J^{n+1/2})
%     ca = (1 - s)/(1 + s), cb = (dt/eps)/(1 + s), s = sigma*dt/(2*eps)
%   curl_e uses forward differences, curl_h backward differences; cell size d(a) per axis.
%   CPML (Roden & Gedney 2000): D -> D/kappa + psi, psi = b*psi + c*D, with the H profile for
%   forward (half-cell) differences and the E profile for backward (node) differences.
%   See docs/theory.md.
%
%   Sources sim.src(q): .type 'J' or 'M', .comp 1..3, .box [i0 i1 j0 j1 k0 k1], .prof (box size),
%   .amp (1 x nmax); step n (n = 0,1,...) uses amp(n+1):
%     J: cb.*prof*amp subtracted in the E update, time (n+1/2)*dt
%     M: dt*prof*amp subtracted in the H update, time n*dt
%
%   Monitors sim.mon(m): .comp 1..6, .box, .omega (1 x Nw). Accumulates
%   F = sum f*exp(+i*omega*t)*dt (time convention exp(-i*omega*t)) in double;
%   E is sampled at t = (n+1)*dt, H at t = (n+1/2)*dt.
%
%   Other sim fields: .N .d .dt .per (1x3 logical) .cb{3} .caBox .ca{3} (may be empty)
%     .pml(a).npLo .npHi .bE .cE .kE .bH .cH .kH (kE, kH hold 1/kappa)
switch cmd
    case 'init',   K = init(arg);
    case 'run',    K = run(K, arg);
    case 'energy', K = energy(K);
    case 'acc',    K = cellfun(@gather, K.acc, 'UniformOutput', false);
    otherwise, error('fd3_coreRef: unknown command %s', cmd);
end
end

% ==========================================================================
function K = init(sim)
K.sim = sim;
proto = sim.cb{1}(1);
z = @() zeros(sim.N, 'like', proto);
K.F = {z(), z(), z(), z(), z(), z()};
K.n = 0;
% CPML: one psi per (axis, difference term), stored only inside the absorbing layers
K.P = struct();
K.pmlIdxE = cell(1, 3); K.pmlIdxH = cell(1, 3);
for a = 1:3
    p = sim.pml(a);
    if sim.per(a) || (p.npLo + p.npHi) == 0, continue; end
    n = sim.N(a);
    % E-type terms (backward differences, at nodes): 1..lo and n-hi+1..n.
    % H-type terms (forward differences, at half cells): 1..lo and n-hi..n-1.
    slabE = [1:p.npLo, n - p.npHi + 1:n];
    slabH = [1:p.npLo, n - p.npHi:n - 1];
    if p.npHi == 0, slabH = 1:p.npLo; end
    K.pmlIdxE{a} = slabE; K.pmlIdxH{a} = slabH;
    shpE = ones(1, 3); shpE(a) = numel(slabE);
    shpH = ones(1, 3); shpH(a) = numel(slabH);
    K.pc(a).bE = reshape(cast(p.bE(slabE), 'like', proto), shpE);
    K.pc(a).cE = reshape(cast(p.cE(slabE), 'like', proto), shpE);
    K.pc(a).kE = reshape(cast(p.kE(slabE), 'like', proto), shpE);
    K.pc(a).bH = reshape(cast(p.bH(slabH), 'like', proto), shpH);
    K.pc(a).cH = reshape(cast(p.cH(slabH), 'like', proto), shpH);
    K.pc(a).kH = reshape(cast(p.kH(slabH), 'like', proto), shpH);
    keys = pmlKeys(a);
    for q = 1:4
        sz = sim.N;
        if q <= 2, sz(a) = numel(slabH); else, sz(a) = numel(slabE); end   % first two: H-update terms
        K.P.(keys{q}) = zeros(sz, 'like', proto);
    end
end
% Accumulators
K.acc = cell(1, numel(sim.mon));
for m = 1:numel(sim.mon)
    b = sim.mon(m).box;
    np = (b(2)-b(1)+1) * (b(4)-b(3)+1) * (b(6)-b(5)+1);
    K.acc{m} = complex(zeros(np, numel(sim.mon(m).omega), 'like', double(proto)));   % double, same device as fields
end
end

function k = pmlKeys(a)
% Per axis: two forward differences (H update), then two backward differences (E update)
switch a
    case 1, k = {'Hy_dEz_dx', 'Hz_dEy_dx', 'Ey_dHz_dx', 'Ez_dHy_dx'};
    case 2, k = {'Hx_dEz_dy', 'Hz_dEx_dy', 'Ex_dHz_dy', 'Ez_dHx_dy'};
    case 3, k = {'Hx_dEy_dz', 'Hy_dEx_dz', 'Ex_dHy_dz', 'Ey_dHx_dz'};
end
end

% ==========================================================================
function K = run(K, nsteps)
s = K.sim;
N = s.N; per = s.per; d = s.d;
dt = cast(s.dt, 'like', K.F{1}(1));
Ex = K.F{1}; Ey = K.F{2}; Ez = K.F{3}; Hx = K.F{4}; Hy = K.F{5}; Hz = K.F{6};
K.F = {};
% Neighbour indices (non-periodic: end index repeated)
ip = fwdIdx(N(1), per(1)); im = bwdIdx(N(1), per(1));
jp = fwdIdx(N(2), per(2)); jm = bwdIdx(N(2), per(2));
kp = fwdIdx(N(3), per(3)); km = bwdIdx(N(3), per(3));
P = K.P; pc = []; if isfield(K, 'pc'), pc = K.pc; end
cb = s.cb; hasCa = ~isempty(s.ca);
if hasCa, cbx = s.caBox; end
for it = 1:nsteps
    n = K.n;                                   % E^n, H^{n-1/2} -> H^{n+1/2}, E^{n+1}
    % ---------------- H update
    dEz_dy = (Ez(:, jp, :) - Ez) / d(2);  dEy_dz = (Ey(:, :, kp) - Ey) / d(3);
    dEx_dz = (Ex(:, :, kp) - Ex) / d(3);  dEz_dx = (Ez(ip, :, :) - Ez) / d(1);
    dEy_dx = (Ey(ip, :, :) - Ey) / d(1);  dEx_dy = (Ex(:, jp, :) - Ex) / d(2);
    if ~isempty(K.pmlIdxH{2})
        [dEz_dy, P] = cpml(dEz_dy, P, 'Hx_dEz_dy', 2, K.pmlIdxH{2}, pc(2), 'H');
        [dEx_dy, P] = cpml(dEx_dy, P, 'Hz_dEx_dy', 2, K.pmlIdxH{2}, pc(2), 'H');
    end
    if ~isempty(K.pmlIdxH{3})
        [dEy_dz, P] = cpml(dEy_dz, P, 'Hx_dEy_dz', 3, K.pmlIdxH{3}, pc(3), 'H');
        [dEx_dz, P] = cpml(dEx_dz, P, 'Hy_dEx_dz', 3, K.pmlIdxH{3}, pc(3), 'H');
    end
    if ~isempty(K.pmlIdxH{1})
        [dEz_dx, P] = cpml(dEz_dx, P, 'Hy_dEz_dx', 1, K.pmlIdxH{1}, pc(1), 'H');
        [dEy_dx, P] = cpml(dEy_dx, P, 'Hz_dEy_dx', 1, K.pmlIdxH{1}, pc(1), 'H');
    end
    Hx = Hx - dt * (dEz_dy - dEy_dz);
    Hy = Hy - dt * (dEx_dz - dEz_dx);
    Hz = Hz - dt * (dEy_dx - dEx_dy);
    clear dEz_dy dEy_dz dEx_dz dEz_dx dEy_dx dEx_dy
    for q = 1:numel(s.src)
        S = s.src(q);
        if S.type ~= 'M', continue; end
        b = S.box; a = cast(S.amp(n + 1), 'like', dt);
        switch S.comp
            case 1, Hx(b(1):b(2), b(3):b(4), b(5):b(6)) = Hx(b(1):b(2), b(3):b(4), b(5):b(6)) - dt * a * S.prof;
            case 2, Hy(b(1):b(2), b(3):b(4), b(5):b(6)) = Hy(b(1):b(2), b(3):b(4), b(5):b(6)) - dt * a * S.prof;
            case 3, Hz(b(1):b(2), b(3):b(4), b(5):b(6)) = Hz(b(1):b(2), b(3):b(4), b(5):b(6)) - dt * a * S.prof;
        end
    end
    [Hx, Hy, Hz] = maskH(Hx, Hy, Hz, N, per);
    % ---------------- E update
    dHz_dy = (Hz - Hz(:, jm, :)) / d(2);  dHy_dz = (Hy - Hy(:, :, km)) / d(3);
    dHx_dz = (Hx - Hx(:, :, km)) / d(3);  dHz_dx = (Hz - Hz(im, :, :)) / d(1);
    dHy_dx = (Hy - Hy(im, :, :)) / d(1);  dHx_dy = (Hx - Hx(:, jm, :)) / d(2);
    if ~isempty(K.pmlIdxE{2})
        [dHz_dy, P] = cpml(dHz_dy, P, 'Ex_dHz_dy', 2, K.pmlIdxE{2}, pc(2), 'E');
        [dHx_dy, P] = cpml(dHx_dy, P, 'Ez_dHx_dy', 2, K.pmlIdxE{2}, pc(2), 'E');
    end
    if ~isempty(K.pmlIdxE{3})
        [dHy_dz, P] = cpml(dHy_dz, P, 'Ex_dHy_dz', 3, K.pmlIdxE{3}, pc(3), 'E');
        [dHx_dz, P] = cpml(dHx_dz, P, 'Ey_dHx_dz', 3, K.pmlIdxE{3}, pc(3), 'E');
    end
    if ~isempty(K.pmlIdxE{1})
        [dHz_dx, P] = cpml(dHz_dx, P, 'Ey_dHz_dx', 1, K.pmlIdxE{1}, pc(1), 'E');
        [dHy_dx, P] = cpml(dHy_dx, P, 'Ez_dHy_dx', 1, K.pmlIdxE{1}, pc(1), 'E');
    end
    cx = dHz_dy - dHy_dz; cy = dHx_dz - dHz_dx; cz = dHy_dx - dHx_dy;
    clear dHz_dy dHy_dz dHx_dz dHz_dx dHy_dx dHx_dy
    for q = 1:numel(s.src)
        S = s.src(q);
        if S.type ~= 'J', continue; end
        b = S.box; a = cast(S.amp(n + 1), 'like', dt);
        switch S.comp
            case 1, cx(b(1):b(2), b(3):b(4), b(5):b(6)) = cx(b(1):b(2), b(3):b(4), b(5):b(6)) - a * S.prof;
            case 2, cy(b(1):b(2), b(3):b(4), b(5):b(6)) = cy(b(1):b(2), b(3):b(4), b(5):b(6)) - a * S.prof;
            case 3, cz(b(1):b(2), b(3):b(4), b(5):b(6)) = cz(b(1):b(2), b(3):b(4), b(5):b(6)) - a * S.prof;
        end
    end
    if hasCa
        r = {cbx(1):cbx(2), cbx(3):cbx(4), cbx(5):cbx(6)};
        Ex0 = Ex(r{:}); Ey0 = Ey(r{:}); Ez0 = Ez(r{:});
    end
    Ex = Ex + cb{1} .* cx;  Ey = Ey + cb{2} .* cy;  Ez = Ez + cb{3} .* cz;
    if hasCa      % inside caBox: add (ca - 1)*E0 (E = ca*E0 + cb*curl)
        Ex(r{:}) = Ex(r{:}) + (s.ca{1} - 1) .* Ex0;
        Ey(r{:}) = Ey(r{:}) + (s.ca{2} - 1) .* Ey0;
        Ez(r{:}) = Ez(r{:}) + (s.ca{3} - 1) .* Ez0;
    end
    clear cx cy cz
    [Ex, Ey, Ez] = maskE(Ex, Ey, Ez, N, per);
    K.n = n + 1;
    % ---------------- Running DFT
    if ~isempty(s.mon)
        F = {Ex, Ey, Ez, Hx, Hy, Hz};
        for m = 1:numel(s.mon)
            M = s.mon(m); b = M.box;
            if M.comp <= 3, t = (n + 1) * s.dt; else, t = (n + 0.5) * s.dt; end
            v = double(reshape(F{M.comp}(b(1):b(2), b(3):b(4), b(5):b(6)), [], 1));   % to double before multiplying
            K.acc{m} = K.acc{m} + v * (exp(1i * M.omega * t) * s.dt);
        end
        clear F
    end
end
K.P = P;
K.F = {Ex, Ey, Ez, Hx, Hy, Hz};
end

function [D, P] = cpml(D, P, key, a, slab, pc, w)
idx = {':', ':', ':'}; idx{a} = slab;
Ds = D(idx{:});
P.(key) = pc.(['b' w]) .* P.(key) + pc.(['c' w]) .* Ds;
D(idx{:}) = pc.(['k' w]) .* Ds + P.(key);
end

function p = fwdIdx(n, per)
if per, p = [2:n, 1]; else, p = [2:n, n]; end
end
function m = bwdIdx(n, per)
if per, m = [n, 1:n-1]; else, m = [1, 1:n-1]; end
end

function [Hx, Hy, Hz] = maskH(Hx, Hy, Hz, N, per)
% Zero H outside the domain (half cell N on non-periodic axes)
if ~per(2), Hx(:, N(2), :) = 0; Hz(:, N(2), :) = 0; end
if ~per(3), Hx(:, :, N(3)) = 0; Hy(:, :, N(3)) = 0; end
if ~per(1), Hy(N(1), :, :) = 0; Hz(N(1), :, :) = 0; end
end

function [Ex, Ey, Ez] = maskE(Ex, Ey, Ez, N, per)
% Non-periodic axes: zero tangential E on the PEC planes (nodes 1 and N) and E outside the domain
if ~per(1), Ey([1 N(1)], :, :) = 0; Ez([1 N(1)], :, :) = 0; Ex(N(1), :, :) = 0; end
if ~per(2), Ex(:, [1 N(2)], :) = 0; Ez(:, [1 N(2)], :) = 0; Ey(:, N(2), :) = 0; end
if ~per(3), Ex(:, :, [1 N(3)]) = 0; Ey(:, :, [1 N(3)]) = 0; Ez(:, :, N(3)) = 0; end
end

function U = energy(K)
s = K.sim; U = 0;
for c = 1:3
    U = U + double(gather(sum(K.F{c}(:).^2 .* (s.dt ./ s.cb{c}(:)))));
    U = U + double(gather(sum(K.F{c + 3}(:).^2)));
end
end
