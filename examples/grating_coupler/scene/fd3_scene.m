function S = fd3_scene(opt)
%FD3_SCENE  Geometry of the 3D grating-coupler scene: grid, layers, waveguide, design region, CPML.
%   S = FD3_SCENE() builds the production scene (half domain, PEC symmetry plane at y = 0) from
%   GCPARAMS and FD3_PARAMS.
%   S = FD3_SCENE(OPT) overrides any default with the fields of OPT, e.g.:
%     .half (true)          compute y >= 0 only; y = 0 is a PEC symmetry plane
%     .periodicY            thin slice: y-periodic, one node; design invariant along y
%     .d [dx dy dz]         grid step, um (default gcParams dx on all axes)
%     .npml                 CPML thickness in cells (default fd3_npml)
%     .L .W                 design region length (x) and width (y), um
%     .wg_side .right       distance from the design region to the left / right CPML, um
%     .yb                   non-CPML y extent: [0, yb] (half) or [-yb, yb] (full)
%     .t_sub .t_box .t_si .air    layer thicknesses, um
%     .wg_width             output waveguide width, um
%     .z_src .z_refl        source / reflection plane height above the Si top surface, um
%     .z_sub                substrate plane depth below the BOX bottom, um
%     .x_mon .x_monscan .x_wgref .x_fluxL .x_fluxR .y_fluxS    monitor plane positions, um
%     .w0 .lam0             fiber beam waist radius and wavelength, um
%     .mode_margin          margin of the mode window around the waveguide, um
%     .wgThrough            waveguide runs straight through the design region (reference run W0)
%     .vacuum               whole box is vacuum (reference run E0)
%
%   Coordinates: x and y centered on the design region, z = 0 at the BOX top surface; nodes
%   x(i) = x0 + (i-1)*dx. Cell (i,j,k) is [x(i),x(i+1)] x [y(j),y(j+1)] x [z(k),z(k+1)]; array
%   layout as in FD3_COREREF. All layer thicknesses, L, W/2 and wg_width/2 must be whole cells.
%   S.key encodes the full geometry and dt and is used as a cache key.
%
%   See also FD3_PARAMS, FD3_CPML, FD3_MATERIAL, FD3_COARSEOPT.
if nargin < 1, opt = struct(); end
Q = fd3_params();
g = struct('half', true, 'periodicY', false, 'd', Q.dx * [1 1 1], 'npml', Q.fd3_npml, ...
    'L', Q.L_design, 'W', Q.W_design, 'wg_side', Q.fd3_wg_side, ...
    'right', Q.lateral_half - Q.L_design / 2, 'yb', Q.lateral_half, ...
    't_sub', Q.t_sub, 't_box', Q.t_box, 't_si', Q.t_si, 'air', Q.air_above, ...
    'wg_width', Q.wg_width, 'z_src', Q.src_height, 'z_refl', Q.fd3_z_refl, 'z_sub', Q.fd3_z_subpl, ...
    'x_mon', Q.fd3_x_mon, 'x_monscan', Q.fd3_x_monscan, 'x_wgref', Q.fd3_x_wgref, ...
    'x_fluxL', Q.fd3_x_fluxL, 'x_fluxR', Q.fd3_x_fluxR, 'y_fluxS', Q.fd3_y_fluxS, ...
    'w0', Q.w0, 'lam0', Q.lam0, 'mode_margin', Q.fd3_mode_margin, ...
    'pml_m', Q.fd3_pml_m, 'pml_kappa', Q.fd3_pml_kappa, 'pml_alpha', Q.fd3_pml_alpha, ...
    'eps_si', Q.eps_si, 'eps_ox', Q.eps_sio2, 'eps_air', Q.eps_air, 'wgThrough', false, 'vacuum', false);
fn = fieldnames(opt);
for q = 1:numel(fn), g.(fn{q}) = opt.(fn{q}); end
if g.periodicY, g.half = false; end
d = g.d(:)';
S.g = g; S.d = d;
S.lam0 = g.lam0; S.w0 = g.w0;
S.eps = struct('si', g.eps_si, 'ox', g.eps_ox, 'air', g.eps_air);

% ---- Layers and design region must be whole cells
chk = @(v, h, what) assert(abs(v / h - round(v / h)) < 1e-9, 'fd3_scene: %s = %g is not a multiple of the grid step %g', what, v, h);
chk(g.t_si, d(3), 't_si'); chk(g.t_box, d(3), 't_box'); chk(g.t_sub, d(3), 't_sub'); chk(g.air, d(3), 'air');
chk(g.L, d(1), 'L'); chk(g.wg_side, d(1), 'wg_side'); chk(g.right, d(1), 'right');
if ~g.periodicY, chk(g.W / 2, d(2), 'W/2'); chk(g.yb, d(2), 'yb'); chk(g.wg_width / 2, d(2), 'wg_width/2'); end

np = g.npml;
% ---- x
xa = -g.L / 2 - g.wg_side; xb = g.L / 2 + g.right;
Nx = round((xb - xa) / d(1)) + 2 * np + 1;
S.x = xa - np * d(1) + (0:Nx - 1)' * d(1);
% ---- y
if g.periodicY
    Ny = 1; S.y = 0; npy = [0 0];
elseif g.half
    Ny = round(g.yb / d(2)) + np + 1; S.y = (0:Ny - 1)' * d(2); npy = [0 np];
else
    Ny = 2 * round(g.yb / d(2)) + 2 * np + 1; S.y = -g.yb - np * d(2) + (0:Ny - 1)' * d(2); npy = [np np];
end
% ---- z
za = -(g.t_box + g.t_sub); zb = g.t_si + g.air;
Nz = round((zb - za) / d(3)) + 2 * np + 1;
S.z = za - np * d(3) + (0:Nz - 1)' * d(3);
S.N = [Nx Ny Nz];
S.per = [false g.periodicY false];
S.npml = [np np npy np np];
S.half = g.half;

% ---- Cell centers and background permittivity
xc = S.x(1:end - 1) + d(1) / 2;
if g.periodicY, yc = 0; else, yc = S.y(1:end - 1) + d(2) / 2; end
zc = S.z(1:end - 1) + d(3) / 2;
S.xc = xc; S.yc = yc; S.zc = zc;
[X, Y, Z] = ndgrid(xc, yc, zc);
E = g.eps_air * ones(size(X));
E(Z < -g.t_box) = g.eps_si;                       % substrate
E(Z > -g.t_box & Z < 0) = g.eps_ox;               % BOX
inLayer = Z > 0 & Z < g.t_si;
wg = inLayer & X < -g.L / 2 & abs(Y) < g.wg_width / 2;
if g.periodicY, wg = inLayer & X < -g.L / 2; end  % thin slice: waveguide becomes a slab
if g.wgThrough                                    % straight waveguide through the design region to +x
    wg = inLayer & abs(Y) < g.wg_width / 2;
    if g.periodicY, wg = inLayer; end
end
E(wg) = g.eps_si;
if g.vacuum, E(:) = 1; end                        % vacuum reference
S.epsBg = E;                                      % design region is air here; filled by fd3_material
% Design cells
iD = find(abs(xc) < g.L / 2);
if g.periodicY, jD = 1; else, jD = find(abs(yc) < g.W / 2); end
kD = find(zc > 0 & zc < g.t_si);
S.desBox = [iD(1) iD(end) jD(1) jD(end) kD(1) kD(end)];
S.nPix = [numel(iD) numel(jD)];                   % one pixel per cell
assert(numel(kD) == round(g.t_si / d(3)), 'fd3_scene: wrong number of cells in the Si layer');
clear X Y Z E wg inLayer

% ---- Node indices of source and monitor planes
nodeX = @(v) idxOf(S.x, v, 'x'); nodeZ = @(v) idxOf(S.z, v, 'z');
S.iDesL = nodeX(-g.L / 2); S.iDesR = nodeX(g.L / 2);
S.iMon = nodeX(g.x_mon);
S.iMonScan = arrayfun(nodeX, g.x_monscan);
S.iWgref = nodeX(g.x_wgref);
S.iFluxL = nodeX(g.x_fluxL); S.iFluxR = nodeX(g.x_fluxR);
S.kSi0 = nodeZ(0); S.kSi1 = nodeZ(g.t_si);
S.kSrc = nodeZ(g.t_si + g.z_src);
S.kPin = S.kSrc - 1;
S.kRefl = nodeZ(g.t_si + g.z_refl);
S.kSub = nodeZ(-g.t_box - g.z_sub);
if g.periodicY
    S.jFluxS = []; S.jFlux0 = 1; S.jFlux1 = 1;
elseif g.half
    S.jFluxS = idxOf(S.y, g.y_fluxS, 'y'); S.jFlux0 = 1; S.jFlux1 = S.jFluxS;
else
    S.jFluxS = idxOf(S.y, g.y_fluxS, 'y'); S.jFlux0 = idxOf(S.y, -g.y_fluxS, 'y'); S.jFlux1 = S.jFluxS;
end
assert(S.kRefl > S.kSrc && S.kSrc < Nz - np && S.kSub > np + 1, 'fd3_scene: invalid source, reflection or substrate plane position');
% Non-CPML node ranges
S.inX = [np + 1, Nx - np];
S.inY = [1 + npy(1), Ny - npy(2)];
S.inZ = [np + 1, Nz - np];
% Mode window (yz section of the monitor plane): waveguide plus mode_margin on each side
if g.periodicY
    S.modeY = [1 1];
elseif g.half
    S.modeY = [1, idxOf(S.y, g.wg_width / 2 + g.mode_margin, 'y')];
else
    S.modeY = [idxOf(S.y, -g.wg_width / 2 - g.mode_margin, 'y'), idxOf(S.y, g.wg_width / 2 + g.mode_margin, 'y')];
end
S.modeZ = [max(np + 1, nodeZ(-g.mode_margin)), min(Nz - np, nodeZ(g.t_si + g.mode_margin))];

% ---- Time step (Courant)
S.dt = Q.courant / sqrt(sum(1 ./ d.^2));
if g.periodicY, S.dt = Q.courant / sqrt(1 / d(1)^2 + 1 / d(3)^2 + 1 / d(2)^2); end
% ---- CPML coefficients
S.pml = fd3_cpml(S.N, d, S.dt, S.npml, 2 * pi / g.lam0, g.pml_m, g.pml_kappa, g.pml_alpha);
% Cache key: readable summary, then a full serialization of g and dt.
S.key = sprintf('N%d_%d_%d_d%g_%g_%g_h%d_p%d_np%d_wg%d_v%d|g{%s}|dt=%s', S.N, d, S.half, g.periodicY, np, ...
    g.wgThrough, g.vacuum, geomKey(g), num2str(S.dt, 17));
end

function k = geomKey(g)
% Fields in sorted order; numbers and logicals via mat2str(v, 17), strings as is.
k = '';
f = sort(fieldnames(g));
for q = 1:numel(f)
    v = g.(f{q});
    if isnumeric(v) || islogical(v), v = mat2str(v, 17); else, v = char(string(v)); end
    k = [k f{q} '=' v ';']; %#ok<AGROW>
end
end

function i = idxOf(v, x, name)
i = round((x - v(1)) / (v(2) - v(1))) + 1;
assert(i >= 1 && i <= numel(v) && abs(v(i) - x) < 1e-9, 'fd3_scene: %s = %g is not on a node', name, x);
end
