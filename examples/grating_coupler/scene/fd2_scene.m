function S = fd2_scene(opt)
%FD2_SCENE  2D xz cross-section of the grating coupler for the frequency-domain solver.
%   S = FD2_SCENE() builds the TE scene (Ey along y, structure invariant in y) from GCPARAMS.
%   S = FD2_SCENE(OPT) with optional fields:
%     .pml_thick   PML thickness, um
%     .x_mon       x of the mode monitor plane, um
%     .wideHalf    lateral interior +/-wideHalf, um; flux faces cutL, cutR one cell from the PML
%     .dx          grid step, um (t_si must be whole cells)
%
%   Layers, bottom to top: PML (Si) | substrate t_sub | BOX t_box | Si t_si | air_above | PML (air).
%   z = 0 at the BOX top surface; the Si top surface is at z = t_si.
%   Along x: PML | output waveguide (220 nm Si slab) over fd2_wg_side | design region [-L/2, L/2]
%   | air up to +lateral_half | PML. The waveguide extends from x = -L/2 into the PML.
%   Ey sits at cell centers; one design pixel per cell (pixel center = Ey node). Material
%   boundaries fall on cell faces.
%
%   Sources and monitors (positions from GCPARAMS):
%     fiber    current row Jy = exp(-(x - xc)^2 / w0^2) at src_height above the Si top, flat phase,
%              normal incidence, xc = 0, non-PML columns only
%     port     one-sided mode source at x = fd2_x_port (TF/SF, see FD2_PORTSOURCE)
%     monitors modal overlap at fd2_x_mon, reflection into the waveguide at fd2_x_wgref,
%              reflection back into the fiber at fd2_z_refl above the Si top
%     power-budget box: left fd2_x_fluxL, right fd2_x_fluxR, bottom fd2_z_subpl below the BOX,
%              top fd2_z_refl
%
%   See also GCPARAMS, FD2_PORTSOURCE.
if nargin < 1, opt = struct(); end
P = gcParams();
S.P = P;
d = P.dx;
if isfield(opt, 'dx'), d = opt.dx; end
S.dx = d; S.dz = d;
pmlT = P.fd2_pml_thick;  if isfield(opt, 'pml_thick'), pmlT = opt.pml_thick; end
xMon = P.fd2_x_mon;      if isfield(opt, 'x_mon'), xMon = opt.x_mon; end

nP = round(pmlT / d);
nDes = round(P.L_design / d);
assert(abs(nDes * d - P.L_design) < 1e-9, 'design length must be whole cells');
assert(abs(P.pixel - d) < 1e-12 || isfield(opt, 'dx'), 'pixel size must equal the grid step');
nWg = round(P.fd2_wg_side / d);
nR = round((P.lateral_half - P.L_design / 2) / d);
if isfield(opt, 'wideHalf')
    nWg = round((opt.wideHalf - P.L_design / 2) / d);
    nR = nWg;
end
S.nP = nP; S.nDes = nDes; S.nWg = nWg; S.nR = nR;
S.Nx = 2 * nP + nWg + nDes + nR;
S.iDes = (nP + nWg + 1:nP + nWg + nDes)';
S.xs = ((1:S.Nx)' - S.iDes(1)) * d - P.L_design / 2 + d / 2;

nSub = round(P.t_sub / d); nBox = round(P.t_box / d);
nSi = round(P.t_si / d); nAir = round(P.air_above / d);
assert(abs(nSi * d - P.t_si) < 1e-9, 't_si must be a multiple of dz');
S.nSi = nSi;
S.Nz = 2 * nP + nSub + nBox + nSi + nAir;
S.kBox0 = nP + nSub + 1;                 % lowest BOX row
S.kSi = (S.kBox0 + nBox:S.kBox0 + nBox + nSi - 1)';
S.kSiTop = S.kSi(end);
S.zs = ((1:S.Nz)' - S.kSi(1)) * d + d / 2;   % z = 0 at the Si layer bottom

% Background permittivity (real)
eb = P.eps_air * ones(S.Nx, S.Nz);
eb(:, 1:S.kBox0 - 1) = P.eps_si;                     % substrate, including the lower PML
eb(:, S.kBox0:S.kSi(1) - 1) = P.eps_sio2;            % BOX
iWg = 1:S.iDes(1) - 1;                               % output waveguide: everything left of the design region
eb(iWg, S.kSi) = P.eps_si;
assert(strcmp(P.outside_material, 'air'));           % right of the design region: air
S.eps_bg = eb;
[ii, kk] = ndgrid(S.iDes, S.kSi);
S.desIdx = sub2ind([S.Nx S.Nz], ii, kk);             % nDes x nSi

% Fiber source
S.lam0 = P.lam0;
S.w0 = P.mfd / 2;
assert(P.theta_deg == 0, 'only normal incidence (theta_deg = 0) is supported');
S.xc = 0;
S.kSrc = S.kSiTop + round(P.src_height / d);
S.inX = (nP + 1:S.Nx - nP)';                          % non-PML columns
S.inZ = (nP + 1:S.Nz - nP)';
S.Jfib = zeros(S.Nx, 1);
S.Jfib(S.inX) = exp(-((S.xs(S.inX) - S.xc) / S.w0).^2);

% Monitor planes
col = @(x) round((x - S.xs(1)) / d) + 1;            % column nearest to x
cut = @(x) round((x - S.xs(1) - d / 2) / d) + 1;     % face between columns i and i+1 nearest to x
S.iMon = col(xMon);
S.iPort = col(P.fd2_x_port);
S.iRef = col(P.fd2_x_wgref);
S.cutL = cut(P.fd2_x_fluxL);
S.cutR = cut(P.fd2_x_fluxR);
if isfield(opt, 'wideHalf')   % wide box: flux faces one cell from the PML
    S.cutL = nP + 1; S.cutR = S.Nx - nP - 1;
end
S.kRef = S.kSiTop + round(P.fd2_z_refl / d);         % top face: between rows kRef and kRef+1
S.cutB = S.kBox0 - round(P.fd2_z_subpl / d) - 1;     % bottom face: between rows cutB and cutB+1
assert(S.kRef + 1 <= S.Nz - nP && S.kRef > S.kSrc, 'reflection plane must lie above the source and below the PML');
assert(S.cutB > nP, 'substrate flux plane must lie above the PML');
if ~isfield(opt, 'wideHalf')
    assert(S.cutL > nP && S.iRef < S.iPort && S.iPort < S.iMon && S.iMon < S.iDes(1), ...
        'left side order must be PML < flux plane < wgref < port < monitor < design');
    assert(S.cutL < S.iRef - 1, 'flux plane must lie left of the reflection plane');
end
S.xMon = S.xs(S.iMon);
S.key = sprintf('d%.4f_p%d_w%d_r%d', d, nP, nWg, nR);
end
