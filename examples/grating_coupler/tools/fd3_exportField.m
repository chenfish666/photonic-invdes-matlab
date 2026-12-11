function info = fd3_exportField(designFile, outDir, prefix, opt)
%FD3_EXPORTFIELD  Export the 3D forward field of a binarized design for ParaView.
%   INFO = FD3_EXPORTFIELD(DESIGNFILE, OUTDIR, PREFIX) runs one forward (fiber-excited) simulation of
%   the binarized nominal design with an extra single-frequency (lam0) DFT monitor of Ex, Ey, Ez over a
%   cropped box, and writes PREFIX_field.vti, PREFIX_slice_*.png and PREFIX_field_info.mat to OUTDIR.
%   Source, scene, materials, tolerance and step limit are those of the engine CE measurement; the
%   extra monitor is appended to Ctx.M.scan.
%   INFO = FD3_EXPORTFIELD(..., OPT) with options:
%     .cfgFile     run configuration (run_config.mat); uses cfg.obj.sim, cfg.params, cfg.P
%     .S           scene (default fd3_scene())
%     .sim         simulation options (default cfg.obj.sim, else struct('core','mex','prec','single'));
%                  when given, used as is apart from .tol / .maxSteps
%     .params      fd3_params overrides (default cfg.params)
%     .P           gcParams overrides, applied after cfg.P
%     .tol         residual tolerance (default production value fd3_params().fd3_resid_tol_opt)
%     .maxSteps    step limit (default production value fd3_params().fd3_max_steps_loop)
%     .cacheDir    context cache directory (default OUTDIR/ctxcache)
%     .gpu         MATLAB gpuDevice index, used with the MEX core (default 1)
%     .c           variant: 1 eroded, 2 nominal, 3 dilated (default 2)
%     .xLim        [x0 x1] crop in x, um (default [x_mon - 1, L/2 + 0.5])
%     .yMax        crop |y| < yMax, um (default min(W/2 + 0.5, inner edge of the y PML))
%     .zLim        [z0 z1] crop in z, um (default [bottom of the mode window, source plane + 0.4])
%     .ds          [dx dy dz] block-averaging factors (default [2 2 1]). [1 1 1] = full resolution,
%                  about 2.2 GB for the production crop
%     .xSlice      x of the yz slice, um (default x_mon, the output-waveguide monitor plane)
%     .compareCE   reference CE; INFO.relDiffCE is the relative difference to it
%     .copyDir     also copy the PNG files to this directory
%
%   Inputs
%     DESIGNFILE  .mat with xi (half domain, size S.nPix; xi = 0 silicon, xi = 1 air), or xi itself
%   Outputs
%     INFO   struct with CE, CE_field, desErr, run statistics, grid geometry and file names
%
%   Fields are complex amplitudes in the exp(-i*omega*t) convention, scaled by 1/sqrt(Ctx.Pin(1))
%   (|E|^2 per unit incident power, arbitrary units).
%   E components are averaged from their Yee edges to cell centers (4 points each) and mirrored to
%   y < 0 using the PEC symmetry plane at y = 0 (Ey even, Ex and Ez odd). Coordinates in um as in
%   fd3_scene (x, y origin at the design-region center, z = 0 at the top of the BOX). The .vti
%   CellData arrays are E2, ReEx, ImEx, ReEy, ImEy, ReEz, ImEz and eps (cell permittivity, binarized
%   design). Downsampling is a block mean of each array; E2 is the mean of |E|^2.
%
%   Consistency checks (in INFO and printed):
%     CE         engine CE (fd3_measOne) of this forward run
%     CE_field   modal overlap recomputed with Ey, Ez at the monitor plane taken from the exported
%                array (H from the engine monitor)
%     desErr     max relative difference to the engine design-region monitor
%
%   See also FD3_EXPORTDESIGN, FD3_HARDCE, FD3_MEASONE.
if nargin < 4, opt = struct(); end
t0 = tic;
if ~isfolder(outDir), mkdir(outDir); end
if ischar(designFile) || isstring(designFile), m = load(designFile, 'xi'); xi = m.xi; else, xi = designFile; end
% ---- Settings (as in fd3_measureCkptHard / fd3_hardCE)
cfg = struct();
if isfield(opt, 'cfgFile') && ~isempty(opt.cfgFile), c = load(opt.cfgFile, 'cfg'); cfg = c.cfg; end
S = getf(opt, 'S', []); if isempty(S), S = fd3_scene(); end
assert(S.half && ~S.per(2), 'fd3_exportField: requires a half-domain scene');
g = S.g;
P = gcParams();
if isfield(cfg, 'P') && ~isempty(cfg.P), fn = fieldnames(cfg.P); for q = 1:numel(fn), P.(fn{q}) = cfg.P.(fn{q}); end, P.eta_xi = 1 - P.eta_solid; end
if isfield(opt, 'P') && ~isempty(opt.P), fn = fieldnames(opt.P); for q = 1:numel(fn), P.(fn{q}) = opt.P.(fn{q}); end, end
P.R_filter = P.filter_R;
Qe = fd3_params();
prm = getf(opt, 'params', getf(cfg, 'params', struct()));
fp = fieldnames(prm); for q = 1:numel(fp), Qe.(fp{q}) = prm.(fp{q}); end
so0 = getf(opt, 'sim', []);
if isempty(so0), if isfield(cfg, 'obj') && isfield(cfg.obj, 'sim'), so0 = cfg.obj.sim; else, so0 = struct('core', 'mex', 'prec', 'single'); end, end
so = so0;
if isfield(opt, 'sim')                         % user sim: apply only explicit tol / maxSteps
    if isfield(opt, 'tol'), so.tol = opt.tol; end
    if isfield(opt, 'maxSteps'), so.maxSteps = opt.maxSteps; end
else                                           % production tolerances
    so.tol = getf(opt, 'tol', Qe.fd3_resid_tol_opt); so.maxSteps = getf(opt, 'maxSteps', Qe.fd3_max_steps_loop);
end
cacheDir = getf(opt, 'cacheDir', fullfile(outDir, 'ctxcache'));
if ~isfolder(cacheDir), mkdir(cacheDir); end
co = struct('cacheDir', cacheDir, 'sim', so0);
c = getf(opt, 'c', 2);
useGPU = strcmp(getf(so, 'core', ''), 'mex') || getf(so, 'useGPU', false);
if useGPU, gd = gpuDevice(getf(opt, 'gpu', 1)); fprintf('GPU: %s (UUID %s)\n', gd.Name, gd.UUID); end

% ---- Design -> pixel permittivity (as in fd3_hardCE)
assert(isequal(size(xi), S.nPix), 'fd3_exportField: xi is %s, expected %s', mat2str(size(xi)), mat2str(S.nPix));
xt = conicFilter([fliplr(xi), xi], P.R_filter, P.pixel);
xb = binarize(xt, P.eta_xi(c));
epsF = epsInterp(xb, P.eps_si, P.eps_air);
epsPix = fd3_halfMap('pick', epsF, 'half');

% ---- Crop box (cell indices; half domain y >= 0)
ds = getf(opt, 'ds', [2 2 1]);
xLim = getf(opt, 'xLim', [S.x(S.iMon) - 1, g.L / 2 + 0.5]);
yMax = getf(opt, 'yMax', min(g.W / 2 + 0.5, S.y(S.inY(2))));
zLim = getf(opt, 'zLim', [S.z(S.modeZ(1)), S.z(S.kSrc) + 0.4]);
ii = find(S.xc > xLim(1) & S.xc < xLim(2));
jj = find(S.yc > 0 & S.yc < yMax);
kk = find(S.zc > zLim(1) & S.zc < zLim(2));
ii = ii(1:floor(numel(ii) / ds(1)) * ds(1)); jj = jj(1:floor(numel(jj) / ds(2)) * ds(2)); kk = kk(1:floor(numel(kk) / ds(3)) * ds(3));
assert(jj(1) == 1 && S.x(S.iMon) >= S.x(ii(1)) && S.x(S.iMon) <= S.x(ii(end) + 1), 'fd3_exportField: crop box must contain y = 0 and x_mon');
cb = [ii(1) ii(end) jj(1) jj(end) kk(1) kk(end)];
nc = [numel(ii) numel(jj) numel(kk)];
B = fd3_edgeBox(S, cb);
fprintf('crop x %g..%g, y 0..%g (half), z %g..%g um; %d x %d x %d cells (half), ds %s\n', S.x(ii(1)), S.x(ii(end) + 1), S.y(jj(end) + 1), S.z(kk(1)), S.z(kk(end) + 1), nc, mat2str(ds));

% ---- Simulate; extra monitor appended to Ctx.M.scan
Ctx = fd3_context(S, co);
mat = fd3_material(S, epsPix, zeros(size(epsPix)), struct('prec', getf(so, 'prec', 'double')));
Ctx2 = Ctx;
ex = Ctx.M.scan(1);
ex.mon = struct('comp', {1, 2, 3}, 'box', {B{1}, B{2}, B{3}}, 'omega', {Ctx.M.w0, Ctx.M.w0, Ctx.M.w0}, 'slot', {0, 0, 0});
Ctx2.M.scan(end + 1) = ex;
fwd = fd3_runOne(S, mat, 'fwd', Ctx2, so);
fprintf('fwd: steps %d resid %.3e (tol %g) sim %.0f s\n', fwd.R.steps, fwd.R.resid, so.tol, fwd.R.seconds);
Mx = fwd.M.scan(end).mon; stepsRun = fwd.R.steps; residRun = fwd.R.resid; simSec = fwd.R.seconds;
A = fwd.R.A;
fwdE = fwd; fwdE.M = Ctx.M;                       % engine M with mon, top, srcE of this run
fwdE.M.mon = fwd.M.mon; fwdE.M.top = fwd.M.top; fwdE.M.srcE = fwd.M.srcE;
mm = fd3_measOne(Ctx, fwdE, [], 1);
CE = mm.CE;
raw = cell(1, 3);
for q = 1:3
    bx = B{q}; n = [bx(2) - bx(1), bx(4) - bx(3), bx(6) - bx(5)] + 1;
    raw{q} = reshape(A{Mx(q).slot}(:, 1), n);
end

% ---- Check: compare with the engine design-region monitor
desErr = zeros(1, 3);
Bd = fd3_edgeBox(S);
for q = 1:3
    nd = [Bd{q}(2) - Bd{q}(1), Bd{q}(4) - Bd{q}(3), Bd{q}(6) - Bd{q}(5)] + 1;
    Dq = reshape(A{fwd.des.slot(q)}(:, 1), nd);
    o = [Bd{q}(1) - B{q}(1), Bd{q}(3) - B{q}(3), Bd{q}(5) - B{q}(5)];
    assert(all(o >= 0), 'fd3_exportField: design region outside the crop box');
    Rq = raw{q}(o(1) + (1:nd(1)), o(2) + (1:nd(2)), o(3) + (1:nd(3)));
    desErr(q) = max(abs(Rq(:) - Dq(:))) / max(abs(Dq(:)));
end
% ---- Check: modal overlap with monitor-plane E taken from the crop
Fp = fd3_planeMon('fields', fwd.M.mon, A, 1);
ix = S.iMon - B{2}(1) + 1;
jm = S.modeY(2); kz = S.modeZ;
Eb = raw{2}(ix, 1:jm - 1, kz(1) - B{2}(5) + 1:kz(2) - B{2}(5) + 1);
Ec = raw{3}(ix, 1:jm, kz(1) - B{3}(5) + 1:kz(2) - 1 - B{3}(5) + 1);
assert(numel(Eb) == numel(Fp.Eb) && numel(Ec) == numel(Fp.Ec), 'fd3_exportField: monitor-plane sample count mismatch');
errEb = max(abs(Eb(:) - Fp.Eb(:))) / max(abs(Fp.Eb(:))); errEc = max(abs(Ec(:) - Fp.Ec(:))) / max(abs(Fp.Ec(:)));
F2 = Fp; F2.Eb = Eb(:); F2.Ec = Ec(:);
o = fd3_planeMon('overlap', F2, Ctx.Mo(1).mon(1), -1);
CEf = o{1} / Ctx.Pin(1);

% ---- Edge -> cell center, normalize, mirror, downsample
nrm = 1 / sqrt(Ctx.Pin(1));
Ec3 = cell(1, 3);
Ec3{1} = 0.25 * (raw{1}(:, 1:end - 1, 1:end - 1) + raw{1}(:, 2:end, 1:end - 1) + raw{1}(:, 1:end - 1, 2:end) + raw{1}(:, 2:end, 2:end));
Ec3{2} = 0.25 * (raw{2}(1:end - 1, :, 1:end - 1) + raw{2}(2:end, :, 1:end - 1) + raw{2}(1:end - 1, :, 2:end) + raw{2}(2:end, :, 2:end));
Ec3{3} = 0.25 * (raw{3}(1:end - 1, 1:end - 1, :) + raw{3}(2:end, 1:end - 1, :) + raw{3}(1:end - 1, 2:end, :) + raw{3}(2:end, 2:end, :));
clear raw A fwd fwdE
for q = 1:3, Ec3{q} = single(Ec3{q} * nrm); end
assert(isequal(size(Ec3{1}), nc) && isequal(size(Ec3{2}), nc) && isequal(size(Ec3{3}), nc), 'fd3_exportField: wrong cell-center array size');
E2h = abs(Ec3{1}).^2 + abs(Ec3{2}).^2 + abs(Ec3{3}).^2;            % half domain, full resolution (for PNG)
% cell permittivity, binarized design region (as in fd3_exportDesign)
C = S.epsBg; bd = S.desBox; nk = bd(6) - bd(5) + 1;
C(bd(1):bd(2), bd(3):bd(4), bd(5):bd(6)) = repmat(reshape(epsPix, S.nPix(1), S.nPix(2)), 1, 1, nk);
epsH = single(C(ii, jj, kk)); clear C
sgn = [-1 1 -1];                                               % parity at the PEC plane y = 0: Ex odd, Ey even, Ez odd
xc = S.xc(ii); yh = S.yc(jj); zc = S.zc(kk); yc = [-flipud(yh(:)); yh(:)];
% Slices at full resolution
iX = find(xc >= getf(opt, 'xSlice', S.x(S.iMon)), 1);
[~, kS] = min(abs(zc - g.t_si / 2));
Sl = struct();
Sl.x = xc; Sl.y = yc; Sl.z = zc; Sl.xSlice = xc(iX); Sl.zSlice = zc(kS);
fld = {'E2', 'ReEy'};
for f = 1:2
    if f == 1, V = E2h; else, V = real(Ec3{2}); end
    Sl.(fld{f}).xz = mirrorY(squeeze(V(:, 1, :)), 1, true);        % xz slice at y = +dy/2, the cell center nearest y = 0
    Sl.(fld{f}).xy = mirrorY(squeeze(V(:, :, kS)), 2, false);
    Sl.(fld{f}).yz = mirrorY(squeeze(V(iX, :, :)), 1, false);
end
Sl.eps.xz = mirrorY(squeeze(epsH(:, 1, :)), 1, true); Sl.eps.xy = mirrorY(squeeze(epsH(:, :, kS)), 2, false);
Sl.eps.yz = mirrorY(squeeze(epsH(iX, :, :)), 1, false);
% Downsample on the half domain (blocks do not cross y = 0)
arr = struct();
arr.E2 = blockMean(E2h, ds); clear E2h
for q = 1:3
    nm = {'Ex', 'Ey', 'Ez'};
    arr.(['Re' nm{q}]) = blockMean(real(Ec3{q}), ds); arr.(['Im' nm{q}]) = blockMean(imag(Ec3{q}), ds);
end
arr.eps = blockMean(epsH, ds);
clear Ec3 epsH
names = {'E2', 'ReEx', 'ImEx', 'ReEy', 'ImEy', 'ReEz', 'ImEz', 'eps'};
odd = struct('E2', 1, 'ReEx', -1, 'ImEx', -1, 'ReEy', 1, 'ImEy', 1, 'ReEz', -1, 'ImEz', -1, 'eps', 1);
for q = 1:numel(names)
    a = arr.(names{q}); arr.(names{q}) = cat(2, odd.(names{q}) * flip(a, 2), a);
end
dd = S.d .* ds;
org = [S.x(ii(1)), -S.y(jj(end) + 1), S.z(kk(1))];                 % lower corner node of the crop
dims = size(arr.E2);
vti = fullfile(outDir, [prefix '_field.vti']);
writeVTI(vti, arr, names, dims, dd, org);

% ---- PNG
png = writeSlices(outDir, prefix, Sl);

fprintf('CE (engine, this run) = %.8f\n', CE);
fprintf('CE_field (monitor E from crop) = %.8f, rel diff %.2e; Eb/Ec rel diff %.2e / %.2e\n', CEf, abs(CEf - CE) / CE, errEb, errEc);
fprintf('design-region rel diff (Ex Ey Ez) = %.2e %.2e %.2e\n', desErr);
relDiff = NaN;
if isfield(opt, 'compareCE'), relDiff = (CE - opt.compareCE) / opt.compareCE; fprintf('rel diff to compareCE = %.8f: %.3e\n', opt.compareCE, relDiff); end
info = struct('CE', CE, 'CE_field', CEf, 'relDiffFieldCE', abs(CEf - CE) / CE, 'errEb', errEb, 'errEc', errEc, 'desErr', desErr, ...
    'compareCE', getf(opt, 'compareCE', NaN), 'relDiffCE', relDiff, 'steps', stepsRun, 'resid', residRun, 'simSeconds', simSec, 'tol', so.tol, 'maxSteps', so.maxSteps, ...
    'normalization', 'E / sqrt(Ctx.Pin(1)): unit incident power', 'Pin', Ctx.Pin(1), 'ds', ds, 'dims', dims, 'spacing', dd, 'origin', org, ...
    'cropCells', cb, 'extentUm', [S.x(ii(1)) S.x(ii(end) + 1); -S.y(jj(end) + 1) S.y(jj(end) + 1); S.z(kk(1)) S.z(kk(end) + 1)], ...
    'arrays', {names}, 'vti', vti, 'png', {png}, 'xSlice', Sl.xSlice, 'zSlice', Sl.zSlice, 'ctxKey', Ctx.key, 'seconds', toc(t0));
save(fullfile(outDir, [prefix '_field_info.mat']), '-struct', 'info');
if isfield(opt, 'copyDir')
    if ~isfolder(opt.copyDir), mkdir(opt.copyDir); end
    for q = 1:numel(png), copyfile(png{q}, opt.copyDir); end
end
end

function v = getf(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end

function V = blockMean(A, ds)
if all(ds == 1), V = A; return, end
n = size(A);
V = reshape(A, ds(1), n(1) / ds(1), ds(2), n(2) / ds(2), ds(3), n(3) / ds(3));
V = squeeze(mean(mean(mean(V, 1), 3), 5));
end

function M = mirrorY(V, dimY, evenOnly) %#ok<INUSD>
% Mirror a half-domain slice along dimension dimY; evenOnly = true returns V unchanged (xz slice).
if evenOnly, M = V; else, M = cat(dimY, flip(V, dimY), V); end
end

function png = writeSlices(outDir, prefix, Sl)
png = {};
specs = {'E2', 'xz', 'E2'; 'E2', 'xy', 'E2'; 'E2', 'yz', 'E2'; 'ReEy', 'xz', 'ReEy'; 'ReEy', 'xy', 'ReEy'; 'ReEy', 'yz', 'ReEy'};
for q = 1:size(specs, 1)
    f = specs{q, 1}; pl = specs{q, 2};
    switch pl
        case 'xz', ax1 = Sl.x; ax2 = Sl.z; xl = 'x (\mum)'; yl = 'z (\mum)';
        case 'xy', ax1 = Sl.x; ax2 = Sl.y; xl = 'x (\mum)'; yl = 'y (\mum)';
        case 'yz', ax1 = Sl.y; ax2 = Sl.z; xl = 'y (\mum)'; yl = 'z (\mum)';
    end
    V = Sl.(f).(pl); Ve = Sl.eps.(pl);
    if strcmp(f, 'E2')
        Z = log10(max(V, realmin('single'))); zm = max(Z(:)); Z(Z < zm - 4) = zm - 4; cl = [zm - 4 zm]; cbl = 'log_{10}|E|^2';
    else
        a = max(abs(V(:))); Z = V; cl = [-a a] * 0.5; cbl = 'Re E_y';
    end
    fg = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 600]);
    imagesc(ax1, ax2, Z'); set(gca, 'YDir', 'normal'); axis image; clim(cl);
    if strcmp(f, 'ReEy'), colormap(gca, redblue()); end
    cb = colorbar; ylabel(cb, cbl); xlabel(xl); ylabel(yl);
    hold on; lvl = (max(Ve(:)) + min(Ve(:))) / 2;
    if max(Ve(:)) > min(Ve(:)), contour(ax1, ax2, Ve', [lvl lvl], 'k', 'LineWidth', 0.5); end
    hold off;
    fn = fullfile(outDir, sprintf('%s_slice_%s_%s.png', prefix, pl, f));
    print(fg, fn, '-dpng', '-r150'); close(fg);
    png{end + 1} = fn; %#ok<AGROW>
end
end

function cm = redblue()
n = 128; r = [linspace(0, 1, n)'; ones(n, 1)]; b = [ones(n, 1); linspace(1, 0, n)']; gg = [linspace(0, 1, n)'; linspace(1, 0, n)'];
cm = [r gg b];
end

function writeVTI(fn, arr, names, n, d, org)
% VTK ImageData with CellData, x fastest; uncompressed Float32 base64 arrays
fid = fopen(fn, 'w'); cl = onCleanup(@() fclose(fid));
fprintf(fid, '<?xml version="1.0"?>\n<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt32">\n');
fprintf(fid, '  <ImageData WholeExtent="0 %d 0 %d 0 %d" Origin="%.9g %.9g %.9g" Spacing="%.9g %.9g %.9g">\n', n, org, d);
fprintf(fid, '    <Piece Extent="0 %d 0 %d 0 %d">\n      <CellData Scalars="E2">\n', n);
for q = 1:numel(names)
    fprintf(fid, '        <DataArray type="Float32" Name="%s" format="binary" NumberOfComponents="1">\n', names{q});
    fprintf(fid, '%s', b64block(single(arr.(names{q})(:))));
    fprintf(fid, '\n        </DataArray>\n');
end
fprintf(fid, '      </CellData>\n    </Piece>\n  </ImageData>\n</VTKFile>\n');
end

function s = b64block(x)
bytes = typecast(x(:), 'uint8');
h = typecast(uint32(numel(bytes)), 'uint8');
s = [char(matlab.net.base64encode(h)) char(matlab.net.base64encode(bytes))];
end
