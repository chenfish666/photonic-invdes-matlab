function info = fd3_exportDesign(designFile, outDir, prefix, opt)
%FD3_EXPORTDESIGN  Export a design as binary top views and a 3D permittivity volume for ParaView.
%   INFO = FD3_EXPORTDESIGN(DESIGNFILE, OUTDIR, PREFIX) binarizes the design xi in DESIGNFILE for the
%   eroded / nominal / dilated variants and writes images, arrays and 3D files to OUTDIR.
%   INFO = FD3_EXPORTDESIGN(..., OPT) with options:
%     .copyDir   also copy the PNG, .fig and .csv files to this directory
%     .zPad      3D crop margin above and below the silicon layer, um (default 0.5)
%     .xLeft     3D crop margin beyond the design region on the output-waveguide side, um (default 1.5)
%     .xRight    3D crop margin beyond the right edge of the design region, um (default 0.5)
%     .yPad      3D crop margin beyond the design region in y, um (default 0.5)
%     .isoEps    eps level of the silicon surface (default (eps_si + eps_air)/2)
%
%   Inputs
%     DESIGNFILE  .mat with xi, size S.nPix (half domain y >= 0; xi = 0 silicon, xi = 1 air)
%     OUTDIR      output directory (created if missing)
%     PREFIX      file name prefix
%   Outputs (files PREFIX_*)
%     _top_{erode,nom,dilate}.png/.fig   binary top views (x, y in um; black = silicon)
%     _bin.mat, _bin_{...}.csv           binary arrays; csv rows = y descending, columns = x
%                                        (as in the image); .mat in engine order (x, y ascending)
%     _eps_nom.vti                       nominal cell permittivity (CellData "eps", Float32)
%     _si_nom.vtp                        silicon surface (eps iso-surface)
%   INFO  struct with dims, spacing, origin, nTri, nVert, epsRange, isoEps, fracSi
%
%   Binarization matches fd3_hardCE: conic filter on the mirrored design, then binarize at
%   P.eta_xi(c). The volume is the engine cell permittivity (fd3_scene background plus
%   epsInterp in the design region).
%   Coordinates follow fd3_scene: x, y centered on the design region, z = 0 at the top of the BOX,
%   silicon at z = 0..0.22 um.
%
%   See also FD3_HARDCE, FD3_SCENE.
if nargin < 4, opt = struct(); end
zPad = getf(opt, 'zPad', 0.5); xLeft = getf(opt, 'xLeft', 1.5); xRight = getf(opt, 'xRight', 0.5); yPad = getf(opt, 'yPad', 0.5);
if ~isfolder(outDir), mkdir(outDir); end
m = load(designFile, 'xi'); xi = m.xi;
P = gcParams();
S = fd3_scene();
assert(S.half, 'fd3_exportDesign: requires the half-domain production scene');
assert(isequal(size(xi), [S.nPix(1) S.nPix(2)]), 'fd3_exportDesign: xi is %dx%d, expected %dx%d', size(xi, 1), size(xi, 2), S.nPix(1), S.nPix(2));
d = S.d; g = S.g;

% ---- Binarize (as in fd3_hardCE)
xiF = [fliplr(xi), xi];
xt = conicFilter(xiF, P.R_filter, P.pixel);
names = {'erode', 'nom', 'dilate'};
xbF = zeros([size(xiF) 3]);
for c = 1:3
    xbF(:, :, c) = binarize(xt, P.eta_xi(c));
end
assert(all(xbF(:) == 0 | xbF(:) == 1), 'fd3_exportDesign: binarized design is not binary');
nx = size(xbF, 1); ny = size(xbF, 2);
xp = ((1:nx) - 0.5) * d(1) - g.L / 2;      % pixel center x (um)
yp = ((1:ny) - 0.5) * d(2) - g.W / 2;      % pixel center y (um)

% ---- PNG + .fig
for c = 1:3
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 800 800]);
    imagesc(xp, yp, xbF(:, :, c)');
    axis image; set(gca, 'YDir', 'normal'); colormap(gray(256)); clim([0 1]);
    xlabel('x (\mum)'); ylabel('y (\mum)');
    fn = fullfile(outDir, sprintf('%s_top_%s', prefix, names{c}));
    print(f, [fn '.png'], '-dpng', '-r150');
    savefig(f, [fn '.fig']);
    close(f);
end

% ---- .mat + .csv
xbin_eng = uint8(xbF);                       %#ok<NASGU> (x, y ascending, c); 1 = air, 0 = silicon
eta = P.eta_xi; R_filter = P.R_filter; pixel = P.pixel; srcFile = designFile; %#ok<NASGU>
save(fullfile(outDir, [prefix '_bin.mat']), 'xbin_eng', 'xp', 'yp', 'names', 'eta', 'R_filter', 'pixel', 'srcFile', 'xi');
for c = 1:3
    writematrix(flipud(uint8(xbF(:, :, c))'), fullfile(outDir, sprintf('%s_bin_%s.csv', prefix, names{c})));
end

% ---- 3D cell permittivity, nominal variant
epsF = epsInterp(xbF(:, :, 2), P.eps_si, P.eps_air);
epsPix = fd3_halfMap('pick', epsF, 'half');
C = S.epsBg; b = S.desBox; nk = b(6) - b(5) + 1;
C(b(1):b(2), b(3):b(4), b(5):b(6)) = repmat(reshape(epsPix, S.nPix(1), S.nPix(2)), 1, 1, nk);
% Crop (cell indices; half domain y >= 0)
xlo = -g.L / 2 - xLeft; xhi = g.L / 2 + xRight; yhi = g.W / 2 + yPad;
zlo = -zPad; zhi = g.t_si + zPad;
ii = find(S.xc > xlo & S.xc < xhi);
jj = find(S.yc > 0 & S.yc < yhi);
kk = find(S.zc > zlo & S.zc < zhi);
Cc = C(ii, jj, kk);
Cf = cat(2, flip(Cc, 2), Cc);                % mirror to full width about y = 0
clear C
xc = S.xc(ii); zc = S.zc(kk); yh = S.yc(jj); yc = [-flipud(yh(:)); yh(:)];
[nxc, nyc, nzc] = size(Cf);
org = [xc(1) - d(1) / 2, yc(1) - d(2) / 2, zc(1) - d(3) / 2];
sz = whos('Cf'); fprintf('3D crop %d x %d x %d cells = %.1f MB (single %.1f MB), spacing %g um\n', nxc, nyc, nzc, sz.bytes / 1e6, sz.bytes / 2e6, d(1));
writeVTI(fullfile(outDir, [prefix '_eps_nom.vti']), single(Cf), [nxc nyc nzc], d, org, 'eps');

% ---- Silicon surface (eps iso-surface)
isoEps = getf(opt, 'isoEps', (P.eps_si + P.eps_air) / 2);
V = permute(single(Cf), [2 1 3]);            % isosurface expects (y, x, z)
fv = isosurface(xc, yc, zc, V, isoEps);
clear V
writeVTP(fullfile(outDir, [prefix '_si_nom.vtp']), fv);

% ---- Copy small files
if isfield(opt, 'copyDir')
    if ~isfolder(opt.copyDir), mkdir(opt.copyDir); end
    for c = 1:3
        for e = {'png', 'fig'}
            copyfile(fullfile(outDir, sprintf('%s_top_%s.%s', prefix, names{c}, e{1})), opt.copyDir);
        end
        copyfile(fullfile(outDir, sprintf('%s_bin_%s.csv', prefix, names{c})), opt.copyDir);
    end
end
info = struct('dims', [nxc nyc nzc], 'spacing', d, 'origin', org, 'nTri', size(fv.faces, 1), 'nVert', size(fv.vertices, 1), ...
    'epsRange', [min(Cf(:)) max(Cf(:))], 'isoEps', isoEps, 'fracSi', mean(xbF(:, :, 2) == 0, 'all'));
end

function v = getf(s, f, def)
if isfield(s, f), v = s.(f); else, v = def; end
end

function writeVTI(fn, A, n, d, org, name)
% VTK ImageData with CellData: WholeExtent = 0..n, one value per cell, x fastest
fid = fopen(fn, 'w'); cl = onCleanup(@() fclose(fid));
fprintf(fid, '<?xml version="1.0"?>\n<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt32">\n');
fprintf(fid, '  <ImageData WholeExtent="0 %d 0 %d 0 %d" Origin="%.9g %.9g %.9g" Spacing="%.9g %.9g %.9g">\n', n, org, d);
fprintf(fid, '    <Piece Extent="0 %d 0 %d 0 %d">\n      <CellData Scalars="%s">\n', n, name);
fprintf(fid, '        <DataArray type="Float32" Name="%s" format="binary" NumberOfComponents="1">\n', name);
fprintf(fid, '%s', b64block(A(:)));
fprintf(fid, '\n        </DataArray>\n      </CellData>\n    </Piece>\n  </ImageData>\n</VTKFile>\n');
end

function writeVTP(fn, fv)
V = single(fv.vertices); F = int32(fv.faces - 1);
nT = size(F, 1);
fid = fopen(fn, 'w'); cl = onCleanup(@() fclose(fid));
fprintf(fid, '<?xml version="1.0"?>\n<VTKFile type="PolyData" version="1.0" byte_order="LittleEndian" header_type="UInt32">\n');
fprintf(fid, '  <PolyData>\n    <Piece NumberOfPoints="%d" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="%d">\n', size(V, 1), nT);
fprintf(fid, '      <Points>\n        <DataArray type="Float32" NumberOfComponents="3" format="binary">\n%s\n        </DataArray>\n      </Points>\n', b64block(reshape(V', [], 1)));
fprintf(fid, '      <Polys>\n        <DataArray type="Int32" Name="connectivity" format="binary">\n%s\n        </DataArray>\n', b64block(reshape(F', [], 1)));
fprintf(fid, '        <DataArray type="Int32" Name="offsets" format="binary">\n%s\n        </DataArray>\n      </Polys>\n', b64block(int32(3:3:3 * nT)'));
fprintf(fid, '    </Piece>\n  </PolyData>\n</VTKFile>\n');
end

function s = b64block(x)
% Uncompressed VTK binary: base64(UInt32 byte count) followed by base64(data), encoded separately
bytes = typecast(x(:), 'uint8');
h = typecast(uint32(numel(bytes)), 'uint8');
s = [char(matlab.net.base64encode(h)) char(matlab.net.base64encode(bytes))];
end
