function [xbinC, diag] = fd3_resampleDesign(xbin20, S, opt)
%FD3_RESAMPLEDESIGN  Resample a 20 nm binary design onto the design pixels of a coarse scene.
%   [XBINC, DIAG] = FD3_RESAMPLEDESIGN(XBIN20, S) computes, for every design pixel of scene S, the
%   exact silicon area fraction from box overlap with the 20 nm pixels and thresholds it at 0.5.
%   [XBINC, DIAG] = FD3_RESAMPLEDESIGN(XBIN20, S, OPT) with options:
%     .px20        fine pixel size, um (default gcParams().pixel = 0.020)
%     .runMinFeat  measure minimum feature sizes (default true)
%     .iptMaxR     iptMaxR passed to FD3_MINFEATURE2D (default 25)
%     .useRuler    also run imageruler (requires Python; default false)
%
%   Inputs
%     XBIN20  nx20-by-ny20 binary design (xi = 0 silicon, xi = 1 air), e.g. 500 x 250 half domain;
%             x spans [-L20/2, L20/2], y spans [0, W20/2] (half) or [-W20/2, W20/2] (full)
%     S       target scene from FD3_SCENE (not a periodicY thin slice)
%   Outputs
%     XBINC   binary design, size S.nPix (double, 0 silicon / 1 air)
%     DIAG    silicon fractions (fine, coarse, continuous), XOR mismatch (exact area and
%             nearest-neighbour upsampling), tie count, minimum feature sizes (nm) of the coarse
%             and fine designs
%
%   Parts of coarse cells beyond the fine design region count as silicon where they continue the
%   waveguide (x < -L20/2, |y| < wg_width/2) and as air elsewhere. Ties (fraction 0.5 within
%   1e-12) go to silicon.
%
%   See also FD3_XICONVERT, FD3_MINFEATURE2D.

if nargin < 3 || isempty(opt), opt = struct(); end
P0 = gcParams();
o = struct('px20', P0.pixel, 'runMinFeat', true, 'iptMaxR', 25, 'useRuler', false);
fn = fieldnames(opt);
for q = 1:numel(fn)
    assert(isfield(o, fn{q}), 'fd3_resampleDesign:badOpt', 'fd3_resampleDesign: unknown option opt.%s', fn{q});
    o.(fn{q}) = opt.(fn{q});
end

assert((isnumeric(xbin20) || islogical(xbin20)) && ismatrix(xbin20) && ~isempty(xbin20), ...
    'fd3_resampleDesign:badInput', 'fd3_resampleDesign: xbin20 must be a nonempty 2D matrix');
x20d = double(xbin20);
assert(all(x20d(:) == 0 | x20d(:) == 1), 'fd3_resampleDesign:notBinary', ...
    'fd3_resampleDesign: xbin20 must be binary (0 = silicon, 1 = air)');
assert(isstruct(S) && isfield(S, 'desBox') && isfield(S, 'nPix') && isfield(S, 'x') && isfield(S, 'y') && isfield(S, 'd'), ...
    'fd3_resampleDesign:badScene', 'fd3_resampleDesign: S must be an fd3_scene output');
assert(~S.per(2), 'fd3_resampleDesign:periodicY', 'fd3_resampleDesign: periodicY thin-slice scenes are not supported');
assert(isnumeric(o.px20) && isscalar(o.px20) && isfinite(o.px20) && o.px20 > 0, ...
    'fd3_resampleDesign:badOpt', 'fd3_resampleDesign: opt.px20 must be a positive real scalar');

% ---- Pixel edges of the coarse and 20 nm design grids (um)
b = S.desBox;
xcE = S.x(b(1):b(2) + 1);
ycE = S.y(b(3):b(4) + 1);
assert(numel(xcE) - 1 == S.nPix(1) && numel(ycE) - 1 == S.nPix(2), ...
    'fd3_resampleDesign:sceneInconsistent', 'fd3_resampleDesign: S.desBox and S.nPix are inconsistent');

[nx20, ny20] = size(x20d);
px20 = o.px20;
L20 = nx20 * px20;
x20E = -L20 / 2 + (0:nx20)' * px20;
if S.half
    y20E = (0:ny20)' * px20;
    yWgLo = 0;
    yWgHi = S.g.wg_width / 2;
else
    W20 = ny20 * px20;
    y20E = -W20 / 2 + (0:ny20)' * px20;
    yWgLo = -S.g.wg_width / 2;
    yWgHi =  S.g.wg_width / 2;
end

% ---- Separable box overlap: A_des = Wx * rho20 * Wy'
Wx = overlapMat1D(xcE, x20E);
Wy = overlapMat1D(ycE, y20E);

rho20 = double(x20d == 0);   % 1 = silicon, 0 = air
A_des = full(Wx * rho20 * Wy');

% Left border strip within |y| < wg_width/2 is silicon (waveguide extension); other borders are air
ovX_left = max(0, min(xcE(2:end), -L20 / 2) - xcE(1:end - 1));
ovY_wg   = max(0, min(ycE(2:end), yWgHi) - max(ycE(1:end - 1), yWgLo));
A_strip  = ovX_left(:) * ovY_wg(:)';

A_cell = diff(xcE(:)) * diff(ycE(:))';
fSi = (A_des + A_strip) ./ A_cell;
assert(min(fSi(:)) >= -1e-12 && max(fSi(:)) <= 1 + 1e-12, ...
    'fd3_resampleDesign:fracRange', 'fd3_resampleDesign: silicon fraction out of range [%.3e, %.3e]', min(fSi(:)), max(fSi(:)));
fSi = min(max(fSi, 0), 1);

% Silicon where fSi >= 0.5 (ties to silicon)
tieMask = abs(fSi - 0.5) <= 1e-12;
rhoC = fSi >= (0.5 - 1e-12);
xbinC = double(~rhoC);
assert(isequal(size(xbinC), S.nPix), 'fd3_resampleDesign:badSize', ...
    'fd3_resampleDesign: output size %s differs from S.nPix %s', mat2str(size(xbinC)), mat2str(S.nPix));

% ---- Diagnostics: area, XOR mismatch, minimum feature size
rhoCd = double(rhoC);
area20Tot = L20 * (y20E(end) - y20E(1));
A_xor = sum(sum(full(Wx' * rhoCd * Wy) .* (1 - rho20) + full(Wx' * (1 - rhoCd) * Wy) .* rho20));
xorAreaFrac = A_xor / area20Tot;

% Nearest-neighbour upsampling to the 20 nm pixel centers
xc20 = 0.5 * (x20E(1:end - 1) + x20E(2:end));
yc20 = 0.5 * (y20E(1:end - 1) + y20E(2:end));
ix = min(max(floor((xc20 - xcE(1)) / S.d(1)) + 1, 1), S.nPix(1));
iy = min(max(floor((yc20 - ycE(1)) / S.d(2)) + 1, 1), S.nPix(2));
xbinUp20 = xbinC(ix, iy);
xorNearestFrac = mean(xbinUp20(:) ~= x20d(:));

diag = struct();
diag.nPix20 = [nx20, ny20];
diag.nPixC = S.nPix;
diag.px20 = px20;
diag.dC = S.d(1:2);
diag.L20 = L20;
diag.LC = xcE(end) - xcE(1);
diag.W20_inDom = y20E(end) - y20E(1);
diag.WC_inDom = ycE(end) - ycE(1);
diag.siFrac20 = mean(rho20(:));
diag.siFracC = mean(rhoCd(:));
diag.siFracCont = sum(A_des(:) + A_strip(:)) / sum(A_cell(:));
diag.siFracDiff = diag.siFracC - diag.siFrac20;
diag.siArea20 = sum(rho20(:)) * px20^2;
diag.siAreaStrip = sum(A_strip(:));
diag.siAreaCont = sum(A_des(:)) + sum(A_strip(:));
diag.siAreaC = sum(rhoCd(:) .* A_cell(:));
diag.nTie = nnz(tieMask);
diag.xorAreaFrac = xorAreaFrac;
diag.xorNearestFrac = xorNearestFrac;
diag.siFracCell = fSi;

diag.minSolid_nm = NaN;
diag.minVoid_nm = NaN;
diag.minSolid_ipt_nm = NaN;
diag.minVoid_ipt_nm = NaN;
diag.nIslandSi = NaN;
diag.nVoid = NaN;
diag.minFeatC = [];
diag.minFeat20 = [];

if o.runMinFeat
    if abs(S.d(1) - S.d(2)) < 1e-12 && S.half
        Pc = P0;
        Pc.pixel = S.d(1);
        Pc.wg_width = S.g.wg_width;
        wgPxC = round(Pc.wg_width / Pc.pixel);
        if wgPxC >= 2 && mod(wgPxC, 2) == 0 && wgPxC <= 2 * S.nPix(2)
            padC = max(4, round(0.4 / Pc.pixel));
            Tc = fd3_minFeature2d(xbinC, Pc, struct('noRuler', ~o.useRuler, 'padPx', padC, 'iptMaxR', o.iptMaxR));
            diag.minSolid_nm = Tc.solid_nm.own;
            diag.minVoid_nm = Tc.void_nm.own;
            diag.minSolid_ipt_nm = Tc.solid_nm.ipt;
            diag.minVoid_ipt_nm = Tc.void_nm.ipt;
            diag.nIslandSi = Tc.nIslandSi;
            diag.nVoid = Tc.nVoid;
            diag.minFeatC = stripLayout(Tc);
        else
            [diag.minSolid_nm, diag.minVoid_nm] = runLenAniso(rhoC, S.d(1), S.d(2), S.half, S.g.wg_width);
        end
        % Same measurement on the 20 nm input
        P20 = P0;
        P20.pixel = px20;
        P20.wg_width = S.g.wg_width;
        wgPx20 = round(P20.wg_width / P20.pixel);
        if wgPx20 >= 2 && mod(wgPx20, 2) == 0 && wgPx20 <= 2 * ny20
            pad20 = max(4, round(0.4 / P20.pixel));
            T20 = fd3_minFeature2d(x20d, P20, struct('noRuler', ~o.useRuler, 'padPx', pad20, 'iptMaxR', o.iptMaxR));
            diag.minFeat20 = stripLayout(T20);
        end
    else
        [diag.minSolid_nm, diag.minVoid_nm] = runLenAniso(rhoC, S.d(1), S.d(2), S.half, S.g.wg_width);
    end
end
end

% ==========================================================================
function W = overlapMat1D(cE, fE)
% Sparse 1D overlap lengths W(p, i) = max(0, min(cE(p+1), fE(i+1)) - max(cE(p), fE(i))).
nc = numel(cE) - 1;
nf = numel(fE) - 1;
% Two-pointer sweep, O(nc + nf).
rr = zeros(nc + nf + 16, 1);
cc = zeros(nc + nf + 16, 1);
vv = zeros(nc + nf + 16, 1);
k = 0;
iStart = 1;
for p = 1:nc
    a = cE(p); b = cE(p + 1);
    while iStart <= nf && fE(iStart + 1) <= a
        iStart = iStart + 1;
    end
    i = iStart;
    while i <= nf && fE(i) < b
        ov = min(b, fE(i + 1)) - max(a, fE(i));
        if ov > 0
            k = k + 1;
            if k > numel(rr)
                rr(end + nc + nf) = 0; cc(end + nc + nf) = 0; vv(end + nc + nf) = 0;
            end
            rr(k) = p; cc(k) = i; vv(k) = ov;
        end
        i = i + 1;
    end
end
W = sparse(rr(1:k), cc(1:k), vv(1:k), nc, nf);
end

function T = stripLayout(T)
if isfield(T, 'layout'), T = rmfield(T, 'layout'); end
end

function [msNm, mvNm] = runLenAniso(rho, hx, hy, isHalf, wgWidth)
% Shortest interior run of silicon / air along x and y (nm), ignoring runs touching the border.
% Fallback when fd3_minFeature2d is not used (anisotropic grid or full domain).
if isHalf
    R = [fliplr(rho), rho];
else
    R = rho;
end
padX = 4; padY = 4;
[nx, ny] = size(R);
L = false(nx + 2 * padX, ny + 2 * padY);
L(padX + (1:nx), padY + (1:ny)) = R;
wgPx = round(wgWidth / hy);
if wgPx >= 2 && mod(wgPx, 2) == 0 && wgPx <= ny
    L(1:padX, padY + ny / 2 + (-wgPx / 2 + 1:wgPx / 2)) = true;
end
[sx, vx] = minRun1D(L, 1);   % along x
[sy, vy] = minRun1D(L, 2);   % along y
msNm = minPos(sx * hx * 1e3, sy * hy * 1e3);
mvNm = minPos(vx * hx * 1e3, vy * hy * 1e3);
end

function [bs, bv] = minRun1D(B, dim)
if dim == 1, B = B.'; end
bs = 0; bv = 0;
for r = 1:size(B, 1)
    row = B(r, :);
    bs = minPos(bs, localMinRun(row, true));
    bv = minPos(bv, localMinRun(row, false));
end
end

function best = localMinRun(row, val)
best = 0; n = numel(row); i = 1;
while i <= n
    if row(i) ~= val, i = i + 1; continue; end
    j = i;
    while j <= n && row(j) == val, j = j + 1; end
    if i > 1 && j <= n, best = minPos(best, j - i); end
    i = j;
end
end

function out = minPos(a, b)
if a <= 0, out = b; elseif b <= 0, out = a; else, out = min(a, b); end
end
