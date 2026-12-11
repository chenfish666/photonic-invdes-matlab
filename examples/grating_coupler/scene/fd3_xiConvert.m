function [xiOut, diag] = fd3_xiConvert(mode, xiIn, S, opt)
%FD3_XICONVERT  Convert gray design variables between design grids by exact box overlap.
%   [XIC, DIAG]  = FD3_XICONVERT('toCoarse', XI20, S) projects a 20 nm design XI20 (nx20-by-ny20,
%   typically 500x250 half domain or 500x500 full domain) onto the design pixels of scene S
%   (output size S.nPix).
%   [XI20, DIAG] = FD3_XICONVERT('to20', XIC, S) projects a design on scene S back onto
%   the 20 nm design grid (default 500x250 half domain, 500x500 full domain).
%   [XIC, DIAG]  = FD3_XICONVERT('from2d', SRC2D, S) stretches a 1D cross-section design from the 2D
%   optimizer uniformly along y and projects it onto the pixels of S. SRC2D is a vector (e.g. 500x1)
%   or the path of a 2D result .mat holding H.xiFinal (or xi).
%   [...] = FD3_XICONVERT(MODE, IN, S, OPT) with options:
%     .px20       fine pixel size, um (default gcParams().pixel = 0.020)
%     .L20        fine design length along x, um (default gcParams().L_design; nx20*px20 for
%                 'toCoarse' and 'from2d')
%     .W20        full fine design width along y, um (default gcParams().W_design; for 'toCoarse'
%                 ny20*px20, or 2*ny20*px20 in a half domain)
%     .nPix20     'to20' only: target grid [nx20, ny20] (default [500 250] half, [500 500] full)
%     .edgeMode   treatment of output pixels extending beyond the input design region:
%                   'clamp' (default) normalizes by the overlap area only (zero-order extension of
%                           the border pixels).
%                   'strip' counts the area left of the input region as silicon within
%                           |y| < wg_width/2 (waveguide extension) and all other outside area as air,
%                           normalized by the full pixel area.
%                   In 'from2d' with 'strip', the stretched design is nx20*px20 wide in y (square
%                   region) unless opt.W20 is set.
%
%   Polarity xi = 0 silicon / xi = 1 air on all grids. The 2D design uses the same x axis as the 3D
%   scene (design centered at x = 0, output waveguide at x < -L/2). 'from2d'
%   takes the unfiltered, unthresholded design variable H.xiFinal.
%   With 'clamp', each output pixel is the area-weighted mean of the input pixels it overlaps:
%     out = (Wx * in * Wy.') ./ A_ov,  Wx(p,i) = overlap length of intervals p and i.
%
%   See also FD3_RESAMPLEDESIGN, FD3_SCENE.

if nargin < 4 || isempty(opt), opt = struct(); end
narginchk(3, 4);
if ~((ischar(mode) && isrow(mode)) || (isstring(mode) && isscalar(mode)))
    error('fd3_xiConvert:badMode', 'fd3_xiConvert: mode must be a string');
end
mode = char(mode);
assert(isstruct(S) && isfield(S, 'desBox') && isfield(S, 'nPix') && isfield(S, 'x') && isfield(S, 'y') && isfield(S, 'd') && isfield(S, 'half'), ...
    'fd3_xiConvert:badScene', 'fd3_xiConvert: S must be an fd3_scene output');
assert(~S.per(2), 'fd3_xiConvert:periodicY', 'fd3_xiConvert: periodicY thin-slice scenes are not supported');

P0 = gcParams();
o = struct('px20', P0.pixel, 'L20', [], 'W20', [], 'nPix20', [], 'edgeMode', 'clamp');
fn = fieldnames(opt);
for q = 1:numel(fn)
    assert(isfield(o, fn{q}), 'fd3_xiConvert:badOpt', 'fd3_xiConvert: unknown option opt.%s', fn{q});
    o.(fn{q}) = opt.(fn{q});
end
assert(isnumeric(o.px20) && isscalar(o.px20) && isfinite(o.px20) && o.px20 > 0, ...
    'fd3_xiConvert:badOpt', 'fd3_xiConvert: opt.px20 must be a positive real scalar');
if isstring(o.edgeMode) && isscalar(o.edgeMode), o.edgeMode = char(o.edgeMode); end
assert(ischar(o.edgeMode) && any(strcmp(o.edgeMode, {'clamp', 'strip'})), ...
    'fd3_xiConvert:badOpt', 'fd3_xiConvert: opt.edgeMode must be ''clamp'' or ''strip''');

b = S.desBox;
xcE = S.x(b(1):b(2) + 1);
ycE = S.y(b(3):b(4) + 1);
assert(numel(xcE) - 1 == S.nPix(1) && numel(ycE) - 1 == S.nPix(2), ...
    'fd3_xiConvert:sceneInconsistent', 'fd3_xiConvert: S.desBox and S.nPix are inconsistent');

switch mode
    case 'toCoarse'
        [xiOut, diag] = doToCoarse(xiIn, S, xcE, ycE, o);

    case 'to20'
        [xiOut, diag] = doTo20(xiIn, S, xcE, ycE, P0, o);

    case 'from2d'
        [xiOut, diag] = doFrom2d(xiIn, S, xcE, ycE, o);

    otherwise
        error('fd3_xiConvert:badMode', ...
            'fd3_xiConvert: unknown mode ''%s'' (valid: ''toCoarse'', ''to20'', ''from2d'')', mode);
end
end

% ==========================================================================
function [xiC, diag] = doToCoarse(xi20, S, xcE, ycE, o)
assert(isnumeric(xi20) && isreal(xi20) && ismatrix(xi20) && ~isempty(xi20) && all(isfinite(xi20(:))), ...
    'fd3_xiConvert:badInput', 'fd3_xiConvert: xi20 must be a finite real 2D matrix');
xi20 = double(xi20);
assert(min(xi20(:)) >= -1e-12 && max(xi20(:)) <= 1 + 1e-12, ...
    'fd3_xiConvert:range', 'fd3_xiConvert: xi20 must lie in [0, 1] (got [%.3e, %.3e])', min(xi20(:)), max(xi20(:)));
xi20 = min(max(xi20, 0), 1);

[nx20, ny20] = size(xi20);
px20 = o.px20;
L20 = nx20 * px20;
if ~isempty(o.L20), L20 = double(o.L20); end
dx20 = L20 / nx20;
x20E = -L20 / 2 + (0:nx20)' * dx20;

if S.half
    W20half = ny20 * px20;
    if ~isempty(o.W20), W20half = double(o.W20) / 2; end
    dy20 = W20half / ny20;
    y20E = (0:ny20)' * dy20;
    yWgLo = 0;
    yWgHi = S.g.wg_width / 2;
else
    W20 = ny20 * px20;
    if ~isempty(o.W20), W20 = double(o.W20); end
    dy20 = W20 / ny20;
    y20E = -W20 / 2 + (0:ny20)' * dy20;
    yWgLo = -S.g.wg_width / 2;
    yWgHi =  S.g.wg_width / 2;
end

Wx = overlapMat1D(xcE, x20E);
Wy = overlapMat1D(ycE, y20E);
wxSum = full(sum(Wx, 2));
wySum = full(sum(Wy, 2));
A_ov = wxSum * wySum.';
A_cell = diff(xcE(:)) * diff(ycE(:)).';

switch o.edgeMode
    case 'clamp'
        assert(all(A_ov(:) > 0), 'fd3_xiConvert:noOverlap', ...
            'fd3_xiConvert: a coarse pixel lies entirely outside the 20 nm design region; edgeMode=''clamp'' not possible');
        xiC = full(Wx * xi20 * Wy.') ./ A_ov;

    case 'strip'
        rho20 = 1 - xi20;                                % 1 = silicon, 0 = air
        A_si_des = full(Wx * rho20 * Wy.');
        ovX_left = max(0, min(xcE(2:end), x20E(1)) - xcE(1:end - 1));
        ovY_wg   = max(0, min(ycE(2:end), yWgHi) - max(ycE(1:end - 1), yWgLo));
        A_si_strip = ovX_left(:) * ovY_wg(:).';
        fSi = (A_si_des + A_si_strip) ./ A_cell;
        xiC = 1 - fSi;
end
xiC = min(max(xiC, 0), 1);
assert(isequal(size(xiC), S.nPix), 'fd3_xiConvert:badSize', ...
    'fd3_xiConvert: output size %s differs from S.nPix %s', mat2str(size(xiC)), mat2str(S.nPix));

diag = struct();
diag.mode = 'toCoarse';
diag.edgeMode = o.edgeMode;
diag.nPix20 = [nx20, ny20];
diag.nPixC = S.nPix;
diag.x20Range = [x20E(1), x20E(end)];
diag.y20Range = [y20E(1), y20E(end)];
diag.xCRange = [xcE(1), xcE(end)];
diag.yCRange = [ycE(1), ycE(end)];
diag.siFracIn = mean(1 - xi20(:));
diag.siFracOut = mean(1 - xiC(:));
diag.overlapFracMin = min(A_ov(:) ./ A_cell(:));
end

% ==========================================================================
function [xi20, diag] = doTo20(xiC, S, xcE, ycE, P0, o)
assert(isnumeric(xiC) && isreal(xiC) && ismatrix(xiC) && all(isfinite(xiC(:))), ...
    'fd3_xiConvert:badInput', 'fd3_xiConvert: xiC must be a finite real 2D matrix');
xiC = double(xiC);
assert(isequal(size(xiC), S.nPix), 'fd3_xiConvert:badSize', ...
    'fd3_xiConvert: size of xiC %s must equal S.nPix %s', mat2str(size(xiC)), mat2str(S.nPix));
assert(min(xiC(:)) >= -1e-12 && max(xiC(:)) <= 1 + 1e-12, ...
    'fd3_xiConvert:range', 'fd3_xiConvert: xiC must lie in [0, 1] (got [%.3e, %.3e])', min(xiC(:)), max(xiC(:)));
xiC = min(max(xiC, 0), 1);

px20 = o.px20;
L20 = P0.L_design; if ~isempty(o.L20), L20 = double(o.L20); end
W20 = P0.W_design; if ~isempty(o.W20), W20 = double(o.W20); end
if isempty(o.nPix20)
    nx20 = round(L20 / px20);
    if S.half
        ny20 = round((W20 / 2) / px20);
    else
        ny20 = round(W20 / px20);
    end
else
    assert(isnumeric(o.nPix20) && numel(o.nPix20) == 2 && all(o.nPix20(:) >= 1) && all(o.nPix20(:) == round(o.nPix20(:))), ...
        'fd3_xiConvert:badOpt', 'fd3_xiConvert: opt.nPix20 must be a positive integer vector [nx20, ny20]');
    nx20 = double(o.nPix20(1));
    ny20 = double(o.nPix20(2));
end

dx20 = L20 / nx20;
x20E = -L20 / 2 + (0:nx20)' * dx20;
if S.half
    dy20 = (W20 / 2) / ny20;
    y20E = (0:ny20)' * dy20;
    yWgLo = 0;
    yWgHi = S.g.wg_width / 2;
else
    dy20 = W20 / ny20;
    y20E = -W20 / 2 + (0:ny20)' * dy20;
    yWgLo = -S.g.wg_width / 2;
    yWgHi =  S.g.wg_width / 2;
end

Wx = overlapMat1D(xcE, x20E);                    % nxC x nx20
Wy = overlapMat1D(ycE, y20E);                    % nyC x ny20
wxSum = full(sum(Wx, 1)).';                      % nx20 x 1
wySum = full(sum(Wy, 1));                        % 1 x ny20
A_ov = wxSum * wySum;
A_cell20 = diff(x20E(:)) * diff(y20E(:)).';

switch o.edgeMode
    case 'clamp'
        assert(all(A_ov(:) > 0), 'fd3_xiConvert:noOverlap', ...
            'fd3_xiConvert: a 20 nm pixel lies entirely outside the coarse design region; edgeMode=''clamp'' not possible');
        xi20 = full(Wx.' * xiC * Wy) ./ A_ov;

    case 'strip'
        rhoC = 1 - xiC;
        A_si_des = full(Wx.' * rhoC * Wy);
        ovX_left = max(0, min(x20E(2:end), xcE(1)) - x20E(1:end - 1));
        ovY_wg   = max(0, min(y20E(2:end), yWgHi) - max(y20E(1:end - 1), yWgLo));
        A_si_strip = ovX_left(:) * ovY_wg(:).';
        xi20 = 1 - (A_si_des + A_si_strip) ./ A_cell20;
end
xi20 = min(max(xi20, 0), 1);

% Silicon area integral over the common region, before and after (conservation check)
siIntFromC  = sum(sum(full(Wx * ones(nx20, 1)) .* (1 - xiC) .* full(Wy * ones(ny20, 1)).'));
siIntFrom20 = sum(sum((1 - xi20) .* A_ov));

diag = struct();
diag.mode = 'to20';
diag.edgeMode = o.edgeMode;
diag.nPixC = S.nPix;
diag.nPix20 = [nx20, ny20];
diag.xCRange = [xcE(1), xcE(end)];
diag.yCRange = [ycE(1), ycE(end)];
diag.x20Range = [x20E(1), x20E(end)];
diag.y20Range = [y20E(1), y20E(end)];
diag.coveredFracMin = min(A_ov(:) ./ A_cell20(:));
diag.siFracIn = mean(1 - xiC(:));
diag.siFracOut = mean(1 - xi20(:));
diag.siIntegralC_on20 = siIntFromC;
diag.siIntegral20 = siIntFrom20;
diag.siIntegralDiff = abs(siIntFrom20 - siIntFromC);
end

% ==========================================================================
function [xiC, diag] = doFrom2d(src2d, S, xcE, ycE, o)
srcFile = '';
ckptEq = NaN;
if (ischar(src2d) && isrow(src2d)) || (isstring(src2d) && isscalar(src2d))
    srcFile = char(src2d);
    assert(isfile(srcFile), 'fd3_xiConvert:noFile', 'fd3_xiConvert: 2D file not found: %s', srcFile);
    L = load(srcFile);
    if isfield(L, 'H') && isstruct(L.H) && isfield(L.H, 'xiFinal')
        xi2d = L.H.xiFinal;
        srcField = 'H.xiFinal';
    elseif isfield(L, 'xi')
        xi2d = L.xi;
        srcField = 'xi';
    else
        error('fd3_xiConvert:badMat', 'fd3_xiConvert: %s contains neither H.xiFinal nor xi', srcFile);
    end
    ckLat = fullfile(fileparts(srcFile), 'ckpt', 'latest.mat');
    if isfile(ckLat)
        C = load(ckLat, 'xi');
        if isfield(C, 'xi'), ckptEq = isequal(xi2d, C.xi); end
    end
else
    xi2d = src2d;
    srcField = '<numeric>';
end

assert(isnumeric(xi2d) && isreal(xi2d) && isvector(xi2d) && ~isempty(xi2d) && all(isfinite(xi2d(:))), ...
    'fd3_xiConvert:badInput', 'fd3_xiConvert: 2D design must be a nonempty finite real vector');
xi2d = double(xi2d(:));
assert(min(xi2d) >= -1e-12 && max(xi2d) <= 1 + 1e-12, ...
    'fd3_xiConvert:range', 'fd3_xiConvert: 2D xi must lie in [0, 1] (got [%.3e, %.3e])', min(xi2d), max(xi2d));
xi2d = min(max(xi2d, 0), 1);

nx20 = numel(xi2d);
L20 = nx20 * o.px20;
if ~isempty(o.L20), L20 = double(o.L20); end
dx20 = L20 / nx20;
x20E = -L20 / 2 + (0:nx20)' * dx20;

switch o.edgeMode
    case 'clamp'
        Wx = overlapMat1D(xcE, x20E);
        wxSum = full(sum(Wx, 2));
        assert(all(wxSum > 0), 'fd3_xiConvert:noOverlap', 'fd3_xiConvert: a coarse x pixel does not overlap the 2D design region');
        xi1dC = full(Wx * xi2d) ./ wxSum;
        xi1dC = min(max(xi1dC, 0), 1);
        xiC = repmat(xi1dC, 1, S.nPix(2));

    case 'strip'
        if S.half
            ny20 = max(1, round((L20 / 2) / dx20));
        else
            ny20 = max(2, round(L20 / dx20));
        end
        [xiC, ~] = doToCoarse(repmat(xi2d, 1, ny20), S, xcE, ycE, o);
end

diag = struct();
diag.mode = 'from2d';
diag.edgeMode = o.edgeMode;
diag.srcFile = srcFile;
diag.srcField = srcField;
diag.ckptMatchesXiFinal = ckptEq;
diag.nx2d = nx20;
diag.nPixC = S.nPix;
diag.x2dRange = [x20E(1), x20E(end)];
diag.xCRange = [xcE(1), xcE(end)];
diag.yCRange = [ycE(1), ycE(end)];
diag.siFrac2d = mean(1 - xi2d);
diag.siFracOut = mean(1 - xiC(:));
diag.maxYVariation = max(max(xiC, [], 2) - min(xiC, [], 2));
end

% ==========================================================================
function W = overlapMat1D(cE, fE)
% Sparse 1D overlap lengths W(p, i) = max(0, min(cE(p+1), fE(i+1)) - max(cE(p), fE(i))).
nc = numel(cE) - 1;
nf = numel(fE) - 1;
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
