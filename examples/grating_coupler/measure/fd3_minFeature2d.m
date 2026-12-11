function T = fd3_minFeature2d(xbin, P, opt)
%FD3_MINFEATURE2D  Minimum feature size and island count of a binary x-y layout.
%   T = FD3_MINFEATURE2D(XBIN) measures the minimum solid and void feature size of the x-y layout of
%   a 3D design with three independent methods and returns the values.
%   T = FD3_MINFEATURE2D(XBIN, P, OPT) with options:
%     .corner        label copied to T.corner (default 2 = nominal; 1/3 = eroded/dilated)
%     .padPx         waveguide cells added at -x, air cells on the other sides (default 20)
%     .tmpDir        directory for imageruler temporary files (default tempdir)
%     .noRuler       skip imageruler; its values and pass140_ruler are NaN (default false)
%     .rawRho        XBIN is already the complete layout (1 = silicon); no flip, mirror, waveguide
%                    or padding is applied (default false)
%     .iptTolPx      edge tolerance of the disk method in cells, see below (default 1; 0 = strict)
%     .iptMaxR       largest disk radius tried (default floor((min(size(layout)) - 1) / 2))
%     .testOverride  struct with fields pass140_own / pass140_ipt / pass140_ruler that replace the
%                    per-method flags before they are combined
%
%   Inputs
%     XBIN  half-domain design pixels, e.g. M.xbin(:,:,c) from FD3_MEASUREFINAL; rows = x,
%           columns = y > 0; xi = 0 silicon, xi = 1 air. Must be binary; gray values are an error.
%     P     parameter struct (default gcParams()); uses .pixel (um), .meas_min_feature (um),
%           .ruler_timeout (s, per imageruler call), .wg_width (um)
%
%   Layout: rho = 1 - xbin is mirrored about y = 0 to the full width [fliplr(rho), rho].
%   padPx rows of output waveguide (round(wg_width/pixel) cells,
%   centred on y = 0) are attached on the -x side and run to the layout edge; padPx cells of air
%   are added on the other sides and beside the waveguide. The result is T.layout (1 = silicon).
%   Material touching the layout edge counts as extending beyond it (own ignores edge runs; the
%   morphological operations treat the outside as the same material). The waveguide width
%   (wgPx cells) is measured.
%
%   Methods
%     own    MINFEATURE: shortest interior run length along x and y. 0 means no interior run in
%            either direction and passes.
%     ipt    largest r for which imopen (solid) / imclose (void) with strel('disk', r, 0) causes
%            no violation; width = (2*r + 1) cells. A removed (solid) or filled (void) cell is a
%            violation unless it lies within iptTolPx cells of retained material of the same
%            kind. The result for iptTolPx = 0 is kept in T.ipt.*_literal.
%            Inf = no violation up to iptMaxR, or a single material.
%     ruler  imageruler via imageruler2d.py, periodic = (False, False), one call per scheme with
%            timeout P.ruler_timeout; result is the brush diameter in cells. The Python
%            interpreter is $IMAGERULER_PYTHON (default python3).
%            ruler = LARGE_FEATURE_EDGES_STRICT; ruler_none = NONE (recorded only). Timeout or
%            failure gives NaN and a message in T.note.
%
%   Outputs
%     T.solid_nm, T.void_nm   structs with fields own, ipt, ruler, ruler_none (nm)
%     T.pass140_own, T.pass140_ipt, T.pass140_ruler
%                    solid and void both >= P.meas_min_feature; NaN if the method has no value.
%                    An own value of 0 passes; pass140_ruler uses ruler, not ruler_none.
%     T.pass140      AND of the non-NaN method flags; NaN unless own and ipt both have values
%     T.methodsAgree true if all non-NaN method flags are equal
%     T.nIslandSi    4-connected silicon components not touching the layout edge
%     T.nVoid        4-connected air components not touching the layout edge (enclosed holes)
%     T.timeout      struct with logical fields ruler, ruler_none
%     T.note         zero/Inf results, imageruler timeouts and failures ('' if none)
%     also .corner .px_nm .thr_nm .padPx .wgPx .size .layout, .ipt (r_solid r_void tolPx maxR
%     solid_nm_literal void_nm_literal) and .seconds (own ipt ruler ruler_none)
%
%   See also MINFEATURE, MINFEATURE1D, FD3_MEASUREFINAL.

if nargin < 3 || isempty(opt), opt = struct(); end
if nargin < 2 || isempty(P), P = gcParams(); end
o = struct('corner', 2, 'padPx', 20, 'tmpDir', tempdir, 'noRuler', false, 'rawRho', false, ...
    'iptTolPx', 1, 'iptMaxR', [], 'testOverride', struct());
fn = fieldnames(opt);
for q = 1:numel(fn)
    assert(isfield(o, fn{q}), 'fd3_minFeature2d:badOpt', 'fd3_minFeature2d: unknown option opt.%s', fn{q});
    o.(fn{q}) = opt.(fn{q});
end
for f = {'pixel', 'meas_min_feature', 'ruler_timeout', 'wg_width'}
    assert(isfield(P, f{1}), 'fd3_minFeature2d:badP', 'fd3_minFeature2d: P lacks field %s', f{1});
end
assert(ismatrix(xbin) && ~isempty(xbin) && all(xbin(:) == 0 | xbin(:) == 1), 'fd3_minFeature2d:notBinary', ...
    'fd3_minFeature2d: input must be a nonempty binary (0/1) matrix');
pxNm = P.pixel * 1000;
thrNm = P.meas_min_feature * 1000;
notes = {};

% ---- Layout: mirror, attach output waveguide, pad with air ----
if o.rawRho
    L = xbin == 1;                                   % complete layout given, 1 = silicon
    wgPx = 0; padPx = 0;
else
    padPx = o.padPx;
    assert(isscalar(padPx) && padPx >= 1 && padPx == round(padPx), 'fd3_minFeature2d:badOpt', ...
        'fd3_minFeature2d: opt.padPx must be an integer >= 1');
    rho = xbin == 0;                                 % rho = 1 - xbin, 1 = silicon
    full = [fliplr(rho), rho];                       % half domain = right half, as fd3_halfMap
    [nx, ny] = size(full);
    wgPx = round(P.wg_width / P.pixel);
    assert(wgPx >= 2 && mod(wgPx, 2) == 0 && wgPx <= ny, 'fd3_minFeature2d:badWg', ...
        'fd3_minFeature2d: waveguide width %d cells must be even and <= full width %d', wgPx, ny);
    L = false(nx + 2 * padPx, ny + 2 * padPx);
    L(padPx + (1:nx), padPx + (1:ny)) = full;
    L(1:padPx, padPx + ny / 2 + (-wgPx / 2 + 1:wgPx / 2)) = true;   % output waveguide at -x
end
T = struct();
T.corner = o.corner; T.px_nm = pxNm; T.thr_nm = thrNm; T.padPx = padPx; T.wgPx = wgPx; T.size = size(L);
T.solid_nm = struct('own', NaN, 'ipt', NaN, 'ruler', NaN, 'ruler_none', NaN);
T.void_nm = T.solid_nm;
T.nIslandSi = NaN; T.nVoid = NaN;
T.timeout = struct('ruler', false, 'ruler_none', false);
T.ipt = struct('r_solid', NaN, 'r_void', NaN, 'tolPx', o.iptTolPx, 'maxR', NaN, ...
    'solid_nm_literal', NaN, 'void_nm_literal', NaN);
T.seconds = struct('own', NaN, 'ipt', NaN, 'ruler', NaN, 'ruler_none', NaN);

% ---- (1) own: run length along x and y ----
t0 = tic;
[ms, mv] = minFeature(L, P.pixel);                   % um
T.solid_nm.own = round(ms / P.pixel) * pxNm;         % round to whole cells first
T.void_nm.own = round(mv / P.pixel) * pxNm;
if ms == 0, notes{end + 1} = 'own solid = 0: no interior solid run'; end
if mv == 0, notes{end + 1} = 'own void = 0: no interior void run'; end
T.seconds.own = toc(t0);

% ---- (2) ipt: disk imopen / imclose; islands via bwconncomp (4-connected) ----
t0 = tic;
try
    rCap = floor((min(size(L)) - 1) / 2);
    if ~isempty(o.iptMaxR), rCap = min(rCap, o.iptMaxR); end
    T.ipt.maxR = rCap;
    [rS, rSlit] = iptDiskR(L, false, o.iptTolPx, rCap);
    [rV, rVlit] = iptDiskR(L, true, o.iptTolPx, rCap);
    T.ipt.r_solid = rS; T.ipt.r_void = rV;
    T.solid_nm.ipt = (2 * rS + 1) * pxNm; T.void_nm.ipt = (2 * rV + 1) * pxNm;
    T.ipt.solid_nm_literal = (2 * rSlit + 1) * pxNm; T.ipt.void_nm_literal = (2 * rVlit + 1) * pxNm;
    if isinf(rS), notes{end + 1} = sprintf('ipt solid = Inf: no violation up to r = %d', rCap); end
    if isinf(rV), notes{end + 1} = sprintf('ipt void = Inf: no violation up to r = %d', rCap); end
    T.nIslandSi = nInterior(L);
    T.nVoid = nInterior(~L);
catch e
    T.solid_nm.ipt = NaN; T.void_nm.ipt = NaN;
    notes{end + 1} = ['ipt failed: ' e.message];
end
T.seconds.ipt = toc(t0);

% ---- (3) ruler: imageruler, one call and timeout per scheme ----
if o.noRuler
    notes{end + 1} = 'imageruler skipped (opt.noRuler)';
else
    fi = [tempname(o.tmpDir) '.csv'];
    try
        writematrix(double(L), fi);
        sch = {'LARGE_FEATURE_EDGES_STRICT', 'ruler'; 'NONE', 'ruler_none'};
        for q = 1:size(sch, 1)
            t0 = tic;
            [s, v, tmo, msg] = rulerCall(fi, sch{q, 1}, P.ruler_timeout, o.tmpDir);
            T.seconds.(sch{q, 2}) = toc(t0);
            T.solid_nm.(sch{q, 2}) = s * pxNm; T.void_nm.(sch{q, 2}) = v * pxNm;
            T.timeout.(sch{q, 2}) = tmo;
            if ~isempty(msg), notes{end + 1} = sprintf('%s:%s', sch{q, 2}, msg); end %#ok<AGROW>
        end
    catch e
        notes{end + 1} = ['cannot write imageruler input file: ' e.message];
    end
    if exist(fi, 'file'), delete(fi); end
end

% ---- Flags: solid and void >= threshold per method, then combined ----
T.pass140_own = passOf(T.solid_nm.own, T.void_nm.own, thrNm, true);
T.pass140_ipt = passOf(T.solid_nm.ipt, T.void_nm.ipt, thrNm, false);
T.pass140_ruler = passOf(T.solid_nm.ruler, T.void_nm.ruler, thrNm, false);
fo = fieldnames(o.testOverride);
for q = 1:numel(fo)
    assert(ismember(fo{q}, {'pass140_own', 'pass140_ipt', 'pass140_ruler'}), 'fd3_minFeature2d:badOpt', ...
        'fd3_minFeature2d: unknown opt.testOverride field %s', fo{q});
    T.(fo{q}) = o.testOverride.(fo{q});
    notes{end + 1} = sprintf('%s overridden by opt.testOverride', fo{q}); %#ok<AGROW>
end
pv = {T.pass140_own, T.pass140_ipt, T.pass140_ruler};
has = ~cellfun(@(x) isnan(double(x)), pv);
vals = cellfun(@(x) x == 1, pv(has));
if has(1) && has(2)
    T.pass140 = all(vals);
else
    T.pass140 = NaN;                                  % requires values from both own and ipt
end
T.methodsAgree = isempty(vals) || all(vals == vals(1));
T.note = strjoin(notes, ';');
T.layout = L;
end

function p = passOf(s, v, thr, zeroIsNoFeature)
% True if solid and void are both >= thr (nm); NaN if either is NaN. With zeroIsNoFeature, 0 passes.
% The comparison is >= thr - 1e-6 nm.
if isnan(s) || isnan(v), p = NaN; return, end
ok = [s, v] >= thr - 1e-6;
if zeroIsNoFeature, ok = ok | [s, v] == 0; end
p = all(ok);
end

function [rTol, rLit] = iptDiskR(L, isVoid, tolPx, rCap)
% Largest r for which imopen (solid) / imclose (void) with strel('disk', r, 0) has no violation.
% rTol tolerates changes within tolPx cells of retained material; rLit allows none.
% Inf = no violation.
rTol = Inf; rLit = Inf;
if all(L(:)) || ~any(L(:)), return, end              % single material: no feature
near = ones(2 * tolPx + 1);
for r = 1:rCap
    se = strel('disk', r, 0);
    if isVoid
        C = imclose(L, se);
        gone = C & ~L;                               % filled void cells
        kept = ~C;                                   % retained void
    else
        B = imopen(L, se);
        gone = L & ~B;                               % removed solid cells
        kept = B;
    end
    if ~any(gone(:)), continue, end
    if isinf(rLit), rLit = r - 1; end
    if tolPx > 0, gone = gone & ~imdilate(kept, near); end
    if any(gone(:)), rTol = r - 1; return, end
end
end

function n = nInterior(B)
% Number of 4-connected components of B not touching the image edge.
cc = bwconncomp(B, 4);
lab = labelmatrix(cc);
edge = [lab(1, :), lab(end, :), lab(:, 1).', lab(:, end).'];
n = cc.NumObjects - numel(unique(edge(edge > 0)));
end

function [s, v, tmo, msg] = rulerCall(fi, scheme, timeoutS, tmpDir)
% Run imageruler2d.py for one scheme. Returns cells; on timeout or failure NaN and a message.
s = NaN; v = NaN; tmo = false; msg = '';
fo = [tempname(tmpDir) '.txt'];
try
    py = getenv('IMAGERULER_PYTHON'); if isempty(py), py = 'python3'; end
    scr = fullfile(fileparts(mfilename('fullpath')), 'imageruler2d.py');
    [st, out] = system(sprintf('timeout %d "%s" -I "%s" "%s" "%s" %s', timeoutS, py, scr, fi, fo, scheme));
    if st == 124
        tmo = true; msg = sprintf('imageruler timed out (%d s)', timeoutS);
    elseif st ~= 0
        msg = sprintf('imageruler failed (exit code %d): %s', st, strtrim(out));
    else
        c = textscan(fileread(fo), '%s %f %f');
        assert(isscalar(c{2}) && isscalar(c{3}) && strcmp(c{1}{1}, scheme), 'unexpected output file format');
        s = c{2}; v = c{3};
    end
catch e
    msg = ['imageruler failed: ' e.message];
end
if exist(fo, 'file'), delete(fo); end
end
