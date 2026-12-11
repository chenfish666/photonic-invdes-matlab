function T = minFeature1d(xbin, opt)
%MINFEATURE1D  Minimum solid/void line width and island count of a binary 1D design.
%   T = MINFEATURE1D(XBIN, OPT) measures XBIN (nDes-by-1, 1 = air, 0 = silicon), padded with
%   silicon on the left (output waveguide) and air on the right. Segments touching either end
%   are not features; features at the junction with the padding are. OPT.noRuler = true skips
%   imageruler. Widths in nm, by three methods:
%     own    run lengths of inner segments              T.own_solid_nm, T.own_void_nm
%     ipt    largest L with imopen(b, ones(1,L)) == b   T.ipt_solid_nm, T.ipt_void_nm
%     ruler  imageruler 0.3.0 via imageruler1d.py (row tiled along y, periodic), Python from
%            IMAGERULER_PYTHON (default python3), timeout P.ruler_timeout s
%            T.ruler_*_nm (ignore scheme NONE), T.ruler_strict_*_nm (LARGE_FEATURE_EDGES_STRICT),
%            T.ruler_note (error message, '' on success)
%   T.solid_nm, T.void_nm    own values (Inf without inner segments)
%   T.nIslandSi, T.nVoid     inner silicon / air segments; T.ipt_nIslandSi from bwconncomp
%   T.pass140                both widths >= P.meas_min_feature
%   T.methodsAgree           own, ipt and (if available) ruler widths are equal
%
%   See also FD3_MINFEATURE2D, GCPARAMS.
if nargin < 2, opt = struct(); end
P = gcParams();
px = P.pixel * 1000;
pad = 100;
solid = [true(pad, 1); xbin(:) == 0; false(pad, 1)].';      % 1 = silicon
% ---- own ----
[sw, vw, nIs, nV] = runLengths(solid);
T.own_solid_nm = sw * px; T.own_void_nm = vw * px;
T.nIslandSi = nIs; T.nVoid = nV;
% ---- ipt ----
T.ipt_solid_nm = iptOpen(solid) * px;
T.ipt_void_nm = iptOpen(~solid) * px;
cc = bwconncomp(solid, 4);
T.ipt_nIslandSi = cc.NumObjects - 1;            % exclude the piece attached to the waveguide
% ---- imageruler ----
T.ruler_solid_nm = NaN; T.ruler_void_nm = NaN; T.ruler_strict_solid_nm = NaN; T.ruler_strict_void_nm = NaN; T.ruler_note = '';
if ~isfield(opt, 'noRuler') || ~opt.noRuler
    try
        fi = [tempname '.csv']; fo = [tempname '.txt'];
        writematrix(double(solid), fi);
        py = getenv('IMAGERULER_PYTHON'); if isempty(py), py = 'python3'; end
        scr = fullfile(fileparts(mfilename('fullpath')), 'imageruler1d.py');
        % on timeout only the ruler values are NaN
        [s, out] = system(sprintf('timeout %d "%s" -I "%s" "%s" "%s"', P.ruler_timeout, py, scr, fi, fo));
        if s == 124, error('imageruler timed out (%d s)', P.ruler_timeout); end
        if s ~= 0, error('imageruler failed: %s', out); end
        c = textscan(fileread(fo), '%s %f %f');
        T.ruler_solid_nm = c{2}(1) * px; T.ruler_void_nm = c{3}(1) * px;
        T.ruler_strict_solid_nm = c{2}(2) * px; T.ruler_strict_void_nm = c{3}(2) * px;
        delete(fi); delete(fo);
    catch e
        T.ruler_note = e.message;
    end
end
T.solid_nm = T.own_solid_nm; T.void_nm = T.own_void_nm;
T.pass140 = T.own_solid_nm >= P.meas_min_feature * 1000 && T.own_void_nm >= P.meas_min_feature * 1000;
T.methodsAgree = isequal(T.own_solid_nm, T.ipt_solid_nm) && isequal(T.own_void_nm, T.ipt_void_nm) ...
    && (isnan(T.ruler_solid_nm) || (T.ruler_solid_nm == T.own_solid_nm && T.ruler_void_nm == T.own_void_nm));
end

function [sw, vw, nIs, nV] = runLengths(b)
d = diff([~b(1), b, ~b(end)]);
st = find(d ~= 0);
len = diff(st);
val = b(st(1:end-1));
inner = true(size(len)); inner(1) = false; inner(end) = false;   % segments touching either end are excluded
s = len(inner & val); v = len(inner & ~val);
if isempty(s), sw = Inf; else, sw = min(s); end
if isempty(v), vw = Inf; else, vw = min(v); end
nIs = numel(s); nV = numel(v);
end

function w = iptOpen(b)
% Largest L for which opening with a 1 x L line leaves b unchanged.
w = 0;
for L = 1:numel(b)
    if ~isequal(imopen(b, true(1, L)), b), break, end
    w = L;
end
if w == numel(b), w = Inf; end
end
