function varargout = fd3_optLog(cmd, varargin)
%FD3_OPTLOG  Writer of the optimisation text outputs iter_log.tsv, events.log and ALERT.txt.
%   The 3D optimisation code writes these three files only through this function. Times are UTC
%   (ISO 8601, trailing Z). ALERT.txt and a rebuilt TSV are written to a temporary file in the
%   same directory and moved into place.
%
%   COLS = FD3_OPTLOG('columns')
%       1x46 cellstr of iter_log.tsv column names. The first 23 match the log header of
%       gc2dOptimize in name and order; the rest are 3D-specific.
%
%   F = FD3_OPTLOG('hfields')
%       33x2 cell {history field name, number of rows}, derived from 'columns' in order of first
%       appearance. Each field of the history H is a (rows)-by-(iterations) double array,
%       column j = iteration j. Mapping:
%         k                      not stored as an array (row j has k = j; H.k = iterations done)
%         X_ero / X_nom / X_dil  rows 1 / 2 / 3 of H.X (CE, gray_xb, Rwg, Rfib)
%         resid_fwd1..3          rows 1..3 of H.resid_fwd, likewise steps_fwd1..3
%                                (row c = variant c: 1 eroded, 2 nominal, 3 dilated)
%         all other columns      a one-row field of the same name
%
%   FD3_OPTLOG('append', RUNDIR, H, K)
%       Appends the row of iteration K to <RUNDIR>/iter_log.tsv, writing the header first if the
%       file is missing or empty.
%
%   FD3_OPTLOG('rebuild', RUNDIR, H)
%       Rewrites the whole TSV: header plus rows 1..H.k (header only if H.k = 0). Used on resume.
%
%   Values are written with %.10g (k included), NaN as NaN, tab-separated, one row per line;
%   'append' and 'rebuild' produce identical rows. Missing fields, wrong row count or too few
%   columns in H raise fd3_optLog:bad_H and nothing is written.
%
%   FD3_OPTLOG('event', RUNDIR, NAME, CONTENT)
%       Appends "UTC time \t NAME \t CONTENT" to <RUNDIR>/events.log. A char CONTENT has
%       newlines and tabs replaced by spaces; a scalar struct becomes "name=value" pairs joined
%       by "; " (mat2str for numeric and logical values, char as is, other types via disp).
%       Empty RUNDIR: no-op.
%
%   FD3_OPTLOG('alert', RUNDIR, CODE, INFO)
%       Writes <RUNDIR>/ALERT.txt and appends an ALERT event (code=<code>; k=<k>). Fixed
%       format, also produced by run_supervised.sh:
%           time: <UTC>
%           code: <code>
%           k: <last committed iteration>     'none' if no checkpoint can be loaded
%           --- info
%           <info>                            scalar struct: one "name: value" line per field;
%                                             char: as is; empty: omitted
%           resume: <restart condition and command>
%       k is obtained from fd3_optCkpt('latest', RUNDIR) (an error there gives 'none'). An
%       existing non-empty ALERT.txt is kept and the new alert is appended after a separator
%       line. Empty RUNDIR is an error.
%
%   T = FD3_OPTLOG('utc')
%       Current UTC time as yyyy-MM-ddTHH:mm:ssZ.
%
%   See also FD3_OPTCKPT, FD3_OPTRUN, FD3_OBJECTIVESUB.

switch cmd
    case 'columns'
        varargout{1} = columns();
    case 'hfields'
        [~, ~, F] = colMap();
        varargout{1} = F;
    case 'append'
        narginchk(4, 4);
        appendRow(varargin{:});
    case 'rebuild'
        narginchk(3, 3);
        rebuildLog(varargin{:});
    case 'event'
        narginchk(4, 4);
        writeEvent(varargin{:});
    case 'alert'
        narginchk(4, 4);
        writeAlert(varargin{:});
    case 'utc'
        varargout{1} = utcNow();
    otherwise
        error('fd3_optLog:unknown_cmd', 'fd3_optLog: unknown command %s', cmd);
end
end

% ---------------------------------------------------------------- columns

function cols = columns()
% The first 23 columns equal the log header of gc2dOptimize.
cols = {'k', 'beta', 'alpha_a', 'CE_ero', 'CE_nom', 'CE_dil', 'worst', 'FOM', 'abs_dFOM', 'literal', ...
    'gray_xit', 'mnd_xit', 'gray_xb_ero', 'gray_xb_nom', 'gray_xb_dil', ...
    'Rwg_ero', 'Rwg_nom', 'Rwg_dil', 'Rfib_ero', 'Rfib_nom', 'Rfib_dil', 'resid_max', 'seconds', ...
    'rel_dFOM', 'relWin', 'consec', 'firstLiteral', 'segStart', 'CEwf_worst', ...
    'resid_fwd1', 'resid_fwd2', 'resid_fwd3', 'resid_adj', ...
    'steps_fwd1', 'steps_fwd2', 'steps_fwd3', 'steps_adj', ...
    'rerun', 'gap', 'specHit', 'worstSwitch', 'gradNorm', 'adamStep', 'wall_fwd', 'wall_adj', 'ctxSeconds'};
end

function [cols, map, F] = colMap()
% map{j, :} = {H field, row} (column 1, k, is {'', 0}); F = {H field, number of rows}.
cols = columns();
suf = {'ero', 'nom', 'dil'};
map = cell(numel(cols), 2);
map(1, :) = {'', 0};
for j = 2:numel(cols)
    c = cols{j};
    t = regexp(c, '^(.+)_(ero|nom|dil)$', 'tokens', 'once');
    u = regexp(c, '^(resid_fwd|steps_fwd)([123])$', 'tokens', 'once');
    if ~isempty(t)
        map(j, :) = {t{1}, find(strcmp(suf, t{2}))};
    elseif ~isempty(u)
        map(j, :) = {u{1}, str2double(u{2})};
    else
        map(j, :) = {c, 1};
    end
end
names = unique(map(2:end, 1), 'stable');
F = cell(numel(names), 2);
for i = 1:numel(names)
    F{i, 1} = names{i};
    F{i, 2} = max([map{strcmp(map(:, 1), names{i}), 2}]);
end
end

% ---------------------------------------------------------------- iter_log.tsv

function txt = headerLine()
txt = [strjoin(columns(), sprintf('\t')), newline];
end

function txt = rowsText(H, ks)
% Data rows of iterations ks; shared by 'append' and 'rebuild'.
txt = '';
if isempty(ks), return, end
[cols, map, F] = colMap();
nC = numel(cols);
V = zeros(numel(ks), nC);
V(:, 1) = ks(:);
for j = 2:nC
    f = map{j, 1}; r = map{j, 2};
    if ~isfield(H, f)
        error('fd3_optLog:bad_H', 'fd3_optLog: H lacks field %s (column %s)', f, cols{j});
    end
    a = H.(f);
    nR = F{strcmp(F(:, 1), f), 2};
    if ~(isnumeric(a) || islogical(a)) || ~ismatrix(a) || size(a, 1) ~= nR || size(a, 2) < max(ks)
        error('fd3_optLog:bad_H', 'fd3_optLog: H.%s must be a %d x (>= %d) numeric array, got %s %s', ...
            f, nR, max(ks), class(a), mat2str(size(a)));
    end
    V(:, j) = double(a(r, ks));
end
fmt = [repmat('%.10g\t', 1, nC - 1), '%.10g\n'];
txt = sprintf(fmt, V.');
end

function appendRow(runDir, H, k)
mustRunDir(runDir);
if ~(isnumeric(k) && isscalar(k) && k >= 1 && k == round(k))
    error('fd3_optLog:bad_H', 'fd3_optLog: append requires a positive integer k');
end
txt = rowsText(H, k);
f = fullfile(runDir, 'iter_log.tsv');
d = dir(f);
if isempty(d) || d.bytes == 0, txt = [headerLine(), txt]; end
appendText(f, txt);
end

function rebuildLog(runDir, H)
mustRunDir(runDir);
if ~isfield(H, 'k') || ~(isnumeric(H.k) && isscalar(H.k) && H.k >= 0 && H.k == round(H.k))
    error('fd3_optLog:bad_H', 'fd3_optLog: rebuild requires H.k (non-negative integer, iterations done)');
end
txt = [headerLine(), rowsText(H, 1:H.k)];
writeAtomic(fullfile(runDir, 'iter_log.tsv'), txt);
end

% ---------------------------------------------------------------- events.log

function writeEvent(runDir, name, content)
if isempty(runDir), return, end
runDir = char(runDir);
if isstruct(content) && isscalar(content)
    fn = fieldnames(content);
    p = cell(1, numel(fn));
    for i = 1:numel(fn), p{i} = [fn{i}, '=', val2str(content.(fn{i}))]; end
    c = strjoin(p, '; ');
else
    c = val2str(content);
end
line = sprintf('%s\t%s\t%s\n', utcNow(), noBreak(val2str(name)), noBreak(c));
appendText(fullfile(runDir, 'events.log'), line);
end

% ---------------------------------------------------------------- ALERT.txt

function writeAlert(runDir, code, info)
mustRunDir(runDir);
runDir = char(runDir);
code = strtrim(noBreak(val2str(code)));
if isempty(code), code = 'unknown'; end
kStr = 'none';
try
    ck = fd3_optCkpt('latest', runDir);
    if ~isempty(ck), kStr = sprintf('%d', ck.k); end
catch
    kStr = 'none';      % checkpoint lookup failed
end
L = {['time: ', utcNow()]; ['code: ', code]; ['k: ', kStr]; '--- info'};
if isstruct(info) && isscalar(info)
    fn = fieldnames(info);
    for i = 1:numel(fn), L{end + 1, 1} = [fn{i}, ': ', val2str(info.(fn{i}))]; end %#ok<AGROW>
elseif ~isempty(info)
    L{end + 1, 1} = val2str(info);
end
L{end + 1, 1} = ['resume: run_supervised.sh exits 2 while this file (ALERT.txt) exists; restart command: examples/grating_coupler/optimize/run_supervised.sh ', runDir];
txt = [strjoin(L', newline), newline];
f = fullfile(runDir, 'ALERT.txt');
d = dir(f);
if ~isempty(d) && d.bytes > 0
    old = fileread(f, 'Encoding', 'UTF-8');
    if old(end) ~= newline, old(end + 1) = newline; end
    txt = [old, alertSep(), newline, txt];
end
writeAtomic(f, txt);
writeEvent(runDir, 'ALERT', struct('code', code, 'k', kStr));
end

function s = alertSep()
% Separator between successive alerts in one ALERT.txt.
s = '======== later ALERT appended below (content above unchanged) ========';
end

% ---------------------------------------------------------------- helpers

function t = utcNow()
t = char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z'''));
end

function mustRunDir(runDir)
if isempty(runDir) || ~(ischar(runDir) || (isstring(runDir) && isscalar(runDir)))
    error('fd3_optLog:no_runDir', 'fd3_optLog: this command requires a non-empty runDir');
end
end

function s = val2str(v)
% One-line text: char rows as is, 2D numeric/logical via mat2str, other types via disp.
try
    if isstring(v) && isscalar(v), v = char(v); end
    if ischar(v) && (isrow(v) || isempty(v))
        s = reshape(v, 1, []);
    elseif (isnumeric(v) || islogical(v)) && ismatrix(v)
        s = mat2str(v);
    else
        s = strtrim(regexprep(evalc('disp(v)'), '\s+', ' '));
    end
catch e
    s = ['<cannot convert to text: ', strtrim(regexprep(e.message, '\s+', ' ')), '>'];
end
end

function s = noBreak(s)
% Replace newlines and tabs by spaces.
s = regexprep(s, '[\r\n\t]', ' ');
end

function appendText(f, txt)
fid = fopen(f, 'a', 'n', 'UTF-8');
if fid < 0, error('fd3_optLog:io', 'fd3_optLog: cannot open %s', f); end
try
    fprintf(fid, '%s', txt);
catch e
    fclose(fid);
    rethrow(e);
end
fclose(fid);
end

function writeAtomic(f, txt)
% Temporary file in the same directory, then rename.
tmp = sprintf('%s.tmp%d', f, matlabProcessID);
fid = fopen(tmp, 'w', 'n', 'UTF-8');
if fid < 0, error('fd3_optLog:io', 'fd3_optLog: cannot open %s', tmp); end
try
    fprintf(fid, '%s', txt);
catch e
    fclose(fid);
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
fclose(fid);
[ok, msg] = movefile(tmp, f, 'f');
if ~ok
    if isfile(tmp), delete(tmp); end
    error('fd3_optLog:io', 'fd3_optLog: movefile to %s failed: %s', f, msg);
end
end
