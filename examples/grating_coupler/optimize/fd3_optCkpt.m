function varargout = fd3_optCkpt(cmd, varargin)
%FD3_OPTCKPT  Iteration checkpoints of the 3D optimisation loop.
%   Manages <runDir>/ckpt/ckpt_####.mat and <runDir>/ckpt/latest.mat. Every checkpoint is written
%   to ckpt_<k>.mat first and then to latest.mat, each through a temporary file in the same
%   directory followed by movefile.
%
%   Checkpoint fields (stored as top-level MAT variables):
%     xi st H k sceneKey cfgId cfgHash tune stage matlabVer host gpuUUIDs utc
%   k is the number of completed iterations (0 in ckpt_0000); xi is the design for iteration k+1.
%
%   FD3_OPTCKPT('save', RUNDIR, CK) writes CK, a scalar struct with all 13 fields and k a
%   non-negative integer (extra fields are saved too). Creates ckpt/ if needed. Temporary files
%   are named tmp_<pid>_<name> and are never candidates for 'latest'. Errors if a variable is
%   missing from the temporary file.
%
%   [CK, INFO] = FD3_OPTCKPT('latest', RUNDIR) returns the newest usable checkpoint: the larger k
%   of latest.mat and the highest usable ckpt_####.mat, latest.mat on a tie. A file is usable if a
%   full load succeeds without any warning, all 13 fields are present and k is a non-negative
%   integer, equal to the file number for ckpt_####.
%   Unusable files are skipped and the search continues downwards.
%     CK     checkpoint struct, or [] if no file is usable
%     INFO   .file      selected file, full path ('' if none)
%            .k         selected k (NaN if none)
%            .rejected  1-by-n cellstr of rejected files
%            .why       1-by-n cellstr, reason for each rejection
%            .nFiles    number of latest.mat and ckpt_*.mat files, usable or not (0 if no ckpt/)
%            .ignored   files matching ckpt_*.mat but not ckpt_<4+ digits>.mat (counted in
%                       nFiles, neither candidates nor rejected)
%
%   CK = FD3_OPTCKPT('load', FILE) loads an explicit file. Errors with fd3_optCkpt:bad_file if it
%   is missing, unreadable, incomplete or has an invalid k. The file number is not checked.
%
%   DELETED = FD3_OPTCKPT('prune', RUNDIR, KNOW, NKEEP, PERMANENTK) deletes the ckpt_#### files
%   numbered <= KNOW - NKEEP and not in PERMANENTK; latest.mat and temporary files are kept.
%   Returns the deleted numbers as a row vector.
%
%   ID = FD3_OPTCKPT('cfgId', PARTS) builds the configuration identity checked on resume. PARTS
%   needs the fields alpha_a dampField betaSched betaIters xi0Hash P sceneKey simM Qe (error
%   fd3_optCkpt:bad_parts otherwise). ID copies them, except that ID.sim keeps only
%   simM.{core prec every tau t0 lam0 minSteps} and ID.Qe drops the tunable keys. Host, GPUs,
%   MATLAB version, pool, paths and hooks are excluded.
%
%   NAMES = FD3_OPTCKPT('cfgId', IDOLD, IDNEW) returns the differing fields as a 1-by-n cellstr
%   (empty if equal). P, sim and Qe are compared per subfield ('P.eta_xi', 'Qe.opt_stopWin'),
%   other fields as a whole, with isequaln. A field missing on one side counts as different.
%
%   KEYS = FD3_OPTCKPT('tuneKeys') returns the seven tunable options, excluded from the identity:
%     maxIters fd3_resid_tol_opt fd3_resid_tol_opt_adj fd3_max_steps_loop
%     opt_badRerunFactor opt_diskStopGB stop_effective
%   maxIters and stop_effective are not fd3_params fields.
%
%   See also FD3_OPTRUN, FD3_OPTLOG, FD3_HASH.

switch cmd
    case 'save'
        narginchk(3, 3);
        saveCkpt(varargin{:});
    case 'latest'
        narginchk(2, 2);
        [varargout{1}, varargout{2}] = latestCkpt(varargin{:});
    case 'load'
        narginchk(2, 2);
        varargout{1} = loadCkpt(varargin{:});
    case 'prune'
        narginchk(5, 5);
        varargout{1} = pruneCkpt(varargin{:});
    case 'cfgId'
        narginchk(2, 3);
        if nargin == 2
            varargout{1} = cfgBuild(varargin{1});
        else
            varargout{1} = cfgDiff(varargin{1}, varargin{2});
        end
    case 'tuneKeys'
        varargout{1} = tuneKeys();
    otherwise
        error('fd3_optCkpt:unknown_cmd', 'fd3_optCkpt: unknown command %s', cmd);
end
end

% ---------------------------------------------------------------- constants

function f = ckFields()
f = {'xi', 'st', 'H', 'k', 'sceneKey', 'cfgId', 'cfgHash', 'tune', 'stage', ...
    'matlabVer', 'host', 'gpuUUIDs', 'utc'};
end

function k = tuneKeys()
k = {'maxIters', 'fd3_resid_tol_opt', 'fd3_resid_tol_opt_adj', 'fd3_max_steps_loop', ...
    'opt_badRerunFactor', 'opt_diskStopGB', 'stop_effective'};
end

function tf = okK(k)
tf = isnumeric(k) && isscalar(k) && isreal(k) && isfinite(k) && k >= 0 && k == round(k);
end

% ---------------------------------------------------------------- save

function saveCkpt(runDir, ck)
if ~(isstruct(ck) && isscalar(ck))
    error('fd3_optCkpt:bad_ck', 'fd3_optCkpt: ck must be a scalar struct');
end
miss = setdiff(ckFields(), fieldnames(ck));
if ~isempty(miss)
    error('fd3_optCkpt:bad_ck', 'fd3_optCkpt: ck is missing fields %s', strjoin(miss, ' '));
end
if ~okK(ck.k)
    error('fd3_optCkpt:bad_ck', 'fd3_optCkpt: ck.k must be a non-negative integer');
end
d = fullfile(char(runDir), 'ckpt');
if ~isfolder(d), mkdir(d); end
pid = matlabProcessID;
nameK = sprintf('ckpt_%04d.mat', ck.k);

% ckpt_<k>: temporary file, check, rename
tmp = fullfile(d, sprintf('tmp_%d_%s', pid, nameK));
try
    save(tmp, '-struct', 'ck', '-v7');
    w = whos('-file', tmp);
    lost = setdiff(fieldnames(ck), {w.name});
    if ~isempty(lost)
        error('fd3_optCkpt:save_incomplete', 'fd3_optCkpt: temporary file lacks variables %s', strjoin(lost, ' '));
    end
    moveOrThrow(tmp, fullfile(d, nameK));
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end

% latest.mat: copy to a temporary file, then rename
tmp = fullfile(d, sprintf('tmp_%d_latest.mat', pid));
try
    [ok, msg] = copyfile(fullfile(d, nameK), tmp, 'f');
    if ~ok, error('fd3_optCkpt:io', 'fd3_optCkpt: copy to %s failed: %s', tmp, msg); end
    moveOrThrow(tmp, fullfile(d, 'latest.mat'));
catch e
    if isfile(tmp), delete(tmp); end
    rethrow(e);
end
end

function moveOrThrow(src, dst)
[ok, msg] = movefile(src, dst, 'f');
if ~ok, error('fd3_optCkpt:io', 'fd3_optCkpt: movefile to %s failed: %s', dst, msg); end
end

% ---------------------------------------------------------------- load / latest

function [k, why] = peekK(f)
% Read only k; on failure k = NaN and WHY gives the reason.
k = NaN; why = '';
ws = warning('off', 'MATLAB:load:variableNotFound');
restore = onCleanup(@() warning(ws));
try
    s = load(f, '-mat', 'k');
    if ~isfield(s, 'k')
        why = 'no variable k';
    elseif ~okK(s.k)
        why = 'k is not a non-negative integer';
    else
        k = double(s.k);
    end
catch e
    why = ['load(f, ''k'') failed: ', oneLine(e.message)];
end
end

function [ck, why] = readCkpt(f, kName)
% Full load with checks; KNAME = file number (NaN = unchecked). On failure CK = [].
ck = [];
[k, why] = peekK(f);
if ~isempty(why), return, end
if ~isnan(kName) && k ~= kName
    why = sprintf('k = %d differs from file number %d', k, kName);
    return
end
[m0, id0] = lastwarn;
lastwarn('');
try
    c = load(f, '-mat');
catch e
    lastwarn(m0, id0);
    why = ['full load failed: ', oneLine(e.message)];
    return
end
wmsg = lastwarn;
if ~isempty(wmsg)               % load issued a warning
    why = ['full load warned: ', oneLine(wmsg)];
    return
end
lastwarn(m0, id0);
miss = setdiff(ckFields(), fieldnames(c));
if ~isempty(miss)
    why = ['missing fields ', strjoin(miss, ' ')];
    return
end
if ~okK(c.k) || double(c.k) ~= k
    why = 'k after full load differs from k read first';
    return
end
ck = c;
end

function ck = loadCkpt(file)
file = char(file);
if ~isfile(file)
    error('fd3_optCkpt:bad_file', 'fd3_optCkpt: checkpoint file not found: %s', file);
end
[ck, why] = readCkpt(file, NaN);
if isempty(ck)
    error('fd3_optCkpt:bad_file', 'fd3_optCkpt: unusable checkpoint file (%s): %s', why, file);
end
end

function [ck, info] = latestCkpt(runDir)
ck = [];
info = struct('file', '', 'k', NaN, 'rejected', {cell(1, 0)}, 'why', {cell(1, 0)}, ...
    'nFiles', 0, 'ignored', {cell(1, 0)});
d = fullfile(char(runDir), 'ckpt');
if ~isfolder(d), return, end
[nums, files, ignored] = listNumbered(d);
fL = fullfile(d, 'latest.mat');
hasL = isfile(fL);
info.nFiles = numel(nums) + numel(ignored) + double(hasL);
info.ignored = ignored;

kL = -Inf;                      % k of latest.mat (-Inf = absent or rejected)
if hasL
    [k, why] = peekK(fL);
    if isempty(why), kL = k; else, info = reject(info, fL, why); end
end
i = 1;
while i <= numel(nums)
    if kL >= nums(i)            % latest.mat has larger or equal k: try it first
        [c, why] = readCkpt(fL, NaN);
        if ~isempty(c), ck = c; info.file = fL; info.k = double(c.k); return, end
        info = reject(info, fL, why); kL = -Inf;
        continue                % compare the same ckpt_#### again
    end
    [c, why] = readCkpt(files{i}, nums(i));
    if ~isempty(c), ck = c; info.file = files{i}; info.k = double(c.k); return, end
    info = reject(info, files{i}, why);
    i = i + 1;
end
if kL > -Inf                    % no usable ckpt_####, only latest.mat left
    [c, why] = readCkpt(fL, NaN);
    if ~isempty(c), ck = c; info.file = fL; info.k = double(c.k); return, end
    info = reject(info, fL, why);
end
end

function info = reject(info, f, why)
info.rejected{1, end + 1} = f;
info.why{1, end + 1} = why;
end

function [nums, files, ignored] = listNumbered(d)
% ckpt_<4+ digits>.mat sorted by number, descending; other ckpt_*.mat files go to IGNORED.
L = dir(fullfile(d, 'ckpt_*.mat'));
L = L(~[L.isdir]);
nums = zeros(1, 0); files = cell(1, 0); ignored = cell(1, 0);
for i = 1:numel(L)
    t = regexp(L(i).name, '^ckpt_(\d{4,})\.mat$', 'tokens', 'once');
    if isempty(t)
        ignored{1, end + 1} = fullfile(d, L(i).name); %#ok<AGROW>
    else
        nums(1, end + 1) = str2double(t{1}); %#ok<AGROW>
        files{1, end + 1} = fullfile(d, L(i).name); %#ok<AGROW>
    end
end
[nums, o] = sort(nums, 'descend');
files = files(o);
end

% ---------------------------------------------------------------- prune

function deleted = pruneCkpt(runDir, kNow, nKeep, permanentK)
deleted = zeros(1, 0);
d = fullfile(char(runDir), 'ckpt');
if ~isfolder(d), return, end
[nums, files] = listNumbered(d);
for i = 1:numel(nums)
    if nums(i) <= kNow - nKeep && ~any(nums(i) == permanentK(:))
        delete(files{i});
        deleted(1, end + 1) = nums(i); %#ok<AGROW>
    end
end
deleted = sort(deleted);
end

% ---------------------------------------------------------------- cfgId

function id = cfgBuild(p)
req = {'alpha_a', 'dampField', 'betaSched', 'betaIters', 'xi0Hash', 'P', 'sceneKey', 'simM', 'Qe'};
if ~(isstruct(p) && isscalar(p))
    error('fd3_optCkpt:bad_parts', 'fd3_optCkpt: cfgId parts must be a scalar struct');
end
miss = setdiff(req, fieldnames(p));
if ~isempty(miss)
    error('fd3_optCkpt:bad_parts', 'fd3_optCkpt: cfgId parts lack fields %s', strjoin(miss, ' '));
end
simKeys = {'core', 'prec', 'every', 'tau', 't0', 'lam0', 'minSteps'};
if ~isstruct(p.simM) || ~all(isfield(p.simM, simKeys))
    error('fd3_optCkpt:bad_parts', 'fd3_optCkpt: parts.simM must have fields %s', strjoin(simKeys, ' '));
end
if ~(isstruct(p.Qe) && isscalar(p.Qe))
    error('fd3_optCkpt:bad_parts', 'fd3_optCkpt: parts.Qe must be a scalar struct');
end
id = struct();                  % fields are assigned one by one below
id.alpha_a = p.alpha_a;
id.dampField = p.dampField;
id.betaSched = p.betaSched;
id.betaIters = p.betaIters;
id.xi0Hash = p.xi0Hash;
id.P = p.P;
id.sceneKey = p.sceneKey;
id.sim = struct();
for i = 1:numel(simKeys), id.sim.(simKeys{i}) = p.simM.(simKeys{i}); end
id.Qe = rmfield(p.Qe, intersect(tuneKeys(), fieldnames(p.Qe)));
end

function names = cfgDiff(a, b)
if ~(isstruct(a) && isscalar(a) && isstruct(b) && isscalar(b))
    error('fd3_optCkpt:bad_parts', 'fd3_optCkpt: both cfgId arguments must be scalar structs');
end
names = cell(1, 0);
fa = fieldnames(a); fb = fieldnames(b);
fAll = [fa; setdiff(fb, fa, 'stable')];
sub = {'P', 'sim', 'Qe'};
for i = 1:numel(fAll)
    f = fAll{i};
    if ~(isfield(a, f) && isfield(b, f))
        names{1, end + 1} = f; %#ok<AGROW>
        continue
    end
    va = a.(f); vb = b.(f);
    if any(strcmp(f, sub)) && isstruct(va) && isstruct(vb) && isscalar(va) && isscalar(vb)
        ga = fieldnames(va); gb = fieldnames(vb);
        gAll = [ga; setdiff(gb, ga, 'stable')];
        for j = 1:numel(gAll)
            g = gAll{j};
            if ~(isfield(va, g) && isfield(vb, g)) || ~isequaln(va.(g), vb.(g))
                names{1, end + 1} = [f, '.', g]; %#ok<AGROW>
            end
        end
    elseif ~isequaln(va, vb)
        names{1, end + 1} = f; %#ok<AGROW>
    end
end
end

function s = oneLine(s)
s = strtrim(regexprep(s, '\s+', ' '));
end
