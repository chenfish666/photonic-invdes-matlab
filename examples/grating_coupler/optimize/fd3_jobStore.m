function varargout = fd3_jobStore(cmd, varargin)
%FD3_JOBSTORE  Per-simulation result cache for resuming an interrupted iteration.
%   Each completed forward or adjoint simulation (one fd3_worker call) is written atomically
%   to <dir>/<key>.mat, where the key is a hash of all inputs. After a restart, simulations
%   already finished within the current iteration are loaded instead of recomputed. The
%   caller passes the per-iteration directory (<jobDir>/k####) as DIR.
%
%   SIMM = FD3_JOBSTORE('simM', SIMOPT, S)
%       Merged simulation options, identical to the merge in fd3_buildSim (same field set as
%       its info.o). Defaults from Q = fd3_params(): tau = Q.fd3_src_tau, t0 = [],
%       lam0 = S.lam0, tol = Q.fd3_resid_tol, every = Q.fd3_resid_every,
%       maxSteps = Q.fd3_max_steps, core = Q.fd3_core, prec = 'double', useGPU = false,
%       minSteps = 0, verbose = false; then every field of SIMOPT is applied; an empty t0
%       becomes Q.fd3_src_t0f * tau.
%
%   KEY = FD3_JOBSTORE('key', S, EPSHALF, SIGHALF, KIND, SIMOPT, CTXKEY)
%       KEY = fd3_hash(EPSHALF, SIGHALF, S.key, KIND, SIMK, CTXKEY, fd3_params(), keyVersion),
%       where SIMK is SIMM without verbose, progressDir and progressFile; any extra fields
%       (e.g. snapR) are included. KIND is 'fwd' or 'adj'; CTXKEY is Ctx.key.
%
%   FD3_JOBSTORE('save', DIR, KEY, OUT)
%       Saves the fd3_worker output OUT (.R .M .des .epsRule .worker .kind, plus .epsCb for
%       'edge4harm'). OUT.simM is a required additional field; KEY is added here. Fields
%       are stored as top-level variables; DIR is created if needed. The file is written as
%       <key>.mat.tmp<PID> (-v7.3) and renamed to <key>.mat.
%       OUT is checked against the load assertions below before writing.
%       Leftover *.tmp<PID> files are removed with their directory by 'purge'.
%
%   [OUT, WHY] = FD3_JOBSTORE('load', DIR, KEY)
%   [OUT, WHY] = FD3_JOBSTORE('load', DIR, KEY, KIND)
%       Hit: OUT = stored struct (with .key and .simM), WHY = ''.
%       No file: OUT = [], WHY = 'missing'.
%       Otherwise OUT = [] and WHY is the rejection reason. A file is accepted if it has
%       R (with resid, steps), M, des, epsRule, worker, epsCb when epsRule = 'edge4harm', a
%       key equal to KEY, and kind 'fwd' or 'adj' (equal to KIND if given). R.resid, R.steps,
%       R.Umax, R.A, R.sJ, R.sM, epsCb and all numbers in M must be finite; non-finite values
%       are rejected on load only.
%
%   REMOVED = FD3_JOBSTORE('purge', JOBDIR, K)
%       Deletes subdirectories k#### (4 or more digits) of JOBDIR with number < K; iteration K
%       is kept. No-op if JOBDIR does not exist. REMOVED is a cell array of deleted names.
%       rmdir errors are rethrown.
%
%   Error identifiers
%     fd3_jobStore:bad_cmd   unknown command
%     fd3_jobStore:bad_arg   invalid argument (key not 64 lowercase hex characters, kind not
%                            fwd/adj, k not a non-negative integer, ...)
%     fd3_jobStore:bad_out   OUT for 'save' is missing fields or OUT.key differs from KEY
%
%   Files are saved with -v7.3 compression unless the local constant noCompression() is true.
%
%   See also FD3_HASH, FD3_WORKER, FD3_BUILDSIM, FD3_OBJECTIVESUB.

switch cmd
    case 'simM'
        narginchk(3, 3);
        varargout{1} = mergeSim(varargin{1}, varargin{2});
    case 'key'
        narginchk(7, 7);
        varargout{1} = makeKey(varargin{:});
    case 'save'
        narginchk(4, 4);
        saveJob(varargin{:});
    case 'load'
        narginchk(3, 4);
        [varargout{1}, varargout{2}] = loadJob(varargin{:});
    case 'purge'
        narginchk(3, 3);
        varargout{1} = purgeJobs(varargin{:});
        if nargout == 0, varargout = {}; end
    otherwise
        error('fd3_jobStore:bad_cmd', 'fd3_jobStore: unknown command %s', char(string(cmd)));
end
end

function v = keyVersion()
% Version of the key definition (hashed fields and order, fields dropped from simK, fd3_hash
% serialization).
v = 1;
end

function tf = noCompression()
% true: save with -nocompression.
tf = false;
end

function simM = mergeSim(simOpt, S)
% Same merge as fd3_buildSim.
if isempty(simOpt), simOpt = struct(); end
if ~(isstruct(simOpt) && isscalar(simOpt))
    error('fd3_jobStore:bad_arg', 'fd3_jobStore(''simM''): simOpt must be a scalar struct or empty');
end
Q = fd3_params();
o = struct('tau', Q.fd3_src_tau, 't0', [], 'lam0', S.lam0, 'tol', Q.fd3_resid_tol, ...
    'every', Q.fd3_resid_every, 'maxSteps', Q.fd3_max_steps, 'core', Q.fd3_core, ...
    'prec', 'double', 'useGPU', false, 'minSteps', 0, 'verbose', false);
fn = fieldnames(simOpt); for q = 1:numel(fn), o.(fn{q}) = simOpt.(fn{q}); end
if isempty(o.t0), o.t0 = Q.fd3_src_t0f * o.tau; end
simM = o;
end

function key = makeKey(S, epsHalf, sigHalf, kind, simOpt, ctxKey)
checkKind(kind, '''key'' kind');
if ~(ischar(ctxKey) && isrow(ctxKey))
    error('fd3_jobStore:bad_arg', 'fd3_jobStore(''key''): ctxKey must be a non-empty char row (Ctx.key)');
end
simK = mergeSim(simOpt, S);
drop = {'verbose', 'progressDir', 'progressFile'};
simK = rmfield(simK, drop(isfield(simK, drop)));
key = fd3_hash(epsHalf, sigHalf, S.key, kind, simK, ctxKey, fd3_params(), keyVersion());
end

function saveJob(dirPath, key, out)
checkKey(key);
if ~(isstruct(out) && isscalar(out))
    error('fd3_jobStore:bad_out', 'fd3_jobStore(''save''): out must be a scalar struct');
end
if isfield(out, 'key') && ~isequal(out.key, key)
    error('fd3_jobStore:bad_out', 'fd3_jobStore(''save''): out.key differs from key');
end
out.key = key;
why = checkOut(out, key, []);
if isempty(why) && ~(isfield(out, 'simM') && isstruct(out.simM))
    why = 'missing_field: simM';
end
if ~isempty(why)
    error('fd3_jobStore:bad_out', 'fd3_jobStore(''save''): %s', why);
end
if ~isfolder(dirPath), mkdir(dirPath); end
final = fullfile(dirPath, [key '.mat']);
tmp = sprintf('%s.tmp%d', final, feature('getpid'));
cleanupTmp = onCleanup(@() deleteIfThere(tmp));        % no temp file left if save or movefile fails
if noCompression()
    save(tmp, '-struct', 'out', '-v7.3', '-nocompression');
else
    save(tmp, '-struct', 'out', '-v7.3');
end
movefile(tmp, final);
end

function [out, why] = loadJob(dirPath, key, kind)
if nargin < 3, kind = []; end
checkKey(key);
if ~isempty(kind), checkKind(kind, '''load'' kind'); end
out = [];
f = fullfile(dirPath, [key '.mat']);
if ~isfile(f)
    why = 'missing';
    return
end
try
    L = load(f);
catch err
    why = sprintf('load_failed: %s', strrep(err.message, newline, ' '));
    return
end
why = checkOut(L, key, kind);
if isempty(why)
    why = checkFinite(L);
end
if isempty(why), out = L; end
end

function why = checkFinite(out)
% Returns a rejection reason if the residual, step count, measurements or field data
% contain non-finite values; '' otherwise.
why = '';
if ~(isnumeric(out.R.resid) && ~isempty(out.R.resid) && all(isfinite(out.R.resid(:))))
    why = 'nonfinite: R.resid';
    return
end
if ~(isnumeric(out.R.steps) && ~isempty(out.R.steps) && all(isfinite(out.R.steps(:))))
    why = 'nonfinite: R.steps';
    return
end
if isfield(out.R, 'Umax') && isnumeric(out.R.Umax) && ~isempty(out.R.Umax) && ~all(isfinite(out.R.Umax(:)))
    why = 'nonfinite: R.Umax';
    return
end
cellFields = {'A', 'sJ', 'sM'};
for q = 1:numel(cellFields)
    fn = cellFields{q};
    if ~isfield(out.R, fn), continue; end
    bad = findNonFinite(out.R.(fn), ['R.' fn]);
    if ~isempty(bad)
        why = ['nonfinite: ' bad];
        return
    end
end
if isfield(out, 'epsCb')
    bad = findNonFinite(out.epsCb, 'epsCb');
    if ~isempty(bad)
        why = ['nonfinite: ' bad];
        return
    end
end
bad = findNonFinite(out.M, 'M');
if ~isempty(bad)
    why = ['nonfinite: ' bad];
end
end

function where = findNonFinite(v, name)
% Path of the first numeric array (searching cells and structs) with NaN/Inf; '' if none.
where = '';
if isnumeric(v)
    if ~isempty(v) && ~all(isfinite(v(:)))
        where = name;
    end
elseif iscell(v)
    for i = 1:numel(v)
        where = findNonFinite(v{i}, sprintf('%s{%d}', name, i));
        if ~isempty(where), return; end
    end
elseif isstruct(v)
    fn = fieldnames(v);
    for i = 1:numel(v)
        for j = 1:numel(fn)
            if isscalar(v), nm = sprintf('%s.%s', name, fn{j}); else, nm = sprintf('%s(%d).%s', name, i, fn{j}); end
            where = findNonFinite(v(i).(fn{j}), nm);
            if ~isempty(where), return; end
        end
    end
end
end

function why = checkOut(out, key, kind)
% Field / key / kind assertions shared by 'load' and 'save'. Returns '' if valid.
why = '';
need = {'R', 'M', 'des', 'epsRule', 'worker'};
has = isfield(out, need);
if ~all(has)
    why = ['missing_field: ' strjoin(need(~has), ',')];
    return
end
if ~isstruct(out.R) || ~all(isfield(out.R, {'resid', 'steps'}))
    why = 'missing_field: R.resid / R.steps';
    return
end
if ischar(out.epsRule) && strcmp(out.epsRule, 'edge4harm') && ~isfield(out, 'epsCb')
    why = 'missing_field: epsCb(epsRule = edge4harm)';
    return
end
if ~isfield(out, 'key') || ~ischar(out.key) || ~strcmp(out.key, key)
    why = 'key_mismatch: stored key differs from file name (or is missing)';
    return
end
if ~isfield(out, 'kind') || ~ischar(out.kind) || ~any(strcmp(out.kind, {'fwd', 'adj'}))
    why = 'bad_kind: kind missing or not fwd/adj';
    return
end
if ~isempty(kind) && ~strcmp(out.kind, kind)
    why = sprintf('kind_mismatch: stored %s, requested %s', out.kind, kind);
    return
end
end

function removed = purgeJobs(jobDir, k)
if ~(isnumeric(k) && isscalar(k) && isfinite(k) && k >= 0 && k == round(k))
    error('fd3_jobStore:bad_arg', 'fd3_jobStore(''purge''): k must be a non-negative integer');
end
removed = {};
if ~isfolder(jobDir), return; end
d = dir(jobDir);
for q = 1:numel(d)
    if ~d(q).isdir, continue; end
    tok = regexp(d(q).name, '^k(\d{4,})$', 'tokens', 'once');
    if isempty(tok), continue; end
    if str2double(tok{1}) < k
        [ok, msg, msgId] = rmdir(fullfile(jobDir, d(q).name), 's');
        if ~ok, error(msgId, 'fd3_jobStore(''purge''): cannot remove %s: %s', d(q).name, msg); end
        removed{end + 1} = d(q).name; %#ok<AGROW>
    end
end
end

function checkKey(key)
if ~(ischar(key) && isrow(key) && ~isempty(regexp(key, '^[0-9a-f]{64}$', 'once')))
    error('fd3_jobStore:bad_arg', 'fd3_jobStore: key must be 64 lowercase hex characters (fd3_hash output)');
end
end

function checkKind(kind, what)
if ~(ischar(kind) && any(strcmp(kind, {'fwd', 'adj'})))
    error('fd3_jobStore:bad_arg', 'fd3_jobStore: %s must be ''fwd'' or ''adj''', what);
end
end

function deleteIfThere(f)
if isfile(f), delete(f); end
end
