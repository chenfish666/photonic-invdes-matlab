function [pool, info] = fd3_poolInit(gpuList, opt)
%FD3_POOLINIT  Process pool for multi-GPU scheduling.
%   [POOL, INFO] = FD3_POOLINIT(GPULIST) starts one worker per GPU in GPULIST (MATLAB GPU indices,
%   1-based). POOL is the opt.pool input of fd3_objectivePar; an existing pool is closed first.
%   [POOL, INFO] = FD3_POOLINIT([], struct('nCPU', N)) starts a CPU-only pool of N workers.
%
%   Options
%     .lockDir  lock-file directory (default $HOME/.fd3_gpulocks; files gpu<nvidia-smi index>.lock)
%     .lock     true (default): each worker takes a flock on its card (UUID -> nvidia-smi index)
%     .nCPU     number of CPU workers when GPULIST is empty (default 0: no pool)
%
%   The client never creates a GPU context; UUIDs come from gpuDeviceTable. Each worker takes the
%   lock (flock -n; gives up the card if it fails), checks with nvidia-smi that no other process is
%   on the card, selects it with gpuDevice, verifies the UUID and sets maxNumCompThreads(1).
%   The lock is held by a background shell that exits within 2 s after the worker process ends;
%   INFO.lockPid is the PID of that shell. Cards that cannot be taken are skipped;
%   with none left, POOL = []. Setting FD3_GPU_COEXIST=1 allows sharing a card with existing
%   processes.
%
%   INFO fields: .mode ('gpu' | 'cpu' | 'none'), .gpu (MATLAB indices), .uuid, .smiIndex,
%   .lockFile, .lockPid, .workerPid, .note (reasons a card was skipped)
if nargin < 1, gpuList = []; end
if nargin < 2, opt = struct(); end
lockDir = fullfile(getenv('HOME'), '.fd3_gpulocks');
if isfield(opt, 'lockDir'), lockDir = opt.lockDir; end
useLock = true; if isfield(opt, 'lock'), useLock = opt.lock; end
nCPU = 0; if isfield(opt, 'nCPU'), nCPU = opt.nCPU; end
info = struct('mode', 'none', 'gpu', [], 'uuid', {{}}, 'smiIndex', [], 'lockFile', {{}}, 'lockPid', [], ...
    'workerPid', [], 'note', {{}});
old = gcp('nocreate'); if ~isempty(old), delete(old); end

if isempty(gpuList)
    pool = [];
    if nCPU < 1, return; end
    pool = parpool('Processes', nCPU);
    spmd, maxNumCompThreads(1); wp = feature('getpid'); end
    info.mode = 'cpu'; info.workerPid = cell2mat(wp(:)');
    return
end

% ---- UUID and nvidia-smi index of each card (no GPU context on the client)
T = gpuDeviceTable(["Index" "Name" "UUID"]);
[~, smi] = system('nvidia-smi --query-gpu=index,uuid --format=csv,noheader');
keep = []; uu = {}; si = []; lf = {};
for k = gpuList(:)'
    r = find(T.Index == k, 1);
    if isempty(r), info.note{end + 1} = sprintf('gpuDevice(%d) does not exist', k); continue; end
    u = char(T.UUID(r));
    tok = regexp(smi, ['(\d+),\s*' regexptranslate('escape', u)], 'tokens', 'once');
    assert(~isempty(tok), 'fd3_poolInit: %s not found by nvidia-smi', u);
    a0 = appsOn(u);
    if ~isempty(a0)
        if coexistOK()
            info.note{end + 1} = sprintf('Sharing (FD3_GPU_COEXIST=1): gpuDevice(%d) %s has %d processes %s, using it', k, u, numel(a0), mat2str(a0));
        else
            info.note{end + 1} = sprintf('gpuDevice(%d) %s is busy, skipped', k, u); continue;
        end
    end
    keep(end + 1) = k; uu{end + 1} = u; si(end + 1) = str2double(tok{1}); %#ok<AGROW>
    lf{end + 1} = fullfile(lockDir, sprintf('gpu%d.lock', si(end))); %#ok<AGROW>
end
for q = 1:numel(info.note), fprintf('fd3_poolInit: %s\n', info.note{q}); end
if isempty(keep), pool = []; return; end

pool = parpool('Processes', numel(keep));
spmd
    k = keep(spmdIndex); u = uu{spmdIndex}; f = lf{spmdIndex};
    [ok, msg, lp, wp] = bindWorker(k, u, f, useLock);
end
ok = cell2mat(ok(:)'); msg = msg(:)'; lp = cell2mat(lp(:)'); wp = cell2mat(wp(:)');
if ~all(ok)
    for q = find(~ok), info.note{end + 1} = msg{q}; fprintf('fd3_poolInit: %s\n', msg{q}); end
    delete(pool);
    pause(3);                                    % let the workers release their locks
    if any(ok)
        [pool, i2] = fd3_poolInit(keep(ok), opt);
        i2.note = [info.note i2.note]; info = i2;
    else
        pool = [];
    end
    return
end
info.mode = 'gpu'; info.gpu = keep; info.uuid = uu; info.smiIndex = si; info.lockFile = lf;
info.lockPid = lp; info.workerPid = wp;
if numel(keep) == 1, info.note{end + 1} = 'Single GPU: 1 worker'; end
end

function [ok, msg, lockPid, pid] = bindWorker(k, u, f, useLock)
% On the worker: take lock -> check card is free -> select card -> verify UUID
ok = false; msg = ''; lockPid = 0; pid = feature('getpid');
maxNumCompThreads(1);
if useLock
    st = [tempname '.lockpid'];
    cmd = sprintf(['flock -n %s -c ''echo $$ > %s; while kill -0 %d 2>/dev/null; do sleep 2; done'' ' ...
        '> /dev/null 2>&1 &'], f, st, pid);
    system(cmd);
    for t = 1:50
        if isfile(st), break; end
        pause(0.2);
    end
    if ~isfile(st), msg = sprintf('Lock %s held by another process, gpuDevice(%d) skipped', f, k); return; end
    pause(0.2);
    lockPid = str2double(strtrim(fileread(st)));
end
a = appsOn(u);
if ~isempty(a) && ~coexistOK()
    msg = sprintf('Card %s still busy after locking (%s), skipped', u, mat2str(a));
    if lockPid > 0, system(sprintf('kill %d', lockPid)); end
    return
end
g = gpuDevice(k);
if ~strcmp(g.UUID, u)
    msg = sprintf('gpuDevice(%d) UUID %s does not match %s', k, g.UUID, u);
    if lockPid > 0, system(sprintf('kill %d', lockPid)); end
    return
end
ok = true;
end

function pids = appsOn(u)
% PIDs of compute processes on the card with UUID u
[~, s] = system('nvidia-smi --query-compute-apps=gpu_uuid,pid --format=csv,noheader');
pids = [];
L = strsplit(strtrim(s), newline);
for q = 1:numel(L)
    p = strsplit(L{q}, ',');
    if numel(p) >= 2 && strcmp(strtrim(p{1}), u), pids(end + 1) = str2double(p{2}); end %#ok<AGROW>
end
end

function tf = coexistOK()
% FD3_GPU_COEXIST=1: use a card even if other processes are on it (the lock is still taken).
% Otherwise a card with any process on it is skipped.
tf = strcmp(getenv('FD3_GPU_COEXIST'), '1');
end
