function runDir = startRun(name, cmd)
%STARTRUN  Create a run directory and record command, parameters, git state and environment.
%   RUNDIR = STARTRUN(NAME, CMD) creates <repo>/runs/<yyyymmdd-HHMMSS>-<NAME>/
%   (local time stamp) and starts a diary in it.
%     NAME  short run name
%     CMD   command string of this run, copied into COMMAND.txt
%
%   Files written:
%     COMMAND.txt               CMD and time stamp
%     PARAMS.txt / params.mat   full gcParams table (printParams output and struct)
%     GIT.txt                   HEAD, uncommitted-changes flag, git status and diff
%     ENV.txt                   ver, host name, maxNumCompThreads, nvidia-smi,
%                               gpuDeviceTable (no GPU is selected, no context created)
%     log.txt                   diary of the rest of the session
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
stamp = char(datetime('now', 'TimeZone', 'local', 'Format', 'yyyyMMdd-HHmmss'));
runDir = fullfile(root, 'runs', [stamp '-' name]);
mkdir(runDir);

writeText(fullfile(runDir, 'COMMAND.txt'), sprintf('%s\nlocal time %s\n', cmd, stamp));

P = gcParams(); %#ok<NASGU>
save(fullfile(runDir, 'params.mat'), 'P');
writeText(fullfile(runDir, 'PARAMS.txt'), evalc('printParams'));

% git is called with the pager disabled.
g = sprintf('GIT_PAGER=cat PAGER=cat git --no-pager -C "%s"', root);
[~, head] = system([g ' rev-parse HEAD']);
[~, st] = system([g ' status --porcelain']);
[~, df] = system([g ' diff HEAD']);
dirty = ~isempty(strtrim(st));
writeText(fullfile(runDir, 'GIT.txt'), sprintf('HEAD %s\nuncommitted changes: %d\n--- status\n%s\n--- diff HEAD\n%s', ...
    strtrim(head), dirty, st, df));

env = evalc('ver');
[~, h] = system('hostname'); env = [env sprintf('\nhostname: %s', h)];
env = [env sprintf('maxNumCompThreads = %d\n', maxNumCompThreads)];
[~, s] = system('nvidia-smi --query-gpu=index,name,uuid,memory.used,memory.total,utilization.gpu,temperature.gpu,clocks.sm,driver_version --format=csv');
env = [env sprintf('--- nvidia-smi\n%s\n', s)];
[~, s] = system('nvidia-smi --query-compute-apps=gpu_uuid,pid,process_name,used_memory --format=csv');
env = [env sprintf('--- nvidia-smi compute apps\n%s\n', s)];
if ~isempty(ver('parallel'))
    try
        env = [env sprintf('--- gpuDeviceTable\n%s', evalc('disp(gpuDeviceTable)'))];
    catch e
        env = [env sprintf('gpuDeviceTable failed: %s\n', e.message)];
    end
end
writeText(fullfile(runDir, 'ENV.txt'), env);

diary(fullfile(runDir, 'log.txt'));
fprintf('# run dir: %s\n# HEAD %s uncommitted changes %d\n', runDir, strtrim(head), dirty);
end

function writeText(f, s)
fid = fopen(f, 'w');
fprintf(fid, '%s', s);
fclose(fid);
end
