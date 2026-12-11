function out = fd3_worker(g, epsHalf, sigHalf, kind, ctxOpt, simOpt)
%FD3_WORKER  One simulation as a unit of work for a pool worker (parfeval).
%   OUT = FD3_WORKER(G, EPSHALF, SIGHALF, KIND, CTXOPT, SIMOPT)
%
%   Inputs
%     G                 scene geometry S.g; the worker scene is fd3_scene(G), kept while G is
%                       unchanged
%     EPSHALF, SIGHALF  per-pixel eps and sigma of the scene (S.nPix; half domain: y > 0 only)
%     KIND              'fwd' | 'adj' (see fd3_runOne) | 'ctx' (compute or load fd3_context and
%                       return Ctx)
%     CTXOPT            options for fd3_context; .cacheDir is the disk cache shared by the workers
%     SIMOPT            options for fd3_runOne / fd3_simulate; .progressDir makes each job append
%                       its residual to <dir>/<kind>_<time>_pid<PID>.txt
%   Output
%     OUT   output of fd3_runOne plus .epsRule (.epsCb) for fd3_grad on the client and
%           .worker (pid, uuid, seconds, simSeconds)
%
%   GPU jobs (core = 'mex' or useGPU) first check that no foreign process is on the worker card
%   and raise fd3_worker:busy otherwise (unless FD3_GPU_COEXIST=1).
t0 = tic;
persistent Sc
if isempty(Sc) || ~isequaln(Sc.g, g), Sc = fd3_scene(g); end
S = Sc;
pid = feature('getpid');
usesGPU = (isfield(simOpt, 'core') && strcmp(simOpt.core, 'mex')) || (isfield(simOpt, 'useGPU') && simOpt.useGPU);
uuid = '';
if usesGPU
    gd = gpuDevice(); uuid = gd.UUID;
    [~, s] = system('nvidia-smi --query-compute-apps=gpu_uuid,pid --format=csv,noheader');
    L = strsplit(strtrim(s), newline);
    onCard = [];
    for q = 1:numel(L)
        p = strsplit(L{q}, ',');
        if numel(p) >= 2 && strcmp(strtrim(p{1}), uuid), onCard(end + 1) = str2double(p{2}); end %#ok<AGROW>
    end
    if any(onCard == pid)
        other = onCard(onCard ~= pid);
    elseif isscalar(onCard)
        % a single process on the card with a PID other than getpid is taken as this worker
        other = [];
    else
        other = onCard;
    end
    if ~isempty(other) && ~strcmp(getenv('FD3_GPU_COEXIST'), '1')   % allowed if FD3_GPU_COEXIST=1
        error('fd3_worker:busy', 'fd3_worker: card %s has processes other than %d: %s', uuid, pid, mat2str(other));
    end
end
Ctx = fd3_context(S, ctxOpt);
if strcmp(kind, 'ctx')
    out = Ctx;
    return
end
prec = 'double'; if isfield(simOpt, 'prec'), prec = simOpt.prec; end
mat = fd3_material(S, epsHalf, sigHalf, struct('prec', prec));
if isfield(simOpt, 'progressDir') && ~isempty(simOpt.progressDir)      % per-job progress file (progressFile of fd3_simulate)
    simOpt.progressFile = fullfile(simOpt.progressDir, sprintf('%s_%s_pid%d.txt', kind, char(datetime('now', 'Format', 'HHmmss')), pid));
    simOpt = rmfield(simOpt, 'progressDir');
end
out = fd3_runOne(S, mat, kind, Ctx, simOpt);
out.epsRule = mat.epsRule;
if isfield(mat, 'epsCb'), out.epsCb = mat.epsCb; end
out.worker = struct('pid', pid, 'uuid', uuid, 'seconds', toc(t0), 'simSeconds', out.R.seconds);
end
