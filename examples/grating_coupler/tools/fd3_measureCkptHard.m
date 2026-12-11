function out = fd3_measureCkptHard(inFile, cfgFile, outDir, opt)
%FD3_MEASURECKPTHARD  Hard-threshold CE of a saved design, measured like the end of an optimisation run.
%   OUT = FD3_MEASURECKPTHARD(INFILE, CFGFILE, OUTDIR) measures the eroded / nominal / dilated CE of the
%   binarized design with fd3_hardCE in production mode (settings of the final measurement in
%   fd3_optRun) and saves OUTDIR/hard_kNNNN.mat.
%   OUT = FD3_MEASURECKPTHARD(..., OPT) with options:
%     .cacheDir   context cache directory (default OUTDIR/ctxcache)
%     .gpuList    GPUs for the worker pool (default cfg.gpuList)
%
%   INFILE is a ckpt_NNNN.mat or mid_final_kNNNN.mat file (fields xi, k); CFGFILE is the run's
%   run_config.mat (uses cfg.P, .obj.sim, .params, .gpuList), with cfg.sceneKind = 'prod' (half
%   domain) and cfg.production = true. OUT has fields k, xi, xiHash, corners, CE, resid, tol,
%   maxSteps, residBad, steps, seconds, wall, ctxKey, utc, src.
%
%   See also FD3_HARDCE, FD3_OPTRUN.
if nargin < 4, opt = struct(); end
tAll = tic;
c = load(cfgFile, 'cfg'); cfg = c.cfg;
if ~strcmp(cfg.sceneKind, 'prod') || ~cfg.production
    error('fd3_measureCkptHard:unsupported', 'requires sceneKind=prod and production=true (got %s)', cfg.sceneKind);
end
m = load(inFile, 'xi', 'k'); xi = m.xi; k = m.k;
if ~isfolder(outDir), mkdir(outDir); end
cacheDir = fullfile(outDir, 'ctxcache');
if isfield(opt, 'cacheDir') && ~isempty(opt.cacheDir), cacheDir = opt.cacheDir; end
if ~isfolder(cacheDir), mkdir(cacheDir); end
gl = cfg.gpuList; if isfield(opt, 'gpuList'), gl = opt.gpuList; end

[pool, pinfo] = fd3_poolInit(gl, struct('nCPU', 0));
cl = onCleanup(@() delete(gcp('nocreate')));
if isempty(pool) || numel(pinfo.gpu) < 1
    error('fd3_measureCkptHard:no_gpu', 'no GPU available: %s', strjoin(pinfo.note, ';'));
end

S = fd3_scene();
P = gcParams();
if isfield(cfg, 'P') && ~isempty(cfg.P)
    fn = fieldnames(cfg.P); for q = 1:numel(fn), P.(fn{q}) = cfg.P.(fn{q}); end
end
P.R_filter = P.filter_R; P.eta_xi = 1 - P.eta_solid;
sim0 = cfg.obj.sim;
prm = struct(); if isfield(cfg, 'params') && ~isempty(cfg.params), prm = cfg.params; end
Qe = fd3_params(); fp = fieldnames(prm); for q = 1:numel(fp), Qe.(fp{q}) = prm.(fp{q}); end
ctxOpt = struct('cacheDir', cacheDir);
if ~isequal(size(xi), S.nPix)
    error('fd3_measureCkptHard:size', 'xi size %s does not match S.nPix %s', mat2str(size(xi)), mat2str(S.nPix));
end

so = sim0; so.tol = Qe.fd3_resid_tol_opt; so.maxSteps = Qe.fd3_max_steps_loop;   % production tolerances
sm = fd3_jobStore('simM', so, S);
wantTol = double(sm.tol); wantMaxSteps = double(sm.maxSteps);

tW = tic;
r = fd3_hardCE(pool, S, xi, 1:3, struct('P', P, 'ctx', ctxOpt, 'sim', sim0, 'params', prm, 'production', true));
wall = toc(tW);

M = struct();
M.k = k; M.xi = xi; M.xiHash = fd3_hash(xi);
M.corners = [r.c]; M.CE = [r.CE]; M.resid = [r.resid];
M.tol = r(1).tol; M.maxSteps = wantMaxSteps; M.residBad = logical([r.residBad]);
M.steps = [r.steps]; M.seconds = [r.seconds]; M.wall = wall;
M.ctxKey = r(1).ctxKey; M.utc = fd3_optLog('utc'); M.src = inFile;
f = fullfile(outDir, sprintf('hard_k%04d.mat', k));
fprintf('measureCkptHard RAW k=%d CE=%s resid=%s steps=%s tol=%g wall=%.0fs\n', k, mat2str(M.CE, 10), mat2str(M.resid, 6), mat2str(M.steps), M.tol, wall);
try
    tmp = [f '.tmp.mat']; save(tmp, '-struct', 'M', '-v7'); movefile(tmp, f);
catch e1
    fprintf('save failed: %s\n', e1.message);
    fn = fieldnames(M);
    for q = 1:numel(fn), fprintf('  %s: %s %s\n', fn{q}, class(M.(fn{q})), mat2str(size(M.(fn{q})))); end
    f = strrep(f, '.mat', '_v73.mat'); save(f, '-struct', 'M');
end
fprintf('measureCkptHard k=%d CE=[%.8f %.8f %.8f] resid=[%.3g %.3g %.3g] tol=%g steps=[%d %d %d] wall=%.0fs total=%.0fs -> %s\n', ...
    k, M.CE, M.resid, M.tol, M.steps, wall, toc(tAll), f);
out = M;
end
