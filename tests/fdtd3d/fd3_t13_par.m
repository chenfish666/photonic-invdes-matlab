function R = fd3_t13_par(what, runDir, refDir)
%FD3_T13_PAR  Checks of parallel scheduling (CPU workers, two GPUs) and of optimization resume.
%   Small scene fd3_testScene('half'), design rng(3) xi = 0.3 + 0.4*rand, beta 8, alpha_a 0.5,
%   three robust variants, opt.sim.tol = 1e-6.
%
%   R = FD3_T13_PAR('a', RUNDIR)          CPU 'ref' double: fd3_objectivePar on 2 CPU workers vs
%                                         fd3_objective on the client, both single-threaded.
%   R = FD3_T13_PAR('b', RUNDIR, ADIR)    'mex' single on two GPUs vs the 'a' results in ADIR.
%                                         fd3_poolInit takes one GPU lock per worker.
%   R = FD3_T13_PAR('d1', RUNDIR)         fd3_optimize: run A, 3 iterations uninterrupted; run B,
%                                         same settings with stopAfter = 1. GPU.
%   R = FD3_T13_PAR('d2', RUNDIR, D1DIR)  in a new MATLAB process: resume B from ckpt_0001 to 3 and
%                                         C from ckpt_0002 of A to 3; pass: bitwise identical to A. GPU.
%   Results are appended to RUNDIR/RESULTS.txt (PASS/FAIL/INFO).
if nargin < 3, refDir = ''; end
cd(runDir);
switch what
    case 'a'
        maxNumCompThreads(1);
        [S, opt, xi] = setup(fullfile(runDir, 'cache'), 'ref');
        t0 = tic; [pool, info] = fd3_poolInit([], struct('nCPU', 2)); opt.pool = pool;
        rec(runDir, 'pool (CPU)', NaN, sprintf('CPU pool %d workers, PID %s', pool.NumWorkers, mat2str(info.workerPid)), t0);
        t0 = tic; outP = fd3_objectivePar(xi, 8, 0.5, opt);
        rec(runDir, 'Parallel (2 CPU workers)', NaN, sprintf('%.0f s, rounds %d, Ctx %.0f s, steps %s', outP.seconds, outP.par.rounds, outP.par.ctxSeconds, mat2str(outP.steps)), t0);
        delete(pool); opt = rmfield(opt, 'pool');
        t0 = tic; outS = fd3_objective(xi, 8, 0.5, opt);
        rec(runDir, 'Sequential (client)', NaN, sprintf('%.0f s', outS.seconds), t0);
        save(fullfile(runDir, 'par_cpu.mat'), 'outP', 'outS', 'xi');
        [worst, tab] = cmpAll(outP, outS);
        rec(runDir, 'Parallel vs sequential: all fields except seconds, gradInfo, par', worst <= 1e-13, ...
            sprintf('tol 1e-13; max rel. diff %.3e; %s', worst, tab), t0);
        R = struct('outP', outP, 'outS', outS);
    case 'b'
        maxNumCompThreads(8);
        L = load(fullfile(refDir, 'par_cpu.mat'));
        [S, opt, xi] = setup(fullfile(runDir, 'cache'), 'mex');
        t0 = tic; [pool, info] = fd3_poolInit([1 2]);
        assert(~isempty(pool) && pool.NumWorkers == 2, 'two GPUs required (%s)', strjoin(info.note, ';'));
        rec(runDir, 'pool (GPU)', NaN, poolTxt(info), t0);
        opt.pool = pool;
        t0 = tic; outM = fd3_objectivePar(xi, 8, 0.5, opt);
        rec(runDir, 'mex on two GPUs', NaN, parTxt(outM), t0);
        save(fullfile(runDir, 'par_gpu.mat'), 'outM', 'info');
        dCE = abs(outM.CE - L.outP.CE) ./ abs(L.outP.CE);
        cs = zeros(1, 3); dg = zeros(1, 3);
        for c = 1:3
            a = outM.gradAll(:, c); b = L.outP.gradAll(:, c);
            cs(c) = (a' * b) / (norm(a) * norm(b)); dg(c) = norm(a - b) / norm(b);
        end
        rec(runDir, 'CE (three variants): mex on two GPUs vs CPU parallel run', all(dCE <= 1e-5), sprintf('tol 1e-5; rel. diff %s', mat2str(dCE, 3)), t0);
        rec(runDir, 'Gradient direction cosine (three variants)', all(cs >= 0.999), sprintf('tol >= 0.999; cos %s; INFO rel. diff (2-norm) %s', mat2str(cs, 12), mat2str(dg, 3)), t0);
        rec(runDir, 'INFO other fields vs CPU parallel run', NaN, sprintf('R_wg %s; R_fib %s; CE_wf %s (rel. diff)', ...
            mat2str(abs(outM.R_wg - L.outP.R_wg) ./ abs(L.outP.R_wg), 3), mat2str(abs(outM.R_fib - L.outP.R_fib) ./ abs(L.outP.R_fib), 3), ...
            mat2str(abs(outM.CE_wf - L.outP.CE_wf) ./ abs(L.outP.CE_wf), 3)), t0);
        delete(pool);
        R = outM;
    case 'd1'
        maxNumCompThreads(1);
        [S, opt, xi] = setup(fullfile(runDir, 'cache'), 'mex');
        t0 = tic; [pool, info] = fd3_poolInit([1 2]);
        assert(~isempty(pool) && pool.NumWorkers == 2, 'two GPUs required (%s)', strjoin(info.note, ';'));
        rec(runDir, 'pool (resume)', NaN, poolTxt(info), t0);
        opt.pool = pool;
        oo = optOpt(opt, xi);
        t0 = tic; HA = fd3_optimize(fullfile(runDir, 'A'), oo);
        rec(runDir, 'Resume: run A, 3 iterations uninterrupted', NaN, sprintf('FOM %s; per iteration %s s', mat2str(HA.FOM, 10), mat2str(HA.seconds, 4)), t0);
        oo.stopAfter = 1;
        t0 = tic; HB1 = fd3_optimize(fullfile(runDir, 'B'), oo);
        rec(runDir, 'Resume: run B stopped after iteration 1', NaN, sprintf('FOM %s', mat2str(HB1.FOM, 10)), t0);
        delete(pool);
        R = struct('HA', HA, 'HB1', HB1);
    case 'd2'
        maxNumCompThreads(1);
        [S, opt, xi] = setup(fullfile(refDir, 'cache'), 'mex');    % reuse the context cache files of the d1 run
        t0 = tic; [pool, info] = fd3_poolInit([1 2]);
        assert(~isempty(pool) && pool.NumWorkers == 2, 'two GPUs required (%s)', strjoin(info.note, ';'));
        rec(runDir, 'Resume pool (new MATLAB process)', NaN, poolTxt(info), t0);
        opt.pool = pool;
        oo = optOpt(opt, xi);
        LA = load(fullfile(refDir, 'A', 'ckpt', 'ckpt_0003.mat'));
        HA = LA.H; HA.xiFinal = LA.xi;
        bDir = fullfile(runDir, 'B'); mkdir(fullfile(bDir, 'ckpt'));
        copyfile(fullfile(refDir, 'B', 'ckpt', 'ckpt_0001.mat'), fullfile(bDir, 'ckpt'));
        cDir = fullfile(runDir, 'C'); mkdir(fullfile(cDir, 'ckpt'));
        copyfile(fullfile(refDir, 'A', 'ckpt', 'ckpt_0002.mat'), fullfile(cDir, 'ckpt'));
        oo.resumeFrom = fullfile(bDir, 'ckpt', 'ckpt_0001.mat');
        t0 = tic; HB = fd3_optimize(bDir, oo);
        [okB, txtB] = cmpH(HA, HB);
        rec(runDir, 'Resume: B stopped at 1, resumed in new process to 3, vs uninterrupted A', okB, ['criterion: bitwise identical; ' txtB], t0);
        oo.resumeFrom = fullfile(cDir, 'ckpt', 'ckpt_0002.mat');
        t0 = tic; HC = fd3_optimize(cDir, oo);
        [okC, txtC] = cmpH(HA, HC);
        rec(runDir, 'Resume: C from checkpoint 2 of A to 3, vs A', okC, ['criterion: bitwise identical; ' txtC], t0);
        delete(pool);
        R = struct('HB', HB, 'HC', HC);
end
end

function [S, opt, xi] = setup(cacheDir, core)
[S, opt] = fd3_testScene('half');
opt.sim.tol = 1e-6;
if strcmp(core, 'mex'), opt.sim.core = 'mex'; opt.sim.prec = 'single'; else, opt.sim.core = 'ref'; opt.sim.prec = 'double'; end
opt.ctx = struct('sim', opt.sim, 'cacheDir', cacheDir);
rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
end

function oo = optOpt(opt, xi)
oo = struct('obj', opt, 'alpha_a', 0.5, 'betaSched', [8 16], 'betaIters', [2 1], 'maxIters', 3, 'xi0', xi);
end

function [worst, tab] = cmpAll(a, b)
skip = {'seconds', 'gradInfo', 'par'};
f = setdiff(union(fieldnames(a), fieldnames(b)), skip);
worst = 0; parts = {};
for q = 1:numel(f)
    if ~isfield(a, f{q}) || ~isfield(b, f{q}), worst = Inf; parts{end + 1} = sprintf('%s missing', f{q}); continue; end %#ok<AGROW>
    x = a.(f{q}); y = b.(f{q});
    if ischar(x) || islogical(x)
        e = double(~isequal(x, y));
    else
        x = double(x); y = double(y);
        if ~isequal(size(x), size(y)), e = Inf;
        else
            ok = ~(isnan(x) & isnan(y));
            den = max(abs(y(ok)), [], 'all'); if isempty(den) || den == 0, den = 1; end
            e = max(abs(x(ok) - y(ok)), [], 'all') / den; if isempty(e), e = 0; end
        end
    end
    worst = max(worst, e);
    parts{end + 1} = sprintf('%s %.1e', f{q}, e); %#ok<AGROW>
end
tab = strjoin(parts, ', ');
end

function [ok, txt] = cmpH(A, B)
f = {'FOM', 'CE', 'worst', 'R_wg', 'R_fib', 'CE_wf', 'resid', 'steps', 'residBad', 'skipped', 'beta', 'xi', 'grad', 'k', 'xiFinal'};
bad = {};
for q = 1:numel(f)
    if ~isequaln(A.(f{q}), B.(f{q}))
        x = double(A.(f{q})); y = double(B.(f{q}));
        if isequal(size(x), size(y)), e = max(abs(x(:) - y(:))) / max(max(abs(x(:))), realmin); else, e = Inf; end
        bad{end + 1} = sprintf('%s differs (max rel. diff %.2e)', f{q}, e); %#ok<AGROW>
    end
end
ok = isempty(bad);
if ok, txt = sprintf('%d fields bitwise identical (%s); FOM %s', numel(f), strjoin(f, ' '), mat2str(B.FOM, 12));
else, txt = strjoin(bad, ';'); end
end

function t = poolTxt(info)
t = sprintf('%s: gpuDevice %s, UUID %s, nvidia-smi index %s, lock %s, lock-holder PID %s, worker PID %s', info.mode, mat2str(info.gpu), ...
    strjoin(info.uuid, ' '), mat2str(info.smiIndex), strjoin(info.lockFile, ' '), mat2str(info.lockPid), mat2str(info.workerPid));
if ~isempty(info.note), t = [t ';' strjoin(info.note, ';')]; end
end

function t = parTxt(o)
j = o.par.jobs;
s = arrayfun(@(x) sprintf('c%d %s pid %d %s... %d steps %.1f s', x.c, x.kind, x.pid, x.uuid(1:min(12, end)), x.steps, x.simSeconds), j, 'uni', 0);
t = sprintf('total %.1f s, Ctx %.1f s, wall time of 6 jobs %.1f s, rounds %d; %s', o.seconds, o.par.ctxSeconds, o.par.wall, o.par.rounds, strjoin(s, ';'));
end

function rec(runDir, name, pass, txt, t0)
if isnan(pass), s = 'INFO'; elseif pass, s = 'PASS'; else, s = 'FAIL'; end
fid = fopen(fullfile(runDir, 'RESULTS.txt'), 'a');
l = sprintf('%s  %s | %s  (%.1f s,%s)\n', s, name, txt, toc(t0), char(datetime('now', 'TimeZone', 'local')));
fprintf(fid, '%s', l); fclose(fid); fprintf('%s', l);
end
