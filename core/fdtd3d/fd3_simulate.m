function R = fd3_simulate(S, mat, srcs, mons, opt)
%FD3_SIMULATE  Run one FDTD simulation until the fields have decayed.
%   R = FD3_SIMULATE(S, MAT, SRCS, MONS, OPT) runs until the source has ended and the residual
%   r = sqrt(U/Umax) <= OPT.tol, or until OPT.maxSteps.
%     MAT   FD3_MATERIAL output
%     SRCS  struct array .type 'J'|'M', .comp 1..3, .box, .prof (box-sized, real). All sources share
%           s(t) = sin(w0 (t - t0)) exp(-((t - t0)/tau)^2), J sampled at (n+1/2)dt, M at n dt.
%     MONS  struct array .comp, .box, .omega
%     OPT   .tau .t0 .lam0 .tol .every .maxSteps .minSteps .core .prec .useGPU .verbose
%           (defaults FD3_DEFAULTS), and optionally
%           .snapR         residual thresholds; R.snap(k) (.thr .n .r .A .sJ .sM) stores the
%                          result a run with tol = thr would return
%           .progressFile  text file to which [step r] is appended at every energy check
%   R.A{m} holds the DFT fields of monitor m (exp(-i*omega*t)); R.sJ{m}, R.sM{m} the source
%   spectra of the J and M samplings at its frequencies. Also R.steps, R.resid, R.Umax,
%   R.rHist ([step r]), R.residBad, R.seconds.
%
%   See also FD3_BUILDSIM, FD3_CORE.
if nargin < 5, opt = struct(); end
t1 = tic;
[sim, info] = fd3_buildSim(S, mat, srcs, mons, opt);
o = info.o; ampJ = info.ampJ; ampM = info.ampM; tOff = info.tOff; dt = sim.dt;
snapR = []; if isfield(o, 'snapR'), snapR = sort(o.snapR(:)', 'descend'); end
R.snap = struct('thr', {}, 'n', {}, 'r', {}, 'A', {}, 'sJ', {}, 'sM', {});
K = fd3_core(o.core, 'init', [], sim);
Umax = 0; U = 0; done = false; rHist = zeros(0, 2);
while ~done
    K = fd3_core(o.core, 'run', K, o.every);
    U = fd3_core(o.core, 'energy', K);
    Umax = max(Umax, U);
    tnow = K.n * dt;
    r = sqrt(U / max(Umax, realmin));
    rHist(end + 1, :) = [K.n, r]; %#ok<AGROW>
    while ~isempty(snapR) && tnow > tOff && K.n >= o.minSteps && r <= snapR(1)
        R.snap(end + 1) = struct('thr', snapR(1), 'n', K.n, 'r', r, 'A', {fd3_core(o.core, 'acc', K)}, 'sJ', {{}}, 'sM', {{}});
        snapR(1) = [];
    end
    if o.verbose, fprintf('  step %6d  t=%8.2f  r=%.3e\n', K.n, tnow, r); end
    if isfield(o, 'progressFile') && ~isempty(o.progressFile)
        fid = fopen(o.progressFile, 'a'); fprintf(fid, '%d %.6e\n', K.n, r); fclose(fid);
    end
    if (tnow > tOff && K.n >= o.minSteps && r <= o.tol) || K.n + o.every > o.maxSteps
        done = true;
    end
end
R.A = fd3_core(o.core, 'acc', K);
fd3_core(o.core, 'free', K);
R.steps = K.n; R.resid = sqrt(U / max(Umax, realmin)); R.Umax = Umax;
R.rHist = rHist;
R.residBad = R.resid > o.tol;
% Source spectra of the sampled sequence over the steps actually taken
nn = (0:K.n - 1);
R.sJ = cell(1, numel(mons)); R.sM = cell(1, numel(mons));
for m = 1:numel(mons)
    om = mons(m).omega(:)';
    R.sJ{m} = (ampJ(1:K.n) * exp(1i * ((nn' + 0.5) * dt) * om)) * dt;
    R.sM{m} = (ampM(1:K.n) * exp(1i * (nn' * dt) * om)) * dt;
end
for k = 1:numel(R.snap)        % snapshot spectra are truncated at the snapshot step
    ns = (0:R.snap(k).n - 1);
    for m = 1:numel(mons)
        om = mons(m).omega(:)';
        R.snap(k).sJ{m} = (ampJ(1:R.snap(k).n) * exp(1i * ((ns' + 0.5) * dt) * om)) * dt;
        R.snap(k).sM{m} = (ampM(1:R.snap(k).n) * exp(1i * (ns' * dt) * om)) * dt;
    end
end
R.opt = o; R.seconds = toc(t1);
end
