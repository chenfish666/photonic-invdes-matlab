function res = t18_optResume()
%T18_OPTRESUME  Resuming gc2dOptimize from a checkpoint reproduces an uninterrupted run.
%   RES = T18_OPTRESUME() uses the full-size scene, uniform 0.5 start, beta schedule [8 16] with
%   2 iterations each (4 total):
%     A: 4 iterations in one go;  B: stop after iteration 2, resume from ckpt_0002.mat to 4.
%   Compares xi, Adam m, v, t after iteration 4 and the 4-iteration CE history. Tolerance:
%   max|dxi|, max|dm|/max|m|, max|dv|/max|v| <= 1e-12, CE history rel. error <= 1e-12, equal t.
res = {};
base = tempname; dA = [base '_A']; dB = [base '_B']; mkdir(dA); mkdir(dB);
o = struct('betaSched', [8 16], 'betaIters', [2 2], 'maxIters', 4, 'quiet', true);
HA = gc2dOptimize(dA, o);
oB = o; oB.stopAfter = 2;
gc2dOptimize(dB, oB);
oB = o; oB.resumeFrom = fullfile(dB, 'ckpt', 'ckpt_0002.mat');
HB = gc2dOptimize(dB, oB);
LA = load(fullfile(dA, 'ckpt', 'ckpt_0004.mat')); LB = load(fullfile(dB, 'ckpt', 'ckpt_0004.mat'));
ex = max(abs(LA.xi - LB.xi));
em = max(abs(LA.st.m - LB.st.m)) / max(abs(LA.st.m));
ev = max(abs(LA.st.v - LB.st.v)) / max(abs(LA.st.v));
ec = max(abs(HA.CE(:) - HB.CE(:)) ./ abs(HA.CE(:)));
ok = ex <= 1e-12 && em <= 1e-12 && ev <= 1e-12 && ec <= 1e-12 && LA.st.t == LB.st.t && size(HB.CE, 1) == 4;
res(end+1, :) = {'Resume: stopped at iteration 2 and resumed vs uninterrupted (4 iterations, full size)', ok, ...
    sprintf('max|dxi| %.1e, m %.1e, v %.1e, CE history %.1e, t %d/%d; CE (iteration 4) %s', ex, em, ev, ec, LA.st.t, LB.st.t, mat2str(HA.CE(end, :), 5))};
res(end+1, :) = {'Resume: iteration count and beta in history', NaN, sprintf('beta %s; per iteration %s s', mat2str(HB.beta), mat2str(HA.seconds, 3))};
rmdir(dA, 's'); rmdir(dB, 's');
end
