function res = t21_paramOverride()
%T21_PARAMOVERRIDE  Explicit parameter struct (opt.P) gives bit-identical outputs.
%   RES = T21_PARAMOVERRIDE() passes the unchanged gcParams as opt.P to gc2dObjective and
%   gc2dMeasureFinal and requires bit-identical results; as a positive control, thresholds
%   0.75/0.25 with R = 138 nm must change them.
res = {};
S = fd2_scene(); D = fd2_testDesigns(S);
P0 = gcParams();
a = gc2dObjective(D.gray, 8, 0.5);
b = gc2dObjective(D.gray, 8, 0.5, struct('P', P0));
same = isequal(a.CE, b.CE) && isequal(a.grad, b.grad) && isequal(a.R_wg, b.R_wg) && isequal(a.grayBar, b.grayBar);
Ma = gc2dMeasureFinal(D.gray, P0.lam0, struct('S', S));
Mb = gc2dMeasureFinal(D.gray, P0.lam0, struct('S', S, 'P', P0));
same = same && isequal(Ma.CE0, Mb.CE0) && isequal(Ma.xbin, Mb.xbin);
P1 = gc2dParamsVariant([0.75 0.50 0.25], 0.138);
c = gc2dObjective(D.gray, 8, 0.5, struct('P', P1));
Mc = gc2dMeasureFinal(D.gray, P0.lam0, struct('S', S, 'P', P1));
ctrl = ~isequal(c.CE, a.CE) && ~isequal(Mc.xbin, Ma.xbin) && isequal(P1.eta_xi, [0.25 0.5 0.75]);
res(end+1, :) = {'Parameter override with default values: gc2dObjective and gc2dMeasureFinal bit-identical', same, ...
    sprintf('CE %s vs %s; binarized CE %s vs %s', mat2str(a.CE, 6), mat2str(b.CE, 6), mat2str(Ma.CE0, 6), mat2str(Mb.CE0, 6))};
res(end+1, :) = {'Positive control: 0.75/0.25, R = 138 nm changes results', ctrl, ...
    sprintf('CE %s; binarized CE %s; eta_xi %s', mat2str(c.CE, 6), mat2str(Mc.CE0, 6), mat2str(P1.eta_xi))};
end
