function res = t12_fdReciprocity()
%T12_FDRECIPROCITY  Reciprocity of the 2D FDFD measurement: fiber -> waveguide vs waveguide -> fiber.
%   RES = T12_FDRECIPROCITY() compares, on the uniform test grating (lossless),
%     fiber -> waveguide:  CE = eta_wg / Pin (modal overlap at x = fd2_x_mon; Pin from the vacuum
%                          reference run);
%     waveguide -> fiber:  waveguide-port mode (power Pmode) overlapped with an upward Gaussian
%                          mode (w0, flat phase) on the plane fd2_z_refl above the Si top, / Pmode.
%   Tolerance: relative difference < 1e-2.
res = {};
S = fd2_scene();
D = fd2_testDesigns(S);
R = fd2_measure(S, D.epsGrating, zeros(S.nDes, 1));
rel = abs(R.CE - R.CE_wf) / R.CE;
res(end+1, :) = {'Reciprocity: fiber->waveguide vs waveguide->fiber (uniform grating, alpha=0)', rel < 1e-2, ...
    sprintf('period %.2f um: CE %.6e, reverse %.6e, rel. error %.1e; residual %s', D.period, R.CE, R.CE_wf, rel, mat2str(R.resid, 2))};
res(end+1, :) = {'Uniform grating period scan (period[um]:CE)', NaN, ...
    sprintf('%s', sprintf('%.2f:%.4f ', D.periodScan.'))};
% INFO: lossy gray design.
P = S.P; w = 2 * pi / P.lam0;
[mat, ~] = designToMaterial(D.gray, P, 2, 8, 0.5, w, 1);
R2 = fd2_measure(S, mat.eps_r, mat.sigma);
res(end+1, :) = {'Reciprocity (gray test design, alpha=0.5)', NaN, ...
    sprintf('CE %.6e, reverse %.6e, rel. error %.1e', R2.CE, R2.CE_wf, abs(R2.CE - R2.CE_wf) / R2.CE)};
end
