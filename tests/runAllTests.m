function nFail = runAllTests(which)
%RUNALLTESTS  Run a group of tests and print PASS / FAIL / INFO / SKIP per row.
%   NFAIL = RUNALLTESTS(WHICH) runs the group WHICH and returns the number of FAIL rows.
%   Groups selected by WHICH (the tests rely on the paths added by setupPaths):
%     runAllTests            basic group: grating-coupler design chain, 1D and small 2D scenes
%     runAllTests('fast')    basic group without t05
%     runAllTests('fdfd2d')  2D frequency-domain engine on the full-size grating coupler section
%     runAllTests('chain2d') 2D chain: symbolic derivatives (t19, Symbolic Math Toolbox),
%                            parameter override, resume consistency, gradient
%     runAllTests('fdtd3d')  3D engine on CPU (reference core, small scenes)
%     runAllTests('every')   all of the above
%
%   Each test returns rows {label, status, details}; status true/false is PASS/FAIL, NaN is INFO
%   (numbers only) and 'SKIP' is SKIP. A test that throws is recorded as one FAIL row.
%   Stand-alone checks in tests/fdtd3d, called directly (each returns the same rows):
%     CPU: fd3_t2_mode (requires WGMODES; path read from WGMODES_DIR), fd3_t8_slice, fd3_t9_epsRule,
%          fd3_t10_measure, fd3_t11_recipSlice
%     GPU / CUDA core: fd3_t12_mexRerun, fd3_t13_par, fd3_t14_prod
if nargin < 1, which = 'all'; end
tests = {@t01_formulas, @t02_lengthscale, @t03_sigma1d, @t04_slabmode, @t07_fixedbeta, @t06_fdfd2d, @t05_adjoint2d};
names = {'t01_formulas', 't02_lengthscale', 't03_sigma1d', 't04_slabmode', 't07_fixedbeta', 't06_fdfd2d', 't05_adjoint2d'};
if strcmp(which, 'fast'), tests(end) = []; names(end) = []; end
g2 = {@t10_fdVacuumFlux, @t11_fdSlabAiry, @t12_fdReciprocity, @t13_fdPML, @t15_fdAbsorption, @t16_fdLightBudget, @t17_fdMeasure, @t14_fdGrad};
g2n = {'t10_fdVacuumFlux', 't11_fdSlabAiry', 't12_fdReciprocity', 't13_fdPML', 't15_fdAbsorption', 't16_fdLightBudget', 't17_fdMeasure', 't14_fdGrad'};
if strcmp(which, 'fdfd2d'), tests = g2; names = g2n; end
gc = {@t19_symbolicDerivs, @t21_paramOverride, @t18_optResume, @t20_fdGradXiTilde};
gcn = {'t19_symbolicDerivs', 't21_paramOverride', 't18_optResume', 't20_fdGradXiTilde'};
if strcmp(which, 'chain2d'), tests = gc; names = gcn; end
g3 = {@fd3_t1_material, @fd3_t3_modeInject, @fd3_t4_vacuum, @() fd3_t5_grad('D2'), @fd3_t6_halfFull, @fd3_t7_budget};
g3n = {'fd3_t1_material', 'fd3_t3_modeInject', 'fd3_t4_vacuum', 'fd3_t5_grad(D2)', 'fd3_t6_halfFull', 'fd3_t7_budget'};
if strcmp(which, 'fdtd3d'), tests = g3; names = g3n; end
if strcmp(which, 'every'), tests = [tests g2 gc g3]; names = [names g2n gcn g3n]; end
nFail = 0; nPass = 0; nInfo = 0; nSkip = 0;
for k = 1:numel(tests)
    t0 = tic;
    try
        r = tests{k}();
    catch err      % record as FAIL and continue with the next test
        r = {'Test threw an error', false, sprintf('%s (%s line %d)', err.message, err.stack(1).name, err.stack(1).line)};
    end
    fprintf('\n[%s]  %.1f s\n', names{k}, toc(t0));
    for j = 1:size(r, 1)
        if ischar(r{j, 2}) && strcmp(r{j, 2}, 'SKIP'), s = 'SKIP'; nSkip = nSkip + 1;
        elseif isnan(r{j, 2}), s = 'INFO'; nInfo = nInfo + 1;
        elseif r{j, 2}, s = 'PASS'; nPass = nPass + 1;
        else, s = 'FAIL'; nFail = nFail + 1;
        end
        fprintf('  %s  %s | %s\n', s, r{j, 1}, r{j, 3});
    end
end
if nSkip > 0
    fprintf('\nPASS %d   FAIL %d   SKIP %d   (plus %d INFO rows, numbers only)\n', nPass, nFail, nSkip, nInfo);
else
    fprintf('\nPASS %d   FAIL %d   (plus %d INFO rows, numbers only)\n', nPass, nFail, nInfo);
end
end
