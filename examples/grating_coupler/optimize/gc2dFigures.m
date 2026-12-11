function gc2dFigures(runDir, H, F)
%GC2DFIGURES  Figures for one 2D optimization run.
%   GC2DFIGURES(RUNDIR, H, F) plots convergence, final design, spectrum and an evolution
%   video of the design from history H (from gc2dOptimize) and final measurement F
%   (from gc2dFinalize).
%   Each figure is saved as .pdf (vector) and .png in RUNDIR/fig. The data go to
%   fig/fig_data.mat; this file is copied to fig/ together with fig/redraw.m, which
%   redraws all figures when run inside fig/.
%
%   See also GC2DFINALIZE.
P = gcParams();
fd = fullfile(runDir, 'fig'); if ~exist(fd, 'dir'), mkdir(fd); end
save(fullfile(fd, 'fig_data.mat'), 'H', 'F');
copyfile([mfilename('fullpath') '.m'], fd);
fid = fopen(fullfile(fd, 'redraw.m'), 'w');
fprintf(fid, '%% Redraws all figures when run in this folder (gcParams must be on the path).\nL = load(''fig_data.mat''); gc2dFigures(fileparts(pwd), L.H, L.F);\n');
fclose(fid);
set(groot, 'defaultFigureVisible', 'off');
k = 1:numel(H.FOM);
x = ((1:size(H.xi, 1))' - 0.5) * P.pixel - P.L_design / 2;
names = {'eroded', 'nominal', 'dilated'};

% ---- Convergence ----
f = figure('Position', [0 0 900 900]);
tl = tiledlayout(f, 4, 1, 'TileSpacing', 'compact');
nexttile; semilogy(k, H.CE, '-o', 'MarkerSize', 3); hold on; semilogy(k, H.FOM, 'k-', 'LineWidth', 1.5);
legend([names {'worst (FOM)'}], 'Location', 'best'); ylabel('CE (in loop)'); grid on
title(tl, sprintf('Convergence (2D; alpha_a = %g; %s)', H.alpha(1), H.stopReason));
nexttile; semilogy(k, H.dFOM, '-o', 'MarkerSize', 3); yline(P.fom_tol, '--'); ylabel('|dFOM|'); grid on
nexttile; plot(k, H.grayTilde(:, 1), '-o', k, squeeze(H.grayBar(2, 1, :)), '-s', 'MarkerSize', 3); ylabel('gray fraction'); grid on
yyaxis right; stairs(k, H.beta, 'k'); ylabel('beta');
legend('xi~ gray fraction', 'projected (nominal) gray fraction', 'beta (right axis)', 'Location', 'best');
nexttile; plot(k, H.R_wg(:, 2), '-o', k, H.R_fib(:, 2), '-s', 'MarkerSize', 3); legend('R_{wg} (nominal)', 'R_{fib} (nominal)');
xlabel('iteration'); ylabel('reflection'); grid on
save2(f, fd, 'convergence');

% ---- Final design ----
f = figure('Position', [0 0 1100 600]);
tiledlayout(f, 2, 1, 'TileSpacing', 'compact');
nexttile; plot(x, H.xiFinal, x, F.M.xi_tilde); yline(P.eta_xi, ':'); ylim([-0.05 1.05]);
legend('xi (design variable)', 'xi~ (filtered)', 'Location', 'best'); ylabel('xi (1 = air)'); title('Final design (2D cross-section along x)'); grid on
nexttile; imagesc(x, 1:3, 1 - F.M.xbin.'); colormap(gca, [1 1 1; 0.3 0.3 0.3]);
yticks(1:3); yticklabels(names); xlabel('x (um)'); title('Binarized variants (gray = Si)')
save2(f, fd, 'final_design');

% ---- Spectrum ----
f = figure('Position', [0 0 800 450]);
lam = [F.M.R{1}.lam] * 1000;
plot(lam, 10 * log10([[F.M.R{1}.CE]; [F.M.R{2}.CE]; [F.M.R{3}.CE]]), '-o', 'MarkerSize', 3);
legend(names, 'Location', 'best'); xlabel('Wavelength (nm)'); ylabel('CE (dB)'); grid on
title('Final measurement: binarized, alpha_a = 0 (2D)');
save2(f, fd, 'spectrum');

% ---- Evolution video ----
try
    v = VideoWriter(fullfile(fd, 'evolution.avi'), 'Motion JPEG AVI'); v.FrameRate = 5; open(v);
    f = figure('Position', [0 0 900 300]);
    for q = 1:size(H.xiTilde, 2)
        clf(f); plot(x, H.xi(:, q), x, H.xiTilde(:, q)); ylim([-0.05 1.05]); grid on
        title(sprintf('iteration %d  beta %g  worst CE %.4f', q, H.beta(q), H.FOM(q))); xlabel('x (um)'); ylabel('xi');
        writeVideo(v, getframe(f));
    end
    close(v); close(f);
catch e
    fid = fopen(fullfile(fd, 'evolution_ERROR.txt'), 'w'); fprintf(fid, '%s\n', e.message); fclose(fid);
end
end

function save2(f, fd, name)
exportgraphics(f, fullfile(fd, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(f, fullfile(fd, [name '.png']), 'Resolution', 150);
close(f);
end
