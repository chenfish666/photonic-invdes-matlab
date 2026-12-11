function res = t07_fixedbeta()
%T07_FIXEDBETA  Fixed beta with a uniform 0.5 start and robust thresholds 0.25 / 0.75.
%   RES = T07_FIXEDBETA() evaluates tanhProjection at beta = 8, 16, 32:
%     - xi_bar and d(xi_bar)/d(xi~) at filtered value 0.5, threshold 0.25 (eroded variant at the
%       uniform start);
%     - remaining Si 1 - xi_bar at filtered value 0.30, threshold 0.25;
%     - d(xi_bar)/d(xi~) at filtered value 0.5, threshold 0.4 (INFO row).
res = {};
betas = [8 16 32];

d = zeros(1, 3); xb = zeros(1, 3);
for k = 1:3
    [xb(k), d(k)] = tanhProjection(0.5, betas(k), 0.25);          % eroded variant (threshold 0.25) at the uniform start
end
res(end+1, :) = {'Fixed beta: eroded variant xi_bar at start (beta = 16, 32)', xb(2) > 0.999 && xb(3) > 0.999999, ...
    sprintf('xi_bar = %.4f / %.6f / %.6f (beta = 8 / 16 / 32; 1 = all air)', xb(1), xb(2), xb(3))};
res(end+1, :) = {'Fixed beta: projection derivative at start, threshold 0.25', d(1) > 0.2 && d(2) < 0.02 && d(3) < 1e-5, ...
    sprintf('d(xi_bar)/d(xi~) = %.3g / %.3g / %.3g', d(1), d(2), d(3))};

left = zeros(1, 3);
for k = 1:3
    left(k) = 1 - tanhProjection(0.30, betas(k), 0.25);           % feature with filtered Si fraction 0.70
end
res(end+1, :) = {'Fixed beta: remaining Si at filtered Si fraction 0.70', left(1) > 0.3 && left(3) < 0.05, ...
    sprintf('remaining Si %.1f%% / %.1f%% / %.1f%%', 100 * left(1), 100 * left(2), 100 * left(3))};

d2 = zeros(1, 3);
for k = 1:3
    [~, d2(k)] = tanhProjection(0.5, betas(k), 0.4);              % thresholds 0.4 / 0.6
end
res(end+1, :) = {'Start derivative with thresholds 0.4/0.6', NaN, ...
    sprintf('d(xi_bar)/d(xi~) = %.3g / %.3g / %.3g', d2(1), d2(2), d2(3))};
end
