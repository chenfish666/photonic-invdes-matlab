function res = t02_lengthscale()
%T02_LENGTHSCALE  Minimum feature and edge shift implied by the conic filter and eroded threshold.
%   RES = T02_LENGTHSCALE() works in units of the filter radius R, with the eroded threshold 0.75
%   (Si fraction). A feature survives erosion when its filtered center value reaches 0.75. Computed,
%   by numerical integration of the conic kernel and bisection:
%     (1) the drawn width of a bar / diameter of a disk that just survives;
%     (2) the width of that feature on the nominal (0.5) contour;
%     (3) the shift of a straight edge between the eroded and nominal contours.
%   Then checks that the gcParams values (eta_solid, filter_R) give a minimum bar width >= 130 nm.
res = {};
R = 1; eta = 0.75;

% 1D hat filter, bar of width b: center value = 1 - (1 - b/(2R))^2
b1 = bisect(@(b) 1 - (1 - b / (2 * R)).^2 - eta, 0.01, 2);

% 2D conic filter (numerical integration)
n = 1601;
[xx, yy] = ndgrid(linspace(-R, R, n), linspace(-R, R, n));
K = max(0, 1 - sqrt(xx.^2 + yy.^2) / R);
tot = sum(K(:));
col = sum(K, 2) / tot;                 % projection of the cone onto one axis
xk = linspace(-R, R, n)';

bar = @(w, x0) sum(col(abs(xk + x0) <= w / 2));                       % bar, filtered value at offset x0
disk = @(d, x0) sum(sum(K(((xx + x0).^2 + yy.^2) <= (d / 2)^2))) / tot;  % disk

wBar = bisect(@(w) bar(w, 0) - eta, 0.01, 2);          % drawn width
dDisk = bisect(@(d) disk(d, 0) - eta, 0.01, 2);        % drawn diameter
wBarNom = 2 * bisect(@(x0) 0.5 - bar(wBar, x0), 0, 1.5);     % width on the nominal contour
dDiskNom = 2 * bisect(@(x0) 0.5 - disk(dDisk, x0), 0, 1.5);  % diameter on the nominal contour
shift = bisect(@(d) sum(col(xk <= d)) - eta, 0, 1);    % straight edge: distance between 0.5 and 0.75 contours

res(end+1, :) = {'Length scale: 1D bar, drawn width', abs(b1 - 1) < 1e-6, sprintf('%.4f R', b1)};
res(end+1, :) = {'Length scale: 2D bar, drawn width', abs(wBar - 0.943) < 3e-3, sprintf('%.4f R', wBar)};
res(end+1, :) = {'Length scale: 2D disk, drawn diameter', abs(dDisk - 1.347) < 3e-3, sprintf('%.4f R', dDisk)};
res(end+1, :) = {'Length scale: 2D bar, width on nominal contour', abs(wBarNom - 0.944) < 5e-3, ...
    sprintf('%.4f R (%.1f nm for R = 130 nm)', wBarNom, wBarNom * 130)};
res(end+1, :) = {'Length scale: 2D disk, diameter on nominal contour', abs(dDiskNom - 1.044) < 5e-3, ...
    sprintf('%.4f R (%.1f nm for R = 130 nm)', dDiskNom, dDiskNom * 130)};
res(end+1, :) = {'Edge shift, threshold 0.75 vs 0.5, straight edge', abs(shift - 0.2825) < 3e-3, ...
    sprintf('%.4f R per edge (%.1f nm for R = 130 nm)', shift, shift * 130)};

% ---- Minimum feature and edge shift for the gcParams values ----
P = gcParams();
e = P.eta_solid(1); Rn = P.filter_R * 1000;
wE = bisect(@(w) bar(w, 0) - e, 0.01, 2);
dE = bisect(@(d) disk(d, 0) - e, 0.01, 2);
wEn = 2 * bisect(@(x0) 0.5 - bar(wE, x0), 0, 1.5);
dEn = 2 * bisect(@(x0) 0.5 - disk(dE, x0), 0, 1.5);
sE = bisect(@(d) sum(col(xk <= d)) - e, 0, 1);
res(end+1, :) = {'gcParams: narrowest bar >= 130 nm', wEn * Rn >= 130, ...
    sprintf('threshold %.2f, R = %.0f nm: bar %.1f nm, disk %.1f nm', e, Rn, wEn * Rn, dEn * Rn)};
res(end+1, :) = {'gcParams: implied edge shift', NaN, ...
    sprintf('%.1f nm per edge (lithography bias per side %.0f to %.0f nm)', sE * Rn, P.cd_bias_side(1) * 1000, P.cd_bias_side(2) * 1000)};
end

function x = bisect(f, lo, hi)
% Requires f(lo) < 0 < f(hi).
for it = 1:60
    mid = 0.5 * (lo + hi);
    if f(mid) > 0, hi = mid; else, lo = mid; end
end
x = 0.5 * (lo + hi);
end
