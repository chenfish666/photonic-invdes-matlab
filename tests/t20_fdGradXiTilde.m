function res = t20_fdGradXiTilde()
%T20_FDGRADXITILDE  Worst-case CE gradient vs FD with damping driven by the filtered field.
%   RES = T20_FDGRADXITILDE() repeats the t14 check (full-size scene, gray test design, beta = 8;
%   5 equispaced pixels + the pixel at the 5th percentile of |g|; random direction rng(11);
%   h = 1e-3; same tolerances) for dampField = 'xi_tilde' (damping from the pre-projection field)
%   with alpha_a = 0.5. t14 covers the default 'xi_bar'.
res = {};
S = fd2_scene();
D = fd2_testDesigns(S);
xi = D.gray; beta = 8; h = 1e-3; alpha = 0.5;
op = struct('dampField', 'xi_tilde');
o = gc2dObjective(xi, beta, alpha, op);
ob = gc2dObjective(xi, beta, alpha);
g = o.grad; gmax = max(abs(g));
[~, ord] = sort(abs(g));
pix = [round(linspace(50, 450, 5)) ord(round(0.05 * S.nDes))];
fd = zeros(size(pix)); same = true;
for q = 1:numel(pix)
    e = zeros(S.nDes, 1); e(pix(q)) = 1;
    [fp, kp] = ev(xi + h * e, beta, alpha); [fm, km] = ev(xi - h * e, beta, alpha);
    fd(q) = (fp - fm) / (2 * h);
    same = same && kp == o.worst && km == o.worst;
end
rng(11); v = randn(S.nDes, 1); v = v / norm(v);
[fp, kp] = ev(xi + h * v, beta, alpha); [fm, km] = ev(xi - h * v, beta, alpha);
fdv = (fp - fm) / (2 * h);
same = same && kp == o.worst && km == o.worst;
rel = abs(g(pix).' - fd) ./ abs(fd);
big = abs(fd) >= 1e-2 * gmax;
absn = abs(g(pix).' - fd) / gmax;
relv = abs(g.' * v - fdv) / abs(fdv);
ok = same && relv < 1e-4 && all(rel(big) < 1e-3) && all(absn < 1e-4);
res(end+1, :) = {'Damping from filtered field: worst-case gradient vs FD (alpha_a = 0.5)', ok, ...
    sprintf(['CE = %s (xi_bar damping %s), worst = variant %d, same worst = %d; pixels %s rel. error %s; ' ...
    'max |g-fd|/max|g| %.1e; directional rel. error %.1e'], mat2str(o.CE, 5), mat2str(ob.CE, 5), o.worst, same, ...
    mat2str(pix), mat2str(rel, 2), max(absn), relv)};
end

function [f, k] = ev(xi, beta, alpha)
o = gc2dObjective(xi, beta, alpha, struct('dampField', 'xi_tilde', 'wantGrad', false));
f = o.CEworst; k = o.worst;
end
