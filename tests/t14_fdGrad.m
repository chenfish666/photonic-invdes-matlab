function res = t14_fdGrad()
%T14_FDGRAD  Worst-case CE gradient of gc2dObjective vs central finite differences.
%   RES = T14_FDGRAD() uses the full-size 2D scene (500 pixels, +/-7 um plus PML), the gray test
%   design and beta = 8, for alpha_a = 0 and 0.5. Compares the gradient values:
%     per pixel   5 equispaced pixels + 1 pixel at the 5th percentile of |g|, h = 1e-3;
%     direction   random unit vector v (rng(11)), h = 1e-3.
%   FAIL if the worst-case variant at either +/-h point differs from the base point.
res = {};
S = fd2_scene();
D = fd2_testDesigns(S);
xi = D.gray; beta = 8; h = 1e-3;
for alpha = [0 0.5]
    o = gc2dObjective(xi, beta, alpha);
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
    res(end+1, :) = {sprintf('Worst-case gradient vs FD (full-size scene, alpha_a = %.1f)', alpha), ok, ...
        sprintf(['CE = %s, worst = variant %d, same worst at FD points = %d; pixels %s: rel. error %s (|fd|/max|g| = %s); ' ...
        'max |g-fd|/max|g| %.1e; directional adjoint %.8e FD %.8e rel. error %.1e; max residual %.1e'], ...
        mat2str(o.CE, 5), o.worst, same, mat2str(pix), mat2str(rel, 2), mat2str(abs(fd) / gmax, 2), ...
        max(absn), g.' * v, fdv, relv, max(o.resid(:)))}; %#ok<AGROW>
end
end

function [f, k] = ev(xi, beta, alpha)
o = gc2dObjective(xi, beta, alpha, struct('wantGrad', false));
f = o.CEworst; k = o.worst;
end
