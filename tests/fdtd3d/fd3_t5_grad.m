function r = fd3_t5_grad(which)
%FD3_T5_GRAD  Adjoint gradient of CE w.r.t. xi vs central finite differences.
%   R = FD3_T5_GRAD(WHICH) compares fd3_objective .gradAll with finite differences (step 1e-3):
%     'D1i', 'D1ii', 'D1iii'  per-pixel check; half domain / half domain with artificial damping
%                             (alpha_a 0.5) / anisotropic grid. Pass: rel. diff <= 1e-4
%                             on pixels with |FD| > 1e-3 max|g|
%     'D2'   random directional derivative, nominal variant. Pass: rel. diff <= 1e-5
%     'D3'   gradient with single- vs double-precision fields (report only)
%     'D4'   directional derivative vs decay tolerance 1e-4..1e-10 (report only)
%   WHICH is a char or cell array; default all. Cases run sequentially. Results (.mat) and a
%   progress log are written to the current directory.
if nargin < 1, which = {'D1i', 'D1ii', 'D1iii', 'D2', 'D3', 'D4'}; end
if ischar(which), which = {which}; end
here = pwd;
cacheDir = fullfile(tempdir, 'fd3ctx_cache'); if ~isfolder(cacheDir), mkdir(cacheDir); end
h = 1e-3;
r = {};
cfgs = {'i', 'half', 0, 2; 'ii', 'half', 0.5, 1; 'iii', 'aniso', 0, 2};    % name, scene, alpha_a, variant
for q = 1:size(cfgs, 1)
    if ~any(strcmp(which, ['D1' cfgs{q, 1}])), continue; end
        [S, opt] = fd3_testScene(cfgs{q, 2});
        opt.corners = cfgs{q, 4}; opt.ctx.cacheDir = cacheDir;
        alpha = cfgs{q, 3}; beta = 8;
        rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
        base = fd3_objective(xi, beta, alpha, opt);
        g = reshape(base.gradAll(:, opt.corners), size(xi));
        nh = size(xi, 2); nx = size(xi, 1);
        pick = [sub2ind(size(xi), 1, nh), sub2ind(size(xi), 1, 1), sub2ind(size(xi), nx, nh)];
        [~, o] = sort(abs(g(:)), 'descend'); o = setdiff(o, pick, 'stable');
        pick = [pick, o(1:2)'];
        rng(4); rest = setdiff(1:numel(xi), pick); pick = [pick, rest(randi(numel(rest)))];
        fd = fdPixels(xi, beta, alpha, opt, pick, h);
        gp = g(pick);
        big = abs(fd) > 1e-3 * max(abs(g(:)));
        rel = abs(gp(:) - fd(:)) ./ abs(fd(:));
        mx = max(rel(big));
        txt = sprintf('CE %.6e; pixels %s; adjoint %s; FD %s; rel. diff %s; residual %s', base.CE(opt.corners), mat2str(pick), ...
            mat2str(gp(:)', 6), mat2str(fd(:)', 6), mat2str(rel', 2), mat2str(base.resid(opt.corners, :), 2));
        r(end + 1, :) = {sprintf('D1(%s) per-pixel gradient: scene %s, alpha_a %g, beta %g, variant %d (dxi = %g)', cfgs{q, 1}, ...
            cfgs{q, 2}, alpha, beta, opt.corners, h), mx <= 1e-4, txt}; %#ok<AGROW>
        save(fullfile(here, sprintf('fd3_t5_D1_%s.mat', cfgs{q, 1})), 'xi', 'g', 'fd', 'pick', 'base');
        writeLog(r(end, :));
end
[S, opt] = fd3_testScene('half'); opt.corners = 2; opt.ctx.cacheDir = cacheDir;
rng(3); xi = 0.3 + 0.4 * rand(S.nPix);
if any(strcmp(which, 'D2')) || any(strcmp(which, 'D4'))
    tols = 1e-10; if any(strcmp(which, 'D4')), tols = [1e-4 1e-6 1e-8 1e-10]; end
    rng(5); v = randn(size(xi)); v = v / norm(v(:));
    txt4 = '';
    for t = tols
        o2 = opt; o2.sim.tol = t;
        base = fd3_objective(xi, 8, 0, o2);
        dd = fdDir(xi, 8, 0, o2, v, h);
        ga = base.gradAll(:, 2)' * v(:);
        rel = abs(ga - dd) / abs(dd);
        if t == 1e-10 && any(strcmp(which, 'D2'))
            r(end + 1, :) = {'D2 random directional derivative (small scene, alpha 0, nominal)', rel <= 1e-5, ...
                sprintf('adjoint %.10e, FD %.10e, rel. diff %.1e', ga, dd, rel)}; %#ok<AGROW>
            writeLog(r(end, :));
        end
        txt4 = [txt4 sprintf('tol %.0e: residual %s, rel. diff %.1e; ', t, mat2str(max(base.resid(2, :)), 2), rel)]; %#ok<AGROW>
    end
    if any(strcmp(which, 'D4'))
        r(end + 1, :) = {'D4 directional derivative vs decay tolerance', NaN, txt4};
        writeLog(r(end, :));
    end
end
if any(strcmp(which, 'D3'))
    bd = fd3_objective(xi, 8, 0, opt);
    o1 = opt; o1.sim.prec = 'single'; o1.sim.tol = 1e-6;
    bs = fd3_objective(xi, 8, 0, o1);
    a = bd.gradAll(:, 2); b = bs.gradAll(:, 2);
    r(end + 1, :) = {'D3 gradient: single vs double precision fields', NaN, sprintf('CE %.8e / %.8e; gradient rel. diff %.2e, cosine %.8f', ...
        bd.CE(2), bs.CE(2), norm(a - b) / norm(a), (a' * b) / norm(a) / norm(b))};
    writeLog(r(end, :));
end
end

function fd = fdPixels(xi, beta, alpha, opt, pick, h)
opt.wantGrad = false;
n = numel(pick); vals = zeros(2 * n, 1);
for q = 1:2 * n
    x = xi; i = pick(ceil(q / 2)); s = 1 - 2 * mod(q - 1, 2);       % +h, -h
    x(i) = x(i) + s * h;
    o = fd3_objective(x, beta, alpha, opt);
    vals(q) = o.CE(opt.corners);
end
fd = (vals(1:2:end) - vals(2:2:end)) / (2 * h);
end

function dd = fdDir(xi, beta, alpha, opt, v, h)
opt.wantGrad = false;
vals = zeros(2, 1);
for q = 1:2
    o = fd3_objective(xi + (3 - 2 * q) * h * v, beta, alpha, opt);
    vals(q) = o.CE(opt.corners);
end
dd = (vals(1) - vals(2)) / (2 * h);
end

function writeLog(row)
f = fullfile(pwd, 'fd3_t5_progress.txt');
fid = fopen(f, 'a'); fprintf(fid, '%s | %s | %s\n', row{1}, mat2str(row{2}), row{3}); fclose(fid);
end
