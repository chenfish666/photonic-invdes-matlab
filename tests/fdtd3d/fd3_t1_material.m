function r = fd3_t1_material()
%FD3_T1_MATERIAL  Checks of the material map onto the Yee grid (fd3_cellToEdge).
%   R = FD3_T1_MATERIAL() runs an inner-product test of fd3_cellToEdge against its 'adj' mode and
%   geometry checks of the edge permittivity: z-integral over one silicon pixel column, y-mirror
%   symmetry in a full-domain scene, and support of the design-region edge boxes. CPU.
r = {};
rng(1);
% ---- Transpose test: non-periodic, y-periodic with one cell (thin slice), y-periodic with several
cases = {[7 6 5], [false false false]; [9 1 6], [false true false]; [5 4 6], [false true false]};
worst = 0; txt = '';
for q = 1:size(cases, 1)
    nc = cases{q, 1}; per = cases{q, 2};
    x = randn(nc);
    N = nc + ~per;
    y = {randn(N), randn(N), randn(N)};
    Ax = fd3_cellToEdge(x, per);
    lhs = sum(Ax{1}(:) .* y{1}(:)) + sum(Ax{2}(:) .* y{2}(:)) + sum(Ax{3}(:) .* y{3}(:));
    rhs = sum(x(:) .* reshape(fd3_cellToEdge(y, per, 'adj'), [], 1));
    nrm = sqrt(sum(cellfun(@(a) sum(a(:).^2), Ax))) * sqrt(sum(cellfun(@(a) sum(a(:).^2), y)));
    e = abs(lhs - rhs) / nrm;
    worst = max(worst, e);
    txt = [txt sprintf('%s per=%s: %.1e;', mat2str(nc), mat2str(per), e)]; %#ok<AGROW>
end
r(end + 1, :) = {'edge4avg transpose: |<Ax,y> - <x,A''y>| / (|Ax||y|)', worst <= 1e-12, txt};

% ---- Production scene: z-integral of eps_y over one design pixel column = 11 silicon cells
S = fd3_scene();
b = S.desBox;
ic = b(1) + 249; jc = b(3) + 100;                       % interior design pixel
C = S.epsBg(ic - 1:ic + 1, :, :);
Csi = C; Csi(:, b(3):b(4), b(5):b(6)) = S.eps.si;      % all design cells of this x slice silicon
Cair = C; Cair(:, b(3):b(4), b(5):b(6)) = S.eps.air;
Esi = fd3_cellToEdge(Csi, S.per); Eair = fd3_cellToEdge(Cair, S.per);
dEy = squeeze(Esi{2}(2, jc, :) - Eair{2}(2, jc, :));     % node x = ic (both neighbours inside the design region)
nSi = sum(dEy) / (S.eps.si - S.eps.air);
dEx = squeeze(Esi{1}(2, jc, :) - Eair{1}(2, jc, :));
nSix = sum(dEx) / (S.eps.si - S.eps.air);
kk = find(abs(dEy) > 0);
r(end + 1, :) = {'Production scene: z-integral of eps_y, eps_x over a pixel column (cells) vs 11 Si cells', ...
    abs(nSi - 11) / 11 <= 1e-12 && abs(nSix - 11) / 11 <= 1e-12, ...
    sprintf('eps_y %.15g, eps_x %.15g cells; affected nodes z = %.2f ... %.2f um', ...
    nSi, nSix, S.z(kk(1)), S.z(kk(end)))};

% ---- Small full-domain scene: all three eps components mirror-symmetric about y = 0
Sf = fd3_scene(struct('half', false, 'npml', 4, 'L', 0.2, 'W', 0.2, 'wg_side', 0.2, 'right', 0.1, 'yb', 0.2, ...
    't_sub', 0.04, 't_box', 0.1, 'air', 0.12, 'z_src', 0.06, 'z_refl', 0.08, 'z_sub', 0.02, 'wg_width', 0.04, ...
    'x_mon', -0.2, 'x_monscan', -0.2, 'x_wgref', -0.24, 'x_fluxL', -0.26, 'x_fluxR', 0.18, 'y_fluxS', 0.18, 'mode_margin', 0.06));
pix = rand(Sf.nPix); pix = 0.5 * (pix + fliplr(pix));   % design symmetric in y, asymmetric in x
mf = fd3_material(Sf, 1 + 11 * pix, []);
jc = find(abs(Sf.y) < 1e-12); Ny = Sf.N(2);
m = 1:min(jc - 1, Ny - jc);
symE = max(max(max(abs(mf.epsE{1}(:, jc + m, :) - mf.epsE{1}(:, jc - m, :)))));
symZ = max(max(max(abs(mf.epsE{3}(:, jc + m, :) - mf.epsE{3}(:, jc - m, :)))));
mh = 1:min(jc - 1, Ny - jc - 1);
symY = max(max(max(abs(mf.epsE{2}(:, jc - 1 + mh, :) - mf.epsE{2}(:, jc - mh, :)))));
r(end + 1, :) = {'Full domain: eps_x, eps_y, eps_z mirror-symmetric about y = 0 (elementwise)', max([symE symY symZ]) == 0, ...
    sprintf('max diff %g %g %g', symE, symY, symZ)};

% ---- Design-region edge boxes = support of edge4avg applied to the design cells
ind = zeros(size(Sf.epsBg)); bb = Sf.desBox;
ind(bb(1):bb(2), bb(3):bb(4), bb(5):bb(6)) = 1;
Ai = fd3_cellToEdge(ind, Sf.per);
B = fd3_edgeBox(Sf);
ok = true; txt = '';
for c = 1:3
    [i, j, k] = ind2sub(size(Ai{c}), find(Ai{c} ~= 0));
    sup = [min(i) max(i) min(j) max(j) min(k) max(k)];
    ok = ok && isequal(sup, B{c});
    txt = [txt sprintf('E%s support %s box %s; ', char('x' + c - 1), mat2str(sup), mat2str(B{c}))]; %#ok<AGROW>
end
r(end + 1, :) = {'Design-region edge boxes = support of edge4avg (incl. outer ring)', ok, txt};
end
