function r = fd3_t4_vacuum()
%FD3_T4_VACUUM  Discrete Poynting theorem in vacuum: flux out of a closed box vs source work.
%   R = FD3_T4_VACUUM() drives the fiber source sheet in vacuum (half-domain test scene, CPU,
%   double) and compares the Poynting flux out of a closed monitor box around the sheet with the
%   work done by the source current, -(1/2) Re sum w conj(J) E V.
%   Pass: relative difference <= 1e-8.
[S0, opt] = fd3_testScene('half');
g = S0.g; g.vacuum = true; S = fd3_scene(g);
mat = fd3_material(S, [], []);
src = fd3_src('fiber', S);
w0 = 2 * pi / S.lam0;
bx = [S.iFluxL S.iFluxR]; by = [S.jFlux0 S.jFlux1]; bz = [S.kSrc - 1, S.kSrc + 1];
mk = @(a, p, rb, rc) fd3_planeMon('make', S, a, p, rb, rc, w0);
faces = {mk(3, bz(1), bx, by), -1; mk(3, bz(2), bx, by), +1; mk(1, bx(1), by, bz), -1; mk(1, bx(2), by, bz), +1; ...
         mk(2, S.jFluxS, bz, bx), +1};
mons = [];
for q = 1:size(faces, 1), [mons, faces{q, 1}] = fd3_addMon(mons, faces{q, 1}); end
[mons, ms] = fd3_addMon(mons, struct('comp', 2, 'box', src.box, 'omega', w0));
R = fd3_simulate(S, mat, src, mons, opt.sim);
out = 0; txt = '';
for q = 1:size(faces, 1)
    f = fd3_planeMon('flux', fd3_planeMon('fields', faces{q, 1}, R.A, 1), faces{q, 2});
    out = out + f; txt = [txt sprintf('%.4e ', f)]; %#ok<AGROW>
end
% Source work inside the box: weight 1/2 on x nodes on the box faces; y on half cells;
% z is the source plane itself
b = src.box;
E = reshape(R.A{ms.slot}(:, 1), b(2) - b(1) + 1, b(4) - b(3) + 1);
J = src.prof * R.sJ{ms.slot}(1);
xi = (b(1):b(2))'; yj = (b(3):b(4));
wx = double(xi >= bx(1) & xi <= bx(2)); wx(xi == bx(1) | xi == bx(2)) = 0.5;
wy = double(yj < S.jFluxS);
W = wx * wy;
Psrc = -0.5 * real(sum(sum(W .* conj(J) .* E))) * prod(S.d);
d = abs(out - Psrc) / abs(Psrc);
r = {'Vacuum: flux out of a closed box vs source work', d <= 1e-8, ...
    sprintf('source %.10e, out %.10e (faces %s), rel. diff %.1e; residual %.1e, %d steps', Psrc, out, txt, d, R.resid, R.steps)};
end
