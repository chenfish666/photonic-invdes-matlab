function B = fd3_budget(S, Ctx, fwd, mat)
%FD3_BUDGET  Power budget of the 3D fiber-excited run at lam0.
%   B = FD3_BUDGET(S, CTX, FWD, MAT) splits the incident power Ctx.Pin(1) over the flux box
%   x [iFluxL, iFluxR], y [jFlux0, jFlux1], z [kSub, kRefl], as FD2_BUDGET does in 2D. In the
%   half domain y = 0 is the symmetry plane and carries no flux. The plane kPin, one cell below
%   the source plane, divides the box: the lower half (no source inside) uses the total field E,
%   the upper half the scattered field Es = E - E0.
%
%   Fields (fractions of Pin)
%     .wg     modal overlap with the -x TE0 mode at the monitor plane
%     .up     +z flux of Es through the reflection plane
%     .down   -z flux of E through the substrate plane
%     .side   outward flux through the side faces (E below, Es above) minus wg, the guided
%             power crossing the left face; .sideLeftNonGuided = left face minus wg
%     .abs    (C/2) sum sigma_e |E_e|^2 V over the Yee edges of the design region,
%             C = cos(omega dt/2); 0 without FWD.des
%     .total, .closure = 1 - total
%     .idLo   Pcut - (down + sides(lower) + abs), Pcut = -(+z flux of E on kPin)
%     .idUp   Pup(Es) - (up + sides(upper)), Pup(Es) = +z flux of Es on kPin
%     .Pcut   Pcut / Pin
%   idLo and idUp are discrete identities.
%   See docs/theory.md.
%
%   See also FD2_BUDGET, FD3_MEASURE, FD3_PLANEMON.
M = fwd.M; A = fwd.R.A;
w = M.w0; Cc = cos(w * S.dt / 2); V = prod(S.d);
Pin = Ctx.Pin(1);
fx = @(pm, s) fd3_planeMon('flux', fd3_planeMon('fields', pm, A, 1), s);
o = fd3_planeMon('overlap', fd3_planeMon('fields', M.mon, A, 1), Ctx.Mo(1).mon(1), -1);
wg = o{1};
down = fx(M.bot, -1);
Fpin = fd3_planeMon('fields', M.pin, A, 1);
Pcut = -fd3_planeMon('flux', Fpin, +1);
Ftop = fd3_planeMon('fields', M.top, A, 1);
up = fd3_planeMon('flux', subF(Ftop, Ctx.E0top{1}), +1);
upCut = fd3_planeMon('flux', subF(Fpin, Ctx.E0pin), +1);
sLo = 0; sHi = 0; leftTot = 0;
for q = 1:numel(M.sides)
    sd = M.sides(q);
    F = fd3_planeMon('fields', sd.pm, A, 1);
    if strcmp(sd.part, 'hi'), F = subF(F, Ctx.E0sides{q}); end
    f = fd3_planeMon('flux', F, sd.out);
    if strcmp(sd.part, 'lo'), sLo = sLo + f; else, sHi = sHi + f; end
    if strcmp(sd.name, 'x-'), leftTot = leftTot + f; end
end
ab = 0;
if ~isempty(fwd.des)
    for c = 1:3
        bx = fwd.des.box{c};
        r = {bx(1):bx(2), bx(3):bx(4), bx(5):bx(6)};
        sg = mat.sigE{c}(r{:});
        E = fwd.R.A{fwd.des.slot(c)}(:, 1);
        ab = ab + (Cc / 2) * sum(sg(:) .* abs(E).^2) * V;
    end
end
B.wg = wg / Pin; B.up = up / Pin; B.down = down / Pin;
B.side = (sLo + sHi - wg) / Pin; B.sideLeftNonGuided = (leftTot - wg) / Pin;
B.abs = ab / Pin;
B.total = B.wg + B.up + B.down + B.side + B.abs;
B.closure = 1 - B.total;
B.idLo = (Pcut - (down + sLo + ab)) / Pin;
B.idUp = (upCut - (up + sHi)) / Pin;
B.Pcut = Pcut / Pin;
end

function F = subF(F, F0)
F.Eb = F.Eb - F0.Eb; F.Ec = F.Ec - F0.Ec; F.Hb = F.Hb - F0.Hb; F.Hc = F.Hc - F0.Hc;
end
