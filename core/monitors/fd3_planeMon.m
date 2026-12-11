function out = fd3_planeMon(cmd, varargin)
%FD3_PLANEMON  Plane monitor: Poynting flux and modal overlap (as a linear functional).
%   PM = FD3_PLANEMON('make', S, A, P, RB, RC, OMEGA) defines a monitor on node plane P normal to
%   axis A (1 x, 2 y, 3 z). Tangential axes (b, c) follow (a,b,c) = (x,y,z), (y,z,x), (z,x,y);
%   RB = [b0 b1], RC = [c0 c1] are tangential node ranges; OMEGA lists the angular frequencies.
%   PM.mon holds four monitors (Eb, Ec, Hc, Hb); PM.mon(q).slot is their index in sim.mon
%   (0 from 'make'; set by FD3_ADDMON). Eb, Ec lie on the plane; the H monitors span the two
%   half-cell planes p-1/2 and p+1/2 (array indices p-1 and p) and are averaged (H_bar);
%   (Eb, Hc_bar) and (Ec, Hb_bar) are co-located.
%
%   F = FD3_PLANEMON('fields', PM, ACC, IW) returns F.Eb F.Ec F.Hb F.Hc (H averaged) at frequency
%   index IW from the kernel accumulators ACC, with quadrature weights F.wb F.wc (trapezoidal along
%   node directions, end weight 1/2; 1 along half-cell directions) and cell area F.dA.
%
%   P = FD3_PLANEMON('flux', F, SGN) is the flux toward SGN*a (SGN = +1 or -1):
%   (1/2) Re sum (E x conj(H_bar)).(SGN*a) w dA.
%
%   OUT = FD3_PLANEMON('overlap', F, MO, SGN) returns {eta, a, Pm} of modeOverlap toward SGN*a.
%   MO.Eb MO.Ec MO.Hb MO.Hc are the target mode on the same points (H averaged: Hm*cos(beta*dx/2)).
%
%   C = FD3_PLANEMON('coef', PM, MO, SGN) returns coefficients with a = sum cE.*E + sum cH.*H:
%   C(q).comp/.box/.c per component; H coefficients are split 1/2 to each half-cell plane
%   (transpose of the averaging). See docs/theory.md.
%
%   See also MODEOVERLAP, FD3_MODE.
switch cmd
    case 'make',    out = make(varargin{:});
    case 'fields',  out = fields(varargin{:});
    case 'flux',    out = flux(varargin{:});
    case 'overlap', [out, a, Pm] = overlap(varargin{:}); out = {out, a, Pm};
    case 'coef',    out = coef(varargin{:});
    otherwise, error('fd3_planeMon: unknown command %s', cmd);
end
end

function pm = make(S, a, p, rb, rc, omega)
ax = [a, mod(a, 3) + 1, mod(a + 1, 3) + 1];   % (a, b, c)
b = ax(2); c = ax(3);
pm.a = a; pm.b = b; pm.c = c; pm.p = p;
% Half-cell range: [b0, b1-1] if non-periodic, the node range if periodic
hb = halfRange(rb, S.per(b)); hc = halfRange(rc, S.per(c));
% Eb: half cells along b, nodes along c; Ec: nodes along b, half cells along c
pm.rEb = {hb, rc}; pm.rEc = {rb, hc};
pm.wb = kron(trap(rc, S.per(c)), ones(diff(hb) + 1, 1));   % trapezoidal along c
pm.wc = kron(ones(diff(hc) + 1, 1), trap(rb, S.per(b)));   % trapezoidal along b
pm.dA = S.d(b) * S.d(c);
pm.omega = omega(:)';
% Eb, Ec at p; Hc, Hb at p-1 and p (H component index = 3 + axis)
pm.mon = [mk(S, b, a, p, p, b, hb, c, rc, omega), mk(S, c, a, p, p, b, rb, c, hc, omega), ...
          mk(S, 3 + c, a, p - 1, p, b, hb, c, rc, omega), mk(S, 3 + b, a, p - 1, p, b, rb, c, hc, omega)];
pm.role = {'Eb', 'Ec', 'Hc', 'Hb'};
end

function m = mk(~, comp, a, p0, p1, b, rb, c, rc, omega)
box = zeros(1, 6);
box(2 * a - 1:2 * a) = [p0 p1];
box(2 * b - 1:2 * b) = rb;
box(2 * c - 1:2 * c) = rc;
m = struct('comp', comp, 'box', box, 'omega', omega(:)', 'slot', 0);
end

function r = halfRange(r, per)
if ~per, r = [r(1), r(2) - 1]; end
end

function w = trap(r, per)
n = r(2) - r(1) + 1;
w = ones(n, 1);
if ~per && n > 1, w([1 end]) = 0.5; end
end

function F = fields(pm, A, iw)
% pm.mon(q).slot gives the position in sim.mon
get = @(q) A{pm.mon(q).slot}(:, iw);
F.Eb = shape(pm, 1, get(1));
F.Ec = shape(pm, 2, get(2));
F.Hc = avgH(pm, 3, get(3));
F.Hb = avgH(pm, 4, get(4));
F.wb = pm.wb; F.wc = pm.wc; F.dA = pm.dA;
end

function v = shape(pm, q, x)
v = x(:);  %#ok<*INUSL>
v = reorder(pm, q, v, 1);
end

function v = avgH(pm, q, x)
% Average the two layers p-1 and p along a
v = reorder(pm, q, x(:), 2);
v = 0.5 * (v(:, 1) + v(:, 2));
end

function v = reorder(pm, q, x, na)
% Accumulator vector (x fastest) -> [(b fastest, c)] x na matrix
box = pm.mon(q).box;
n = [box(2) - box(1), box(4) - box(3), box(6) - box(5)] + 1;
X = reshape(x, n);
X = permute(X, [pm.b, pm.c, pm.a]);
v = reshape(X, [], na);
end

function P = flux(F, s)
% (E x H*).a = Eb Hc* - Ec Hb*
P = s * 0.5 * real(sum(F.Eb .* conj(F.Hc) .* F.wb) - sum(F.Ec .* conj(F.Hb) .* F.wc)) * F.dA;
end

function [eta, a, Pm] = overlap(F, Mo, s)
% Toward s*a: tangential order (b, c) for s > 0, (c, b) for s < 0. The pairs (Eb, Hc) and
% (Ec, Hb) are on different point sets; each set is stacked with zeros for the other pair.
% The quadrature weights multiply the simulated fields.
assert(numel(F.Eb) == numel(Mo.Eb) && numel(F.Ec) == numel(Mo.Ec), ...
    'fd3_planeMon: monitor and mode sizes differ (Eb %d/%d, Ec %d/%d)', numel(F.Eb), numel(Mo.Eb), numel(F.Ec), numel(Mo.Ec));
zb = zeros(numel(F.Eb), 1); zc = zeros(numel(F.Ec), 1);
Eb = [F.Eb .* F.wb; zc]; Ec = [zb; F.Ec .* F.wc]; Hb = [zb; F.Hb .* F.wc]; Hc = [F.Hc .* F.wb; zc];
mEb = [Mo.Eb(:); zc]; mEc = [zb; Mo.Ec(:)]; mHb = [zb; Mo.Hb(:)]; mHc = [Mo.Hc(:); zc];
if s > 0
    [eta, a, Pm] = modeOverlap(Eb, Ec, Hb, Hc, mEb, mEc, mHb, mHc, F.dA);
else
    [eta, a, Pm] = modeOverlap(Ec, Eb, Hc, Hb, mEc, mEb, mHc, mHb, F.dA);
end
end

function C = coef(pm, Mo, s)
% a = (1/4) sum [E1 conj(Hm2) - E2 conj(Hm1) + conj(Em1) H2 - conj(Em2) H1] w dA,
% (1,2) = (b, c) for s > 0 and (c, b) for s < 0
q = 0.25 * pm.dA;
if s > 0
    cEb = q * pm.wb .* conj(Mo.Hc);  cEc = -q * pm.wc .* conj(Mo.Hb);
    cHc = q * pm.wb .* conj(Mo.Eb);  cHb = -q * pm.wc .* conj(Mo.Ec);
else
    cEc = q * pm.wc .* conj(Mo.Hb);  cEb = -q * pm.wb .* conj(Mo.Hc);
    cHb = q * pm.wc .* conj(Mo.Ec);  cHc = -q * pm.wb .* conj(Mo.Eb);
end
C = [one(pm, 1, cEb, 1), one(pm, 2, cEc, 1), one(pm, 3, cHc, 2), one(pm, 4, cHb, 2)];
end

function c = one(pm, q, v, na)
% Map (b, c)-ordered coefficients back to the component box; H split 1/2 to each half-cell plane
box = pm.mon(q).box;
n = [box(2) - box(1), box(4) - box(3), box(6) - box(5)] + 1;
ord = [pm.b, pm.c, pm.a];
nb = n(ord);
V = reshape(v, nb(1), nb(2));
if na == 2, V = cat(3, 0.5 * V, 0.5 * V); end
X = ipermute(V, ord);
c = struct('comp', pm.mon(q).comp, 'box', box, 'c', X);
end
