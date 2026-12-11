function [gEps, gSig, info] = fd3_grad(S, fwd, adj, a, Pm, Pin, mat)
%FD3_GRAD  Adjoint gradient per design pixel from forward and adjoint FDTD runs.
%   [GEPS, GSIG, INFO] = FD3_GRAD(S, FWD, ADJ, A, PM, PIN, MAT) multiplies the forward and adjoint
%   E fields on the design-region Yee edges, applies the transpose of the cell-to-edge rule of
%   MAT.epsRule (FD3_DEFAULTS if MAT is omitted) and sums over z. GEPS and GSIG (size S.nPix)
%   are dCE/d(eps) and dCE/d(sigma) for CE = |a|^2 / (Pm * Pin). INFO holds the adjoint source
%   spectra .sJ, .sM and their relative difference .dJM.
%
%   With the adjoint source from FD3_SRC 'coef':
%     da/d(eps_e) = (i*Omega*V/s) Ea_e Ef_e,   da/d(sigma_e) = (-C*V/s) Ea_e Ef_e
%   Omega = (2/dt) sin(w dt/2), C = cos(w dt/2), V = dx*dy*dz, s = adjoint source spectrum
%   (J sampling).
%   See docs/theory.md.
%
%   FWD and ADJ describe the forward and adjoint runs:
%     .R          output of FD3_SIMULATE (accumulators R.A; ADJ.R.sJ, ADJ.R.sM source spectra)
%     .des.box{c} Yee-edge box of E component c covering MAT.edgeBox{c} (FD3_EDGEBOX)
%     .des.slot(c) index of the monitor recording E component c on that box (lam0 first)
%     .M.w0       (FWD only) angular frequency of the objective
%   A is the complex overlap amplitude, PM the mode power, PIN the incident power.
%
%   See also FD3_MATERIAL, FD3_CELLTOEDGE, FD3_SRC.
w = fwd.M.w0;
Om = (2 / S.dt) * sin(w * S.dt / 2);
Cc = cos(w * S.dt / 2);
V = prod(S.d);
sl = adj.des.slot;
sJ = adj.R.sJ{sl(1)}(1); sM = adj.R.sM{sl(1)}(1);
info.sJ = sJ; info.sM = sM; info.dJM = abs(sJ - sM) / abs(sJ);
assert(info.dJM < 1e-8, 'fd3_grad: J and M source spectra differ by %.1e (limit 1e-8)', info.dJM);
kE = 2 * real(conj(a) * (1i * Om * V / sJ)) / (Pm * Pin);
% Cell box = design box grown by one cell
nc = S.N - ~S.per;
b = S.desBox;
cb = zeros(1, 6);
for ax = 1:3
    if S.per(ax), cb(2 * ax - 1:2 * ax) = [1 nc(ax)];
    else, cb(2 * ax - 1:2 * ax) = [max(1, b(2 * ax - 1) - 1), min(nc(ax), b(2 * ax) + 1)];
    end
end
nn = [cb(2) - cb(1), cb(4) - cb(3), cb(6) - cb(5)] + 1 + ~S.per;   % nodes in the cropped box
GE = cell(1, 3); GS = cell(1, 3);
for c = 1:3
    bx = fwd.des.box{c};
    n = [bx(2) - bx(1), bx(4) - bx(3), bx(6) - bx(5)] + 1;
    Ef = reshape(fwd.R.A{fwd.des.slot(c)}(:, 1), n);
    Ea = reshape(adj.R.A{adj.des.slot(c)}(:, 1), n);
    p = Ea .* Ef;
    ge = 2 * real(conj(a) * (1i * Om * V / sJ) * p) / (Pm * Pin);
    gs = 2 * real(conj(a) * (-Cc * V / sJ) * p) / (Pm * Pin);
    GE{c} = zeros(nn); GS{c} = zeros(nn);
    r = {bx(1) - cb(1) + 1:bx(2) - cb(1) + 1, bx(3) - cb(3) + 1:bx(4) - cb(3) + 1, bx(5) - cb(5) + 1:bx(6) - cb(5) + 1};
    GE{c}(r{:}) = ge; GS{c}(r{:}) = gs;
end
% Use the averaging rule the material was built with
if nargin >= 7 && ~isempty(mat) && isfield(mat, 'epsRule'), rule = mat.epsRule;
else, rule = fd3_defaults().fd3_eps_rule;
end
if strcmp(rule, 'edge4harm')
    assert(nargin >= 7 && ~isempty(mat) && isfield(mat, 'epsCb'), 'fd3_grad: edge4harm requires argument 7 mat (with epsCb)');
    gcE = fd3_cellToEdge(GE, S.per, 'adj', 'edge4harm', mat.epsCb);
else
    gcE = fd3_cellToEdge(GE, S.per, 'adj', 'edge4avg');
end
gcS = fd3_cellToEdge(GS, S.per, 'adj', 'edge4avg');
r = {b(1) - cb(1) + 1:b(2) - cb(1) + 1, b(3) - cb(3) + 1:b(4) - cb(3) + 1, b(5) - cb(5) + 1:b(6) - cb(5) + 1};
gEps = sum(gcE(r{:}), 3);
gSig = sum(gcS(r{:}), 3);
info.kE = kE;
end
