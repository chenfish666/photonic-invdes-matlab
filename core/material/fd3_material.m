function mat = fd3_material(S, epsPix, sigPix, opt)
%FD3_MATERIAL  Material map: design pixels and scene background -> Yee-edge update coefficients.
%   MAT = FD3_MATERIAL(S, EPSPIX, SIGPIX, OPT) pastes per-pixel eps and sigma (size S.nPix,
%   extruded in z through the design box; empty = background) into the scene cells, maps cells
%   to Yee edges and builds the update coefficients. Options:
%     .epsCell, .sigCell  full cell arrays instead of S.epsBg / zeros
%     .epsE, .sigE        edge values {ex, ey, ez} given directly (no cell-to-edge rule)
%     .eps_rule           'edge4avg' or 'edge4harm' (default from FD3_DEFAULTS)
%     .prec, .useGPU      'double' (default) or 'single'; false (default) or true
%
%   MAT.epsE, MAT.sigE are the edge values (double, CPU). MAT.cb{c} = (dt/eps)/(1+s) and
%   MAT.ca{c} = (1-s)/(1+s), s = sigma*dt/(2*eps); ca is stored only inside MAT.caBox, the union
%   of MAT.edgeBox (FD3_EDGEBOX); sigma is zero outside it. MAT.epsRule is the rule
%   used; for 'edge4harm', MAT.epsCb holds the cell eps on the design box grown by one cell
%   (read by FD3_GRAD).
%
%   See also FD3_CELLTOEDGE, FD3_EDGEBOX, FD3_GRAD.
if nargin < 4, opt = struct(); end
prec = 'double'; if isfield(opt, 'prec'), prec = opt.prec; end
useGPU = false; if isfield(opt, 'useGPU'), useGPU = opt.useGPU; end
epsRule = fd3_defaults().fd3_eps_rule;
if isfield(opt, 'eps_rule') && ~isempty(opt.eps_rule), epsRule = opt.eps_rule; end
b = S.desBox; nk = b(6) - b(5) + 1;
if isfield(opt, 'epsE')
    mat.epsE = opt.epsE;
    mat.sigE = {zeros(S.N), zeros(S.N), zeros(S.N)};
    if isfield(opt, 'sigE'), mat.sigE = opt.sigE; end
    mat.epsRule = 'edge4avg';
else
    if isfield(opt, 'epsCell'), C = opt.epsCell; else, C = S.epsBg; end
    G = zeros(size(C));
    if isfield(opt, 'sigCell'), G = opt.sigCell; end
    if ~isempty(epsPix)
        C(b(1):b(2), b(3):b(4), b(5):b(6)) = repmat(reshape(epsPix, S.nPix(1), S.nPix(2)), 1, 1, nk);
    end
    if ~isempty(sigPix)
        G(b(1):b(2), b(3):b(4), b(5):b(6)) = repmat(reshape(sigPix, S.nPix(1), S.nPix(2)), 1, 1, nk);
    end
    mat.epsE = fd3_cellToEdge(C, S.per, 'fwd', epsRule);
    mat.sigE = fd3_cellToEdge(G, S.per, 'fwd', 'edge4avg');
    mat.epsRule = epsRule;
    if strcmp(epsRule, 'edge4harm')
        nc = S.N - ~S.per;
        cb = zeros(1, 6);
        for ax = 1:3
            if S.per(ax), cb(2 * ax - 1:2 * ax) = [1 nc(ax)];
            else, cb(2 * ax - 1:2 * ax) = [max(1, b(2 * ax - 1) - 1), min(nc(ax), b(2 * ax) + 1)];
            end
        end
        mat.epsCb = C(cb(1):cb(2), cb(3):cb(4), cb(5):cb(6));
    end
end
mat.edgeBox = fd3_edgeBox(S);
% Update coefficients
dt = S.dt;
mat.cb = cell(1, 3); mat.ca = {};
hasSig = any(cellfun(@(g) any(g(:) ~= 0), mat.sigE));
U = mat.edgeBox{1};
for c = 2:3, U = [min(U(1:2:end), mat.edgeBox{c}(1:2:end)); max(U(2:2:end), mat.edgeBox{c}(2:2:end))]; U = U(:)'; end
mat.caBox = U;
for c = 1:3
    s = mat.sigE{c} * dt ./ (2 * mat.epsE{c});
    mat.cb{c} = place(cast((dt ./ mat.epsE{c}) ./ (1 + s), prec), useGPU);
    if hasSig
        r = {U(1):U(2), U(3):U(4), U(5):U(6)};
        sb = s(r{:});
        mat.ca{c} = place(cast((1 - sb) ./ (1 + sb), prec), useGPU);
        % assert s = 0 outside caBox
        tmp = s; tmp(r{:}) = 0;
        assert(~any(tmp(:)), 'fd3_material: sigma is nonzero outside the design box');
    end
end
end

function x = place(x, useGPU)
if useGPU, x = gpuArray(x); end
end
