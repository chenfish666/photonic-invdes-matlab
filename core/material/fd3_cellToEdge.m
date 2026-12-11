function out = fd3_cellToEdge(X, per, mode, rule, C)
%FD3_CELLTOEDGE  Map cell-centred material to the Yee E-component edges, and its transpose.
%   E = FD3_CELLTOEDGE(C, PER) maps the cell array C (nx x ny x nz) to E{1..3}, each of node size
%   N = size(C) + ~PER (PER is 1x3 logical).
%   E = FD3_CELLTOEDGE(C, PER, 'fwd', RULE) selects the rule (default fd3_defaults().fd3_eps_rule):
%     'edge4avg'   arithmetic mean of the four cells sharing the edge
%     'edge4harm'  harmonic mean 1/mean(1./C)
%   G = FD3_CELLTOEDGE(GEDGE, PER, 'adj', RULE, C) applies the transpose: edge gradients GEDGE{1..3}
%   (size N) -> cell array. 'edge4harm' needs the forward cell array C.
%
%   Cells averaged for each component:
%     Ex(i,j,k) at (i+1/2, j, k): cells (i, j-1|j, k-1|k)
%     Ey(i,j,k) at (i, j+1/2, k): cells (i-1|i, j, k-1|k)
%     Ez(i,j,k) at (i, j, k+1/2): cells (i-1|i, j-1|j, k)
%   On non-periodic axes the outermost layer copies the nearest cell; periodic axes wrap.
%   Implemented as 1D sparse matrices (average or own cell) applied per axis; the adjoint uses
%   their transposes. See docs/theory.md.
if nargin < 3 || isempty(mode), mode = 'fwd'; end
if nargin < 4 || isempty(rule), rule = fd3_defaults().fd3_eps_rule; end
assert(any(strcmp(rule, {'edge4avg', 'edge4harm'})), 'fd3_cellToEdge: unknown rule %s', rule);
per = logical(per(:)');
switch mode
    case 'fwd'
        C = X;
        nc = [size(C, 1), size(C, 2), size(C, 3)];
        cls = class(C);
        C = double(C);
        Av = cell(1, 3); Ow = cell(1, 3);
        for a = 1:3
            Av{a} = avgMat(nc(a), per(a)); Ow{a} = ownMat(nc(a), per(a));
        end
        out = cell(1, 3);
        if strcmp(rule, 'edge4avg')
            out{1} = cast(along(Ow{1}, along(Av{2}, along(Av{3}, C, 3), 2), 1), cls);
            out{2} = cast(along(Av{1}, along(Ow{2}, along(Av{3}, C, 3), 2), 1), cls);
            out{3} = cast(along(Av{1}, along(Av{2}, along(Ow{3}, C, 3), 2), 1), cls);
        else
            invC = 1 ./ C;
            out{1} = cast(1 ./ along(Ow{1}, along(Av{2}, along(Av{3}, invC, 3), 2), 1), cls);
            out{2} = cast(1 ./ along(Av{1}, along(Ow{2}, along(Av{3}, invC, 3), 2), 1), cls);
            out{3} = cast(1 ./ along(Av{1}, along(Av{2}, along(Ow{3}, invC, 3), 2), 1), cls);
        end
    case 'adj'
        G = X;
        N = [size(G{1}, 1), size(G{1}, 2), size(G{1}, 3)];
        nc = N - ~per;
        cls = class(G{1});
        AvF = cell(1, 3); OwF = cell(1, 3);
        Av = cell(1, 3); Ow = cell(1, 3);
        for a = 1:3
            AvF{a} = avgMat(nc(a), per(a)); OwF{a} = ownMat(nc(a), per(a));
            Av{a} = AvF{a}'; Ow{a} = OwF{a}';
        end
        if strcmp(rule, 'edge4avg')
            g1 = along(Av{3}, along(Av{2}, along(Ow{1}, double(G{1}), 1), 2), 3);
            g2 = along(Av{3}, along(Ow{2}, along(Av{1}, double(G{2}), 1), 2), 3);
            g3 = along(Ow{3}, along(Av{2}, along(Av{1}, double(G{3}), 1), 2), 3);
            out = cast(g1 + g2 + g3, cls);
        else
            assert(nargin >= 5 && ~isempty(C), 'fd3_cellToEdge: edge4harm adj requires the forward cell array C');
            C = double(C);
            assert(isequal([size(C, 1), size(C, 2), size(C, 3)], nc), ...
                'fd3_cellToEdge: size of C %s does not match cell count %s', mat2str(size(C)), mat2str(nc));
            invC = 1 ./ C;
            E1 = 1 ./ along(OwF{1}, along(AvF{2}, along(AvF{3}, invC, 3), 2), 1);
            E2 = 1 ./ along(AvF{1}, along(OwF{2}, along(AvF{3}, invC, 3), 2), 1);
            E3 = 1 ./ along(AvF{1}, along(AvF{2}, along(OwF{3}, invC, 3), 2), 1);
            g1 = along(Av{3}, along(Av{2}, along(Ow{1}, (E1.^2) .* double(G{1}), 1), 2), 3);
            g2 = along(Av{3}, along(Ow{2}, along(Av{1}, (E2.^2) .* double(G{2}), 1), 2), 3);
            g3 = along(Ow{3}, along(Av{2}, along(Av{1}, (E3.^2) .* double(G{3}), 1), 2), 3);
            out = cast((g1 + g2 + g3) ./ (C.^2), cls);
        end
    otherwise
        error('fd3_cellToEdge: unknown mode %s', mode);
end
end

function M = avgMat(nc, per)
% node j = (cell j-1 + cell j)/2
if per
    j = (1:nc)';
    lo = mod(j - 2, nc) + 1; hi = j;
    M = sparse([j; j], [lo; hi], 0.5, nc, nc);
else
    j = (1:nc + 1)';
    lo = max(j - 1, 1); hi = min(j, nc);
    M = sparse([j; j], [lo; hi], 0.5, nc + 1, nc);
end
end

function M = ownMat(nc, per)
% half cell i+1/2 = cell i (non-periodic: the entry beyond the last node plane copies the nearest cell)
if per
    M = speye(nc);
else
    i = (1:nc + 1)';
    M = sparse(i, min(i, nc), 1, nc + 1, nc);
end
end

function Y = along(M, X, a)
% Apply the 1D matrix M along axis a
sz = [size(X, 1), size(X, 2), size(X, 3)];
ord = [a, setdiff(1:3, a)];
Xp = reshape(permute(X, ord), sz(a), []);
Yp = M * Xp;
szp = sz(ord); szp(1) = size(M, 1);
Y = ipermute(reshape(full(Yp), szp), ord);
end
