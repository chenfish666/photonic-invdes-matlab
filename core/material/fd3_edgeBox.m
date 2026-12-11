function B = fd3_edgeBox(S, cellBox)
%FD3_EDGEBOX  Yee edges whose material depends on a box of cells (support of edge4avg).
%   B = FD3_EDGEBOX(S) uses the design box S.desBox.
%   B = FD3_EDGEBOX(S, CELLBOX) uses CELLBOX = [i0 i1 j0 j1 k0 k1] (cell indices).
%   B{c} = [i0 i1 j0 j1 k0 k1] is the node/edge index range of component c. Along its own axis an
%   edge takes its own cell range; along the two averaged axes the range grows by one:
%     Ex: i0..i1,   j0..j1+1, k0..k1+1
%     Ey: i0..i1+1, j0..j1,   k0..k1+1
%     Ez: i0..i1+1, j0..j1+1, k0..k1
%   A range passing N(a) becomes the full axis 1..N(a) on a periodic axis and is clipped
%   at N(a) otherwise.
if nargin < 2, cellBox = S.desBox; end
cb = cellBox;
own = @(a) cb(2 * a - 1:2 * a);
avg = @(a) clampR([cb(2 * a - 1), cb(2 * a) + 1], S.N(a), S.per(a));
B = {[own(1) avg(2) avg(3)], [avg(1) own(2) avg(3)], [avg(1) avg(2) own(3)]};
end

function r = clampR(r, n, per)
if per && r(2) > n, r = [1 n]; end
r(2) = min(r(2), n);
end
