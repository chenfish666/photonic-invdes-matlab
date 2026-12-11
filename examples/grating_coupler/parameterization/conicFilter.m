function [xt, op] = conicFilter(xi, R, dx)
%CONICFILTER  Conic density filter.
%   [XT, OP] = CONICFILTER(XI, R, DX) filters XI (N-by-1 vector or Nx-by-Ny array) with
%     xt_i = sum_{j in D} h_ij xi_j / sum_{j in D} h_ij,   h_ij = max(0, R - |r_i - r_j|),
%   where D is the design region. R is the filter radius and DX the pixel size, both in um.
%
%   OP.fwd(x) applies the filter, OP.adj(g) its transpose; OP.K is the kernel.
%
%   See also TANHPROJECTION, DESIGNTOMATERIAL.
r = floor(R / dx + 1e-9);
if isvector(xi)
    d = abs(-r:r) * dx;
    K = max(0, R - d);
    if size(xi, 1) > 1, K = K(:); end
else
    [ii, jj] = ndgrid(-r:r, -r:r);
    K = max(0, R - sqrt(ii.^2 + jj.^2) * dx);
end
den = conv2(ones(size(xi)), K, 'same');          % sum_{j in D} h_ij
op.K = K;
op.fwd = @(x) conv2(x, K, 'same') ./ den;
op.adj = @(g) conv2(g ./ den, K, 'same');        % transpose of op.fwd
xt = op.fwd(xi);
end
