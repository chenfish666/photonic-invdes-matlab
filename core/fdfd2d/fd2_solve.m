function [X, res, dec] = fd2_solve(A, B, dec)
%FD2_SOLVE  Sparse direct solve with a reusable LU decomposition.
%   [X, RES, DEC] = FD2_SOLVE(A, B, DEC) returns X = A \ B for all columns of B, the relative
%   residual norm(A*x - b)/norm(b) per column, and the decomposition object DEC, which can be
%   passed back to reuse the factorization. For A = A.' (FD2_OPERATOR) the same DEC solves the
%   adjoint system A.' * lam = c.
if nargin < 3 || isempty(dec)
    dec = decomposition(A, 'lu');
end
X = dec \ B;
nb = vecnorm(B);
res = vecnorm(A * X - B) ./ max(nb, realmin);
end
