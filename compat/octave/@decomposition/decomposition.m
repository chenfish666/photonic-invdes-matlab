function d = decomposition(A, varargin)
%DECOMPOSITION  GNU Octave compatibility shim: sparse LU factorization reusable for several right-hand sides.
[L, U, P, Q] = lu(A);
d = class(struct('L', L, 'U', U, 'P', P, 'Q', Q), 'decomposition');
end
