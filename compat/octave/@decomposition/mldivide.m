function X = mldivide(d, B)
%MLDIVIDE  Solve A*X = B with the factors stored by the decomposition shim.
X = d.Q * (d.U \ (d.L \ (d.P * B)));
end
