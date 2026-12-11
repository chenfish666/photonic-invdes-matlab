function [gf, mnd] = grayFraction(x, tol)
%GRAYFRACTION  Grayness of a field in [0, 1].
%   [GF, MND] = GRAYFRACTION(X, TOL) returns
%     GF   fraction of pixels in (TOL, 1 - TOL); TOL defaults to 0.05
%     MND  measure of non-discreteness 4*mean(x .* (1 - x)) (Sigmund 2007): 0 binary,
%          1 all 0.5
if nargin < 2, tol = 0.05; end
x = x(:);
gf = mean(x > tol & x < 1 - tol);
mnd = 4 * mean(x .* (1 - x));
end
