function [f, k, w] = worstCaseMin(vals)
%WORSTCASEMIN  Worst case (minimum) over robust variants.
%   [F, K, W] = WORSTCASEMIN(VALS) returns F = min(VALS), the index K of the worst variant and
%   a gradient weight vector W (1 at K, 0 elsewhere). Ties go to the lower index.
[f, k] = min(vals(:));
w = zeros(numel(vals), 1);
w(k) = 1;
end
