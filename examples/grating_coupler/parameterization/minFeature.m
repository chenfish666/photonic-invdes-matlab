function [minSolidUm, minVoidUm] = minFeature(rho, pxUm)
%MINFEATURE  Minimum solid and void line width of a binary pixel map.
%   [MINSOLIDUM, MINVOIDUM] = MINFEATURE(RHO, PXUM) scans every row and column of RHO
%   (nx-by-ny, rows = x, columns = y; RHO = 1 - xi, solid where RHO > 0.5) and returns the
%   shortest run of solid and of void pixels, in um. PXUM is the pixel size in um.
%
%   Runs touching the domain boundary are not counted.
%   Each output is 0 when no scan line contains an interior run of that kind.
%
%   See also FD3_MINFEATURE2D, MINFEATURE1D.
    arguments
        rho {mustBeNumericOrLogical, mustBeReal, mustBeNonempty}
        pxUm (1, 1) double {mustBePositive, mustBeFinite}
    end

    if ~ismatrix(rho)
        error('minFeature:notMatrix', ...
            ['rho must be a 2D (nx, ny) matrix, got %d ' ...
             'dimensions.'], ...
            ndims(rho));
    end
    b = double(rho) > 0.5;

    bestSolid = 0;
    bestVoid = 0;
    % Scan along y (fixed x)
    for i = 1:size(b, 1)
        row = b(i, :);
        bestSolid = localBetter(bestSolid, localMinRun(row, true));
        bestVoid = localBetter(bestVoid, localMinRun(row, false));
    end
    % Scan along x (fixed y)
    for j = 1:size(b, 2)
        col = b(:, j).';
        bestSolid = localBetter(bestSolid, localMinRun(col, true));
        bestVoid = localBetter(bestVoid, localMinRun(col, false));
    end

    minSolidUm = bestSolid * pxUm;
    minVoidUm = bestVoid * pxUm;
end


function best = localMinRun(row, value)
%LOCALMINRUN  Shortest interior run of VALUE in ROW (0 if none).
%   i is the run start, j the first index after it; run length is j - i.
    best = 0;
    n = numel(row);
    i = 1;
    while i <= n
        if row(i) ~= value
            i = i + 1;
            continue
        end
        j = i;
        while j <= n && row(j) == value
            j = j + 1;
        end
        if i > 1 && j <= n              % interior runs only
            best = localBetter(best, j - i);
        end
        i = j;
    end
end


function best = localBetter(best, candidate)
%LOCALBETTER  Smaller positive value; 0 means no value yet.
    if candidate <= 0
        return
    end
    if best == 0
        best = candidate;
    else
        best = min(best, candidate);
    end
end
