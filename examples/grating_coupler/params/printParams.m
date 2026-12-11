function printParams()
%PRINTPARAMS  Print the gcParams table, one line per parameter: name = value unit | note.
%
%   See also GCPARAMS.
T = gcParams('table');
for r = 1:size(T, 1)
    v = T{r, 2};
    if ischar(v)
        vs = v;
    elseif islogical(v)
        if v, vs = 'true'; else, vs = 'false'; end
    else
        vs = strtrim(sprintf('%g ', v));
    end
    fprintf('  %-18s = %-16s %-4s | %s\n', T{r, 1}, vs, T{r, 3}, T{r, 4});
end
end
