function tf = contains(str, pat)
%CONTAINS  GNU Octave compatibility shim: true where STR contains PAT (char or cellstr, case-sensitive).
if iscell(pat), tf = false; for k = 1:numel(pat), tf = tf | contains(str, pat{k}); end, return, end
if iscell(str), tf = cellfun(@(s) ~isempty(strfind(s, pat)), str); else, tf = ~isempty(strfind(str, pat)); end
end
