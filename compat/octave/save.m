function save(varargin)
%SAVE  GNU Octave compatibility shim: drop the '-v7.3' option and call the built-in save in the caller's workspace.
a = varargin(~strcmp(varargin, '-v7.3'));
q = cellfun(@(s) ['''' strrep(s, '''', '''''') ''''], a, 'UniformOutput', false);
evalin('caller', ['builtin(''save'', ' strjoin(q, ', ') ');']);
end
