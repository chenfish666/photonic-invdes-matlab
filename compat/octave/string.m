function s = string(x)
%STRING  GNU Octave compatibility shim covering char(string(v)) for char, cellstr, logical and numeric v.
if ischar(x), s = x;
elseif iscellstr(x), s = x;
elseif islogical(x) || isnumeric(x), s = num2str(x);
else, error('string: unsupported class %s', class(x));
end
end
