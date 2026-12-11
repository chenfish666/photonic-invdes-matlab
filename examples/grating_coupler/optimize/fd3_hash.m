function h = fd3_hash(varargin)
%FD3_HASH  SHA-256 of serialized MATLAB values.
%   H = FD3_HASH(A1, A2, ...) serializes each argument (format below), concatenates the bytes
%   and returns their SHA-256 as a 1x64 lowercase hex char. Used for job-store keys and for
%   config and design hashes.
%   H = FD3_HASH('raw', BYTES) hashes the uint8 array BYTES(:) directly. This form applies when
%   nargin == 2, the first argument is 'raw' and the second is uint8; the same pair wrapped in a
%   cell is hashed as values.
%
%   Serialization (integers as uint64 in native byte order):
%     [class name length][class name UTF-8][ndims][size] followed by
%       numeric   [complex flag, 1 byte] + typecast(x(:), 'uint8'); complex: all real, then all imag
%       logical   uint8(x(:))
%       char      [byte count] + UTF-8 bytes
%       struct    [field count] + sorted field names, then each element (linear index), each
%                 field in sorted order, recursively
%       cell      each element (linear index), recursively
%   Class and size are hashed. NaN payloads and
%   -0/+0 are hashed bitwise. Any other class (function_handle, string, table, sparse, gpuArray,
%   objects, ...) raises fd3_hash:unsupported_type.
%
%   The bytes are written to a temporary file and hashed with the external sha256sum command.
%   Errors: fd3_hash:bad_args, :unsupported_type, :io, :no_sha256sum
%   (nonzero exit status), :bad_output (output does not start with 64 hex characters).

if nargin == 0
    error('fd3_hash:bad_args', 'fd3_hash: at least one argument required');
end
tmp = tempname;
fid = fopen(tmp, 'w');
if fid < 0
    error('fd3_hash:io', 'fd3_hash: cannot open temporary file %s', tmp);
end
cleanupFile = onCleanup(@() deleteIfThere(tmp));
isRaw = nargin == 2 && ischar(varargin{1}) && isequal(varargin{1}, 'raw') && isa(varargin{2}, 'uint8');
try
    if isRaw
        put(fid, varargin{2}(:));
    else
        for q = 1:nargin
            ser(fid, varargin{q}, sprintf('arg %d', q));
        end
    end
catch err
    fclose(fid);
    rethrow(err);
end
st = fclose(fid);
if st ~= 0
    error('fd3_hash:io', 'fd3_hash: failed to close temporary file %s', tmp);
end
[status, txt] = system(sprintf('sha256sum ''%s''', tmp));
if status ~= 0
    error('fd3_hash:no_sha256sum', 'fd3_hash: sha256sum failed (exit status %d): %s', status, strtrim(txt));
end
tok = regexp(txt, '^([0-9a-f]{64})\s', 'tokens', 'once');
if isempty(tok)
    error('fd3_hash:bad_output', 'fd3_hash: sha256sum output is not 64 hex characters: %s', strtrim(txt));
end
h = tok{1};
end

function ser(fid, x, where)
% Serialize one value (format in the file header).
cls = class(x);
if issparse(x)
    error('fd3_hash:unsupported_type', 'fd3_hash: sparse not supported (%s, class %s)', where, cls);
end
putStr(fid, cls);
sz = size(x);
putInt(fid, numel(sz));
putInt(fid, sz);
switch cls
    case {'double', 'single', 'int8', 'int16', 'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64'}
        if isreal(x)
            put(fid, uint8(0));
            put(fid, typecast(x(:), 'uint8'));
        else
            put(fid, uint8(1));
            put(fid, typecast(real(x(:)), 'uint8'));
            put(fid, typecast(imag(x(:)), 'uint8'));
        end
    case 'logical'
        put(fid, uint8(x(:)));
    case 'char'
        putBytes(fid, unicode2native(x(:).', 'UTF-8'));
    case 'struct'
        f = sort(fieldnames(x));
        putInt(fid, numel(f));
        for q = 1:numel(f), putStr(fid, f{q}); end
        for e = 1:numel(x)
            for q = 1:numel(f)
                ser(fid, x(e).(f{q}), sprintf('%s(%d).%s', where, e, f{q}));
            end
        end
    case 'cell'
        for e = 1:numel(x)
            ser(fid, x{e}, sprintf('%s{%d}', where, e));
        end
    otherwise
        error('fd3_hash:unsupported_type', 'fd3_hash: unsupported class %s (%s)', cls, where);
end
end

function putStr(fid, s)
putBytes(fid, unicode2native(s, 'UTF-8'));
end

function putBytes(fid, b)
% Length-prefixed byte string.
putInt(fid, numel(b));
put(fid, b);
end

function putInt(fid, v)
put(fid, typecast(uint64(v(:)), 'uint8'));
end

function put(fid, b)
n = fwrite(fid, b, 'uint8');
if n ~= numel(b)
    error('fd3_hash:io', 'fd3_hash: short write to temporary file (%d bytes requested, %d written)', numel(b), n);
end
end

function deleteIfThere(f)
if isfile(f), delete(f); end
end
