function h = sha256(path)
% SHA256 lower-case SHA-256 of a file, cached by path, size and modification time
%   h = sfc.sha256(path) returns the hex digest as a string. A file seen
%   before in this MATLAB session, unchanged in size and date, is not read
%   again (fcmat.mat is 7.4 GB).
persistent cache
if isempty(cache), cache = containers.Map('KeyType','char','ValueType','char'); end
d = dir(path);
assert(isscalar(d) && ~d.isdir,'sfc:sha256:missing','No file %s',path);
key = sprintf('%s|%d|%.10f',fullfile(d.folder,d.name),d.bytes,d.datenum);
if ~isKey(cache,key)
    cache(key) = lower(sfc.coupling_validation('hash',path));
end
h = string(cache(key));
end
