function out = mustBeColor(value)
if ~isnumeric(value) || size(value,2) ~= 3
    error('Invalid color specification. Color must be a Nx3 numeric matrix.');
end
out = value;
end
