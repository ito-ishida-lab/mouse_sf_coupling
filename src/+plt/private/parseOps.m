function ops = parseOps(ops, defOps)
% passes default options to missing fields in ops

if nargin < 2
    defOps = struct();
end

if ~isstruct(ops)
    ops = struct();
end

if ~isstruct(defOps)
    defOps = struct();
end

% get all fields in defOps
defFields = fieldnames(defOps);

% get all fields in ops
opsFields = fieldnames(ops);

% get all fields in ops that are not in defOps
newFields = setdiff(opsFields, defFields);

% add new fields to defOps
for i = 1:length(newFields)
    defOps.(newFields{i}) = [];
end

% get all fields in defOps that are not in ops
missingFields = setdiff(defFields, opsFields);

% add missing fields to ops
for i = 1:length(missingFields)
    ops.(missingFields{i}) = defOps.(missingFields{i});
end

end