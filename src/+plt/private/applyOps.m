function ops = applyOps(ops, arg)
% passes arg fields to fields in ops if not already set

% get all fields in arg
argFields = fieldnames(arg);

% update these fields to ops
for i = 1:length(argFields)
    if ~isfield(ops, argFields{i})
        ops.(argFields{i}) = arg.(argFields{i});
    end
end

end