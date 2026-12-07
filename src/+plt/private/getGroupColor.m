function c = getGroupColor(colorSpec, i)
% GETGROUPCOLOR Return the color for group i.
% colorSpec can be:
%   - a 1x3 RGB row vector (same color for all groups)
%   - an Nx3 numeric matrix (one row per group)
%   - a cell array of color specs (one element per group)
%   - a char/string (e.g. 'r', 'blue') applied to all groups
if iscell(colorSpec)
    c = colorSpec{min(i, numel(colorSpec))};
elseif isnumeric(colorSpec) && size(colorSpec,1) > 1
    c = colorSpec(min(i, size(colorSpec,1)), :);
else
    c = colorSpec;
end
end
