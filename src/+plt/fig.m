function fH = fig(WH,ops)
% shortcut to create figure
arguments
    WH (1,2) double {mustBeNumeric} = [400,300];
    ops struct = struct();
end
h = fig(WH,ops);


if nargout > 0; fH = h; end

end