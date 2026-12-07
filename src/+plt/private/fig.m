function fH = fig(WH,ops)
% shortcut to create figure

defops.figurePos = [100,100];
defops.figureUnit = 'pixel';


if nargin < 2
    ops = defops;
else
    ops = parseOps(defops,ops);
end


if nargin == 0
    WH = 400;
end

if numel(WH) == 1
    hf = figure('Position',[ops.figurePos(1),ops.figurePos(2),WH,WH]);
else
    hf = figure('Position',[ops.figurePos(1),ops.figurePos(2),WH(1),WH(2)]);
end

hf.Units = ops.figureUnit;


if nargout > 0
    fH = hf;
end