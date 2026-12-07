function fH = bars(data,ops,args)
% plot bar chart for each group with errorbar
%
% --- Syntax ---
% plt.bars(data, *ops, *arg)
% data, a cell array, each is a group
% ops, a struct with specific options (optional)
% arg, name-value paired arguments (optional)
%
% errorType:
% 'none', no error bars (default)
% 'sd', standard deviation
% 'se', standard error
% 'ci', 95%, confidence interval using t-distribution
% 'boot', 95%, confidence interval using bootstrapping
%
% showIdv:
% true/false, show individual data points as dots (default: false)
%
% --- Example ---
% data = {abs(randn(40,1))+1, abs(randn(40,1))+2, abs(randn(40,1))+3, abs(randn(40,1))+4};
% plt.bars(data,'x',[1,4,2,5],'barColor',plt.getcm(4));
%
% --- Revision history ---
% Jun, 2020, written by R.Li
% Aug, 2021, updated by R.Li
% Jul, 2024, updated by R.Li
% Oct, 2025, updated by R.Li

arguments
    data cell
    ops struct = struct()
    % behavior options
    args.xTick = [] % bar positions on x-axis
    args.xName = [] % x-axis labels
    args.avgType {mustBeMember(args.avgType, {'mean', 'median'})} = 'mean'
    args.errorType {mustBeMember(args.errorType, {'idv', 'sd', 'se', 'ci', 'boot','none'})} = 'none'
    args.showIdv logical = true % show individual data points
    args.bootNum {mustBeNumeric} = 1000
    args.paring logical = false
    args.fig = []; % pass a figure handle to plot
    args.tag = 'bars';
    % style options
    args.faceColor {mustBeColor} = [0.6,0.6,0.6]; % bar color
    args.faceAlpha {mustBeScalarOrEmpty(args.faceAlpha)} = 0.5 % bar alpha
    args.barWidth {mustBeScalarOrEmpty(args.barWidth)} = 0.8 % bar width
    args.edgeColor {mustBeColor} = [0.3,0.3,0.3] % line color of bar outline
    args.edgeAlpha {mustBeScalarOrEmpty(args.edgeAlpha)} = 1 % line alpha
    args.edgeWidth {mustBeScalarOrEmpty(args.edgeWidth)} = 1 % line width of bar outline
    args.EBLineColor {mustBeColor} = [0.3,0.3,0.3] % line color of error bars
    args.EBLineWidth {mustBeScalarOrEmpty(args.EBLineWidth)} = 1 % line width of error bars
    args.EBCapSize {mustBeScalarOrEmpty(args.EBCapSize)} = 12 % cap size of error bars
    args.dotColor {mustBeColor} = [0.5,0.5,0.5] % dot color
    args.dotAlpha {mustBeScalarOrEmpty(args.dotAlpha)} = 1 % dot alpha
    args.dotSize {mustBeScalarOrEmpty(args.dotSize)} = 15 % dot size individual points
end

ops = applyOps(ops,args);

gNum = length(data);


if isempty(ops.fig)
    h = fig([80*gNum,300]);
    h.Name = args.tag;
    h.Tag = args.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

if isempty(ops.xTick) || size(ops.xTick(:),1) ~= gNum
    xPos = 1:2:(2*gNum-1);
else
    xPos = ops.xTick(:);
end

mus = zeros(gNum,1);

% plot bar
for i = 1:gNum
    switch ops.avgType
        case "mean"
            mus(i) = mean(data{i}(~isnan(data{i})));
        case "median"
            mus(i) = median(data{i}(~isnan(data{i})));
        otherwise
            error("wrong average type");
    end
    
    bar(xPos(i), mus(i), ops.barWidth, ...
        'FaceColor', getGroupColor(ops.faceColor, i), ...
        'FaceAlpha', ops.faceAlpha, ...
        'EdgeColor', getGroupColor(ops.edgeColor, i), ...
        'EdgeAlpha', ops.edgeAlpha, ...
        'Linewidth', ops.edgeWidth)
    hold on
end

box off
xlim([min(xPos)-1,max(xPos)+1])

switch ops.errorType
    case 'none'
        % do nothing
    case 'idv'
        % Backward compatibility: 'idv' now behaves like showIdv=true with no error bars
        % This case is deprecated, use showIdv argument instead
        ops.showIdv = true;
        
    case 'sd'
        for i = 1:gNum
            gdata = data{i}(:);
            sd = std(gdata,1,1,"omitmissing");  % Use sample std (N-1)
            errorbar(xPos(i),mus(i),sd,sd, ...
                'Color', getGroupColor(ops.EBLineColor, i), ...
                'Linewidth',ops.EBLineWidth, ...
                'CapSize',ops.EBCapSize)
        end
        
    case 'se'
        for i = 1:gNum
            gdata = data{i}(:);
            pNum = sum(~isnan(gdata));  % Count only non-NaN values
            sem = std(gdata,1,1,"omitmissing")./sqrt(pNum);  % Use sample std (N-1)
            errorbar(xPos(i),mus(i),sem,sem, ...
                'Color', getGroupColor(ops.EBLineColor, i), ...
                'Linewidth',ops.EBLineWidth, ...
                'CapSize',ops.EBCapSize)
        end
        
    case 'ci'
        % get 95% confidence interval using t distribution
        for i = 1:gNum
            gdata = data{i}(:);
            pNum = sum(~isnan(gdata));  % Count only non-NaN values
            sem = std(gdata,1,1,"omitmissing")./sqrt(pNum);  % Use sample std (N-1)
            ts = tinv([.025 .975],pNum-1);
            cilow = ts(1) * sem;
            cihigh = ts(2) * sem;
            errorbar(xPos(i),mus(i),cilow,cihigh,...
                'Color', getGroupColor(ops.EBLineColor, i), 'Linewidth',ops.EBLineWidth, 'CapSize',ops.EBCapSize)
        end
        
    case 'boot'
        % get 95% confidence interval using bootstrap
        for i = 1:gNum
            gdata = data{i}(~isnan(data{i}));
            ci = bootci(ops.bootNum,@mean,gdata);
            errorbar(xPos(i),mus(i),mus(i)-ci(1),ci(2)-mus(i),...
                'Color', getGroupColor(ops.EBLineColor, i), 'Linewidth',ops.EBLineWidth, 'CapSize',ops.EBCapSize)
        end
        
end

% Plot individual data points if showIdv is true
if ops.showIdv
    for i = 1:gNum
        gdata = data{i}(:);
        pNum = sum(~isnan(gdata));  % Count only non-NaN values
        if pNum > 5 && ~ops.paring
            % Calculate violin-shaped distribution offsets
            xOffset = calculateViolinOffsets(gdata, ops.barWidth);
            gxPos = xPos(i) + xOffset;
            scatter(gxPos, gdata, ...
                ops.dotSize, getGroupColor(ops.dotColor, i), ...
                'Linewidth', 1, 'MarkerFaceAlpha', ops.dotAlpha)
        else
            scatter(xPos(i)*ones(pNum,1), gdata, ...
                ops.dotSize, getGroupColor(ops.dotColor, i), ...
                'Linewidth', 1, 'MarkerFaceAlpha', ops.dotAlpha)
        end
    end
    
    if ops.paring
        for i = 1:gNum-1
            gdata_1 = data{i}(:);
            gdata_2 = data{i+1}(:);
            pNum = length(gdata_1);
            line([xPos(i)*ones(1,pNum); xPos(i+1)*ones(1,pNum)],[gdata_1'; gdata_2'],'lineWidth',1,'color',[0.6,0.6,0.6])
        end
    end
end

hold off
set(gca,'xtick',sort(xPos,"ascend"),'xticklabel',ops.xName)

if nargout > 0, fH = h; end
end

function xOffset = calculateViolinOffsets(gdata, barWidth)
% Calculate x-axis offsets for violin-shaped distribution of dots
%
% Inputs:
%   gdata - vector of y-values for the data points
%   barWidth - width of the bar for scaling
%
% Outputs:
%   xOffset - vector of x-offsets for each data point

pNum = length(gdata);

% Calculate maximum width for violin distribution (60% of bar width)
maxWidth = barWidth * 0.6;

% Create density estimation for violin shape
[density, yValues] = ksdensity(gdata);

% Normalize density to fit within maxWidth
density = density / max(density) * maxWidth / 2;

% For each data point, find its density at that y-value
xOffset = zeros(pNum, 1);
for j = 1:pNum
    % Find the density at this data point's y-value
    [~, closestIdx] = min(abs(yValues - gdata(j)));
    pointDensity = density(closestIdx);
    
    % Count how many points have similar y-values (within a small range)
    tolerance = (max(gdata) - min(gdata)) / 10; % 10% of data range
    similarPoints = find(abs(gdata - gdata(j)) <= tolerance);
    nSimilar = length(similarPoints);
    
    % Find position within similar points
    posInGroup = similarPoints == j;
    
    if nSimilar == 1
        % Single point at this level - place at center
        xOffset(j) = 0;
    else
        % Multiple points - distribute symmetrically within density width
        % Create symmetric distribution from -pointDensity to +pointDensity
        positions = linspace(-pointDensity, pointDensity, nSimilar);
        xOffset(j) = positions(posInGroup);
    end
end
end
