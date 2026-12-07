function fH = scatter(x,y,ops,args)
% plot scatter plot with multiple coloring styles and analysis features
%
% --- Syntax ---
% fH = plt.scatter(x, y, *ops, *args)
% x, x-axis data (vector)
% y, y-axis data (vector, same length as x)
% ops, a struct with specific options (optional)
% args, name-value paired arguments (optional)
%
% colorStyle:
% 'categorical', color by group using group information (default)
% 'linear', color by continuous scale using cs data
% 'density', color by point distribution density
% 'custom', color by a custom colormap in cm or cs data
%
% densityMap (for density coloring):
% 'color', use colormap for density visualization
% 'alpha', use transparency for density visualization
% fitLine: if true, show a fit line (linear regression) on the scatter plot
% fitCI: if true, show confidence interval for the fit line
% identityLine: if true, show line of identity (y=x)
% corrType: correlation coefficient type to show(default: 'Spearman')
%
% --- Example ---
% % Categorical coloring
% x = randn(100,1); y = randn(100,1);
% group = randi(3,100,1);
% plt.scatter(x, y, 'group', group);
%
% % Linear coloring
% cs = x.^2 + y.^2;
% plt.scatter(x, y, 'colorStyle', 'linear', 'cs', cs);
%
% % Density coloring
% plt.scatter(x, y, 'colorStyle', 'density', 'showcb', true);
%
% % Custom coloring
% plt.scatter(x, y, 'colorStyle', 'custom', 'cm', rand(100,3));
%
% %% Fit line example
% plt.scatter(x, y, 'fitLine', true);
%
% --- Revision History ---
% Sep, 2021, written by R.Li
% Jul, 2024, updated by R.Li
% Oct, 2025, updated by R.Li

arguments
    x
    y
    ops struct = struct()
    args.sz = 36 % marker size
    args.cm = [] % color map
    args.cs {mustBeNumeric} = [] % color scale
    args.group = [] % group vector
    args.colorStyle {mustBeMember(args.colorStyle, {'categorical','linear','density','custom'})} = 'categorical'
    args.densityMap {mustBeMember(args.densityMap, {'color','alpha'})} = 'color'
    args.density {mustBeMember(args.density, {'ksdensity','histcounts'})} = 'ksdensity'
    args.densityRange {mustBeNumeric} = [0.2, 1]
    args.marker {mustBeMember(args.marker, {'o','s','d','^','v','>','<','p','h'})} = 'o'
    args.edgeColor = [0.3, 0.3, 0.3]; % marker edge color
    args.faceAlpha = 0.8; % marker transparency
    args.edgeAlpha = 0; % edge transparency
    args.showcb logical = true; % whether to show colorbar
    args.equalAxis logical = false; % whether to use equal axis
    args.fitLine logical = false; % whether to show fit line
    args.fitLineWidth {mustBeNumeric} = 2; % fit line width
    args.fitLineStyle {mustBeMember(args.fitLineStyle, {'-','--',':','-.'})} = '-';
    args.fitLineColor {mustBeNumeric} = [0.8, 0.1, 0.1]; % fit line color
    args.fitCI logical = false; % whether to show confidence interval
    args.fitCIColor {mustBeColor} = [0.7,0.7,0.7];
    args.fitCIAlpha {mustBeNumeric} = 0.3; % confidence interval transparency
    args.identityLine logical = false; % whether to show line of identity
    args.idLineWidth {mustBeNumeric} = 1; % identity line width
    args.idLineStyle {mustBeMember(args.idLineStyle, {'-','--',':','-.'})} = '--';
    args.idLineColor {mustBeNumeric} = [0.3, 0.3, 0.3]; % identity line color
    args.corrType{mustBeMember(args.corrType, {'Pearson','Spearman','Kendall','none'})} = 'Spearman';
    args.textPos {mustBeMember(args.textPos, {'sw','se','nw','ne'})} = 'nw';
    args.textSize = 15; % font size for correlation text
    args.fig = []; % pass a figure handle to plot
    args.tag = 'scatter';
end

x = x(:);
y = y(:);
assert(numel(x) == numel(y),'X and Y must have the same number of elements');

ops = applyOps(ops,args);

if ~isempty(ops.cs) && size(ops.cs,2) == 1
    ops.colorStyle = 'linear';
end

if size(ops.cs,1) == numel(x) && size(ops.cs,2) == 3
    ops.colorStyle = 'custom';
end

if size(ops.cm,1) == numel(x) && size(ops.cm,2) == 3
    ops.colorStyle = 'custom';
end

if isempty(ops.fig)
    h = fig([300,300]);
    h.Name = ops.tag;
    h.Tag = ops.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

hold on

switch ops.colorStyle
    case 'categorical'
        % get group information
        [group, gNum] = getGroup(x, y, ops.group);
        x = splitByGroup(x, group); % cell of groups
        y = splitByGroup(y, group); % cell of groups
        groupName = categories(group);
        
        if isempty(ops.cm)
            cm = getcm(gNum);
        else
            assert(size(ops.cm,1) == gNum);
            cm = ops.cm;
        end
        
        for i = 1:gNum
            scatter(x{i},y{i},ops.sz, ...
                'Marker',ops.marker, ...
                'MarkerFaceColor',cm(i,:), ...
                'MarkerFaceAlpha',ops.faceAlpha, ...
                'MarkerEdgeColor',ops.edgeColor, ...
                'MarkerEdgeAlpha',ops.edgeAlpha, ...
                'DisplayName',groupName{i})
        end
        
        if gNum > 1
            l = legend('show','Location','best');
            l.Box = 'off';
        end
        
    case 'linear'
        assert(~iscell(x) && ~iscell(y))
        assert(numel(x) == numel(ops.cs), 'Color scale must match data size');
        % linear color mapping
        if isempty(ops.cm)
            cm = gray(256);
        else
            cm = ops.cm;
        end
        
        colormap(cm)
        scatter(x,y,ops.sz,ops.cs,'filled', ...
            'Marker',ops.marker, ...
            'MarkerFaceAlpha',ops.faceAlpha, ...
            'MarkerEdgeColor',ops.edgeColor, ...
            'MarkerEdgeAlpha',ops.edgeAlpha)
        
        if ops.showcb
            colorbar;
        end
        
    case 'custom'
        assert(~iscell(x) && ~iscell(y))
        
        if isequal(size(ops.cm), [size(x(:),1) 3])
            cm = ops.cm;
        elseif isequal(size(ops.cs), [size(x(:),1) 3])
            cm = ops.cs;
        elseif isempty(ops.cm) && isempty(ops.cs)
            cm = rand(numel(x),3);
        else
            error('wrong color specification.');
        end
        
        scatter(x,y,ops.sz,cm,'filled', ...
            'Marker',ops.marker, ...
            'MarkerFaceAlpha',ops.faceAlpha, ...
            'MarkerEdgeColor',ops.edgeColor, ...
            'MarkerEdgeAlpha',ops.edgeAlpha)
        
    case 'density'
        if isempty(ops.cm)
            ops.cm = gray;
        end
        
        density = createDensityMap(x, y, ops.density,1);
        densityNorm = rescale(density, ops.densityRange(1), ops.densityRange(2));
        
        sH = scatter(x,y,ops.sz, ...
            'MarkerFaceColor','flat', ...
            'MarkerEdgeColor','none', ...
            'AlphaDataMapping','scaled');
        
        % Apply color based on density
        switch ops.densityMap
            case 'color'
                sH.CData = densityNorm;
                sH.MarkerFaceAlpha = 1;
                colormap(ops.cm);
            case 'alpha'
                assert(isequal(size(ops.cm), [1, 3]), 'take a triplet color');
                sH.CData = repmat(ops.cm, numel(x), 1);
                sH.MarkerFaceAlpha = "flat";
                sH.AlphaData = densityNorm;
        end
        
        if ops.showcb
            colorbar;
        end
        
end

if ops.fitLine
    if iscell(x) && iscell(y)
        x = cell2mat(x);
        y = cell2mat(y);
    end
    mdl = fitlm(x,y);
    xl = xlim;
    xrange = linspace(xl(1),xl(2),100);
    yprid = mdl.Coefficients.Estimate(1) + mdl.Coefficients.Estimate(2)*xrange;
    plot(xrange,yprid,'LineStyle',ops.fitLineStyle,'LineWidth',ops.fitLineWidth,'Color',ops.fitLineColor)
    
    if ops.fitCI
        [~,yCI] = predict(mdl,xrange','Alpha',0.05);
        fill([xrange fliplr(xrange)], [yCI(:,1)' fliplr(yCI(:,2)')], ops.fitCIColor, 'FaceAlpha', ops.fitCIAlpha, 'EdgeColor', 'none')
    end
    
    if ~strcmpi(ops.corrType,'none')
        r = corr(x(:),y(:),'type',ops.corrType);
        if strcmpi(ops.textPos,'nw')
            text(0.05,0.98,sprintf('%s r = %.2f',ops.corrType,r),'Units','normalized','FontSize',ops.textSize)
            text(0.05,0.89,sprintf('R^2 = %.2f',mdl.Rsquared.Ordinary),'Units','normalized','FontSize',ops.textSize)
        elseif strcmpi(ops.textPos,'ne')
            text(0.05+0.42,0.98,sprintf('%s r = %.2f',ops.corrType,r),'Units','normalized','FontSize',ops.textSize)
            text(0.05+0.42,0.89,sprintf('R^2 = %.2f',mdl.Rsquared.Ordinary),'Units','normalized','FontSize',ops.textSize)
        elseif strcmpi(ops.textPos,'sw')
            text(0.05,0.98-0.85,sprintf('%s r = %.2f',ops.corrType,r),'Units','normalized','FontSize',ops.textSize)
            text(0.05,0.89-0.85,sprintf('R^2 = %.2f',mdl.Rsquared.Ordinary),'Units','normalized','FontSize',ops.textSize)
        elseif strcmpi(ops.textPos,'se')
            text(0.05+0.42,0.98-0.85,sprintf('%s r = %.2f',ops.corrType,r),'Units','normalized','FontSize',ops.textSize)
            text(0.05+0.42,0.89-0.85,sprintf('R^2 = %.2f',mdl.Rsquared.Ordinary),'Units','normalized','FontSize',ops.textSize)
            hold off
        end
    end
end

if ops.identityLine
    xrange = xlim;
    yrange = ylim;
    xyrange = [max(xrange(1), yrange(1)), min(xrange(2), yrange(2))];
    hold on
    plot(xyrange, xyrange, 'Color', ops.idLineColor, 'LineStyle', ops.idLineStyle, 'LineWidth', ops.idLineWidth)
    hold off
end

if ops.equalAxis; axis equal; end

if nargout
    fH = h;
end

end


function [group, gNum] = getGroup(x, y, groupInput)
if isempty(groupInput)
    % if x and y are vectors and groupInput is empty, single group
    
    if iscell(x) && iscell(y)
        group = categorical(1:numel(x));
        gNum = numel(x);
    else
        group = categorical(ones(size(x)));
        gNum = 1;
    end
    
else
    group = categorical(groupInput);
    gNum = numel(categories(group));
    assert(size(x,1)==numel(group), 'X and Y must have the same number of elements as group');
end
end

function dout = splitByGroup(data, group)
if ~iscell(data)
    catName = categories(group);
    dout = cell(numel(catName), 1);
    for i = 1:numel(catName)
        dout{i} = data(group == catName{i}, :);
    end
end

if iscell(data)
    catName = categories(group);
    assert(numel(data) == numel(catName), 'Data and group must have the same number of elements');
    dout = data;
end
end

function densityMap = createDensityMap(x, y, method, Exponent)

switch method
    case 'histcounts'
        % Define number of bins
        nbins = 100;
        [n,~,~,binX, binY] = histcounts2(x, y, nbins);
        % Accumulate counts for each point
        densityMap = n(sub2ind(size(n), binX, binY));
    case 'ksdensity'
        [densityMap, ~] = ksdensity([x(:), y(:)], [x(:), y(:)]);
end
densityMap = densityMap .^ Exponent;

end