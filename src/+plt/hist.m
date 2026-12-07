function fH = hist(x,ops,args)
% plot histogram with optional median line and fitted distribution
%
% --- Syntax ---
% fH = plt.hist(x,*ops,*args)
% x, a numeric vector of data
% ops, a struct with specific options (optional)
% args, name-value paired arguments (optional)
%
% normalization:
% 'probability', default, probability of each bin
% 'count', count of observations in each bin
% 'pdf', probability density function
% 'cdf', cumulative distribution function
%
% fit:
% 'none', no fitting curve
% 'normal', fit normal distribution
% 'kernel', fit kernel density (default)
%
% --- Example ---
% x = randn(1000,1);
% plt.hist(x,'bins',30,'fit','kernel','plotMedian',1);
%
% --- Revision History ---
% Apr, 2022, written by R.Li
% Dec, 2025, updated by R.Li

arguments
    x {mustBeNumeric}
    ops struct = struct()
    args.bins = []; % number of bins or bin edges
    args.normalization {mustBeMember(args.normalization, {'probability', 'count', 'pdf', 'cdf'})} = 'probability';
    args.faceColor {mustBeColor} = [0.7,0.7,0.7];
    args.faceAlpha {mustBeScalarOrEmpty(args.faceAlpha)} = 0.8;
    args.edgeColor {mustBeColor} = [0.3,0.3,0.3];
    args.edgeWidth {mustBeScalarOrEmpty(args.edgeWidth)} = 0.5; %
    args.edgeAlpha {mustBeScalarOrEmpty(args.edgeAlpha)} = 1; %
    args.plotMedian {mustBeNumericOrLogical} = 1; % plot median line or not
    args.medLineColor {mustBeColor} = [0.3,0.3,0.3];
    args.medLineWidth {mustBeScalarOrEmpty(args.medLineWidth)} = 1.5;
    args.medLineStyle {mustBeText} = '--';
    args.fit {mustBeMember(args.fit, {'none', 'normal', 'kernel'})} = 'none'; % fit type
    args.fitLineColor {mustBeColor} = [1,0,0];
    args.fitLineWidth {mustBeScalarOrEmpty(args.fitLineWidth)} = 1.5;
    args.fitLineStyle {mustBeText} = '-';
    args.fig = []; % pass a figure handle to plot
    args.tag = 'hist';
    
end

ops = applyOps(ops,args);

x = x(~isnan(x));

if isempty(ops.fig)
    h = fig([400,300]);
    h.Name = ops.tag;
    h.Tag = ops.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

x = x(:);

if isempty(ops.bins)
    hisH = histogram(x,'EdgeAlpha',ops.edgeAlpha,'EdgeColor',ops.edgeColor,...
        'FaceAlpha',ops.faceAlpha,'FaceColor',ops.faceColor,'LineWidth',ops.edgeWidth,'Normalization',ops.normalization);
else
    hisH = histogram(x,ops.bins,'EdgeAlpha',ops.edgeAlpha,'EdgeColor',ops.edgeColor,...
        'FaceAlpha',ops.faceAlpha,'FaceColor',ops.faceColor,'LineWidth',ops.edgeWidth,'Normalization',ops.normalization);
end

hc = hisH.Values;

bedges = hisH.BinEdges;

if ops.plotMedian
    yL = get(gca,'ylim');
    hold on
    line([median(x),median(x)],yL,'Color',ops.medLineColor,'LineWidth',ops.medLineWidth,'LineStyle',ops.medLineStyle)
    ylim(yL)
end

if ops.normalization == "cdf"
    % for cdf, adjust the bin edges to be the right edge
    bedges = bedges(2:end);
    ylim([0 1]);
end

switch ops.fit
    case 'normal'
        pd = fitdist(x,'Normal');
        if ~isempty(ops.bins)
            x_values = linspace(min(ops.bins), max(ops.bins), 100);
        else
            x_values = linspace(min(x), max(x), 100);
        end
        y = pdf(pd,x_values);
        
        % Scale the fitted curve according to histogram normalization
        switch ops.normalization
            case 'probability'
                bin_width = mean(diff(bedges));
                y = y * bin_width;
            case 'count'
                bin_width = mean(diff(bedges));
                y = y * length(x) * bin_width;
            case 'pdf'
                % No scaling needed for PDF
            case 'cdf'
                y = cdf(pd,x_values);
        end
        
        hold on
        plot(x_values,y,'LineWidth',ops.fitLineWidth,'Color',ops.fitLineColor,'LineStyle',ops.fitLineStyle)
        
    case 'kernel'
        [f,xi] = ksdensity(x);
        
        % Scale the kernel density according to histogram normalization
        switch ops.normalization
            case 'probability'
                bin_width = mean(diff(bedges));
                f = f * bin_width;
            case 'count'
                bin_width = mean(diff(bedges));
                f = f * length(x) * bin_width;
            case 'pdf'
                % No scaling needed for PDF (kernel density is already PDF)
            case 'cdf'
                f = cumsum(f) * mean(diff(xi));
                f = f / f(end);
        end
        
        hold on
        plot(xi,f,'LineWidth',ops.fitLineWidth,'Color',ops.fitLineColor,'LineStyle',ops.fitLineStyle)
end

if nargout > 0
    fH = h;
end

end