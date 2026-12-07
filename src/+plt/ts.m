function fH = ts(data,ops,args)
% visualize time series traces
% assume each time series is a column
% enable compare multiple time series data
%
% --- Syntax ---
% fH = plt.ts(data, *ops, *args)
% data, a 2d array of time series or a cell of 2d arrays
% ops, a struct with specific options (optional)
% args, name-value paired arguments (optional)
%
% --- Example ---
% data = randn(1000,5);
% plt.ts(data,'fs',100,'lineWidth',2);
%
% --- Revision history ---
% Jul, 2020, written by R.Li
% Oct, 2020, modified by R.Li
% Jan, 2026, updated by R.Li

arguments
    data
    ops struct = struct()
    args.label = '' % labels for each time series
    args.fs = [] % sampling frequency, if not provided, x axis will be frame number
    args.normalization {mustBeMember(args.normalization, {'none', 'minmax', 'zscore'})} = 'none' % normalize each trace
    args.fig = [] % pass a figure handle to plot
    args.tag = 'ts'
    args.cm = [] % color map
    args.lineWidth {mustBeNumeric} = 1.5
    args.spaceBetweenTraces = [] % space between traces
    args.xName = [] % x-axis name
    args.yTickLabel = []
    args.xAxisLocation {mustBeMember(args.xAxisLocation, {'bottom', 'top'})} = 'bottom'
    args.xGrid {mustBeMember(args.xGrid, {'on', 'off'})} = 'on'
end

ops = applyOps(ops,args);

if ~iscell(data); data = {data}; end
nTS = length(data);

if isempty(ops.label)
    labels = cell(1,nTS);
else
    if ~iscell(ops.label); labels = {ops.label}; else; labels = ops.label; end
end

if isempty(ops.cm)
    ops.cm = getcm(nTS);
end

maxT = 0;
maxCh = 0;
maxD = [];

for i = 1:nTS
    if ~strcmp(ops.normalization, 'none')
        base = median(data{i},1)+1;
        data{i} = bsxfun(@minus, data{i}, base);
        data{i} = bsxfun(@times, data{i}, 1./base);
        if strcmp(ops.normalization, 'zscore')
            data{i} = zscore(data{i}, 0, 1);
        elseif strcmp(ops.normalization, 'minmax')
            dmin = min(data{i}, [], 1, 'omitnan');
            dmax = max(data{i}, [], 1, 'omitnan');
            data{i} = (data{i} - dmin) ./ (dmax - dmin + eps);
        end
    end
    maxT = max(maxT, size(data{i},1));
    maxCh = max(maxCh, size(data{i},2));
    for iCh = 1: size(data{i},2)
        maxD = cat(1, maxD, max(data{i}(:,iCh)) - min(data{i}(:,iCh)));
    end
    if isempty(labels{i})
        labels{i} = ['data #' num2str(i)];
    end
end

figWidth = round(min([900 maxT*5]));
figHeight = round(max(200, min([400 maxCh*50])));

ncm = size(ops.cm,1);

if isempty(ops.fig)
    h = fig([figWidth,figHeight]);
    h.Name = ops.tag;
    h.Tag = ops.tag;
else
    h = figure(ops.fig);
    h.NumberTitle = 'off';
    h.Name = ops.tag;
    h.Tag = ops.tag;
end

if isempty(ops.spaceBetweenTraces)
    intendStep = round(0.7*median(maxD,'omitnan'),2);
else
    intendStep = ops.spaceBetweenTraces;
end
intendV = 0:intendStep:((maxCh-1)*intendStep);
hold on

for i = 1:nTS
    if isempty(ops.fs)
        xVals = 1:size(data{i},1);
    else
        xVals = (0:(size(data{i},1)-1)) / double(ops.fs);
    end
    
    for nCh = 1:size(data{i},2)
        p(i) = plot(xVals, data{i}(:,nCh) + intendV(nCh),...
            'Linewidth',ops.lineWidth,'Color',ops.cm(rem(i-1,ncm)+1,:),'LineStyle','-');
    end
    
end

if nTS > 1
    ld = legend(p,labels);
    ld.Box = 'off';
end

hold off
box off
YTicKs = intendV;
YTickLabel = cell(1,maxCh);

if isempty(ops.yTickLabel) || length(ops.yTickLabel) ~= maxCh
    
    for nCh = 1:maxCh
        YTickLabel{nCh} = num2str(nCh);
    end
    
else
    YTickLabel = ops.yTickLabel;
end

if maxCh >= 20; YTickLabel = []; end % not show label when too many traces

set(gca,'XGrid',ops.xGrid,'GridLineStyle','--',...
    'XAxisLocation',ops.xAxisLocation,'YTick',YTicKs,'YTickLabel',YTickLabel,...
    'YLim',[-1*intendStep, intendV(end)+intendStep],'XLim',[0,max(xVals)]);

ylabel(sprintf('1 u. = %.2f', intendStep));

if ~isempty(ops.xName)
    xlabel(ops.xName,'FontWeight','normal');
else
    if isempty(ops.fs)
        xlabel('Frame','FontWeight','normal');
    else
        xlabel('Time(s)','FontWeight','normal');
    end
end

if nargout > 0; fH = h; end

end
