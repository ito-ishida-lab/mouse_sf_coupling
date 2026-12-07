function fH = lines(y,ops,args)
% plot a line chart with error bars
% assume each column is an observation (a series of data points)
%
% --- Syntax ---
% fH = plt.lines(y,*ops,*args)
% y, a series of observations (samples), a matrix
% each column of y is an observation with multiple data points (rows)
% ops, a struct with specific options (optional)
% arg, name-value paired arguments (optional)
%
% style, either 'line' or 'shade'
% errorType, string optional, from 'sd', 'idv', 'se', 'ci' and 'boot'
% 'sd', standard deviation, default
% 'se', standard error
% 'idv', show each value with a dot
% 'ci', 95%, confidence interval using t-distribution
% 'boot', 95%, confidence interval using bootstrapping
%
% --- Example ---
% y = randn(100,5);
% plt.lines(y,'errorType','ci');
%
% --- Revision History ---
% Jun, 2022, written by R. Li
% Jun, 2023, updated by R. Li
% Jul, 2024, updated by R. Li
% Oct, 2025, updated by R. Li

arguments
    y {mustBeNumeric}
    ops struct = struct()
    % behavior options
    args.xTick {mustBeNumeric} = [];
    args.errorType {mustBeMember(args.errorType, {'sd', 'idv', 'se', 'ci', 'boot','none'})} = 'none';
    args.fig = []; % pass a figure handle to plot
    args.tag = 'lines';
    % style options
    args.style {mustBeMember(args.style, {'line', 'shade'})} = 'line';
    args.lineColor {mustBeColor} = [0.3, 0.3, 0.3];
    args.lineWidth {mustBeNumeric} = 2.5;
    args.EBLineWidth {mustBeNumeric} = 1;
    args.EBCapSize {mustBeNumeric} = 5;
    args.areaAlpha {mustBeNumeric} = 0.5;
    args.areaColor {mustBeColor} = [0.7, 0.7, 0.7];
    args.marker {mustBeMember(args.marker, {'o', 's', 'd', '^', 'v', '<', '>', 'none'})} = 'none';
    args.markerSize {mustBeNumeric} = 6;
    
end

ops = applyOps(ops,args);

% Computing the mean and standard deviation of the data matrix

if isempty(ops.xTick)
    x = (1:size(y,1))';
else
    x = ops.xTick(:);
    assert(numel(x) == size(y,1),'Length of x must match number of rows in y');
end

data_mean = nanmean(y,2)';
data_std  = std(y,0,2)';
pNum = size(y,2);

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

if size(y,2) > 1
    
    % Type of error plot
    switch ops.style
        
        case 'line'
            % Plotting the mean line
            hold on;
            switch ops.errorType
                case 'sd'
                    err = data_std;
                    errorbar(x,data_mean,err,'vertical','LineWidth',ops.EBLineWidth,...
                        'CapSize',ops.EBCapSize,'Color',ops.lineColor)
                    
                case 'se'
                    err = data_std./sqrt(pNum);
                    errorbar(x,data_mean,err,'vertical','LineWidth',ops.EBLineWidth,...
                        'CapSize',ops.EBCapSize,'Color',ops.lineColor)
                case 'ci'
                    sem = data_std./sqrt(pNum);
                    ts = tinv([.025 .975],pNum-1);
                    cilow = ts(1) * sem;
                    cihigh = ts(2) * sem;
                    errorbar(x,data_mean,cilow,cihigh,'vertical','LineWidth',ops.EBLineWidth,...
                        'CapSize',ops.EBCapSize,'Color',ops.lineColor)
                    
                case 'idv'
                    plot(x,y,'LineWidth',ops.EBLineWidth,'Color',[.8,.8,.8])
                case 'none'
                    % do nothing
            end
            
            plot(x,data_mean,'LineWidth',ops.lineWidth,'Color',ops.lineColor,'Marker',ops.marker,'MarkerSize',ops.markerSize);
            
        case 'shade'
            % Type of error plot
            hold on;
            switch ops.errorType
                case 'sd', err = data_std;
                case 'se', err = data_std./sqrt(pNum);
                case 'ci', err = (data_std./sqrt(pNum)) * tinv(0.975,pNum-1);
                case 'boot', ci = bootci(10000, {@mean, y}, 'dim', 2)';
            end
            
            % Plotting the shawdow area
            x_vector = [x' fliplr(x')];
            if strcmpi(ops.errorType,'boot')
                patch = fill(x_vector, [ci(1,:) fliplr(ci(2,:))], ops.areaColor);
            else
                patch = fill(x_vector, [data_mean+err fliplr(data_mean-err)], ops.areaColor);
            end
            
            set(patch, 'edgecolor', 'none');
            set(patch, 'FaceAlpha', ops.areaAlpha);
            
            plot(x, data_mean,'color',ops.lineColor,'LineWidth',ops.lineWidth,'Marker',ops.marker,'MarkerSize',ops.markerSize);
            hold off; box off
            
    end
else
    plot(x, data_mean,'color',ops.lineColor,'LineWidth',ops.lineWidth);
end

if nargout > 0
    fH = h;
end

end