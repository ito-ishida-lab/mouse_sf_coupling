function imH = raster(X,clim,ops)
% plot rastermap of the matrix data X

% INPUT
% X [T x K matrix] with K neuron or pixels and T for time axis
% clim, color range, default as zscore [.5 3]
% ops.xTick, xTick, default as []
% ops.fs, sampling frequency if empty, just plot frame #
% ops.rs, rescale each column into [0,1]


% OUTPUT
% imH, figure handel

% written by Ruix.Li in Jun,2020
% modified in Sep, 2020
% modified in Nov, 2021
% modified in Jun, 2022
% updated in Jul, 2024

% check input

defops.fs = [];
defops.rs = 0;
defops.xTick = [];
defops.cb = 1;
defops.cm = flip(gray(64));

if nargin < 2 || isempty(clim)
    clim = [0.5 3];
end

if nargin < 3
    ops = defops;
else
    ops = parseOps(ops,defops);
end

X = double(X);
[t,n] = size(X);

if isempty(ops.fs)
    disp(['show ' num2str(t) ' frames of ' num2str(n) ' points'])
else
    TimeN = t / double(ops.fs);
    disp(['show ' num2str(TimeN) ' secs of ' num2str(n) ' points'])
end

imLength = round(min([t/2, 1200]));
imHight = max(200,round(min([n*2, 600])));

if nargout > 0
    hh = gcf;
    %hh.Position = [200,300, imLength, imHight];
else
    hh = figure('Position', [200,300, imLength, imHight]);
    
end

Xn = zscore(X,0,1);

if ops.rs
    disp('rescale individual channel')
    for i = 1:size(Xn,2)
        Xn(:,i) = rescale(Xn(:,i));
        clim = [0.1, 1];
    end
end

imagesc(Xn', clim);
imAX = gca;
colormap(ops.cm)
axis tight

if ops.cb
    cb = colorbar;
    cb.FontSize = 10;
    cb.FontWeight = 'normal';
    cb.LineWidth = 1;
end

if ~isempty(ops.xTick); imAX.XTick = ops.xTick; end

if isempty(ops.fs)
    set(imAX,'LineWidth',1,'YTick',[],'Fontsize',12,'FontWeight','normal')
else
    XTicks = imAX.XTick;
    XTickLable = cell(1,length(XTicks));
    for i = 1:length(XTicks)
        XTickLable{i} = sprintf('%d',(XTicks(i))/ops.fs);
    end
    set(imAX,'LineWidth',1,'YTick',[],'Fontsize',12,'FontWeight','normal')
    set(imAX, 'XTick',XTicks,'XTickLabel',XTickLable)
end

if isempty(ops.fs)
    xlabel('# frame','Fontsize',12,'FontWeight','normal')
else
    xlabel('Time(sec)','Fontsize',12,'FontWeight','normal')
end

if nargout > 0
    imH = hh;
end

end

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