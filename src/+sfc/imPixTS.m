function [ts,ROI] = imPixTS(imstack,ROIin,normFlg,fps,cm)
% imPixTS get time series of selected pixels in the imstack

% INPUT
% imstack: a xyt stack of imaging data
% (optional)
% ROIin: predifined ROIs produced with imROI
% normFlg: whether normalize, default as 0
% fps: frame per second; if empty, use frame numbers.
% baselineFraction: the baseline is the smallest 1/n of the points
%
% OUTPUT
% - if no output, just plot time series
% ts: double, time series of selected pixels
%      tcs is a t x n matrix where n is ROI number and t is time bin
% ROI: ROIs used

% written by Ruix.Li in Nov, 2019
% - update in Jun, 2020
% -- update in Apr, 2021
% --- update in Jul, 2021

% DEPENDENCE
% imROI

%% input check
if nargin < 2 || isempty(ROIin)
    ROIin = []; % select the ROIs manually
end

if nargin < 3 || isempty(normFlg)
    normFlg = 0; % will normalized the input data
end

if nargin < 4 
    fps = [];  % default as 10, if empty, just plot frame #s
end

if ~exist('cm','var')
    cm = lines(64);
end 

%% prepare the FOV for ROI selection or display
dims = size(imstack);
imt = dims(3);
nbaseline = round(imt/10); % use the smallest 1/10 value as base

if length(dims) < 2 || length(dims) > 4
    error('unexpected input data')
end

FOV = rescale(imstack(:,:,1));

%% select ROIs if not defined
if isempty(ROIin) 
    ROI = sfc.imROI(FOV,[],[],6,cm);
else
    ROI = ROIin;
end

nROIs = length(ROI);
disp([num2str(nROIs) ' ROIs has been selected'])

%% extract time series
tcs = zeros(imt,nROIs);

%% get time series and plot
for i = 1:nROIs
    if normFlg
        % get time series
        timetmp = sum(sum(imstack(ROI{i}(1,:), ROI{i}(2,:),:),1),2);
        % define baseline
        sorttmp = sort(timetmp(:));
        xbaseline = sum(sorttmp(1:nbaseline)) / nbaseline;
        % normalize to get change
        tcs(:,i) = timetmp(:) / xbaseline;
        %tcs(:,i) = detrend(tcs(:,i));
    else
        tcs(:,i) = squeeze(mean(mean(imstack(ROI{i}(1,:), ROI{i}(2,:),:),1),2));
        %tcs(:,i) = detrend(tcs(:,i));
    end
end

%% setup time series figure
if nargout == 0
% adjust width and height of the figure by content
figWidth = round(min([950 imt*4]));
figHeight = round(min([600 nROIs*80]));
tcsFigSize = [450,100,figWidth,figHeight]; % [450,50,950,600] is the max size
figure('Position',tcsFigSize);

%% specific x axis
if isempty(fps)
    xVals = 1:imt;  % use frame #'s
else 
    xVals = (0:(imt-1)) / double(fps);
end

%% specific plot intend
vertScale = (max(tcs(:)) - min(tcs(:)));
if normFlg && vertScale < .4
    intendStep = .4;
    intendV = 0:intendStep:((nROIs-1)*intendStep);
else
    intendStep = .4 * (max(tcs(:)) - min(tcs(:)));
    intendV = 0:intendStep:((nROIs-1)*intendStep);
end
disp(['unit scale is ' num2str(intendStep)])
YTicKL = cell(1,nROIs);
for i = 1:nROIs
    plot(xVals,tcs(:,i)+intendV(i),'Linewidth',1.5,'Color',cm(i,:));
    hold on
    YTicKL{i} = num2str(i);
end

hold off
box off
YTicKs = intendV;

set(gca,'XLim',[min(xVals) max(xVals)],'XGrid','on','GridLineStyle','--',...
    'FontSize',12,'lineWidth',1.5,'FontWeight','Bold', ...
    'XAxisLocation','top','YTick',YTicKs,'YTickLabel',YTicKL,...
    'YLim',[-1*intendStep, intendV(end)+intendStep]);

ylabel(['dF/F  1 u. = ' num2str(intendStep)],'FontWeight','bold');

if isempty(fps)
    xlabel('Frame','FontWeight','bold');
else
    xlabel('Time(s)','FontWeight','bold');
end 

else
    ts = tcs;
end

end




    
