function [ROI2,ROI1,imH,FOV,idxMap] = imROI(image,ROIin,ROIsname,roisize,cm)
% select square ROIs for a imaging data
% or create a FOV+ROI image with given ROIs and name

% INPUT
% image[XY/XYT], a image or stacks (only use 1st frame)
% ROIin[cell], index of pre-defined ROI2 or ROI1 (optional)
% ROIsname[cell] must be the same length as ROIin (optional)
% roifraction [int], size of ROI square (optional, default as 16)
% cm[matrix],a Nx3 RGB color indeces, using LINES as default

% OUTPUT
% ROI2[Nx1 cell], 2d ROI coodinates, [row, col]
% ROI1[Nx1 cell], 1d ROI indx
% imH, image handle for FOV
% FOV with boxes indiating positions of ROI
% idxMap, a zero map with ROI's location and labeled as its index

% USAGE
% ROI[Nx1 cell], contains indeces of region of interest in FOV
% ROI2 has element as [y1,y2,...; x1,x2,...]
% indexing the ith ROI: XYT(ROI2{i}(1,:),ROI2{i}(2,:),:)
% ROI1 has element as [ind1,ind2,...]
% indexing the ith ROI: TP(:,ROI1{i})

% DEPENDENCE
% image processing toolbox


% wirtten by RuiX.Li in Dec, 2019
% -updated in Oct, 2020, fix bugs
% -updated in Jul, 2021, fix bugs
% -modified in May, 2023

%% check the inputs
if nargin < 2 || isempty(ROIin); ROIin = []; end

if nargin < 3 || isempty(ROIsname); ROIsname = []; end

if nargin < 4 || isempty(roisize); roisize = 16; end

dim = size(image);

if length(dim) > 4 || length(dim) < 2; error('Bad Input'); end

if length(dim) == 3; FOV = rescale(image(:,:,1),0,0.7); end

if length(dim) == 2; FOV = rescale(image,0,0.7); end

[d1,d2] = size(FOV);

if ~isempty(ROIin)
    selectFlg = 0;
    numROIs1 = length(ROIin); % numROIs1, the number of input ROIs
    if ~isempty(ROIsname)
        disp(['Get input of ' num2str(numROIs1) ' ROIs'])
        numROIs2 = length(ROIsname); % numROIs2, the number of input ROIs name
        disp(['Get input of ' num2str(numROIs2) ' ROI names to match with'])
        if numROIs1 ~= numROIs1
            error('Wrong match ROI with ROIsname')
        end
    end
    
    disp(['Using pre-defined ' num2str(numROIs1) ' ROIs'])
    
    % check the format of ROIs
    sv = size(ROIin{1});
    if sv(1) == 2
        ROI2 = ROIin;
        ROI1 = [];
    elseif sv(1) == 1
        ROI1 = ROIin;
        ROI2 = [];
    else
        disp('wrong input ROI')
        return
    end
    
else
    selectFlg = 1;
    ROI1 = [];
    ROI2 = [];
    disp('select regions of interest')
    if ~isempty(ROIsname)
        numROIs2 = length(ROIsname);
        disp(['Select ' num2str(numROIs2) ' ROIs to match names'])
        disp(ROIsname)
    end
end

imH = figure('Position',[50,200,400,400]);

%% select ROIs
if selectFlg
    roi_hs = round(roisize/2); % half of roisize; used to get ROI boxes
    figure(imH)
    imagesc(FOV,[0,1])
    axis off; axis tight; axis equal;
    colormap gray
    disp(['select the center of ' num2str(roisize)...
        ' X ' num2str(roisize)  ' pixel square ROI'])
    disp('left-click to select, right-click to end')
    [x,y,~] = impixel;  % select N pixels for R0I centers
    
    if exist('numROIs2','var')
        if length(x) ~= numROIs2
            warning('Wrong number selected')
        end
        nROIs = numROIs2;
    else
        nROIs = length(x);
    end
    
    % intervals to define boxes
    boxxs = zeros(2,nROIs);
    boxys = boxxs;
    ROI2 = cell(nROIs,1);
    for i = 1:nROIs
        boxxs(1,i) = min ( max(x(i)-roi_hs,1), d2 - roisize + 1);  % fix if on edge
        boxxs(2,i) = boxxs(1,i) + roisize -1;
        boxys(1,i) = min ( max(y(i)-roi_hs,1), d1 - roisize + 1);  % fix if on edge
        boxys(2,i) = boxys(1,i) + roisize -1;
        boxxs = floor(boxxs);
        boxys = floor(boxys);
        rangex= boxxs(1,i): boxxs(2,i);
        rangey= boxys(1,i): boxys(2,i);
        ROI2{i}=[rangey;rangex]; % [index of row, index of column]
    end
    
end

idxMap = zeros(d1,d2);

%% transfer ROI2 to ROI1
if isempty(ROI1)
    ROI1 = cell(length(ROI2),1);
    for pp = 1:length(ROI2)
        if ~isempty(ROI2{pp})
            idxMap(ROI2{pp}(1,:),ROI2{pp}(2,:)) = pp;
            ROI1{pp} = find(idxMap == pp)';
        else
            ROI1{pp} = [];
        end
    end
end

% transfer ROI1 to ROI2
if isempty(ROI2)
    ROI2 = cell(length(ROI1),1);
    for pp = 1:length(ROI1)
        idxMap(ROI1{pp}) = pp;
        [idy,idx] = find(idxMap == pp);
        ROI2{pp}(1,:) = unique(idy);
        ROI2{pp}(2,:) = unique(idx);
    end
end

for pp = 1:length(ROI2)
    width = 2; % set inner edges width of ROIs in FOV
    width = width - 1;
    if ~isempty(ROI2{pp})
        FOV(ROI2{pp}(1,:),ROI2{pp}(2,1:1+width)) = 1;
        FOV(ROI2{pp}(1,:),ROI2{pp}(2,end-width:end)) = 1;
        FOV(ROI2{pp}(1,1:1+width),ROI2{pp}(2,:)) = 1;
        FOV(ROI2{pp}(1,end-width:end),ROI2{pp}(2,:)) = 1;
    end
end

% show the results
figure(imH)
imagesc(FOV,[0,1])
colormap gray
axis equal; axis tight; axis off

if exist('cm','var')
    for i = 1:length(ROI2)
        if ~isempty(ROI2{i})
            if ~isempty(ROIsname) && length(ROI2) == numROIs2
                text(ROI2{i}(2,1),ROI2{i}(1,end)+2,ROIsname{i},'color',cm(i,:),'FontSize',12,'FontWeight','bold');
            else
                text(ROI2{i}(2,end),ROI2{i}(1,end)+5,num2str(i),'color',cm(i,:),'FontSize',12,'FontWeight','bold');
            end
        end
    end
else
    cm = plt.getcm(length(ROI2));
    for i = 1:length(ROI2)
        if ~isempty(ROI2{i})
            if ~isempty(ROIsname) && length(ROI2) == numROIs2 && ~isempty(ROI2{i})
                text(ROI2{i}(2,end)+2,ROI2{i}(1,1)+2,ROIsname{i},'color',cm(i,:),'FontSize',12,'FontWeight','bold');
            else
                text(ROI2{i}(2,end),ROI2{i}(1,end)+5,num2str(i),'color',cm(i,:),'FontSize',12,'FontWeight','bold');
            end
        end
    end
end

ROI2t = ROI2; clear ROI2;
if nargout > 0; ROI2 = ROI2t; end
end






