function fcMaps = imFCMap(data,ROIin,mask,normFlg)
% imFCMap get seeded funtional connectivity maps for given ROIs as seeds

% INPUT:
% data, xyt dF/F data
% ROI(optional), manually select if not defined
% mask(optioanl), use all data if not defined
% normFlg, if is 1, recenter the data before calculation

% OUTPUT:
% if no output assigned, plot figures
% fcMap.maps is a stack for each FC map
% fcMap.zmaps is maps after fisher transformation
% fcMap.ROI is ROIs that Maps are based
% fcMap.FOV FOV with seeds

% written by Ruix.Li in Nov, 2019
% modified by Ruix.Li in Feb, 2020
% modified by Ruix.Li in Jul, 2022

% DEPENDENCE
% imROI

if nargin < 2 || isempty(ROIin) % need to select ROIs
    ROIin = [];
end

if nargin < 3 || isempty(mask)
    maskFlg = 0;
else
    maskFlg = 1;
end

if nargin < 4
    normFlg = 0;
end

%% get ROI locations
data = double(data);
[d1,d2,T] = size(data);
FOV = rescale(data(:,:,1),0,0.7);

if isempty(ROIin)
    disp('select ROIs')
    [ROIin,~,~,FOV] = sfc.imROI(FOV,ROIin,[],32);
end
nPlots = length(ROIin);

%% recenter the data by regression the mean of all pixels if normFlg is 1

if normFlg
    if maskFlg
        Xt = sfc.imT(data,mask);
    else
        Xt = sfc.imT(data);
    end
    % regress out the global activity
    b = sum(mean(Xt,2).*Xt,1) ./ sum(mean(Xt,2).*mean(Xt,2),1);
    Xt = Xt - mean(Xt,2)*b;
    
    if maskFlg
        data = sfc.imT(Xt,mask);
    else
        data = sfc.imT(Xt);
    end
    clear Xt
end


%% prepare data X and Y
Y = zeros(T,nPlots);

for i = 1:nPlots
    Y(:,i) = mean(mean(data(ROIin{i}(1,:),ROIin{i}(2,:),:),2),1);
end

if maskFlg
    X = sfc.imT(data,mask);
    maskind = mask.maskind;
else
    X = sfc.imT(data);
end

tic; C = corr(X,Y); toc;

if maskFlg
    fcM = zeros(d1*d2,nPlots);
    fcMz = zeros(d1*d2,nPlots);
    
    for i = 1:nPlots
        fcM(maskind,i) = C(:,i);
        fcMz(maskind,i) = atanh(C(:,i));
    end
    
else
    fcM = C;
    fcMz = atanh(C);
end

fcM = reshape(fcM, [d1,d2,nPlots]);
fcMz = reshape(fcMz, [d1,d2,nPlots]);

fcMap.map = fcM;
fcMap.zmap = fcMz;
fcMap.ROI = ROIin;
fcMap.FOV = FOV;

%% plot results
if nargout == 0
    % direct plot the results for confirm
    disp('plotting results')
    ims = fcMap.map;
    for i=1:nPlots
        ims(fcMap.ROI{i}(1,:),fcMap.ROI{i}(2,:),i) = 1;
    end
    ops.clim = [0,1];
    plt.montage(ims,[],ops)
else
    fcMaps = fcMap;
end

end
