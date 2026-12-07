function dataOUT = rescale(dataIN, range)
% non-linear rescale images to range

% INPUT
% dataIN, input data, rescale will ingnore the structure
% range, [min, max] indicate range after rescale, deflut [0,1]

% OUTPUT
% dataOUT, data after rescale

% wirtten by Ruix.Li at Apr,2019
% modified in Nov, 2019, upgrade the function
% modified in Feb, 2020, add the zscore function
% modified in Jun, 2020, fix NaN bug
% modified in Jul, 2021, add non-linear rescale
% modified in Oct, 2023, delete unused functions

% compared with the build-in RESCALE, this function is more robust to outliers

if nargin < 2
    range = [0,1]; % default range is [0,1]
end

dType = class(dataIN);
dataIN = double(dataIN);
nel = min(1e12,numel(dataIN));
inMin=quantile(dataIN(1:nel),0.01);
inMax=quantile(dataIN(1:nel),0.99);

if inMin == inMax
    dataOUT = zeros(size(dataIN));
else
    scaleFactor = (range(2)-range(1)) / (inMax-inMin);
    dataOUT=(dataIN - inMin).* scaleFactor + range(1);
end

dataOUT(dataOUT > range(2)) = range(2);
dataOUT(dataOUT < range(1)) = range(1);
dataOUT = cast(dataOUT,dType);
end
