%% Cortical pixels and areas of the topview (pipeline rule cortex_index)
% Paths from sfc.paths (configs/paths.json). Reads the topview and the saved
% area colours and modules; writes cortex_index.mat in one save:
%   ipind, cpind      pixels of the right (source) and left hemisphere, ordered
%                     by area (linear index, 114 x 114, rot90 of the topview)
%   ipbar, cpbar      area (1-26) of each pixel
%   areaID, areaName  Allen ID and acronym of the 26 areas
%   areaMap, areaMapip, areaMapcp  area maps (both, right, left)
%   areacm            area colours (configs/area_colors.csv; first drawn by an
%                     unseeded randperm, saved 2026-11-07)
%   module            area modules (configs/area_modules.json)
%   edgeMap           area borders of the 114 x 114 topview (rows 4-117)
%   target_mask       mask struct of the 5,420 area pixels (sfc.imMask)

P = sfc.paths();
tpd = load(P.topview,'areaMap','edgeMap');

areaMap = rot90(tpd.areaMap(4:117,:));
areaMapip = areaMap;
areaMapip(58:end,:) = 0;
areaMapcp = areaMap;
areaMapcp(1:57,:) = 0;

areaID = [49,25,47,62,54,57,38,52,24,50,34,5,10,56,3,31,46,14,11,18,82,72,32,55,77,68];

areaName = {'MOs','MOp','SSp-bfd','SSp-un','SSp-tr','SSp-ll','SSp-ul','SSp-m','SSp-n', ...
    'SSs','AUDp','AUDd','AUDpo','TEa','RSPd','RSPagl','VISam','VISp','VISpm','VISpl','VISpor','VISli','VISl','VISal','VISrl','VISa'};

ipind = [];
cpind = [];
ipbar = [];
cpbar = [];

for jj = 1:26
    ipind = [ipind; find(areaMapip==areaID(jj))];
    cpind = [cpind; find(areaMapcp==areaID(jj))];
    ipbar = [ipbar; jj*ones(size(find(areaMapip==areaID(jj))))];
    cpbar = [cpbar; jj*ones(size(find(areaMapcp==areaID(jj))))];
end

%% saved decisions: area colours and modules
colors = readtable(P.area_colors,'TextType','string');
assert(isequal(colors.area',string(areaName)),'area_colors.csv does not list the 26 areas in order');
areacm = [colors.r colors.g colors.b];
module = jsondecode(fileread(P.area_modules));
for f = string(fieldnames(module))'
    module.(f) = reshape(cellstr(module.(f)),1,[]);
end

% the mask of the 5,420 area pixels (this reproduces the saved target_mask; the
% whole-cortex mask the script computed before was never saved)
bitmap = zeros(size(areaMap));
bitmap([ipind; cpind]) = 1;
target_mask = sfc.imMask(bitmap,1);

edgeMap = tpd.edgeMap;
edgeMap(isnan(edgeMap)) = 0;
edgeMap = logical(edgeMap(4:117,:));

save(P.cortex_index,'cpind','ipind','cpbar','ipbar','areaID','areaName', ...
    'areaMapip','areaMapcp','areaMap','areacm','module','edgeMap','target_mask')
