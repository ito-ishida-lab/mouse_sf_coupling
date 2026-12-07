%% Seed FC maps of the resting-state sessions (pipeline rule fcmaps_rs)
% Paths from sfc.paths (configs/paths.json). Five seeds (source pixels 1139,
% 2792, 1927, 486, 1735: MOs, SSp-bfd, SSp-ll, VISp, RSP), each a 5 x 5-pixel
% ROI; for every session of the scan table the dF/F is aligned as in make_fc.m
% and correlated with the mean of each ROI (sfc.imFCMap). Writes:
%   fcmap_rois.mat  source_flatmap, roi, expInds, pixel_location
%   fcmaps_rs.mat   edgeMap, roi, mask, and fcexpK_db, fcexpK_dbf, fcexpK_df
%                   (seed K = 1-5; 114 x 114 x 28 sessions; raw, raw band-passed
%                   0.02-2 Hz, corrected)
% The forced-running, Cux2 and Rbp4 parts moved to make_example_fc_maps_other.m.

P = sfc.paths();
%% calculate example FC maps
tpd = load(P.topview);
smask = load(P.knox_source_mask);
edgeMap = tpd.edgeMap;
edgeMap(isnan(edgeMap)) = 0;
edgeMap = edgeMap(4:117,:);

lookupView = tpd.lookupView;
lookupView = rot90(lookupView,-1);
lookupView = lookupView(4:117,:);
lookupView = lookupView > 1;
lookupView(49,70) = 1;
lookupView(49,45) = 1;
mask = sfc.imMask(lookupView,1);

source_flatmap = double(rot90(tpd.lookupView,-1))+1;
source_mask = topview_project(smask.vol_bi,tpd)>0;
source_flatmap = source_mask.*source_flatmap;
% souce_ind contain pixels on the cortex top view projection
source_ind = source_flatmap(source_flatmap~=0);
source_flatmap = source_flatmap(4:117,:);
pixel_location = zeros(length(source_ind),1);

for jj = 1:length(source_ind)
    idx = source_ind(jj);
    pixel_location(jj) = find(source_flatmap==idx);
end

% 1139 2792 1927 486 1735
expInds = [1139,2792,1927,486,1735];
roi = cell(numel(expInds),1);
for k = 1:numel(expInds)
    [roiy,roix] = ind2sub(size(source_flatmap),pixel_location(expInds(k)));
    roi{k}(1,:) = roiy-2:roiy+2;
    roi{k}(2,:) = roix-2:roix+2;
end

save(P.fcmap_rois,'source_flatmap','roi','expInds','pixel_location')

%% resting-state FC maps
load(P.ccfd,'CCFdX')
scans = readtable(P.scan_table,'TextType','string');
[~,name,ext] = fileparts(scans.source_path);
dataList = cellstr(fullfile(P.root.sessions,name + ext));
nd = numel(dataList);

fc = struct();
for k = 1:numel(expInds)
    for sig = ["db","dbf","df"]
        fc.(sprintf('fcexp%d_%s',k,sig)) = zeros(114,114,nd); % raw, filtered raw, corrected
    end
end

t0 = tic;
for jj = 1:nd
    load(dataList{jj},'df','db','CCFd')
    dfc = brainreg.alignToCCF(df,CCFd);
    dbc = brainreg.alignToCCF(db,CCFd);
    dfc = imresize(dfc,[114,114],'bilinear');
    dbc = imresize(dbc,[114,114],'bilinear');
    dfc = brainreg.alignToCCF(dfc,CCFdX);
    dbc = brainreg.alignToCCF(dbc,CCFdX);

    dbc(isnan(dbc)) = 0;
    dbc(isinf(dbc)) = 0;
    dfc(isnan(dfc)) = 0;
    dfc(isinf(dfc)) = 0;

    dbf = sfc.bpFilter(dbc,[0.02,2],5);
    stacks = struct('db',dbc,'dbf',dbf,'df',dfc);
    for sig = ["db","dbf","df"]
        fcmap = sfc.imFCMap(stacks.(sig),roi,mask,0);
        for k = 1:numel(expInds)
            fc.(sprintf('fcexp%d_%s',k,sig))(:,:,jj) = fcmap.map(:,:,k);
        end
    end

    sfc.loopdisp(dataList,jj,t0)
end

fc.edgeMap = edgeMap;
fc.roi = roi;
fc.mask = mask;
save(P.fcmaps_rs,'-struct','fc')
