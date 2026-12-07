%% Seed FC maps of the Cux2 and Rbp4 sessions (pipeline rule fcmaps_layers)
% Paths from sfc.paths (configs/paths.json). The five seeds and ROIs of
% fcmap_rois.mat (rule fcmaps_rs), for every session of the layer scan table
% (configs/layer_scans.csv, as make_fc_layers.m): the dF/F is aligned as in
% make_fc.m and correlated with the mean of each ROI (sfc.imFCMap). Writes:
%   fcmaps_cux.mat, fcmaps_rbp.mat  edgeMap, roi, mask, and fcexpK_db,
%                   fcexpK_dbf, fcexpK_df (seed K = 1-5; 114 x 114 x sessions;
%                   raw, raw band-passed 0.02-2 Hz, corrected)
% Moved on 2026-11-08 from make_example_fc_maps_other.m, which listed the
% session files by name; the sessions now come from the
% scan table. Source of Fig. S2a (export_sfig_2.m).

P = sfc.paths();
%% the mask and edges of make_example_fc_maps.m, and its ROIs
tpd = load(P.topview);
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

R = load(P.fcmap_rois,'roi','expInds');
roi = R.roi;

%% FC maps of each line
load(P.ccfd,'CCFdX')
scans = readtable(P.layer_scan_table,'TextType','string');
lines = struct('line',{"Cux2","Rbp4"},'file',{P.fcmaps_cux,P.fcmaps_rbp});
for L = 1:numel(lines)
    rows = scans(scans.line==lines(L).line,:);
    [~,name,ext] = fileparts(rows.source_path);
    dataList = cellstr(fullfile(P.root.layer_sessions,name + ext));
    nd = numel(dataList);

    fc = struct();
    for k = 1:numel(R.expInds)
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
            for k = 1:numel(R.expInds)
                fc.(sprintf('fcexp%d_%s',k,sig))(:,:,jj) = fcmap.map(:,:,k);
            end
        end

        sfc.loopdisp(dataList,jj,t0)
    end

    fc.edgeMap = edgeMap;
    fc.roi = roi;
    fc.mask = mask;
    fc.scans = rows.subject_id + "-" + rows.trial_id;
    save(lines(L).file,'-struct','fc')
end
