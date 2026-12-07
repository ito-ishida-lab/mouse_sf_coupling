%% Figure 1 source data (L2): data/final/fig1
% Pipeline rule fig1; paths from sfc.paths (configs/paths.json). It rebuilds
% the data drawn in Figure 1 and the numbers the text cites with it, and writes
% each file with a provenance sidecar <file>.json (sfc.write_manifest).
% make_fig_1.m draws the figure from these files only.
%
%
% Files:
%   fig1a_model_pd.mat    Knox-model projection density of two AMBCA injections:
%                         volumes (3D render) and topview maps
%   fig1c_traces.csv      raw and corrected dF/F at the example ROI
%   fig1c_roi.csv         the ROI pixels in the example session
%   fig1d_fc_maps.mat     seed FC maps, raw and corrected, mean of 28 sessions
%   fig1e_split_half.csv  split-half FC correlation of every split, raw and corrected
%   fig1_numbers.csv      the numbers the text cites with Figure 1, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs;
% L4 = source data):
%   data/ambca_knox/*.mat         the Knox et al. (2018) model (L4): nodes, weights,
%                                 source and target masks
%   data/ambca                              AMBCA experiments (L4, Allen Institute)
%   external/ccf_streamline/topview_100.mat topview streamlines (L4, ccf_streamlines)
%   data/sessions/IMC-20240624-DA/M08-T001.mat  one resting-state session (L4: df, db,
%                                 ROI; preprocessed outside this project)
%   data/interim/fcmaps_rs.mat, fcmap_rois.mat  make_example_fc_maps.m <- the 28
%                                 sessions of data/sessions/IMC-20240624-DA (L4),
%                                 data/raw/ccfd_sim2full.mat, topview_100.mat,
%                                 source_mask.mat
%   data/interim/fcmat.mat        make_fc.m; see export_connectivity.m
%   data/interim/scmat.mat        make_sc.m; see export_connectivity.m
% The split-half loop of calc_fc_split_half_corr.m and the averaging of the FC
% maps (formerly in make_fig_1.m) are done here.
%
% Panel b (set-up diagram and FOV images) is drawn by hand and has no data here.
% Panel d now uses the plain mean of the 28 sessions (it was a bootstrap mean
% without a fixed seed). Panel e keeps all 3,432 ordered splits of the 14 mice,
% so each split appears twice, as published. fcmat.mat is read twice (3.3 GB
% each); the split-half loop takes most of the run time.
% Panel e's raw split-half r come from the per-session raw stack; the published
% ones (0.95 +/- 0.02) came from a stale db. The "printed" column of
% fig1_numbers.csv
% holds the raw rows as the text prints them after the 2026-11-08 correction.

P = sfc.paths();
outDir = fileparts(P.fig1_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_1.m';
ambca = P.root.ambca;
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly

%% a: Knox-model projection density of two AMBCA injections
experiment = ["experiment_100141599";"experiment_100142655"];
load(P.knox_nodes,'nodes');
load(P.knox_weights,'weights');
smask = load(P.knox_source_mask);
tmask = load(P.knox_target_mask);
tpd = load(P.topview);
nExp = numel(experiment);
volume = zeros([tmask.shape nExp]);
topview = zeros(132,114,nExp);
r_real = zeros(nExp,1);
centroid = zeros(nExp,3);
inA = strings(0,1);
for jj = 1:nExp
    d = fullfile(ambca,experiment(jj));
    id = nrrd.read(fullfile(d,'injection_density_100.nrrd')); % real injection density
    idf = id(smask.ind);
    vpd = idf*weights*nodes; % model (virtual) projection density
    vpd3 = zeros(tmask.shape);
    vpd3(tmask.ind) = vpd;
    volume(:,:,:,jj) = vpd3;
    rpd = nrrd.read(fullfile(d,'projection_density_100.nrrd')); % real projection density
    rpd = rpd(tmask.ind);
    r_real(jj) = corr(vpd',rpd');
    map = 0.1*topview_project(vpd3,tpd,'mean'); % calibrate the scale
    map(52,45) = map(51,45);
    map(52,70) = map(51,70);
    topview(:,:,jj) = sfc.z2n(map);
    [i1,i2,i3] = ind2sub(size(id),find(id>0));
    w = double(id(id>0));
    centroid(jj,:) = [i1 i2 i3]'*w/sum(w);
    inA = [inA; fullfile(d,'injection_density_100.nrrd'); fullfile(d,'projection_density_100.nrrd')]; %#ok<AGROW>
end
brain = tmask.vol_bi;
clear nodes weights
fA = P.fig1_model_pd;
save(fA,'experiment','volume','brain','topview','r_real','centroid')
inA = [string({P.knox_nodes;P.knox_weights;P.knox_source_mask;P.knox_target_mask;P.topview}); inA];
sfc.write_manifest(fA,'producer',me,'inputs',inA, ...
    'is',"Fig. 1a: Knox-model projection density (PD) of AMBCA experiments 100141599 and 100142655", ...
    'legend',struct( ...
    'experiment',"AMBCA experiment of each slice", ...
    'volume',"model PD, target voxels of the 100-um CCF volume (132 x 80 x 114 x experiment), 0 elsewhere; drawn with sfc.ccfVol", ...
    'brain',"brain mask of the same volume (target_mask vol_bi), the outline of the 3D render", ...
    'topview',"0.1 x mean model PD along each topview streamline (132 x 114 x experiment), NaN outside the cortex; pixels (52,45) and (52,70) copy the pixel above; drawn as log10, colour range -5 to -1", ...
    'r_real',"Pearson r between model and real PD over the target voxels", ...
    'centroid',"injection-density-weighted centroid of the injection, CCF voxel indices (1-based, 100 um)"));

%% c: example time courses (M08-T001)
src = P.example_session;
S = load(src,'db','df','ROI');
ts_db = sfc.imPixTS(S.db,S.ROI);
ts_df = sfc.imPixTS(S.df,S.ROI);
frame = (1:numel(ts_db))';
traces = table(frame,(frame-1)/5,num17(ts_db),num17(ts_df),frame>=130 & frame<=430, ...
    'VariableNames',{'frame','time_s','raw_dff','corrected_dff','in_zoom'});
fC = P.fig1_traces;
writetable(traces,fC)
sfc.write_manifest(fC,'producer',me,'inputs',src, ...
    'is',"Fig. 1c: raw and corrected dF/F at the example ROI of session M08-T001 (5 Hz per channel)", ...
    'legend',struct('frame',"frame of the 5-Hz channel", 'time_s',"(frame-1)/5", ...
    'raw_dff',"dF/F of the 470-nm signal (db), mean over the ROI pixels", ...
    'corrected_dff',"dF/F after the 405-nm correction (df), mean over the ROI pixels", ...
    'in_zoom',"frames 130-430, the 1-min inset"));
roi = table(S.ROI{1}(1,:)',S.ROI{1}(2,:)','VariableNames',{'row','col'});
fR = P.fig1_roi;
writetable(roi,fR)
sfc.write_manifest(fR,'producer',me,'inputs',src, ...
    'is',"Fig. 1b-c: the ROI of session M08-T001", ...
    'legend',struct('row',"image row (256 x 256 frame)",'col',"image column; the ROI is every row x col pair"));
clear S

%% d: example seed FC maps, raw and corrected
fcmaps = P.fcmaps_rs;
rois = P.fcmap_rois;
F = load(fcmaps,'fcexp5_db','fcexp5_df','edgeMap');
R = load(rois,'pixel_location','expInds');
assert(R.expInds(5)==1735,'fcexp5 is not the seed of pixel 1735');
raw = mean(F.fcexp5_db,3,'omitnan');
corrected = mean(F.fcexp5_df,3,'omitnan');
edge = logical(F.edgeMap);
[seedRow,seedCol] = ind2sub(size(edge),R.pixel_location(1735));
seed = [seedRow seedCol];
n_sessions = size(F.fcexp5_df,3);
fD = P.fig1_fc_maps;
save(fD,'raw','corrected','edge','seed','n_sessions')
sfc.write_manifest(fD,'producer',me, ...
    'inputs',table(string({fcmaps;rois}),["scripts/process/make_example_fc_maps.m";"scripts/process/make_example_fc_maps.m"], ...
    'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 1d: seed FC maps from the raw and corrected signals, mean over 28 sessions (14 mice x 2)", ...
    'legend',struct('raw',"Pearson r of every pixel with the seed ROI (5 x 5 pixels), raw 470-nm signal, mean over sessions; 0 outside the cortex", ...
    'corrected',"the same for the corrected signal", ...
    'edge',"area borders, not drawn", ...
    'seed',"seed pixel [row col] of the 114 x 114 map (pixel_location(1735))", ...
    'n_sessions',"sessions averaged"));
clear F

%% e: split-half FC correlation (as calc_fc_split_half_corr.m)
fcmat = P.fcmat;
x = nchoosek(1:14,7);
ncomb = size(x,1);
d1 = false(ncomb,14);
for jj = 1:ncomb
    d1(jj,x(jj,:)) = true;
end
d2 = ~d1;
r = zeros(ncomb,2);
vars = ["fcMat_db","fcMat_df"];
for v = 1:2
    M = load(fcmat,vars(v));
    M = reshape(M.(vars(v)),2712,5420,2,14); % 2 sessions for 14 mice
    M = squeeze(mean(M,3));
    for jj = 1:ncomb
        c1 = mean(M(:,:,d1(jj,:)),3,'omitnan');
        c2 = mean(M(:,:,d2(jj,:)),3,'omitnan');
        r(jj,v) = corr(c1(:),c2(:));
    end
    clear M
end
scans = readtable(P.scan_table,'TextType','string');
mouse = unique(scans.subject_id,'stable');
assert(height(scans)==28 && numel(mouse)==14 && all(scans.subject_id==repelem(mouse,2)), ...
    'expected 28 sessions of 14 mice, two in a row per mouse');
half_a = strings(ncomb,1);
for jj = 1:ncomb
    half_a(jj) = strjoin(mouse(d1(jj,:))," ");
end
split = table((1:ncomb)',half_a,num17(r(:,1)),num17(r(:,2)), ...
    'VariableNames',{'split','half_a','r_raw','r_corrected'});
fE = P.fig1_split_half;
writetable(split,fE)
sfc.write_manifest(fE,'producer',me, ...
    'inputs',table(string({fcmat;P.scan_table}),["scripts/process/make_fc.m";""],'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 1e: split-half correlation of the FC matrix, every ordered split of the 14 mice into 7 + 7 (each split appears twice)", ...
    'legend',struct('split',"row of nchoosek(1:14,7)", ...
    'half_a',"mice in half A (half B is the rest); mouse order of the scan table, as in make_fc.m", ...
    'r_raw',"Pearson r between the mean FC matrices (2712 x 5420) of the two halves, raw 470-nm signal; each mouse is first averaged over its 2 sessions", ...
    'r_corrected',"the same for the corrected signal"));

%% numbers cited with Figure 1
scmat = P.scmat;
load(scmat,'scMat');
pd = scMat(:);
clear scMat
[p,~,st] = signrank(r(:,2),r(:,1),'method','approximate'); % the default for n > 15
where1 = "Results, Fig. 1a paragraph ('We first established...')";
where2 = "Results, Fig. 1b-e paragraph ('Resting-state FC was obtained...')";
numbers = [ ...
    "sc_pd_min","1a",where1,"1.2 x 10-23",num17(min(pd)),"data/interim/scmat.mat","smallest PD of the SC matrix (2712 x 5420)"; ...
    "sc_pd_p01","1a",where1,"1.3 x 10-9",num17(prctile(pd,1)),"data/interim/scmat.mat","1st percentile of the PD (prctile)"; ...
    "sc_pd_nonpositive","1a",where1,"There was no zero or negative PD values",num17(nnz(pd<=0)),"data/interim/scmat.mat","number of PD values <= 0"; ...
    "n_mice","1e",where2+"; legend 1e","n = 14 mice",num17(numel(mouse)),"data/final/fig1/fig1e_split_half.csv","mice in the split-half analysis"; ...
    "split_half_n","1e","Methods (FC construction); legend 1e","3,432 combinations",num17(ncomb),"data/final/fig1/fig1e_split_half.csv","nchoosek(14,7); each split appears twice"; ...
    "split_half_corrected_mean","1e",where2,"0.97",num17(mean(r(:,2))),"data/final/fig1/fig1e_split_half.csv","mean of r_corrected"; ...
    "split_half_corrected_sd","1e",where2,"0.01",num17(std(r(:,2))),"data/final/fig1/fig1e_split_half.csv","standard deviation of r_corrected"; ...
    "split_half_raw_mean","1e",where2,"0.84",num17(mean(r(:,1))),"data/final/fig1/fig1e_split_half.csv","mean of r_raw"; ...
    "split_half_raw_sd","1e",where2,"0.04",num17(std(r(:,1))),"data/final/fig1/fig1e_split_half.csv","standard deviation of r_raw"; ...
    "split_half_signrank_p","1e",where2+"; legend 1e","p < 0.001",num17(p),"data/final/fig1/fig1e_split_half.csv","Wilcoxon signed-rank test, r_corrected vs r_raw over the 3,432 splits; 0 means below double precision"; ...
    "split_half_signrank_z","1e","not cited","",num17(st.zval),"data/final/fig1/fig1e_split_half.csv","z statistic of the signed-rank test"; ...
    "model_r_100141599","1a","not cited (comment in the old make_fig_1.m: 0.9315)","",num17(r_real(1)),"data/final/fig1/fig1a_model_pd.mat","Pearson r of model and real PD, experiment 100141599"; ...
    "model_r_100142655","1a","not cited (comment in the old make_fig_1.m: 0.9965)","",num17(r_real(2)),"data/final/fig1/fig1a_model_pd.mat","Pearson r of model and real PD, experiment 100142655"];
numbers = array2table(numbers,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.fig1_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me, ...
    'inputs',table(string({scmat;fE;fA}),["scripts/process/make_sc.m";me;me],'VariableNames',{'path','made_by'}), ...
    'is',"Numbers cited with Figure 1, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed; for the raw-signal rows, as the text prints them after the 2026-11-08 correction", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(:,{'id','printed','value'}))
