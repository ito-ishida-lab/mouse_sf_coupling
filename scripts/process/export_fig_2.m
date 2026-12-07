%% Figure 2 source data (L2): data/final/fig2
% Pipeline rule fig2, after rule shared; paths from sfc.paths
% (configs/paths.json). It rebuilds the data drawn in Figure 2 and the numbers
% the text cites with it, each file with a provenance sidecar <file>.json
% (sfc.write_manifest). Panel b draws the matrices in data/final/shared
% directly. make_fig_2.m draws from these files.
%
%
% Files:
%   fig2a_example_maps.mat    five example SC and FC maps and their seeds
%   fig2c_scatter_edges.csv   the 5,000 connections plotted in c, raw and corrected FC
%   fig2d_split_half_r2.csv   split-half R2, version fill, raw and corrected (Fig. 2d since 2026-11-19)
%   fig2d_loso_r2.csv         held-out R2 of each mouse, z-scored (Fig. 2d until 2026-11-19; kept)
%   fig2e_distance_profiles.csv  SC and FC by distance and target hemisphere
%   fig2f_points.csv          the 5,000 connections per hemisphere plotted in f
%   fig2f_models.csv          the distance-adjusted model of each hemisphere
%   fig2_numbers.csv          the numbers the text cites with Figure 2, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs;
% L4 = source data):
%   data/final/shared/*           export_connectivity.m <- scmat.mat, fcmat.mat,
%                                 cortex_index.mat; see its lineage
%   data/interim/scmaps.mat       make_projection_density_maps.m <- the Knox et al.
%                                 (2018) model and topview_100.mat (L4)
%   data/interim/fcmaps_rs.mat, fcmap_rois.mat  make_example_fc_maps.m <- the 28
%                                 sessions of data/sessions/IMC-20240624-DA (L4),
%                                 data/raw/ccfd_sim2full.mat, topview_100.mat,
%                                 source_mask.mat
%   data/interim/sc_fc_cv_forward.mat  cal_sc_fc_cv_forward.m <- scmat.mat,
%                                 fcmat.mat (fcMat_df, fcMat_db),
%                                 configs/local_coupling_subjects.csv,
%                                 configs/split_half_partitions.csv
%   data/interim/sc_fc_eud_hemisphere_summary.mat  cal_fc_sc_along_distance.m <-
%                                 scmat.mat, fcmat.mat (fcMat_df), cortex_index.mat
% Panel f's fits and R2 are computed here.
%
% Panel a's FC maps are the plain mean of the 28 sessions (they were bootstrap
% means without a fixed seed), and their seeds are in the 114-row frame of the
% FC maps (the old script drew them in the 132-row frame of the SC maps, three
% rows too low). Panel d is the signed held-out R2 after z-scoring each mouse's
% FC map (cal_sc_fc_cv_forward.m; user decision 2026-11-08; the published panel
% was the absolute value without normalization). The raw-signal data of panels
% c and d come from the per-session raw stack (the published ones came from a
% stale db). Panel e and the
% SC x hemisphere test come from cal_fc_sc_along_distance.m.
% Panel f's R2 is adjusted for its two predictors, 1 - (1 - R2)(n - 1)/(n - 3), as
% the revised Methods state for every reported R2 (since 2026-11-12; it was the
% ordinary 1 - SSE/SST, which differs by about 1e-7 over 7.35 million connections).
% The "printed" column of fig2_numbers.csv holds the values as the text prints
% them after the 2026-11-08 correction (an earlier draft printed the old
% raw-signal and panel d values).

P = sfc.paths();
outDir = fileparts(P.fig2_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_2.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
fS = P.shared_sc;
fF = P.shared_fc;
fA = P.shared_areas;
SC = load(fS,'sc');
FC = load(fF,'fc_corrected','fc_raw');
A = load(fA,'ipind','cpind');
logsc = log10(SC.sc);
clear SC

%% a: example SC and FC maps
seeds = [1139 2792 1927 486 1735];
scmaps = P.scmaps;
fcmaps = P.fcmaps_rs;
rois = P.fcmap_rois;
M = load(scmaps,'scmap_edge','pixel_x','pixel_y');
n_sc_maps = size(M.scmap_edge,3);
sc_maps = M.scmap_edge(:,:,seeds);
seed_sc = [M.pixel_x(seeds) M.pixel_y(seeds)];
clear M
F = load(fcmaps,'fcexp1_df','fcexp2_df','fcexp3_df','fcexp4_df','fcexp5_df','edgeMap');
R = load(rois,'pixel_location','expInds');
assert(isequal(R.expInds,seeds),'fcexp1-5 are not the seeds of panel a');
fc_maps = zeros(114,114,numel(seeds));
for k = 1:numel(seeds)
    fc_maps(:,:,k) = mean(F.(sprintf('fcexp%d_df',k)),3,'omitnan');
end
edge = logical(F.edgeMap);
[r,c] = ind2sub(size(edge),R.pixel_location(seeds));
seed_fc = [c(:) r(:)];
assert(isequal(seed_fc(:,1),seed_sc(:,1)) && all(seed_sc(:,2)-seed_fc(:,2)==3), ...
    'the SC and FC frames are not three rows apart');
n_sessions = size(F.fcexp1_df,3);
clear F
fa = P.fig2_example_maps;
save(fa,'seeds','sc_maps','seed_sc','fc_maps','seed_fc','edge','n_sessions')
sfc.write_manifest(fa,'producer',me, ...
    'inputs',table(string({scmaps;fcmaps;rois}),["scripts/process/make_projection_density_maps.m";"scripts/process/make_example_fc_maps.m";"scripts/process/make_example_fc_maps.m"], ...
    'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 2a: SC and FC maps of five seeds (MOs, SSp-bfd, SSp-ll, VISp, RSP)", ...
    'legend',struct('seeds',"seed index among the 3,518 topview source pixels", ...
    'sc_maps',"PD from each seed (132 x 114 topview, area borders NaN); drawn as log10, colour range -5 to -1", ...
    'seed_sc',"seed [x y] in the 132-row frame of sc_maps", ...
    'fc_maps',"Pearson r of every pixel with the seed ROI (5 x 5 pixels), corrected signal, mean over sessions (114 x 114, rows 4-117 of the topview); 0 outside the cortex", ...
    'seed_fc',"seed [x y] in the 114-row frame of fc_maps", ...
    'edge',"area borders of fc_maps, not drawn",'n_sessions',"sessions averaged"));

%% c: global SC-FC correspondence
rng(1234)
idx = randperm(numel(FC.fc_corrected),5000)';
[src,tgt] = ind2sub(size(logsc),idx);
scatter_edges = table(idx,src,tgt,num17(logsc(idx)),num17(FC.fc_raw(idx)),num17(FC.fc_corrected(idx)), ...
    'VariableNames',{'edge','source','target','log10_sc','fc_raw','fc_corrected'});
fc = P.fig2_scatter;
writetable(scatter_edges,fc)
sfc.write_manifest(fc,'producer',me,'inputs',string({fS;fF}), ...
    'is',"Fig. 2c: the 5,000 connections plotted (randperm after rng(1234))", ...
    'legend',struct('edge',"linear index into the 2,712 x 5,420 matrices",'source',"row",'target',"column", ...
    'log10_sc',"log10 PD",'fc_raw',"group-mean FC, raw signal",'fc_corrected',"group-mean FC, corrected signal"));
spearman = [corr(FC.fc_raw(:),logsc(:),'type','Spearman'); corr(FC.fc_corrected(:),logsc(:),'type','Spearman')];
mdl = fitlm(logsc(:),FC.fc_raw(:));
r2_global = mdl.Rsquared.Adjusted;
mdl = fitlm(logsc(:),FC.fc_corrected(:));
r2_global(2,1) = mdl.Rsquared.Adjusted;
clear mdl

%% d: split-half R2, version fill (cal_sc_fc_cv_forward.m; user, 2026-11-19)
% Fig. 2d since 2026-11-19: the 20 partitions of configs/split_half_partitions.csv
% (as Fig. 3c-e), each half's mean FC predicting the other's, with each mouse's FC
% the mean of its two scans, missing FC set to 0 and no z-score. Until then the
% panel showed the z-scored leave-one-mouse-out R2, still written below.
cvPath = P.cv_forward;
L = load(cvPath,'loso','splits_fill');
loso = L.loso; halves = L.splits_fill;
assert(height(halves)==40 && isequal(halves.partition,repmat((1:20)',2,1)),'expected 20 partitions, both directions');
fh = P.fig2_split_half;
writetable(table(halves.partition,halves.fitted_half,num17(halves.r2_raw),num17(halves.r2_corrected), ...
    'VariableNames',{'partition','fitted_half','r2_raw','r2_corrected'}),fh)
sfc.write_manifest(fh,'producer',me, ...
    'inputs',table(string(cvPath),"scripts/process/cal_sc_fc_cv_forward.m",'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 2d: split-half R2 of FC = a + b*log10(SC), fitted on one half's mean FC (7 mice) and scored on the other half's (20 partitions of configs/split_half_partitions.csv, both directions); each mouse's FC the mean of its two scans, missing FC set to 0, no z-score", ...
    'legend',struct('partition',"partition (row of configs/split_half_partitions.csv)",'fitted_half',"the half fitted (A or B); the other is scored", ...
    'r2_raw',"1 - SSE/SST (signed) on the scored half's mean FC, raw signal",'r2_corrected',"the same for the corrected signal"));
perPartition = (halves.r2_raw(1:20) + halves.r2_raw(21:40))/2;
perPartitionC = (halves.r2_corrected(1:20) + halves.r2_corrected(21:40))/2;
[~,p_split] = ttest(perPartition,perPartitionC);
nHigher = nnz(halves.r2_corrected > halves.r2_raw);
fd = P.fig2_loso;
writetable(table(loso.held_out,num17(loso.r2_raw),num17(loso.r2_corrected),'VariableNames',{'mouse','r2_raw','r2_corrected'}),fd)
sfc.write_manifest(fd,'producer',me, ...
    'inputs',table(string(cvPath),"scripts/process/cal_sc_fc_cv_forward.m",'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 2d until 2026-11-19 (kept for the notebooks): leave-one-mouse-out R2 of FC = a + b*log10(SC), trained on the mean FC of 13 mice; each mouse's FC map z-scored over its finite connections", ...
    'legend',struct('mouse',"held-out mouse", ...
    'r2_raw',"1 - SSE/SST (signed) on the held-out mouse's z-scored FC, raw signal", ...
    'r2_corrected',"the same for the corrected signal"));
[~,p_loso] = ttest(loso.r2_raw,loso.r2_corrected);

%% e: SC and FC along distance, and the SC x hemisphere test (cal_fc_sc_along_distance.m)
distPath = P.eud_summary;
D = load(distPath,'summary');
D = D.summary;
rows = cell(2,1);
for h = 1:2
    pr = D.profile{h};
    n = numel(pr.distance_mm);
    rows{h} = table(repmat(string(D.hemisphere{h}),n,1),num17(pr.distance_mm),pr.count,num17(pr.mean_sc),num17(pr.sem_sc), ...
        num17(pr.mean_fc),num17(pr.sem_fc),'VariableNames',{'hemisphere','distance_mm','n_edges','mean_log10_sc','sem_log10_sc','mean_fc','sem_fc'});
end
fe = P.fig2_profiles;
writetable(vertcat(rows{:}),fe)
sfc.write_manifest(fe,'producer',me, ...
    'inputs',table(string(distPath),"scripts/process/cal_fc_sc_along_distance.m",'VariableNames',{'path','made_by'}), ...
    'is',"Fig. 2e: log10(SC) and corrected FC by Euclidean distance (0.5-mm bins) and target hemisphere", ...
    'legend',struct('hemisphere',"target hemisphere",'distance_mm',"bin centre", ...
    'n_edges',"connections in the bin (bins with < 0.2% of the hemisphere's connections are dropped)", ...
    'mean_log10_sc',"mean log10 PD",'sem_log10_sc',"its standard error; the panel shades +/- SD = sem x sqrt(n_edges)", ...
    'mean_fc',"mean FC",'sem_fc',"its standard error"));
interaction = D.linear_model.sc_slope_difference_contralateral_minus_ipsilateral;
p_perm = D.linear_model.permutation_p_sc_by_hemisphere;
n_perm = D.linear_model.permutation_count;

%% f: distance-adjusted model of each target hemisphere
EUD = 0.1*sfc.get_euclidean_distance(A.ipind,[A.ipind;A.cpind],[114,114]); % mm
nIP = numel(A.ipind);
targetColumns = {1:nIP, nIP+(1:numel(A.cpind))};
hemisphere = ["Ipsilateral";"Contralateral"];
rng(20260904,'twister')
points = cell(2,1);
models = table(hemisphere,zeros(2,1),zeros(2,3),zeros(2,1),zeros(2,1), ...
    'VariableNames',{'hemisphere','n_edges','beta','median_eud_mm','r2'});
for h = 1:2
    x = logsc(:,targetColumns{h});
    y = FC.fc_corrected(:,targetColumns{h});
    d = EUD(:,targetColumns{h});
    valid = isfinite(x) & isfinite(y) & isfinite(d);
    X = [ones(nnz(valid),1), x(valid), d(valid)];
    beta = X \ y(valid); % FC = beta(1) + beta(2)*log10(SC) + beta(3)*EUD
    res = y(valid) - X*beta;
    models.n_edges(h) = nnz(valid);
    models.beta(h,:) = beta';
    models.median_eud_mm(h) = median(d(valid));
    n = nnz(valid); k = 2;   % predictors: log10(SC) and distance
    models.r2(h) = 1 - (sum(res.^2)/(n-k-1))/(sum((y(valid)-mean(y(valid))).^2)/(n-1));   % adjusted R2
    sample = find(valid);
    sample = sample(randperm(numel(sample),min(5000,numel(sample))));
    [src,tgt] = ind2sub(size(x),sample);
    points{h} = table(repmat(hemisphere(h),numel(sample),1),src,targetColumns{h}(tgt)',num17(x(sample)),num17(y(sample)),num17(d(sample)), ...
        'VariableNames',{'hemisphere','source','target','log10_sc','fc_corrected','eud_mm'});
end
clear X res x y d valid
ff = P.fig2_points;
writetable(vertcat(points{:}),ff)
sfc.write_manifest(ff,'producer',me,'inputs',string({fS;fF;fA}), ...
    'is',"Fig. 2f: the 5,000 connections per target hemisphere plotted (randperm after rng(20260904,'twister'))", ...
    'legend',struct('hemisphere',"target hemisphere",'source',"row of the matrices",'target',"column of the matrices", ...
    'log10_sc',"log10 PD",'fc_corrected',"group-mean FC, corrected signal",'eud_mm',"Euclidean distance between the pixels"));
modelsOut = table(models.hemisphere,models.n_edges,num17(models.beta(:,1)),num17(models.beta(:,2)),num17(models.beta(:,3)), ...
    num17(models.median_eud_mm),num17(models.r2),'VariableNames',{'hemisphere','n_edges','intercept','slope_log10_sc','slope_eud_mm','median_eud_mm','r2'});
fm = P.fig2_models;
writetable(modelsOut,fm)
sfc.write_manifest(fm,'producer',me,'inputs',string({fS;fF;fA}), ...
    'is',"Fig. 2f: FC = intercept + slope_log10_sc*log10(SC) + slope_eud_mm*EUD, least squares over all finite connections of each target hemisphere", ...
    'legend',struct('hemisphere',"target hemisphere",'n_edges',"connections fitted",'intercept',"",'slope_log10_sc',"FC per log10 PD", ...
    'slope_eud_mm',"FC per mm",'median_eud_mm',"median distance; the panel draws the fit at this distance", ...
    'r2',"adjusted R2 of the fit, 1 - (SSE/(n - 3))/(SST/(n - 1)) with n = n_edges (two predictors)"));

%% numbers cited with Figure 2
res2 = "Results, Fig. 2a-d paragraph ('We next examined...')";
res3 = "Results, Fig. 2e-f paragraph ('Despite weakened SC...')";
fN = P.fig2_numbers;
numbers = [ ...
    "n_sc_maps","Methods","Methods (SC reconstruction)","3,518 SC maps",num17(n_sc_maps),"data/interim/scmaps.mat","topview source pixels with an SC map"; ...
    "n_sources","2b","Methods (SC reconstruction)","2,712 maps",num17(nIP),"data/final/shared/cortex_areas.mat","source pixels off the area borders (matrix rows)"; ...
    "n_pixels","2b","Methods (FC construction)","5,420 pixels",num17(nIP+numel(A.cpind)),"data/final/shared/cortex_areas.mat","target pixels in both hemispheres (matrix columns)"; ...
    "spearman_raw","2c",res2+"; panel c","Spearman r = 0.53",num17(spearman(1)),"data/final/shared","Spearman r of FC (raw) and log10(SC) over all connections"; ...
    "spearman_corrected","2c",res2+"; panel c; Discussion","Spearman r = 0.72",num17(spearman(2)),"data/final/shared","Spearman r of FC (corrected) and log10(SC)"; ...
    "r2_raw","2c",res2+"; panel c; Discussion","R2 = 0.20",num17(r2_global(1)),"data/final/shared","adjusted R2 of fitlm(log10(SC), FC raw)"; ...
    "r2_corrected","2c",res2+"; panel c; Discussion","R2 = 0.49",num17(r2_global(2)),"data/final/shared","adjusted R2 of fitlm(log10(SC), FC corrected)"; ...
    "split_half_raw_mean","2d",res2,"-0.03",num17(mean(halves.r2_raw)),"data/final/fig2/fig2d_split_half_r2.csv","mean of r2_raw over the 40 directed scores (Fig. 2d since 2026-11-19)"; ...
    "split_half_raw_sd","2d",res2,"0.24",num17(std(halves.r2_raw)),"data/final/fig2/fig2d_split_half_r2.csv","standard deviation of r2_raw, 40 scores"; ...
    "split_half_corrected_mean","2d",res2,"0.46",num17(mean(halves.r2_corrected)),"data/final/fig2/fig2d_split_half_r2.csv","mean of r2_corrected, 40 scores"; ...
    "split_half_corrected_sd","2d",res2,"0.02",num17(std(halves.r2_corrected)),"data/final/fig2/fig2d_split_half_r2.csv","standard deviation of r2_corrected, 40 scores"; ...
    "split_half_corrected_higher","2d","not cited (yet)","",num17(nHigher),"data/final/fig2/fig2d_split_half_r2.csv","directed scores (of 40) in which corrected exceeds raw"; ...
    "split_half_ttest_p","2d",res2+"; legend 2d","p < 0.001",num17(p_split),"data/final/fig2/fig2d_split_half_r2.csv","paired t-test, raw vs corrected, over the 20 partitions (the two directions averaged); the partitions share mice, so not independent (kept as the paper's test, user 2026-11-19)"; ...
    "loso_raw_mean","2d","not cited since 2026-11-19 (Fig. 2d shows split-half)","",num17(mean(loso.r2_raw)),"data/final/fig2/fig2d_loso_r2.csv","mean of r2_raw (printed 0.10 until 2026-11-19)"; ...
    "loso_raw_sd","2d","not cited since 2026-11-19","",num17(std(loso.r2_raw)),"data/final/fig2/fig2d_loso_r2.csv","standard deviation of r2_raw (printed 0.06)"; ...
    "loso_corrected_mean","2d","not cited since 2026-11-19","",num17(mean(loso.r2_corrected)),"data/final/fig2/fig2d_loso_r2.csv","mean of r2_corrected (printed 0.41)"; ...
    "loso_corrected_sd","2d","not cited since 2026-11-19","",num17(std(loso.r2_corrected)),"data/final/fig2/fig2d_loso_r2.csv","standard deviation of r2_corrected (printed 0.06)"; ...
    "loso_ttest_p","2d","not cited since 2026-11-19","",num17(p_loso),"data/final/fig2/fig2d_loso_r2.csv","paired t-test, raw vs corrected, 14 mice (printed p < 0.001)"; ...
    "r2_ipsilateral","2f",res3+"; panel f; Discussion","R2 = 0.65",num17(models.r2(1)),"data/final/fig2/fig2f_models.csv","adjusted R2 (two predictors), ipsilateral targets"; ...
    "r2_contralateral","2f",res3+"; panel f","R2 = 0.52",num17(models.r2(2)),"data/final/fig2/fig2f_models.csv","adjusted R2 (two predictors), contralateral targets"; ...
    "sc_by_hemisphere","2f",res3,"-0.03",num17(interaction),"data/interim/sc_fc_eud_hemisphere_summary.mat","contralateral minus ipsilateral slope on log10(SC), distance-adjusted"; ...
    "sc_by_hemisphere_p","2f",res3,"p < 0.001",num17(p_perm),"data/interim/sc_fc_eud_hemisphere_summary.mat","two-sided permutation p, target hemisphere labels shuffled (seed 20260904); 1/1001 is the smallest attainable"; ...
    "sc_by_hemisphere_n_perm","2f",res3,"1,000 hemisphere-label permutation",num17(n_perm),"data/interim/sc_fc_eud_hemisphere_summary.mat","permutations"];
numbers = array2table(numbers,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me, ...
    'inputs',table(string({fS;fF;fA;scmaps;fh;fd;fm;distPath}), ...
    ["scripts/process/export_connectivity.m";"scripts/process/export_connectivity.m";"scripts/process/export_connectivity.m"; ...
     "scripts/process/make_projection_density_maps.m";me;me;me;"scripts/process/cal_fc_sc_along_distance.m"],'VariableNames',{'path','made_by'}), ...
    'is',"Numbers cited with Figure 2, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed; for the raw-signal and panel d rows, as the text prints them after the 2026-11-08 correction", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(:,{'id','printed','value'}))
