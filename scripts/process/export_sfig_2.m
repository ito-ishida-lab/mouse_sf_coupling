%% Figure S2 source data (L2): data/final/sfig2
% Pipeline rule sfig2; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S2 for the Cux2 (layer 2/3) and Rbp4 (layer 5) lines,
% each file with a provenance sidecar <file>.json (sfc.write_manifest).
% make_sfig_2.m draws from these files. The Camk2 row of panel a is Fig. 2a.
%
%
% Files:
%   sfig2a_example_maps.mat   FC maps of the five Fig. 2a seeds, each line
%   sfig2b_fc_matrices.mat    group FC matrix of each line
%   sfig2c_scatter_edges.csv  the 5,000 connections plotted in c
%   sfig2_numbers.csv         the statistics printed on panel c, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/fcmaps_cux.mat, fcmaps_rbp.mat   make_example_fc_maps_layers.m
%       (rule fcmaps_layers) <- the layer sessions (configs/layer_scans.csv),
%       fcmap_rois.mat, ccfd_sim2full.mat, topview_100.mat
%   data/interim/fcmap_rois.mat   make_example_fc_maps.m (rule fcmaps_rs)
%   data/interim/fcmat_cux.mat, fcmat_rbp.mat   make_fc_layers.m (rule
%       fcmat_layers) <- the layer sessions, cortex_index.mat, ccfd_sim2full.mat
%   data/final/shared/sc_matrix.mat   export_connectivity.m <- scmat.mat
% As for Fig. 2a, panel a's maps are the plain mean over sessions (the old
% script drew bootstrap means without a fixed seed) and the seeds are in the
% 114-row frame of the FC maps. Panel c plots the connections of Fig. 2c
% (randperm after rng(1234)); the old script drew a new unseeded sample.

P = sfc.paths();
outDir = fileparts(P.sfig2_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_2.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input

%% a: example FC maps of the two lines
R = load(P.fcmap_rois,'pixel_location','expInds');
seeds = R.expInds(:)';
[r,c] = ind2sub([114 114],R.pixel_location(seeds));
seed_fc = [c(:) r(:)];
lineNames = ["Cux2","Rbp4"];
mapFiles = {P.fcmaps_cux,P.fcmaps_rbp};
fc_maps = zeros(114,114,numel(seeds),2);
n_sessions = zeros(1,2);
for L = 1:2
    F = load(mapFiles{L},'fcexp1_df','fcexp2_df','fcexp3_df','fcexp4_df','fcexp5_df','edgeMap');
    for k = 1:numel(seeds)
        fc_maps(:,:,k,L) = mean(F.(sprintf('fcexp%d_df',k)),3,'omitnan');
    end
    n_sessions(L) = size(F.fcexp1_df,3);
    edge = logical(F.edgeMap);
end
fa = P.sfig2_example_maps;
save(fa,'seeds','fc_maps','seed_fc','edge','n_sessions','lineNames')
sfc.write_manifest(fa,'producer',me, ...
    'inputs',made({P.fcmaps_cux;P.fcmaps_rbp;P.fcmap_rois},["scripts/process/make_example_fc_maps_layers.m";"scripts/process/make_example_fc_maps_layers.m";"scripts/process/make_example_fc_maps.m"]), ...
    'is',"Fig. S2a: FC maps of the five seeds of Fig. 2a (MOs, SSp-bfd, SSp-ll, VISp, RSP) for the Cux2 and Rbp4 lines", ...
    'legend',struct('seeds',"seed index among the 3,518 topview source pixels", ...
    'fc_maps',"114 x 114 x seed x line (Cux2, Rbp4): Pearson r of every pixel with the seed ROI (5 x 5 pixels), corrected signal, mean over the line's sessions; 0 outside the cortex", ...
    'seed_fc',"seed [x y] in the frame of fc_maps",'edge',"area borders, not drawn", ...
    'n_sessions',"sessions averaged, per line",'lineNames',"the lines, in the order of the fourth dimension"));

%% b: group FC matrices
C = load(P.fcmat_cux,'fcMat_df_cux'); fc_cux = mean(C.fcMat_df_cux,3,'omitnan'); clear C
B = load(P.fcmat_rbp,'fcMat_df_rbp'); fc_rbp = mean(B.fcMat_df_rbp,3,'omitnan'); clear B
fb = P.sfig2_fc_matrices;
save(fb,'fc_cux','fc_rbp','-v7.3')
sfc.write_manifest(fb,'producer',me,'inputs',made({P.fcmat_cux;P.fcmat_rbp},["scripts/process/make_fc_layers.m";"scripts/process/make_fc_layers.m"]), ...
    'is',"Fig. S2b: group FC matrices (corrected signal, mean over sessions) of the Cux2 and Rbp4 lines", ...
    'legend',struct('fc_cux',"2,712 seed pixels (right hemisphere) x 5,420 target pixels, Cux2", ...
    'fc_rbp',"the same, Rbp4"));

%% c: SC against FC, the 5,000 connections of Fig. 2c
S = load(P.shared_sc,'sc');
logsc = log10(S.sc); clear S
assert(isequal(size(logsc),size(fc_cux),size(fc_rbp)),'SC and FC matrices differ in size');
rng(1234)
idx = randperm(numel(fc_cux),5000)';
[src,tgt] = ind2sub(size(logsc),idx);
edges = table(idx,src,tgt,num17(logsc(idx)),num17(fc_cux(idx)),num17(fc_rbp(idx)), ...
    'VariableNames',{'idx','source','target','log10_sc','fc_cux','fc_rbp'});
fs = P.sfig2_scatter;
writetable(edges,fs)
sfc.write_manifest(fs,'producer',me,'inputs',made({P.shared_sc;fb},["scripts/process/export_connectivity.m";string(me)]), ...
    'is',"Fig. S2c: the 5,000 connections plotted, those of Fig. 2c (randperm after rng(1234))", ...
    'legend',struct('idx',"linear index into the 2,712 x 5,420 matrices",'source',"row (seed pixel)",'target',"column (target pixel)", ...
    'log10_sc',"log10 SC (x)",'fc_cux',"group FC, Cux2 (y, left)",'fc_rbp',"group FC, Rbp4 (y, right)"));

%% statistics of c over all connections, as the panel prints them (2026-11-09)
% Camk2's panel is Fig. 2c: the group FC of shared/fc_matrix.mat (fc_corrected)
rho = [corr(logsc(:),fc_cux(:),'Type','Spearman'), corr(logsc(:),fc_rbp(:),'Type','Spearman')];
r2 = [sfc.rsquared(logsc(:),fc_cux(:)), sfc.rsquared(logsc(:),fc_rbp(:))];
Fc = load(P.shared_fc,'fc_corrected');
assert(isequal(size(Fc.fc_corrected),size(logsc)),'shared SC and FC differ in size');
rhoC = corr(logsc(:),Fc.fc_corrected(:),'Type','Spearman'); r2C = sfc.rsquared(logsc(:),Fc.fc_corrected(:)); clear Fc
where = "Fig. S2c (panel text)";
rows = [ ...
    "spearman_camk2","c",where,"Spearman r = 0.72",num17(rhoC),"data/final/shared/fc_matrix.mat","Spearman r of log10 SC and the Camk2 group FC (fc_corrected), all connections; Fig. 2c's spearman_corrected"; ...
    "r2_camk2","c",where,"R2 = 0.49",num17(r2C),"data/final/shared/fc_matrix.mat","adjusted R2 of the linear fit; Fig. 2c's r2_corrected"; ...
    "spearman_cux","c",where,"Spearman r = 0.68",num17(rho(1)),"data/final/sfig2/sfig2b_fc_matrices.mat","Spearman r of log10 SC and the Cux2 group FC, all connections"; ...
    "r2_cux","c",where,"R2 = 0.44",num17(r2(1)),"data/final/sfig2/sfig2b_fc_matrices.mat","adjusted R2 of the linear fit of the Cux2 group FC on log10 SC"; ...
    "spearman_rbp","c",where,"Spearman r = 0.64",num17(rho(2)),"data/final/sfig2/sfig2b_fc_matrices.mat","Spearman r of log10 SC and the Rbp4 group FC"; ...
    "r2_rbp","c",where,"R2 = 0.40",num17(r2(2)),"data/final/sfig2/sfig2b_fc_matrices.mat","adjusted R2 of the linear fit of the Rbp4 group FC on log10 SC (the old script recorded 0.3950, which the panel rounded up)"; ...
    "n_sessions_cux","a","not cited","",num17(n_sessions(1)),"data/final/sfig2/sfig2a_example_maps.mat","Cux2 sessions (7 mice x 2)"; ...
    "n_sessions_rbp","a","not cited","",num17(n_sessions(2)),"data/final/sfig2/sfig2a_example_maps.mat","Rbp4 sessions (5 mice x 2)"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig2_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fa;fb;P.shared_fc},[string(me);string(me);"scripts/process/export_connectivity.m"]), ...
    'is',"Numbers of Fig. S2, unrounded: the statistics printed on panel c (none is cited in the text)", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to",'cited_in',"where it is cited", ...
    'printed',"as printed",'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','value'}))
