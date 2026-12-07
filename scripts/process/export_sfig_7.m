%% Figure S7 source data (L2): data/final/sfig7
% Pipeline rule sfig7; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S7 and the numbers of the Supplementary Text "Rank-
% based S-F coupling and linear S-F R2", each file with a provenance sidecar
% <file>.json (sfc.write_manifest). make_sfig_7.m draws from these files.
%
%
% Files:
%   sfig7a_maps.mat            S-F R2 and rank-based coupling maps, as drawn (a)
%   sfig7b_coupling_r2.csv     both per target pixel (b)
%   sfig7c_features.mat        Euclidean distance, path length, communicability (c)
%   sfig7d_global.csv          the 5,000 connections of d: FC and the two models' predictions
%   sfig7ef_maps.mat           augmented S-F R2 and its gain over SC alone, as drawn (e-f)
%   sfig7_numbers.csv          the numbers cited, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/sc_fc_dist_rs.mat   calc_sc_fc_distance.m (rule sc_fc_dist):
%       target_dist, target_map and r2_target (from cal_sf_r2.m, rule sf_r2)
%   data/interim/sfc_augmented_r2.mat   cal_sfc_augmented_r2.m (rule
%       sfc_augmented) <- scmat.mat, fcmat.mat, cortex_index.mat,
%       local_coupling_baseline.mat: per-profile nested-CV ridge models
%       (seed 20260924; the published e-f equal this model's maps exactly
%       with the old path length and without distance). Since 2026-11-18
%       (user) the augmented model of e-f includes distance, as d's does:
%       SC + distance + 1/path length + communicability.
% Path length since 2026-11-09 (user decision, after the code read): shortest
% paths that may pass through other source pixels (sfc.sc_shortest_paths).
% The published c-f used sfc.sc_path_length, whose "path" was the direct edge,
% -log(SC / max SC); so c's path-length map, d's augmented model and e-f are
% new by design (comparison: cal_sfc_augmented_r2_shortest_paths.m).
%   data/interim/scmat.mat, fcmat.mat, cortex_index.mat
% Panel d plots the connections of Fig. 2c (randperm after rng(1234)); the old
% script drew an unseeded sample. Its models are fitted on all connections,
% with missing values set to 0 (sfc.n2z), as the old script.

P = sfc.paths();
outDir = fileparts(P.sfig7_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_7.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input
I = load(P.cortex_index,'ipind','cpind','ipbar','cpbar');
pixel = double([I.ipind(:); I.cpind(:)]);
toMap = @(v) map_of(v,pixel);   % as sfc.map2brain

%% a-b: S-F R2 and rank-based coupling
D = load(P.sc_fc_dist_rs,'target_dist','target_map','r2_target');
r2_map = toMap(D.r2_target(:));
coupling_map = 1 - D.target_map;
fa = P.sfig7_maps;
save(fa,'r2_map','coupling_map')
sfc.write_manifest(fa,'producer',me,'inputs',made({P.sc_fc_dist_rs;P.cortex_index},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S7a: S-F R2 (linear model of FC on log10 SC, per target pixel) and the rank-based S-F coupling, as drawn", ...
    'legend',struct('r2_map',"114 x 114, NaN off the 5,420 target pixels; colour range 0-0.8 in a, 0-0.9 as e's SC-only map (since 2026-11-18)",'coupling_map',"the same, 1 - S-F distance; 0.4-0.95"));
b = table(pixel,double([I.ipbar(:); I.cpbar(:)]),num17(1-double(D.target_dist(:))),num17(double(D.r2_target(:))), ...
    'VariableNames',{'pixel','area_index','sf_coupling','sf_r2'});
fb = P.sfig7_scatter;
writetable(b,fb)
sfc.write_manifest(fb,'producer',me,'inputs',made({P.sc_fc_dist_rs;P.cortex_index},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S7b: rank-based coupling against S-F R2 for the 5,420 target pixels", ...
    'legend',struct('pixel',"linear index (ipind, then cpind)",'area_index',"area (1-26), the colour of each point", ...
    'sf_coupling',"x",'sf_r2',"y"));

%% c: the SC-derived features, as make_sfig_7 builds them
S = load(P.scmat,'scMat');
SC = log10(S.scMat);
SC = SC - min(SC(:));
EUD = sfc.get_euclidean_distance(I.ipind,[I.ipind;I.cpind],[114,114]);
PL = sfc.sc_shortest_paths(S.scMat);   % since 2026-11-09 (user); was sfc.sc_path_length (direct edge)
CM = sfc.sc_communicability(S.scMat);
clear S
euclidean_distance_mm = 0.1*EUD; path_length = PL; communicability = CM;
fc = P.sfig7_features;
save(fc,'euclidean_distance_mm','path_length','communicability','-v7.3')
sfc.write_manifest(fc,'producer',me,'inputs',made({P.scmat;P.cortex_index},["scripts/process/make_sc.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S7c: the SC-derived predictors of the augmented model, 2,712 sources x 5,420 targets", ...
    'legend',struct('euclidean_distance_mm',"distance between pixels, mm; drawn 1-10",'path_length',"shortest path length on the directed SC graph, -log(SC / max SC) per edge, paths through other source pixels allowed (sfc.sc_shortest_paths, since 2026-11-09); drawn 5-15", ...
    'communicability',"communicability of the SC graph (sfc.sc_communicability); drawn as 1000 x value, 0-5"));

%% d: global models, SC alone and augmented
F = load(P.fcmat,'fcMat_df');
FC = mean(F.fcMat_df,3,'omitnan'); clear F
SCz = sfc.n2z(SC); FCz = sfc.n2z(FC); PLz = sfc.n2z(PL); CMz = sfc.n2z(CM); EUDz = sfc.n2z(EUD);   % NaN to 0
clear EUD PL CM
mdl_base = fitlm(SCz(:),FCz(:));
mdl_full = fitlm([SCz(:),EUDz(:),PLz(:),CMz(:)],FCz(:));
X = mdl_base.predict;
Y = mdl_full.predict;
clear mdl_base mdl_full SCz PLz CMz EUDz
rng(1234)
idx = randperm(numel(FCz),5000)';
d = table(idx,num17(FCz(idx)),num17(X(idx)),num17(Y(idx)), ...
    'VariableNames',{'idx','fc','predicted_sc_only','predicted_sc_augmented'});
fd = P.sfig7_global;
writetable(d,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({P.fcmat;P.scmat;P.cortex_index},["scripts/process/make_fc.m";"scripts/process/make_sc.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S7d: the 5,000 connections of Fig. 2c: observed FC and the FC predicted by SC alone and by SC with distance, path length and communicability (missing values set to 0 as the old script; fitted on all connections)", ...
    'legend',struct('idx',"linear index into the 2,712 x 5,420 matrices",'fc',"group FC (x)", ...
    'predicted_sc_only',"prediction of the SC-only model (y, left)",'predicted_sc_augmented',"prediction of the augmented model (y, right)"));
rhoBase = corr(FCz(:),X,'Type','Spearman'); rhoFull = corr(FCz(:),Y,'Type','Spearman');
pearsonBase = corr(FCz(:),X); pearsonFull = corr(FCz(:),Y);   % the panel's label says Pearson (2026-11-09)
r2Base = sfc.rsquared(FCz(:),X); r2Full = sfc.rsquared(FCz(:),Y);
clear X Y FCz

%% e-f: augmented local S-F R2
A = load(P.sfc_augmented,'R','summary');
r2_augmented_map = toMap(A.R.seed_R2.COMBINED);
r2_gain_map = toMap(A.R.delta_R2.COMBINED);
fe = P.sfig7_augmented;
save(fe,'r2_augmented_map','r2_gain_map')
sfc.write_manifest(fe,'producer',me,'inputs',made({P.sfc_augmented;P.cortex_index},["scripts/process/cal_sfc_augmented_r2.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S7e-f: cross-validated S-F R2 of the augmented model (SC + distance + 1/path length + communicability; distance since 2026-11-18) and its gain over SC alone, as drawn", ...
    'legend',struct('r2_augmented_map',"114 x 114; colour range 0-0.9 (0-0.8 until 2026-11-18)",'r2_gain_map',"COMBINED minus SC; colour range 0-0.3 (0-0.2 until 2026-11-18)"));

%% numbers
td = double(D.target_dist(:)); r2t = double(D.r2_target(:));
sm = A.summary;
where = "Supplementary Text, 'Rank-based S-F coupling and linear S-F R2'";
rows = [ ...
    "r_coupling_r2","b",where,"Pearson r = 0.92",num17(corr(1-td,r2t)),"data/final/sfig7/sfig7b_coupling_r2.csv","Pearson r of rank-based coupling and S-F R2 over the 5,420 pixels"; ...
    "r2_coupling_r2","b",where,"R2 = 0.85",num17(sfc.rsquared(td,r2t)),"data/final/sfig7/sfig7b_coupling_r2.csv","adjusted R2 of the linear fit"; ...
    "spearman_sc_only","d","Fig. S7d (panel text, revised 2026-11-09)","Pearson r = 0.7152",num17(rhoBase),"data/final/sfig7/sfig7d_global.csv","Spearman r of FC and the SC-only prediction, all connections (submitted panel 0.7151, old comment 0.7152; the panel labels it Pearson r); equals Fig. 2c's Spearman r"; ...
    "r2_sc_only","d","Fig. S7d (panel text, revised 2026-11-09)","R2 = 0.4906",num17(r2Base),"data/final/sfig7/sfig7d_global.csv","adjusted R2 (old comment 0.4906)"; ...
    "spearman_sc_augmented","d","Fig. S7d (panel text, revised 2026-11-09)","Pearson r = 0.7177",num17(rhoFull),"data/final/sfig7/sfig7d_global.csv","Spearman r of FC and the augmented prediction, path length by shortest paths since 2026-11-09 (the submitted panel, direct-edge path length: 0.7231; the panel labels it Pearson r)"; ...
    "r2_sc_augmented","d","Fig. S7d (panel text, revised 2026-11-09)","R2 = 0.5282",num17(r2Full),"data/final/sfig7/sfig7d_global.csv","adjusted R2, path length by shortest paths since 2026-11-09 (submitted, direct-edge path length: 0.5185)"; ...
    "pearson_sc_only","d","not cited","",num17(pearsonBase),"data/final/sfig7/sfig7d_global.csv","Pearson r of FC and the SC-only prediction, which the panel's label names"; ...
    "pearson_sc_augmented","d","not cited","",num17(pearsonFull),"data/final/sfig7/sfig7d_global.csv","Pearson r of FC and the augmented prediction"; ...
    "gain_ipsi_mean","f","not cited","",num17(sm.ipsi_gain_mean(sm.model=="COMBINED")),"data/interim/sfc_augmented_r2.mat","mean gain of local R2 over SC alone, ipsilateral"; ...
    "gain_contra_mean","f",where+" ('especially within contralateral hemisphere')","",num17(sm.contra_gain_mean(sm.model=="COMBINED")),"data/interim/sfc_augmented_r2.mat","mean gain, contralateral"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig7_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fb;fd;P.sfc_augmented},[string(me);string(me);"scripts/process/cal_sfc_augmented_r2.m"]), ...
    'is',"Numbers of Fig. S7, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the supplement or the panel text cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','printed','value'}))

function map = map_of(v,pixel)
% a 5,420-pixel vector as a 114 x 114 map, as sfc.map2brain draws it
im = zeros(114); im(pixel) = v;
map = rot90(im,-1); map(map==0) = nan;
end
