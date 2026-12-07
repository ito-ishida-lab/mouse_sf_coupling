%% Figure S6 source data (L2): data/final/sfig6
% Pipeline rule sfig6; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S6 and the numbers cited with it, each file with a
% provenance sidecar <file>.json (sfc.write_manifest). make_sfig_6.m draws
% from these files.
%
%
% Files:
%   sfig6a_gradient_maps.mat        Gradients 1-3 of the group FC and of the SC, as drawn (a)
%   sfig6b_lambda.csv               variance explained by the top 20 gradients (b)
%   sfig6c_coupling_sc_gradients.csv  S-F coupling and SC Gradients 1-2 per pixel (c)
%   sfig6d_individual_r2.csv        each mouse's R2 of coupling on SC Gradients 1-2 (d)
%   sfig6e_splits.csv               the 40 split-half rows: within and cross r (e)
%   sfig6f_example.csv              the example split of f, per pixel
%   sfig6a_spatial_null.csv         the null of a's spatial p (2026-11-09)
%   sfig6_numbers.csv               the numbers cited with Fig. S6 and printed
%                                   on panels a and c, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/gradient_maps_rs.mat, gradient_maps_sc.mat   make_grads.m
%       (rule gradients) <- fcmat.mat, scmat.mat: group and individual FC
%       gradients, SC gradients
%   data/interim/sc_fc_dist_rs.mat   calc_sc_fc_distance.m (rule sc_fc_dist)
%   data/interim/gradient_coupling_splits.mat   cal_gradient_coupling_splits.m
%       (rule gradient_splits) <- the same, local_coupling_splits.mat and
%       perm_sc_fc_dist.mat: gradient of one half of the mice against the
%       coupling map of each half
%   data/interim/perm_sc_fc_dist.mat   cal_moran_permutation.m (rule
%       moran_surrogates): the coupling surrogates of the spatial p of c
%   data/interim/cortex_index.mat, configs/local_coupling_subjects.csv
% Panel d follows Fig. 6d: each mouse's adjusted R2 over the pixels where its
% coupling map has a value (the old script set its missing pixels to 0; that
% version is kept as r2_*_nan_as_zero), tested with the paired t-test of the
% legend (the old script ran a one-sample test on the 28 values together).

P = sfc.paths();
outDir = fileparts(P.sfig6_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_6.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input
I = load(P.cortex_index,'ipind','cpind','ipbar','cpbar','target_mask');
nIP = numel(I.ipind);
GF = load(P.gradients_rs,'gmapfc','gvectfc','GM_fc');
GS = load(P.gradients_sc,'gmapsc','gvectsc','gm_sc');

%% a: the FC and SC gradients as drawn
fc_maps = GF.gmapfc(:,:,1:3); sc_maps = GS.gmapsc(:,:,1:3);
fa = P.sfig6_maps;
save(fa,'fc_maps','sc_maps')
sfc.write_manifest(fa,'producer',me,'inputs',made({P.gradients_rs;P.gradients_sc},["scripts/process/make_grads.m";"scripts/process/make_grads.m"]), ...
    'is',"Fig. S6a: Gradients 1-3 of the group FC (top) and of the SC (bottom), as drawn", ...
    'legend',struct('fc_maps',"114 x 114 x 3, NaN off the 5,420 target pixels; colour range -7 to 7",'sc_maps',"the same for the SC gradients"));

%% b: variance explained by the top 20 gradients
scans = readtable(P.scan_table,'TextType','string');
mice = unique(scans.subject_id,'stable');
lamFC = zeros(20,numel(GF.GM_fc));
for kk = 1:numel(GF.GM_fc), lamFC(:,kk) = GF.GM_fc{kk}.lambda{1}(1:20); end
lamSC = GS.gm_sc.lambda{1}(1:20);
b = array2table([(1:20)' lamSC(:) lamFC],'VariableNames',["component","sc","fc_"+mice']);
b = convertvars(b,2:width(b),@(v) num17(v));
fb = P.sfig6_lambda;
writetable(b,fb)
sfc.write_manifest(fb,'producer',me,'inputs',made({P.gradients_rs;P.gradients_sc;P.scan_table},["scripts/process/make_grads.m";"scripts/process/make_grads.m";""]), ...
    'is',"Fig. S6b: variance explained (BrainSpace lambda, percent) by each of the top 20 gradients: the SC, and each mouse's FC (drawn as mean +/- SD)", ...
    'legend',struct('component',"gradient",'sc',"SC gradients (blue)",'fc_M',"FC gradients of one mouse (columns fc_<mouse>; orange, mean +/- SD)"));

%% c: S-F coupling against the SC gradients
D = load(P.sc_fc_dist_rs,'target_dist','targetDistance');
coupling = 1 - double(D.target_dist(1:nIP))';
gs = GS.gvectsc(1:nIP,1:2);
c = table(double(I.ipind(:)),double(I.ipbar(:)),num17(coupling),num17(gs(:,1)),num17(gs(:,2)), ...
    'VariableNames',{'pixel','area_index','sf_coupling','sc_gradient1','sc_gradient2'});
fc = P.sfig6_coupling;
writetable(c,fc)
sfc.write_manifest(fc,'producer',me,'inputs',made({P.sc_fc_dist_rs;P.gradients_sc;P.cortex_index},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_grads.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S6c: S-F coupling and SC Gradients 1-2 of the 2,712 imaged target pixels", ...
    'legend',struct('pixel',"linear index (ipind)",'area_index',"area (1-26), the colour of each point",'sf_coupling',"S-F coupling (x)", ...
    'sc_gradient1',"SC Gradient 1 (y, left)",'sc_gradient2',"SC Gradient 2 (y, right)"));
mem = sfc.moran_basis(sfc.pixel_coords(I.ipind,size(I.target_mask.bitmap)));
[rC,pC] = sfc.moran_test(coupling,gs,mem,20000,1234);   % randomises coupling, as Fig. 6c
r2C = [sfc.rsquared(gs(:,1),coupling) sfc.rsquared(gs(:,2),coupling)];
pearsonC = corr(gs,coupling);

%% d: each mouse's coupling against the SC gradients
nM = size(D.targetDistance,2);
assert(nM==numel(mice),'mice and targetDistance differ');
r2 = zeros(nM,2); r2zero = r2;
for kk = 1:nM
    t = double(D.targetDistance(1:nIP,kk));
    t0 = t; t0(isnan(t0)) = 0;   % the old script
    for k = 1:2
        r2(kk,k) = sfc.rsquared(gs(:,k),t');
        r2zero(kk,k) = sfc.rsquared(gs(:,k),t0');
    end
end
d = table(mice,num17(r2(:,1)),num17(r2(:,2)),num17(r2zero(:,1)),num17(r2zero(:,2)), ...
    'VariableNames',{'mouse','r2_sc_gradient1','r2_sc_gradient2','r2_sc_gradient1_nan_as_zero','r2_sc_gradient2_nan_as_zero'});
fd = P.sfig6_individual;
writetable(d,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({P.sc_fc_dist_rs;P.gradients_sc;P.scan_table},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_grads.m";""]), ...
    'is',"Fig. S6d: each mouse's adjusted R2 of the linear fit of its S-F distance (1 - coupling) on SC Gradients 1 and 2", ...
    'legend',struct('mouse',"mouse",'r2_sc_gradient1',"over the pixels where the mouse's map has a value (bars and points, left)", ...
    'r2_sc_gradient2',"the same, SC Gradient 2 (right)",'r2_sc_gradient1_nan_as_zero',"the old script's value: missing pixels set to 0", ...
    'r2_sc_gradient2_nan_as_zero',"the same, SC Gradient 2"));
[~,pPaired,~,st] = ttest(r2(:,1),r2(:,2));
[~,pOld] = ttest([r2zero(:,1); r2zero(:,2)]);

%% e-f: split-half gradients against coupling
G = load(P.gradient_splits,'stats','reference','gradient','coupling');
S = G.stats;
e = table(S.fit,S.split,S.gradient_half,S.coupling_half, ...
    num17(S.rho_g1_within),num17(S.rho_g1_cross),num17(S.rho_g2_within),num17(S.rho_g2_cross), ...
    num17(S.p_g1_cross),num17(S.p_g2_cross), ...
    'VariableNames',{'fit','split','gradient_half','coupling_half','rho_g1_within','rho_g1_cross', ...
    'rho_g2_within','rho_g2_cross','p_g1_cross','p_g2_cross'});
fe = P.sfig6_splits;
writetable(e,fe)
sfc.write_manifest(fe,'producer',me,'inputs',made(P.gradient_splits,"scripts/process/cal_gradient_coupling_splits.m"), ...
    'is',"Fig. S6e: Spearman r of the FC gradient of one half of the mice with the coupling map of the same half (within) and of the other half (cross), 20 splits x 2 directions", ...
    'legend',struct('fit',"row (1-20: gradient from half A; 21-40: from half B)",'split',"partition (1-20)", ...
    'gradient_half',"half of the gradient",'coupling_half',"half of the cross map",'rho_g1_within',"Gradient 1, same half (grey)", ...
    'rho_g1_cross',"Gradient 1, other half",'rho_g2_within',"Gradient 2, same half",'rho_g2_cross',"Gradient 2, other half", ...
    'p_g1_cross',"spatial p of rho_g1_cross (20,000 surrogates of the coupling map)",'p_g2_cross',"the same, Gradient 2"));
example = 6;   % the partition of the published example (gradient from half A)
partner = [21:40, 1:20]';
f = table(double(I.ipind(:)),double(I.ipbar(:)),num17(G.coupling(1:nIP,partner(example))),num17(G.gradient.g2(1:nIP,example)), ...
    'VariableNames',{'pixel','area_index','sf_coupling_half_b','gradient2_half_a'});
ff = P.sfig6_example;
writetable(f,ff)
sfc.write_manifest(ff,'producer',me,'inputs',made(P.gradient_splits,"scripts/process/cal_gradient_coupling_splits.m"), ...
    'is',"Fig. S6f: split 6, S-F coupling of half B against Gradient 2 of half A, per imaged pixel", ...
    'legend',struct('pixel',"linear index (ipind)",'area_index',"area (1-26), the colour of each point", ...
    'sf_coupling_half_b',"x",'gradient2_half_a',"y"));

%% numbers cited with Fig. S6
gf = double(GF.gvectfc); gsAll = double(GS.gvectsc);
rFS = arrayfun(@(k) corr(gf(:,k),gsAll(:,k)),1:3);
% a: spatial p of each SC-FC gradient pair (requested 2026-11-09). As the old
% code (script_gradient_compare.m, moran_map_corr): the FC gradient is
% randomised on the basis of both hemispheres (5,420 pixels; mem_bi of
% cal_moran_permutation.m) and correlated (Pearson) with the SC gradient of
% the same rank; here 20,000 surrogates, seed 1234, p = (1 + #{|null| >= |r|})
% / 20,001. The old code ran 10,000 unseeded surrogates and printed p*10, a
% Bonferroni correction over the first 10 gradients (the user, 2026-11-09),
% which the submitted panel showed; the uncorrected p is cited (the user).
% The printed column holds the revised panel text (2026-11-09) and the
% submitted text is kept in what.
memBi = sfc.moran_basis(sfc.pixel_coords([I.ipind;I.cpind],size(I.target_mask.bitmap)));
pFS = zeros(1,3); nullFS = zeros(20000,3);
for k = 1:3
    [rk,pFS(k),nullFS(:,k)] = sfc.moran_test(gf(:,k),gsAll(:,k),memBi,20000,1234,'Type','Pearson');
    assert(abs(rk-rFS(k))<=1e-12,'moran_test r differs from corr');
end
clear memBi
na = table(num17(nullFS(:,1)),num17(nullFS(:,2)),num17(nullFS(:,3)),'VariableNames',{'null_r_gradient1','null_r_gradient2','null_r_gradient3'});
fnull = P.sfig6_null;
writetable(na,fnull)
sfc.write_manifest(fnull,'producer',me,'inputs',made({P.gradients_rs;P.gradients_sc;P.cortex_index},["scripts/process/make_grads.m";"scripts/process/make_grads.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Spatial null of Fig. S6a: Pearson r of each SC gradient with 20,000 Moran surrogates of the FC gradient of the same rank (5,420 pixels, basis of both hemispheres, seed 1234)", ...
    'legend',struct('null_r_gradient1',"surrogate r, Gradient 1; spatial p = (1 + #{|null r| >= |r|}) / 20,001", ...
    'null_r_gradient2',"the same, Gradient 2",'null_r_gradient3',"the same, Gradient 3"));
sN = "data/final/sfig6/";
pa = "Fig. S6a (panel text)"; pc = "Fig. S6c (panel text, revised 2026-11-09)";
bonf = "; the submitted panel showed 10 x p (Bonferroni, first 10 gradients)";
rows = [ ...
    "r_fc_sc_gradient1","a",pa,"Pearson r = 0.87",num17(rFS(1)),sN+"sfig6a_gradient_maps.mat","Pearson r of FC and SC Gradient 1 over the 5,420 pixels"; ...
    "r_fc_sc_gradient2","a",pa,"Pearson r = 0.53",num17(rFS(2)),sN+"sfig6a_gradient_maps.mat","the same, Gradient 2"; ...
    "r_fc_sc_gradient3","a",pa,"Pearson r = 0.55",num17(rFS(3)),sN+"sfig6a_gradient_maps.mat","the same, Gradient 3 (submitted: 0.56)"; ...
    "p_fc_sc_gradient1","a",pa,"Spatial p < 0.001",num17(pFS(1)),sN+"sfig6a_spatial_null.csv","spatial p, uncorrected: 20,000 Moran surrogates of FC Gradient 1"+bonf; ...
    "p_fc_sc_gradient2","a",pa,"Spatial p < 0.01",num17(pFS(2)),sN+"sfig6a_spatial_null.csv","the same, Gradient 2"+bonf; ...
    "p_fc_sc_gradient3","a",pa,"Spatial p = 0.0698",num17(pFS(3)),sN+"sfig6a_spatial_null.csv","the same, Gradient 3"+bonf+" (0.64)"; ...
    "spearman_sc_gradient1","c",pc,"Spearman r = 0.11",num17(rC(1)),sN+"sfig6c_coupling_sc_gradients.csv","Spearman r of coupling and SC Gradient 1 (submitted: -0.006, a Pearson r with the sign of S-F distance)"; ...
    "pearson_sc_gradient1","c","not cited","",num17(pearsonC(1)),sN+"sfig6c_coupling_sc_gradients.csv","Pearson r (the old script's comment: 0.0061, against S-F distance)"; ...
    "r2_sc_gradient1","c",pc,"R2 = -0.0003",num17(r2C(1)),sN+"sfig6c_coupling_sc_gradients.csv","adjusted R2 (submitted: 0.0003, its absolute value; old comment 0.0003)"; ...
    "p_sc_gradient1","c",pc,"Spatial p = 0.5616",num17(pC(1)),sN+"sfig6c_coupling_sc_gradients.csv","spatial p, 20,000 surrogates of the coupling map (submitted: 0.67)"; ...
    "spearman_sc_gradient2","c",pc,"Spearman r = -0.59",num17(rC(2)),sN+"sfig6c_coupling_sc_gradients.csv","Spearman r of coupling and SC Gradient 2 (submitted: -0.53, the Pearson r)"; ...
    "pearson_sc_gradient2","c","not cited","",num17(pearsonC(2)),sN+"sfig6c_coupling_sc_gradients.csv","Pearson r (old comment 0.5341, against S-F distance)"; ...
    "r2_sc_gradient2","c",pc,"R2 = 0.28",num17(r2C(2)),sN+"sfig6c_coupling_sc_gradients.csv","adjusted R2 (submitted: 0.29; old comment 0.2850)"; ...
    "p_sc_gradient2","c",pc,"Spatial p = 0.0018",num17(pC(2)),sN+"sfig6c_coupling_sc_gradients.csv","spatial p (submitted: 0.07)"; ...
    "n_mice","d","legend S6d","n = 14",num17(nM),sN+"sfig6d_individual_r2.csv","mice"; ...
    "r2_mouse_sc_gradient1_mean","d","not cited","",num17(mean(r2(:,1))),sN+"sfig6d_individual_r2.csv","mean R2, SC Gradient 1"; ...
    "r2_mouse_sc_gradient2_mean","d","not cited","",num17(mean(r2(:,2))),sN+"sfig6d_individual_r2.csv","mean R2, SC Gradient 2"; ...
    "p_paired","d","legend S6d","p<0.001",num17(pPaired),sN+"sfig6d_individual_r2.csv","paired t-test of SC Gradient 1 and 2"; ...
    "t_paired","d","not cited","",num17(st.tstat),sN+"sfig6d_individual_r2.csv","its t (df 13)"; ...
    "p_old_script","d","not cited","",num17(pOld),sN+"sfig6d_individual_r2.csv","the old make_sfig_6.m test: one-sample t-test of the 28 values (missing pixels as 0)"; ...
    "n_splits","e","Results, Fig. 6 paragraph; legend S6e","20 random half-splits",num17(max(S.split)),sN+"sfig6e_splits.csv","partitions of the 14 mice"; ...
    "n_comparisons","e","legend S6e","40 directed comparisons",num17(height(S)),sN+"sfig6e_splits.csv","rows"; ...
    "rho_g2_cross_example","f","not cited","",num17(S.rho_g2_cross(example)),sN+"sfig6f_example.csv","r of the example split"; ...
    "rho_full_g1","e","not cited","",num17(G.reference.rho_g1),sN+"sfig6e_splits.csv","full-sample r, Gradient 1 (dashed line)"; ...
    "rho_full_g2","e","not cited","",num17(G.reference.rho_g2),sN+"sfig6e_splits.csv","full-sample r, Gradient 2 (dashed line)"; ...
    "p_g2_cross_max","e","not cited","",num17(max(S.p_g2_cross)),sN+"sfig6e_splits.csv","largest spatial p of the cross-half Gradient 2 r"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig6_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fa;fc;fd;fe;ff;fnull},repmat(string(me),6,1)), ...
    'is',"Numbers of Fig. S6, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript, the supplement or the panel text cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','printed','value'}))
