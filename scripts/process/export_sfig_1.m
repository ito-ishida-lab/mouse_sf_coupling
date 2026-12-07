%% Figure S1 source data (L2): data/final/sfig1
% Pipeline rule sfig1; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S1d-f and the numbers cited with them, each file with
% a provenance sidecar <file>.json (sfc.write_manifest). make_sfig_1.m draws
% from these files. Panels a-c (AMBCA examples, virtual injections, top-view
% schematic) are not rebuilt.
%
% Since 2026-11-25 the panels as assembled in sFig1.ai: d and e how similar
% the 26 SC recipes are, pair by pair, in their SC and in their S-F coupling
% map; f the coupling maps of the recipe used and of no Gaussian kernel. Until
% then d was the recipes' global correspondence with FC (a scatter) and e the
% maps of Recipes A and B (sfig1e_maps.mat, sfig1e_coupling.csv; no longer
% written).
%
% Files:
%   sfig1d_recipes.csv        the 26 recipes (the key of the pairs) with the
%                             screen's scores, which the Supplementary Text
%                             cites
%   sfig1de_recipe_pairs.csv  the 325 pairs of recipes: Spearman r of their SC
%                             (d) and Pearson r of their coupling maps (e)
%   sfig1f_maps.mat           the coupling maps of the used recipe and of no
%                             kernel (f)
%   sfig1_numbers.csv         the numbers cited, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/sc_recipe_similarity.mat   cal_sc_recipe_similarity.m (rule
%       sc_recipe_similarity) <- the Knox model (L4), topview_100.mat,
%       scmat.mat, fcmat.mat, cortex_index.mat, sc_stability.mat and, for its
%       checks, sc_fc_dist_rs.mat and sc_fc_distance_recipe_check.mat: the 26
%       SCs, their S-F distance maps and the two 26 x 26 similarity matrices
%   data/interim/sc_stability.mat   cal_sc_stability.m (rule sc_recipes) <- the
%       same inputs: the 26 recipes, each scored on 200,000 sampled edges
%   data/interim/cortex_index.mat   make_cortex_parcellation.m (rule
%       cortex_index)
% Recipe A is the smallest Spearman r with FC (screen row 8), Recipe B the
% largest adjusted R2 (row 19), as the Supplementary Text names them; the
% no-kernel recipe of f is row 13 (sum along the streamline, no kernel: it
% differs from the used recipe, row 1, by the kernel only). Asserted below.

P = sfc.paths();
outDir = fileparts(P.sfig1_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_1.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input

%% the 26 recipes
S = load(P.sc_stability,'stability');
res = S.stability.result;
Q = load(P.sc_recipe_similarity,'similarity'); Q = Q.similarity;
nR = height(res);
assert(isequaln(Q.recipe,S.stability.recipe) && isequaln(res(:,{'tp_mode','kernel','sigma_px','center'}),Q.recipe), ...
    'the similarity file and the screen list different recipes');
[~,rowA] = min(res.sc_fc_rho);            % Recipe A: smallest Spearman r with FC
[~,rowB] = max(res.sc_fc_adjusted_r2);     % Recipe B: largest adjusted R2
rowNoKernel = find(res.tp_mode=="sum" & res.kernel=="uniform");
assert(isequal(rowA,8) && isequal(rowB,19) && isequal(rowNoKernel,13),'Recipe A is not row 8, B not row 19 or no kernel not row 13');
label = strings(nR,1); label(1) = "used"; label(rowA) = "A"; label(rowB) = "B"; label(rowNoKernel) = "no kernel";
recipes = table((1:nR)',res.tp_mode,res.kernel,res.sigma_px,res.center,Q.recipe_name,label, ...
    num17(res.sc_baseline_rho),num17(res.sc_fc_rho),num17(res.sc_fc_adjusted_r2), ...
    'VariableNames',{'recipe','tp_mode','kernel','sigma_px','center','name','label', ...
    'sc_reference_rho','sc_fc_rho','sc_fc_adjusted_r2'});
fd = P.sfig1_recipes;
writetable(recipes,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({P.sc_stability;P.sc_recipe_similarity},["scripts/process/cal_sc_stability.m";"scripts/process/cal_sc_recipe_similarity.m"]), ...
    'is',"Fig. S1d-f: the 26 SC recipes (the key of sfig1de_recipe_pairs.csv) and the screen's scores of each, cited in the Supplementary Text", ...
    'legend',struct('recipe',"row of the recipe screen; 1 is the recipe used in the main text", ...
    'tp_mode',"aggregation along the streamline: sum or mean",'kernel',"gaussian, or uniform (no kernel)", ...
    'sigma_px',"Gaussian width, voxels (10 = 0.5 mm)",'center',"Gaussian centre along the streamline",'name',"the recipe in words", ...
    'label',"used (row 1); A, smallest Spearman r with FC, and B, largest adjusted R2, as the Supplementary Text names them; no kernel (row 13, panel f)", ...
    'sc_reference_rho',"Spearman r of log10 SC with the used SC, on the screen's 200,000 sampled edges", ...
    'sc_fc_rho',"Spearman r of log10 SC with the group FC on the same edges", ...
    'sc_fc_adjusted_r2',"adjusted R2 of the linear fit of FC on log10 SC on the same edges"));

%% d and e: the 325 pairs
[i,j] = find(triu(true(nR),1));
[~,o] = sortrows([i j]); i = i(o); j = j(o);
k = sub2ind([nR nR],i,j);
twin = res.tp_mode(i)~=res.tp_mode(j) & res.kernel(i)==res.kernel(j) & ...
    (res.sigma_px(i)==res.sigma_px(j) | res.kernel(i)=="uniform") & res.center(i)==res.center(j);
pairs = table(i,j,Q.recipe_name(i),Q.recipe_name(j),num17(Q.sc_r(k)),num17(Q.map_r(k)),twin, ...
    'VariableNames',{'recipe_a','recipe_b','name_a','name_b','sc_spearman_r','map_pearson_r','same_kernel_sum_vs_mean'});
fp = P.sfig1_pairs;
writetable(pairs,fp)
sfc.write_manifest(fp,'producer',me,'inputs',made(P.sc_recipe_similarity,"scripts/process/cal_sc_recipe_similarity.m"), ...
    'is',"Fig. S1d-e: every pair of the 26 SC recipes (325), how similar their SC matrices (d) and their S-F coupling maps (e) are; the histograms of d and e count these pairs", ...
    'legend',struct('recipe_a',"screen row of one recipe (sfig1d_recipes.csv)",'recipe_b',"screen row of the other",'name_a',"recipe a in words",'name_b',"recipe b in words", ...
    'sc_spearman_r',"Spearman r of the two log10 SC matrices over all edges (2,712 x 5,420, all finite) (d)", ...
    'map_pearson_r',"Pearson r of the two target S-F coupling maps (1 - S-F distance, 5,420 pixels) (e)", ...
    'same_kernel_sum_vs_mean',"true for the 13 pairs that differ only by sum or mean along the streamline (their maps are identical)"));

%% f: the coupling maps of the used recipe and of no kernel
show = [1 rowNoKernel];
maps = 1 - Q.target_map(:,:,show);
map_label = ["Used","No Gaussian kernel"];
screen_row = show;
fe = P.sfig1_maps;
save(fe,'maps','map_label','screen_row')
sfc.write_manifest(fe,'producer',me,'inputs',made(P.sc_recipe_similarity,"scripts/process/cal_sc_recipe_similarity.m"), ...
    'is',"Fig. S1f: target S-F coupling maps (1 - S-F distance, both hemispheres) from the SC of the recipe used (equal to Fig. 3b) and of the recipe without Gaussian kernel (sum)", ...
    'legend',struct('maps',"114 x 114 x 2, used then no kernel; NaN off the cortex",'map_label',"name of each map",'screen_row',"screen row of each map's recipe"));

%% numbers
up = triu(true(nR),1);
sr = Q.sc_r(up); mr = Q.map_r(up);
a = maps(:,:,1); b = maps(:,:,2); ok = ~isnan(a) & ~isnan(b);
rF = corr(a(ok),b(ok));
asm = "Fig. S1 as assembled (sFig1.ai, 2026-11-25)";
txt26 = "Supplementary Text [26]";
srcR = "data/final/sfig1/sfig1d_recipes.csv"; srcP = "data/final/sfig1/sfig1de_recipe_pairs.csv"; srcM = "data/final/sfig1/sfig1f_maps.mat";
rows = [ ...
    "n_recipes","d-e",asm+" titles of d and e; "+txt26,"26 SC variations",num17(nR),srcR,"SC recipes"; ...
    "n_pairs","d-e","","",num17(nnz(up)),srcP,"pairs of recipes counted by the histograms"; ...
    "sc_pairs_r_min","d","","",num17(min(sr)),srcP,"smallest Spearman r between two recipes' SC"; ...
    "sc_pairs_r_median","d","","",num17(median(sr)),srcP,"median of the 325"; ...
    "sc_pairs_r_max","d","","",num17(max(sr)),srcP,"largest"; ...
    "map_pairs_r_min","e","","",num17(min(mr)),srcP,"smallest Pearson r between two recipes' coupling maps"; ...
    "map_pairs_r_median","e","","",num17(median(mr)),srcP,"median of the 325"; ...
    "map_pairs_r_max","e","","",num17(max(mr)),srcP,"largest (1 for the sum and mean versions of one kernel)"; ...
    "map_used_no_kernel_r","f",asm+", panel f","Pearson r > 0.99",num17(rF),srcM,"Pearson r of the two maps over the pixels with a value"; ...
    "sc_reference_rho_min","",txt26,"Spearman r > 0.98",num17(min(res.sc_baseline_rho(2:end))),srcR,"smallest Spearman r with the used SC (screen, 200,000 edges)"; ...
    "sc_fc_rho_min","",txt26,"Spearman r = 0.70",num17(min(res.sc_fc_rho)),srcR,"smallest Spearman r of SC with FC (Recipe A)"; ...
    "sc_fc_rho_max","",txt26,"0.74",num17(max(res.sc_fc_rho)),srcR,"largest Spearman r of SC with FC"; ...
    "sc_fc_r2_min","",txt26,"linear R2 = 0.48",num17(min(res.sc_fc_adjusted_r2)),srcR,"smallest adjusted R2 (screen row 2)"; ...
    "sc_fc_r2_max","",txt26,"0.51",num17(max(res.sc_fc_adjusted_r2)),srcR,"largest adjusted R2 (Recipe B)"; ...
    "map_r_recipe_a_b","",txt26,"Pearson r > 0.99",num17(Q.map_r(rowA,rowB)),srcP,"Pearson r of the coupling maps of Recipes A (row 8) and B (row 19); the old panel e"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig1_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fd;fp;fe},[string(me);string(me);string(me)]), ...
    'is',"Numbers of Fig. S1, unrounded, with where they are printed (empty: not printed yet)", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to (empty: cited in the text only)", ...
    'cited_in',"where it is printed",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','printed','value'}))
