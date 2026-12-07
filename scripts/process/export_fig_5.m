%% Figure 5 source data (L2): data/final/fig5
% Pipeline rule fig5; paths from sfc.paths (configs/paths.json). It writes the
% data drawn in Figure 5c-e and the numbers the text cites with it, each file
% with a provenance sidecar <file>.json (sfc.write_manifest). make_fig_5.m
% draws from these files. Panels a-b are redrawn from the ABC atlas metadata
% (Yao et al., 2023) and are not reproduced here.
%
%
% Files:
%   fig5c_maps.mat               the nine example cell-type maps, as drawn
%   fig5d_celltype_coupling.csv  the 109 maps of Zhuang 'sum': Pearson r with
%                                S-F coupling, spatial p and q
%   fig5e_ridge.mat              coupling and the ridge model's held-out
%                                prediction, and the full-model weights
%   fig5_numbers.csv             the numbers the text cites with Figure 5, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/celltype_maps.mat  cal_celltype_maps.m <- cortex_index.mat,
%       topview_100.mat and the two cell-type flat maps
%   data/interim/celltype_flatmaps_<atlas>.mat  make_celltype_flatmaps.m <-
%       the ABC atlas cell tables (Zhuang and MERFISH) and their interpolation
%       weights, the WMB-10X categories (L4, data/raw/abc_metadata) and
%       topview_100.mat; until 2026-11-17 the two cell-type files of data/raw
%   data/final/celltype_coupling.csv, celltype_ridge.csv,
%       data/interim/celltype_coupling.mat  cal_celltype_coupling.m
%       <- celltype_maps.mat, cortex_index.mat, sc_fc_dist_rs.mat
%   data/interim/sc_fc_dist_rs.mat   calc_sc_fc_distance.m (Fig. 3)
%   data/final/shared/cortex_areas.mat  export_connectivity.m
%   external/ccf_streamline/topview_100.mat (L4)

P = sfc.paths();
outDir = fileparts(P.fig5_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_5.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});
atlas = "Zhuang-ABAC-all";

%% c: example cell-type maps, as drawn
% The Zhuang maps with exact neurotransmitter categories, smoothed and
% z-scored (cal_celltype_maps.m), drawn as the published panel
% (sfc.prep_celltype_data): each map plus its left-right flip, NaN counted as
% 0, on the whole cortex with the area edges blank. Zhuang measured one
% hemisphere, so each pixel shows the measured value plus z(0), the z-score of
% an empty pixel.
fMaps = P.celltype_maps; fTop = P.topview;
C = load(fMaps,'categories','processed');
T = load(fTop,'edgeMap','cortexMask');
types = C.categories(C.categories.atlas==atlas,:);
M = C.processed.Zhuang_ABAC_all;                      % mirrored, map frame
M(isnan(M)) = 0;
M = M + fliplr(M);
blank = logical(T.edgeMap(4:117,:)) | ~logical(T.cortexMask(4:117,:));
M(repmat(blank,[1 1 size(M,3)])) = NaN;
label = ["05 OB-IMN GABA";"06 CTX-CGE GABA";"30 Astro-Epen"; ...
         "004 L6 IT CTX Glut";"016 CA1-ProS Glut";"052 Pvalb Gaba"; ...
         "Glut";"GABA";"Glut-GABA"];
[ok,at] = ismember(label,types.label);
assert(all(ok),'Cell types missing from the rebuilt maps: %s',strjoin(label(~ok),', '));
level = types.level(at);
maps = M(:,:,at);
fc = P.fig5_maps;
save(fc,'maps','label','level')
sfc.write_manifest(fc,'producer',me,'inputs',made({fMaps;fTop},["scripts/process/cal_celltype_maps.m";""]), ...
    'is',"Fig. 5c: nine example cell-type density maps (Zhuang, column sums of cell fractions, smoothed and z-scored), as drawn", ...
    'legend',struct('maps',"114 x 114 x 9, in the drawn frame: the map mirrored onto the imaged side plus its left-right flip (NaN as 0), area edges and off-cortex NaN; colour range -1 to 3", ...
    'label',"cell type of each map (rows of three: classes, subclasses, neurotransmitters)",'level',"class, subclass or neurotransmitter"));

%% d: S-F coupling against each cell-type map, with the spatial p
fCsv = P.celltype_coupling_csv;
R = readtable(fCsv,'TextType','string');
Z = R(R.atlas==atlas & R.projection=="sum" & R.hemisphere=="mirror",:);
assert(isequal(Z.label,types.label) && isequal(Z.level,types.level),'celltype_coupling.csv rows differ from celltype_maps.mat');
[~,order] = sort(abs(Z.pearson_r),'descend');
rank = zeros(height(Z),1); rank(order) = 1:height(Z);
d = table(Z.level,Z.label,Z.n_pixels,num17(Z.pearson_r),num17(Z.spearman_r),num17(Z.p_spatial),num17(Z.q_spatial),rank, ...
    'VariableNames',{'level','label','n_pixels','pearson_r','spearman_r','p_spatial','q_spatial','rank_abs_r'});
fd = P.fig5_coupling;
writetable(d,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({fCsv;fMaps},["scripts/process/cal_celltype_coupling.m";"scripts/process/cal_celltype_maps.m"]), ...
    'is',sprintf("Fig. 5d: association of S-F coupling with each of the %d cell-type maps (Zhuang, 'sum', mirrored onto the imaged hemisphere) over the %d imaged target pixels",height(d),Z.n_pixels(1)), ...
    'legend',struct('level',"class, subclass or neurotransmitter (bar colour)",'label',"cell type",'n_pixels',"pixels scored", ...
    'pearson_r',"Pearson r with S-F coupling (the bar is |r|)",'spearman_r',"Spearman r, for reference", ...
    'p_spatial',"two-sided spatial p of the Pearson r: 20,000 Moran spectral surrogates of the coupling map (published ipsilateral basis, seed 1234), (1 + #{|null r| >= |r|}) / 20,001", ...
    'q_spatial',"Benjamini-Hochberg q of p_spatial over the maps, capped at 1",'rank_abs_r',"rank by |r| (the panel draws ranks 1-30)"));

%% e: ridge model predicting S-F coupling from all the maps
fFit = P.celltype_coupling; fRidge = P.celltype_ridge_csv; fDist = P.sc_fc_dist_rs; fA = P.shared_areas;
F = load(fFit,'ridgeFit');
fit = F.ridgeFit.Zhuang_ABAC_all.sum;
assert(isequal(fit.label,types.label),'ridge predictors differ from celltype_maps.mat');
D = load(fDist,'target_dist');
A = load(fA,'ipind');
pixel = double(A.ipind(:));
coupling = 1 - double(D.target_dist(1:numel(pixel)))';
coupling_z = zscore(coupling);
support = fit.support(:);
prediction_z = nan(numel(pixel),1); prediction_z(support) = fit.prediction_z;
im = zeros(114); im(pixel(support)) = fit.prediction_z;
map_prediction = sfc.z2n(sfc.imRot(im,-1));
im = zeros(114); im(pixel) = coupling_z;
map_coupling = sfc.z2n(sfc.imRot(im,-1));
weights = fit.weights(:); weight_label = fit.label(:); weight_level = fit.level(:);
lambda = fit.lambda; intercept = fit.intercept;
fe = P.fig5_ridge;
save(fe,'pixel','coupling','coupling_z','prediction_z','support','map_coupling','map_prediction', ...
    'weights','weight_label','weight_level','lambda','intercept')
sfc.write_manifest(fe,'producer',me,'inputs',made({fFit;fDist;fA},["scripts/process/cal_celltype_coupling.m";"scripts/process/calc_sc_fc_distance.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 5e: ridge regression of S-F coupling on the 109 cell-type maps, leave-one-area-out over the 26 areas; held-out prediction and the weights of the model refitted on all pixels", ...
    'legend',struct('pixel',"imaged target pixel (linear index, 114 x 114, cortex_areas.mat ipind)",'coupling',"S-F coupling (1 - target_dist)", ...
    'coupling_z',"coupling z-scored over the pixels (the left map)",'prediction_z',"held-out prediction at the chosen lambda, z-scored (the right map); NaN off the support", ...
    'support',"pixels valid in every map",'map_coupling',"coupling_z as drawn (114 x 114, NaN off the pixels), colour range -3 to 3", ...
    'map_prediction',"prediction_z as drawn, colour range -5 to 5",'weights',"weight of each map in the model refitted on all pixels (the bars, sorted)", ...
    'weight_label',"cell type of each weight",'weight_level',"class, subclass or neurotransmitter (bar colour)", ...
    'lambda',"ridge penalty chosen by the published metric",'intercept',"intercept of the refitted model"));

%% numbers cited with Figure 5
X = load(P.celltype_flat_zhuang,'ctx_class','ctx_subclass');
G = readtable(fRidge,'TextType','string');
G = G(G.atlas==atlas & G.projection=="sum" & G.hemisphere=="mirror",:);
assert(height(G)==1 && abs(G.lambda-lambda)<=1e-12*lambda,'celltype_ridge.csv differs from the saved fit');
res = "Results, Fig. 5 paragraph ('To determine whether the heterogeneous distribution...')";
src = ["data/interim/celltype_flatmaps_Zhuang-ABAC-all.mat","data/final/fig5/fig5d_celltype_coupling.csv","data/final/celltype_ridge.csv"];
p = Z.p_spatial; q = Z.q_spatial;
[~,top] = max(abs(Z.pearson_r));
[~,best] = min(p);
numbers = [ ...
    "n_classes_cortex","a",res,"27 classes",num17(numel(X.ctx_class)),src(1),"cell classes found in the cortex (ctx_class)"; ...
    "n_subclasses_cortex","a",res,"151 subclasses",num17(numel(X.ctx_subclass)),src(1),"cell subclasses found in the cortex (ctx_subclass)"; ...
    "n_maps_class","c",res,"21 cell classes",num17(nnz(types.level=="class")),src(2),"class maps kept (at least 10 non-zero pixels)"; ...
    "n_maps_subclass","c",res,"83 subclasses",num17(nnz(types.level=="subclass")),src(2),"subclass maps kept"; ...
    "n_maps_nt","c",res,"5 neurotransmitter types",num17(nnz(types.level=="neurotransmitter")),src(2),"neurotransmitter maps kept (exact categories)"; ...
    "n_maps","d","not cited","",num17(height(Z)),src(2),"maps scored"; ...
    "n_pixels","d","not cited","",num17(Z.n_pixels(1)),src(2),"imaged target pixels"; ...
    "max_abs_r","d","not cited","",num17(abs(Z.pearson_r(top))),src(2),"largest |Pearson r| ("+Z.label(top)+")"; ...
    "min_p_spatial","d","not cited","",num17(p(best)),src(2),"smallest spatial p ("+Z.label(best)+")"; ...
    "n_p_spatial_05","d","not cited","",num17(nnz(p<0.05)),src(2),"maps with spatial p < 0.05"; ...
    "n_q_spatial_05","d",res+"; legend 5d","No single cell type showed significant spatial alignment",num17(nnz(q<0.05)),src(2),"maps with q < 0.05 (Benjamini-Hochberg over the maps)"; ...
    "ridge_spearman_r","e",res+"; panel 5e","Spearman r = 0.26",num17(G.spearman_r),src(3),"Spearman r of the held-out prediction and coupling at the chosen lambda"; ...
    "ridge_linear_r2","e","panel 5e","R2 = 0.0252",num17(G.published_metric),src(3),"the published metric: adjusted R2 of a line fitted to the held-out prediction (submitted panel: Linear R2 = 0.025)"; ...
    "ridge_p","e",res,"p = 0.67",num17(G.p_published),src(3),"p of the published metric against 1,000 Moran surrogates of coupling, refitted the same way"; ...
    "ridge_p_legend","e","legend 5e","p = 0.67",num17(G.p_published),src(3),"as ridge_p"; ...
    "ridge_heldout_r2","e","not cited","",num17(G.heldout_r2_at_lambda),src(3),"held-out R2 (1 - SSE/SST) at the chosen lambda"; ...
    "ridge_p_heldout","e","not cited","",num17(G.p_heldout),src(3),"p of the best held-out R2 over lambda against the same surrogates"];
numbers = array2table(numbers,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.fig5_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({P.celltype_flat_zhuang;fd;fRidge},["scripts/process/make_celltype_flatmaps.m";string(me);"scripts/process/cal_celltype_coupling.m"]), ...
    'is',"Numbers cited with Figure 5, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(:,{'id','printed','value'}))
