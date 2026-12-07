%% Figure 3 source data (L2): data/final/fig3
% Pipeline rule fig3; paths from sfc.paths (configs/paths.json). It writes the
% data drawn in Figure 3 and the numbers the text cites with it, each file
% with a provenance sidecar <file>.json (sfc.write_manifest). make_fig_3.m
% draws from these files. Panel a is a schematic.
%
%
% Files:
%   fig3b_coupling_map.mat   S-F coupling map (1 - S-F distance) and its area means
%   fig3c_split_half.mat     the two half maps of the example split
%   fig3d_loso.mat           one held-out mouse's map (M13) and the map of the other 13
%                            (since 2026-11-24; before, the group map and the mean held-out map)
%   fig3e_map_agreement.csv  Pearson r between maps: 20 split halves, 14 held-out mice
%                            (each against the other 13 mice's map since 2026-11-18)
%   fig3f_layer_r2.csv       R2 of log10(SC) on FC of each mouse of the three lines
%   fig3g_layer_maps.mat     S-F coupling maps of the Cux2 and Rbp4 lines
%   fig3_numbers.csv         the numbers the text cites with Figure 3, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/final/shared/cortex_areas.mat   export_connectivity.m <- cortex_index.mat
%   data/interim/sc_fc_dist_rs.mat       calc_sc_fc_distance.m <- scmat.mat,
%                                        fcmat.mat (fcMat_df), cortex_index.mat, sf_r2_rs.mat
%   data/interim/sc_fc_dist_cux.mat, _rbp.mat  calc_sc_fc_distance_layers.m <-
%                                        scmat.mat, fcmat_cux.mat, fcmat_rbp.mat
%   data/interim/local_coupling_*.mat    cal_local_coupling_baseline/loso/splits.m <-
%                                        scmat.mat, fcmat.mat, cortex_index.mat,
%                                        configs/local_coupling_subjects.csv
%   data/interim/sc_fc_fitting_layers.mat  cal_sc_fc_fitting_layers.m <- scmat.mat,
%                                        fcmat.mat, fcmat_cux.mat, fcmat_rbp.mat
%   fcmat_cux.mat, fcmat_rbp.mat         make_fc_layers.m <- the 24 sessions of
%                                        configs/layer_scans.csv (L4)
% The coupling of a pixel is the Spearman r between its SC and FC profiles
% (target columns: right hemisphere ipsilateral, left contralateral).

P = sfc.paths();
outDir = fileparts(P.fig3_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_3.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
fA = P.shared_areas;
A = load(fA,'ipind','cpind','ipbar','cpbar','area_name');
nIP = numel(A.ipind);
toMap = @(v) to_map(v,A.ipind,A.cpind);
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});

%% b: S-F coupling map, ipsilateral vs contralateral
fDist = P.sc_fc_dist_rs;
D = load(fDist,'target_dist','target_map');
coupling = 1 - D.target_dist(:);
coupling_map = 1 - D.target_map;
assert(isequaln(coupling_map,toMap(coupling)),'target_map is not the map of target_dist');
% area means of each hemisphere (legacy script_v3/script_fig_3.m)
area_ipsilateral = accumarray(A.ipbar(:),coupling(1:nIP),[26 1],@(x) mean(x,'omitnan'));
area_contralateral = accumarray(A.cpbar(:),coupling(nIP+1:end),[26 1],@(x) mean(x,'omitnan'));
r_hemisphere = corr(area_ipsilateral,area_contralateral);
area_name = A.area_name;
fb = P.fig3_coupling_map;
save(fb,'coupling_map','coupling','area_ipsilateral','area_contralateral','area_name')
sfc.write_manifest(fb,'producer',me, ...
    'inputs',made({fDist;fA},["scripts/process/calc_sc_fc_distance.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 3b: S-F coupling of each target pixel, Spearman r of its log10(SC) and group-mean FC (corrected) profiles over the 2,712 sources", ...
    'legend',struct('coupling_map',"the map drawn (114 x 114; right hemisphere ipsilateral, left contralateral; NaN off the cortex), colour range 0.4-1", ...
    'coupling',"the 5,420 target pixels, columns of the matrices in data/final/shared (1 - target_dist of sc_fc_dist_rs.mat)", ...
    'area_ipsilateral',"mean coupling of the ipsilateral pixels of each of the 26 areas (cortex_areas.mat ipbar)", ...
    'area_contralateral',"the same for the contralateral pixels (cpbar)",'area_name',"area of each row"));

%% c, d, e: split-half and leave-one-mouse-out maps (cal_local_coupling_*.m)
fSplit = P.local_coupling_splits; fLoso = P.local_coupling_loso; fBase = P.local_coupling_baseline;
Sp = load(fSplit,'target','membership');
L = load(fLoso,'target','stats','reference','training');
B = load(fBase,'target');
nSplit = size(Sp.membership,1);
% rho is indexed by the half that was tested: column k (k <= 20) holds half B's
% map, column k+20 holds half A's (cal_local_coupling_splits.m, stats).
mapB = Sp.target.rho(:,1:nSplit);
mapA = Sp.target.rho(:,nSplit+1:end);
group = B.target.rho;
assert(max(abs(group-coupling),[],'omitnan')<=1e-12 && isequal(isnan(group),isnan(coupling)), ...
    'the baseline map differs from the map of b');
r_split = arrayfun(@(k) corr(mapA(:,k),mapB(:,k)),(1:nSplit)');
nFold = size(L.target.rho,2);
% LOSO agreement: each held-out mouse's map against the map of the other 13
% mice's averaged FC on the same pairs (reference of cal_local_coupling_loso.m),
% as the Methods describe. Until 2026-11-18 against the group map of all 14, which includes
% the held-out mouse (r 0.7252 +/- 0.1011, now 0.6987 +/- 0.1028).
assert(size(L.reference.target.rho,2)==nFold && all(sum(L.training,2)==nFold-1) && ~any(diag(L.training)), ...
    'the LOSO reference maps are not leave-one-out');
r_loso = arrayfun(@(k) corr(L.target.rho(:,k),L.reference.target.rho(:,k),'Rows','complete'),(1:nFold)');

example = 6;
ids = L.stats.held_out;
half_a = join(ids(Sp.membership(example,:))," ");
half_b = join(ids(~Sp.membership(example,:))," ");
map_a = toMap(mapA(:,example)); map_b = toMap(mapB(:,example));
coupling_a = mapA(:,example); coupling_b = mapB(:,example);
target_area = [A.ipbar(:);A.cpbar(:)];
fc = P.fig3_split_half;
save(fc,'example','half_a','half_b','map_a','map_b','coupling_a','coupling_b','target_area')
sfc.write_manifest(fc,'producer',me, ...
    'inputs',made({fSplit;fLoso;fA},["scripts/process/cal_local_coupling_splits.m";"scripts/process/cal_local_coupling_loso.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 3c: S-F coupling maps of the two halves of split 6 (7 mice each, seed 20260907)", ...
    'legend',struct('example',"split drawn (of 20)",'half_a',"mice of half A",'half_b',"mice of half B", ...
    'map_a',"coupling map of half A (114 x 114), colour range 0.4-1",'map_b',"of half B", ...
    'coupling_a',"the 5,420 target pixels of half A (the scatter's x)",'coupling_b',"of half B (y)", ...
    'target_area',"area (1-26) of each target pixel; the scatter colours each by area_color of cortex_areas.mat"));

% d (since 2026-11-24, user): one held-out mouse against the map of the other
% 13 mice's averaged FC, the comparison of e's LOSO bar, as c shows one split.
% The mouse is M13, the user's choice (2026-11-24, "Use M13 for the fig.3d";
% earlier the same day M18, the best-agreeing mouse). M13 ranks 3rd of 14
% (r 0.8056; M22 0.8056, M18 0.8380). Until 2026-11-24, d showed the all-14
% group map against the mean of the 14 held-out maps (maps averaged).
heldout_mouse = 'M13';
iMouse = find(string(ids)==heldout_mouse);
assert(isscalar(iMouse),'held-out mouse %s is not one LOSO fold',heldout_mouse);
r_example = r_loso(iMouse);
coupling_other13 = L.reference.target.rho(:,iMouse);   % the other 13 mice's averaged FC, ranked on M13's pairs
coupling_heldout = L.target.rho(:,iMouse);
map_other13 = toMap(coupling_other13); map_heldout = toMap(coupling_heldout);
nBelow = nnz(coupling_heldout<0 | coupling_other13<0);   % outside the scatter's 0-1 range (user: keep c's range)
fd = P.fig3_loso;
save(fd,'heldout_mouse','r_example','map_other13','map_heldout','coupling_other13','coupling_heldout','target_area')
sfc.write_manifest(fd,'producer',me, ...
    'inputs',made({fLoso;fA},["scripts/process/cal_local_coupling_loso.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 3d: S-F coupling maps of held-out mouse "+heldout_mouse+" (the user's choice; LOSO r rank "+sum(r_loso>=r_example)+" of "+nFold+") and of the other 13 mice's averaged FC (since 2026-11-24; before, the all-14 group map and the mean of the 14 held-out maps)", ...
    'legend',struct('heldout_mouse',"the held-out mouse drawn",'r_example',"Pearson r of the two maps, "+heldout_mouse+"'s LOSO r in fig3e_map_agreement.csv", ...
    'map_other13',"coupling map of the 13 training mice's averaged FC, on "+heldout_mouse+"'s pairs (114 x 114), colour range 0.4-1",'map_heldout',"coupling map of "+heldout_mouse, ...
    'coupling_other13',"the 5,420 target pixels of map_other13 (the scatter's x)", ...
    'coupling_heldout',"of "+heldout_mouse+"'s map (y); the scatter's range is 0-1 as c's, so the "+nBelow+" pixels below 0 are not drawn", ...
    'target_area',"area (1-26) of each target pixel; the scatter colours each by area_color of cortex_areas.mat"));

agreement = table([repmat("split_half",nSplit,1);repmat("loso",nFold,1)], ...
    [string(1:nSplit)';ids(:)],num17([r_split;r_loso]),'VariableNames',{'analysis','unit','pearson_r'});
fe = P.fig3_agreement;
writetable(agreement,fe)
sfc.write_manifest(fe,'producer',me, ...
    'inputs',made({fSplit;fLoso;fBase},["scripts/process/cal_local_coupling_splits.m";"scripts/process/cal_local_coupling_loso.m";"scripts/process/cal_local_coupling_baseline.m"]), ...
    'is',"Fig. 3e: Pearson r between S-F coupling maps over the 5,420 target pixels", ...
    'legend',struct('analysis',"split_half: half A vs half B of each split; loso: each held-out mouse's map vs the map of the other 13 mice's averaged FC (since 2026-11-18; before, vs the all-14 group map)", ...
    'unit',"split number, or held-out mouse",'pearson_r',"Pearson r"));

%% f: R2 of log10(SC) on FC for each mouse of the three lines
fFit = P.fitting_layers;
R = load(fFit,'R2_camk','R2_cux','R2_rbp','p_anova','tbl_anova');
camk = readtable(P.scan_table,'TextType','string');
layer = readtable(P.layer_scan_table,'TextType','string');
mice = {unique(camk.subject_id,'stable'),unique(layer.subject_id(layer.line=="Cux2"),'stable'), ...
    unique(layer.subject_id(layer.line=="Rbp4"),'stable')};
r2 = {R.R2_camk(:),R.R2_cux(:),R.R2_rbp(:)};
lines = ["Camk2a","Cux2","Rbp4"];
assert(isequal(cellfun(@numel,mice),cellfun(@numel,r2)),'mice and R2 do not match');
layer_r2 = table(repelem(lines',cellfun(@numel,r2)'),vertcat(mice{:}),num17(vertcat(r2{:})), ...
    'VariableNames',{'line','mouse','r2'});
ff = P.fig3_layer_r2;
writetable(layer_r2,ff)
sfc.write_manifest(ff,'producer',me, ...
    'inputs',made({fFit;P.scan_table;P.layer_scan_table},["scripts/process/cal_sc_fc_fitting_layers.m";"";""]), ...
    'is',"Fig. 3f: adjusted R2 of fitlm(FC, log10(SC)) over all connections, for each mouse (mean of its two sessions, corrected signal)", ...
    'legend',struct('line',"Camk2a (full layer), Cux2 (layer 2/3), Rbp4 (layer 5)",'mouse',"mouse",'r2',"adjusted R2"));
F_anova = R.tbl_anova{2,5}; df_anova = [R.tbl_anova{2,3} R.tbl_anova{3,3}];

%% g: S-F coupling maps of the Cux2 and Rbp4 lines
fCux = P.sc_fc_dist_cux; fRbp = P.sc_fc_dist_rbp;
C = load(fCux,'target_map_cux'); Rb = load(fRbp,'target_map_rbp');
map_cux = 1 - C.target_map_cux; map_rbp = 1 - Rb.target_map_rbp;
fg = P.fig3_layer_maps;
save(fg,'map_cux','map_rbp')
sfc.write_manifest(fg,'producer',me, ...
    'inputs',made({fCux;fRbp},["scripts/process/calc_sc_fc_distance_layers.m";"scripts/process/calc_sc_fc_distance_layers.m"]), ...
    'is',"Fig. 3g: S-F coupling maps of the Cux2 (7 mice) and Rbp4 (5 mice) lines, Spearman r of SC and the line's mean FC per target pixel", ...
    'legend',struct('map_cux',"Cux2 (114 x 114), colour range 0.4-1",'map_rbp',"Rbp4"));

%% numbers cited with Figure 3
res1 = "Results, Fig. 3a-b paragraph ('The incomplete S-F coupling...')";
res2 = "Results, Fig. 3c-e paragraph ('We used both split-half...')";
res3 = "Results, Fig. 3f-g paragraph ('Intratelencephalic neurons...')";
fN = P.fig3_numbers;
numbers = [ ...
    "r_hemisphere","3b",res1+"; legend 3b","Pearson r = 0.89",num17(r_hemisphere),"data/final/fig3/fig3b_coupling_map.mat","Pearson r of area_ipsilateral and area_contralateral (26 areas)"; ...
    "coupling_ipsilateral","3b","not cited (supports 'weaker in the contralateral hemisphere')","",num17(mean(coupling(1:nIP),'omitnan')),"data/final/fig3/fig3b_coupling_map.mat","mean coupling of the ipsilateral target pixels"; ...
    "coupling_contralateral","3b","not cited (as above)","",num17(mean(coupling(nIP+1:end),'omitnan')),"data/final/fig3/fig3b_coupling_map.mat","mean coupling of the contralateral target pixels"; ...
    "n_splits","3c",res2+"; Methods; legend 3e","20 random splits",num17(nSplit),"data/final/fig3/fig3e_map_agreement.csv","split-half partitions"; ...
    "split_half_r_mean","3e",res2,"Pearson r = 0.91",num17(mean(r_split)),"data/final/fig3/fig3e_map_agreement.csv","mean Pearson r, split_half rows"; ...
    "split_half_r_sd","3e",res2,"0.04",num17(std(r_split)),"data/final/fig3/fig3e_map_agreement.csv","standard deviation, split_half rows"; ...
    "n_loso","3d",res2+"; legend 3e","n = 14 mice",num17(nFold),"data/final/fig3/fig3e_map_agreement.csv","held-out mice"; ...
    "loso_r_mean","3e",res2,"Pearson r = 0.70",num17(mean(r_loso)),"data/final/fig3/fig3e_map_agreement.csv","mean Pearson r, loso rows: held-out mouse vs the other 13 (printed 0.73 until 2026-11-18, vs the all-14 group)"; ...
    "loso_r_sd","3e",res2,"0.10",num17(std(r_loso)),"data/final/fig3/fig3e_map_agreement.csv","standard deviation, loso rows"; ...
    "r2_camk_mean","3f",res3,"Camk2 = 0.41",num17(mean(r2{1})),"data/final/fig3/fig3f_layer_r2.csv","mean R2, Camk2a"; ...
    "r2_camk_sd","3f",res3,"0.06",num17(std(r2{1})),"data/final/fig3/fig3f_layer_r2.csv","standard deviation, Camk2a"; ...
    "n_camk","3f",res3+"; legend 3f","n = 14",num17(numel(r2{1})),"data/final/fig3/fig3f_layer_r2.csv","Camk2a mice"; ...
    "r2_cux_mean","3f",res3,"Cux2 = 0.40",num17(mean(r2{2})),"data/final/fig3/fig3f_layer_r2.csv","mean R2, Cux2"; ...
    "r2_cux_sd","3f",res3,"0.05",num17(std(r2{2})),"data/final/fig3/fig3f_layer_r2.csv","standard deviation, Cux2"; ...
    "n_cux","3f",res3+"; legend 3f","n = 7",num17(numel(r2{2})),"data/final/fig3/fig3f_layer_r2.csv","Cux2 mice"; ...
    "r2_rbp_mean","3f",res3,"Rbp4 = 0.35",num17(mean(r2{3})),"data/final/fig3/fig3f_layer_r2.csv","mean R2, Rbp4"; ...
    "r2_rbp_sd","3f",res3,"0.10",num17(std(r2{3})),"data/final/fig3/fig3f_layer_r2.csv","standard deviation, Rbp4"; ...
    "n_rbp","3f",res3+"; legend 3f","n = 5",num17(numel(r2{3})),"data/final/fig3/fig3f_layer_r2.csv","Rbp4 mice"; ...
    "anova_f","3f",res3+"; legend 3f","F (2,23) = 1.57",num17(F_anova),"data/interim/sc_fc_fitting_layers.mat","one-way ANOVA of R2 across the three lines (anova1)"; ...
    "anova_df_between","3f",res3+"; legend 3f","2",num17(df_anova(1)),"data/interim/sc_fc_fitting_layers.mat","degrees of freedom between lines"; ...
    "anova_df_within","3f",res3+"; legend 3f","23",num17(df_anova(2)),"data/interim/sc_fc_fitting_layers.mat","degrees of freedom within lines"; ...
    "anova_p","3f",res3+"; legend 3f","p = 0.2303",num17(R.p_anova),"data/interim/sc_fc_fitting_layers.mat","p of the ANOVA"];
numbers = array2table(numbers,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me, ...
    'inputs',made({fb;fe;ff;fFit},[me;me;me;"scripts/process/cal_sc_fc_fitting_layers.m"]), ...
    'is',"Numbers cited with Figure 3, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(:,{'id','printed','value'}))

%% Local functions

function map = to_map(v,ipind,cpind)
% the 114 x 114 map of a vector over the target pixels (as sfc.map2brain)
im = zeros(114,114);
im([ipind;cpind]) = v;
map = rot90(im,-1);
map(map==0) = NaN;
end
