%% Figure 6 source data (L2): data/final/fig6
% Pipeline rule fig6; paths from sfc.paths (configs/paths.json). It writes the
% data drawn in Figure 6 and the numbers the text cites with it, each file
% with a provenance sidecar <file>.json (sfc.write_manifest). make_fig_6.m
% draws from these files.
%
%
% Files:
%   fig6a_gradient_maps.mat       Gradients 1-2 of the group FC, as drawn
%   fig6b_gradient_space.csv      each of the 5,420 target pixels: gradients and colour
%   fig6c_coupling_gradients.csv  the 2,712 imaged pixels: S-F coupling, Gradients 1-2
%   fig6c_spatial_null.csv        Spearman r of each gradient with 20,000 surrogates of coupling
%   fig6d_individual_r2.csv       each mouse: R2 of coupling on its Gradients 1-2, their variance
%   fig6e_human_sfc.mat           human atlas volume and S-F R2 of its cortical parcels
%   fig6f_cross_species.csv       the 26 areas: mouse and translated human S-F R2
%   fig6_numbers.csv              the numbers the text cites with Figure 6, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/gradient_maps_rs.mat  make_grads.m <- fcmat.mat, scmat.mat,
%       cortex_index.mat, configs/gradient_colors.csv (the colours of 6b,
%       chosen by hand)
%   data/interim/sc_fc_dist_rs.mat     calc_sc_fc_distance.m (Fig. 3); its
%       r2_target from cal_sf_r2.m
%   data/interim/cortex_index.mat      make_cortex_parcellation.m
%   data/final/shared/cortex_areas.mat export_connectivity.m
%   data/raw: TransBrain_Human_127atlas_2mm_symmetry.nii.gz, Human_SFC_r2.csv
%       (S-F R2 of Collins et al., 2024, re-parcelled), TransBrain_sfc_human2mouse.csv
%       (the same translated to the mouse areas with TransBrain) (L4)
%   data/final/cross_species_robustness.csv  cal_cross_species_robustness.m
%       (not yet a rule): the LORO range and spatial p of 6f
% 6c: Spearman r and adjusted R2 (sfc.rsquared) of coupling and each gradient;
% spatial p from 20,000 Moran surrogates of the S-F coupling map on the
% ipsilateral basis, seed 1234 (the Methods' null and the Fig. 5d set,
% 1 - perm_target_dist), (1 + #{|null r| >= |r|}) / 20,001. The published
% panel randomised each gradient instead (perm_gvectfc.mat); switched by the
% user on 2026-11-08 so that every spatial p randomises the S-F map.
% 6d: paired t-test, as the legend says.
% 6f: 21 areas, VISrl takes PTLp's value (user, 2026-10-01).

P = sfc.paths();
outDir = fileparts(P.fig6_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_6.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});
seed = 1234; nPerm = 20000;

fG = P.gradients_rs; fDist = P.sc_fc_dist_rs; fIdx = P.cortex_index; fA = P.shared_areas;
G = load(fG,'gmapfc','gvectfc','GM_fc','cm1');
A = load(fA,'ipind','cpind','ipbar','cpbar','area_name');
nIP = numel(A.ipind);
pixel = double([A.ipind(:); A.cpind(:)]);
area = double([A.ipbar(:); A.cpbar(:)]);
assert(isequal(size(G.gvectfc),[numel(pixel) 3]),'gradients and cortex_areas.mat differ in pixels');

%% a: Gradients 1-2 as drawn
gradient_maps = G.gmapfc(:,:,1:2);
fa = P.fig6_maps;
save(fa,'gradient_maps')
sfc.write_manifest(fa,'producer',me,'inputs',made({fG},"scripts/process/make_grads.m"), ...
    'is',"Fig. 6a: Gradients 1 and 2 of the group FC (mean of the 28 corrected resting-state sessions; BrainSpace, normalized angle kernel, PCA)", ...
    'legend',struct('gradient_maps',"114 x 114 x 2 maps as drawn (rot90 of the topview frame), NaN off the 5,420 target pixels; colour range -7 to 7"));

%% b: the gradient space
hemisphere = [repmat("ipsilateral",nIP,1); repmat("contralateral",numel(pixel)-nIP,1)];
b = table(pixel,hemisphere,area,num17(G.gvectfc(:,1)),num17(G.gvectfc(:,2)),num17(G.gvectfc(:,3)), ...
    num17(G.cm1(:,1)),num17(G.cm1(:,2)),num17(G.cm1(:,3)), ...
    'VariableNames',{'pixel','hemisphere','area_index','gradient1','gradient2','gradient3','color_r','color_g','color_b'});
fb = P.fig6_space;
writetable(b,fb)
sfc.write_manifest(fb,'producer',me,'inputs',made({fG;fA},["scripts/process/make_grads.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 6b: each of the 5,420 target pixels in the space of Gradients 1 and 2, with its colour (and the inset map)", ...
    'legend',struct('pixel',"linear index in the 114 x 114 frame (cortex_areas.mat ipind, then cpind; draw with rot90(map,-1))", ...
    'hemisphere',"ipsilateral (imaged) or contralateral",'area_index',"area (1-26)",'gradient1',"Gradient 1 (x)", ...
    'gradient2',"Gradient 2 (y)",'gradient3',"Gradient 3, not drawn", ...
    'color_r',"colour of the pixel (RGB, 0-1), by its position between the three peaks, chosen by hand (configs/gradient_colors.csv)", ...
    'color_g',"green",'color_b',"blue"));

%% c: S-F coupling against Gradients 1-2, with the spatial null
D = load(fDist,'target_dist','targetDistance','r2_target');
I = load(fIdx,'ipind','target_mask');
assert(isequal(double(I.ipind(:)),pixel(1:nIP)),'cortex_index.mat and cortex_areas.mat differ');
% the S-F coupling of the article (the Spearman r of SC and FC; see
% calc_sc_fc_distance.m) of the 2,712 right-hemisphere target pixels
coupling = 1 - double(D.target_dist(1:nIP))';
g = G.gvectfc(1:nIP,1:2);
c = table(pixel(1:nIP),area(1:nIP),num17(coupling),num17(g(:,1)),num17(g(:,2)), ...
    'VariableNames',{'pixel','area_index','sf_coupling','gradient1','gradient2'});
fc = P.fig6_coupling;
writetable(c,fc)
sfc.write_manifest(fc,'producer',me,'inputs',made({fDist;fG;fA},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_grads.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 6c: S-F coupling and Gradients 1-2 of the 2,712 imaged target pixels", ...
    'legend',struct('pixel',"linear index (cortex_areas.mat ipind)",'area_index',"area (1-26); the scatter colours each by area_color of cortex_areas.mat", ...
    'sf_coupling',"S-F coupling (1 - target_dist), the x of both scatters",'gradient1',"Gradient 1 (y, left)",'gradient2',"Gradient 2 (y, right)"));

mem = sfc.moran_basis(sfc.pixel_coords(I.ipind,size(I.target_mask.bitmap)));
r = zeros(2,1); r2 = r;
for k = 1:2
    r(k) = corr(g(:,k),coupling,'Type','Spearman');
    r2(k) = sfc.rsquared(g(:,k),coupling);
end
% one surrogate set of coupling for both gradients
[rk,pSpatial,nullR] = sfc.moran_test(coupling,g(:,1:2),mem,nPerm,seed);
assert(max(abs(rk(:)-r))<=1e-12,'moran_test r differs from corr');
pSpatial = pSpatial(:);
null = table(num17(nullR(:,1)),num17(nullR(:,2)),'VariableNames',{'null_r_gradient1','null_r_gradient2'});
fn = P.fig6_null;
writetable(null,fn)
sfc.write_manifest(fn,'producer',me,'inputs',made({fDist;fG;fIdx},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_grads.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. 6c spatial null: Spearman r of each gradient with each of 20,000 Moran spectral surrogates of S-F coupling (2,712 imaged pixels, inverse-distance basis of their pixel positions, singleton procedure, seed 1234; the Fig. 5d set)", ...
    'legend',struct('null_r_gradient1',"surrogate r, Gradient 1; spatial p = (1 + #{|null r| >= |r|}) / 20,001", ...
    'null_r_gradient2',"surrogate r, Gradient 2"));

%% d: each mouse's coupling against its own gradients
scans = readtable(P.scan_table,'TextType','string');
mice = unique(scans.subject_id,'stable');
nMouse = numel(G.GM_fc);
assert(numel(mice)==nMouse && size(D.targetDistance,2)==nMouse,'mice differ between the gradients and the coupling maps');
r2Mouse = zeros(nMouse,2); variance = zeros(nMouse,2);
for kk = 1:nMouse
    gm = G.GM_fc{kk};
    for k = 1:2
        r2Mouse(kk,k) = sfc.rsquared(gm.gradients{1}(1:nIP,k),D.targetDistance(1:nIP,kk)');
    end
    lam = gm.lambda{1}(:);
    variance(kk,:) = 100*lam(1:2)'/sum(lam);
end
[~,pPaired,~,st] = ttest(r2Mouse(:,1),r2Mouse(:,2));
[~,pOld] = ttest([r2Mouse(:,1);r2Mouse(:,2)]);   % the test of the old make_fig_6.m
top2 = sum(variance,2);
dT = table(mice,num17(r2Mouse(:,1)),num17(r2Mouse(:,2)),num17(variance(:,1)),num17(variance(:,2)), ...
    'VariableNames',{'mouse','r2_gradient1','r2_gradient2','variance_gradient1','variance_gradient2'});
fd = P.fig6_individual;
writetable(dT,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({fG;fDist;P.scan_table},["scripts/process/make_grads.m";"scripts/process/calc_sc_fc_distance.m";""]), ...
    'is',"Fig. 6d: for each mouse, the adjusted R2 of its S-F coupling map on its own Gradients 1 and 2 (2,712 imaged pixels), and the variance its gradients explain (Fig. 6a text)", ...
    'legend',struct('mouse',"mouse (configs/local_coupling_subjects.csv); FC and coupling are the mean of its two sessions", ...
    'r2_gradient1',"adjusted R2 of the linear fit of the mouse's S-F distance (1 - coupling) on its Gradient 1 (sfc.rsquared; the bars and points)", ...
    'r2_gradient2',"the same for Gradient 2",'variance_gradient1',"percent of the variance explained by the mouse's Gradient 1 (BrainSpace lambda)", ...
    'variance_gradient2',"percent explained by its Gradient 2"));

%% e: human S-F R2 (Collins et al., 2024) on the TransBrain atlas
fAtlas = P.human_atlas; fHuman = P.human_sfc_r2;
atlas = niftiread(fAtlas);
H = readtable(fHuman,'TextType','string');
nParcel = 105;   % the cortical parcels drawn, as published
parcel_r2 = H.sfcr2(1:nParcel);
parcel_name = H.Name(1:nParcel);
fe = P.fig6_human;
save(fe,'atlas','parcel_r2','parcel_name')
sfc.write_manifest(fe,'producer',me,'inputs',made({fAtlas;fHuman},["";""]), ...
    'is',"Fig. 6e: regional S-F R2 of the human cortex (Collins et al., 2024, re-parcelled to the TransBrain human atlas)", ...
    'legend',struct('atlas',"label volume of the TransBrain human atlas (2 mm, MNI152, symmetric); the panel draws the isosurface of atlas > 0, each vertex in the colour of its parcel's S-F R2", ...
    'parcel_r2',"S-F R2 of parcels 1-105 (the voxels of label j take parcel_r2(j); other labels have none)", ...
    'parcel_name',"name of each parcel"));

%% f: mouse against translated human S-F R2, 21 areas
fT = P.human2mouse_sfc_r2; fX = P.cross_species;
Tm = readtable(fT,'TextType','string');
human_area = Tm.Var1;
assert(human_area(17)=="PTLp",'row 17 of the TransBrain table is not PTLp');
name = human_area; name(name=="PTLp") = "VISrl";   % VISrl takes PTLp's value, as Fig. 4
[has,at] = ismember(lower(string(A.area_name(:))),lower(name));
human = nan(26,1); human(has) = Tm.sfcr2(at(has));
source = strings(26,1); source(has) = human_area(at(has));
mouse = zeros(26,1);
r2t = double(D.r2_target(:));
for jj = 1:26, mouse(jj) = mean(r2t(area==jj),'omitnan'); end
used = isfinite(human);
[rF,pF] = corr(human(used),mouse(used),'Type','Spearman');
r2F = sfc.rsquared(mouse,human);
X = readtable(fX,'TextType','string');
XC = X(X.support=="ptlp21" & X.statistic=="rank_coupling",:);
X = X(X.support=="ptlp21" & X.statistic=="sf_r2",:);
assert(height(X)==1 && X.n==nnz(used) && abs(X.r-rF)<=1e-12,'cross_species_robustness.csv differs from the 21-area association');
% The same comparison with the rank-based S-F coupling of the primary analysis
% in place of the mouse S-F R2 (user, 2026-11-11: kept in the pipeline "in case
% we need it", not reported: r 0.43, p 0.055, spatial p 0.17).
ct = 1 - double(D.target_dist(:));
coupling_area = zeros(26,1);
for jj = 1:26, coupling_area(jj) = mean(ct(area==jj),'omitnan'); end
[rC,pC] = corr(human(used),coupling_area(used),'Type','Spearman');
assert(height(XC)==1 && XC.n==nnz(used) && abs(XC.r-rC)<=1e-12,'cross_species_robustness.csv differs from the rank-coupling association');
f = table((1:26)',string(A.area_name(:)),num17(mouse),num17(coupling_area),num17(human),source,used, ...
    'VariableNames',{'area_index','acronym','mouse_sf_r2','mouse_sf_coupling','human_sf_r2','human_area','used'});
ff = P.fig6_cross_species;
writetable(f,ff)
sfc.write_manifest(ff,'producer',me,'inputs',made({fT;fDist;fA},["";"scripts/process/calc_sc_fc_distance.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 6f: S-F R2 of the 26 mouse areas against the human S-F R2 translated to them with TransBrain (21 areas with a value)", ...
    'legend',struct('area_index',"row of the areas in cortex_areas.mat; the scatter colours each by its area_color",'acronym',"area", ...
    'mouse_sf_r2',"mean S-F R2 (adjusted R2 of FC on log10 SC, r2_target) of the area's target pixels, both hemispheres (x)", ...
    'mouse_sf_coupling',"mean rank-based S-F coupling (1 - target_dist) of the area's target pixels, both hemispheres; not drawn, not reported", ...
    'human_sf_r2',"translated human S-F R2 (y); NaN: TransBrain has no value for the area",'human_area',"TransBrain area whose value is used (VISrl takes PTLp's)", ...
    'used',"area in the correlation"));

%% numbers cited with Figure 6
resA = "Results, Fig. 6a-b paragraph ('In humans, regional variation...')";
resC = "Results, Fig. 6c-d paragraph ('Consistent with this interpretation...')";
resF = "Results, Fig. 6e-f paragraph ('Our findings so far suggest...')";
sC = "data/final/fig6/fig6c_coupling_gradients.csv"; sN = "data/final/fig6/fig6c_spatial_null.csv";
sD = "data/final/fig6/fig6d_individual_r2.csv"; sF = "data/final/fig6/fig6f_cross_species.csv"; sX = "data/final/cross_species_robustness.csv";
numbers = [ ...
    "variance_top2_mean","a",resA,"50%",num17(mean(top2)),sD,"mean over the mice of the variance explained by Gradients 1 and 2 together (percent)"; ...
    "variance_top2_sd","a",resA,"4%",num17(std(top2)),sD,"its standard deviation"; ...
    "r_gradient2","c",resC+"; panel 6c","Spearman r = -0.65",num17(r(2)),sC,"Spearman r of sf_coupling and gradient2"; ...
    "r2_gradient2","c",resC+"; panel 6c","R2 = 0.34",num17(r2(2)),sC,"adjusted R2 of the linear fit (sfc.rsquared)"; ...
    "p_gradient2","c",resC,"spatial p < 0.001",num17(pSpatial(2)),sN,"spatial p of Gradient 2, 20,000 Moran surrogates of S-F coupling"; ...
    "p_gradient2_panel","c","panel 6c","Spatial p < 0.001",num17(pSpatial(2)),sN,"as p_gradient2 (submitted panel: 0.0043)"; ...
    "r_gradient1","c",resC+"; panel 6c","Spearman r = 0.05",num17(r(1)),sC,"Spearman r of sf_coupling and gradient1"; ...
    "r2_gradient1","c",resC+"; panel 6c","R2 = 0.01",num17(r2(1)),sC,"adjusted R2 of the linear fit"; ...
    "p_gradient1","c",resC,"spatial p = 0.7171",num17(pSpatial(1)),sN,"spatial p of Gradient 1, 20,000 Moran surrogates of S-F coupling"; ...
    "p_gradient1_panel","c","panel 6c","Spatial p = 0.7171",num17(pSpatial(1)),sN,"as p_gradient1 (submitted panel: 0.76)"; ...
    "n_mice","c",resC,"n = 14",num17(nMouse),sD,"mice"; ...
    "n_pixels","c","not cited","",num17(nIP),sC,"imaged target pixels"; ...
    "r2_mouse_gradient2_mean","d",resC,"R2 = 0.16",num17(mean(r2Mouse(:,2))),sD,"mean of r2_gradient2"; ...
    "r2_mouse_gradient2_sd","d",resC,"0.12",num17(std(r2Mouse(:,2))),sD,"standard deviation of r2_gradient2"; ...
    "r2_mouse_gradient1_mean","d",resC,"R2 = 0.03",num17(mean(r2Mouse(:,1))),sD,"mean of r2_gradient1"; ...
    "r2_mouse_gradient1_sd","d",resC,"0.03",num17(std(r2Mouse(:,1))),sD,"standard deviation of r2_gradient1"; ...
    "p_paired","d",resC+"; legend 6d","p < 0.01",num17(pPaired),sD,"paired t-test of r2_gradient1 and r2_gradient2"; ...
    "t_paired","d","not cited","",num17(st.tstat),sD,"its t (df "+st.df+")"; ...
    "p_old_script","d","not cited","",num17(pOld),sD,"the old make_fig_6.m test: one-sample t-test of the 28 values together"; ...
    "n_areas_cross","f",resF+"; legend 6f","n = 21",num17(nnz(used)),sF,"areas with a translated human value"; ...
    "r_cross","f",resF+"; panel 6f","Spearman r = 0.49",num17(rF),sF,"Spearman r of mouse_sf_r2 and human_sf_r2"; ...
    "r2_cross","f",resF+"; panel 6f","R2 = 0.13",num17(r2F),sF,"adjusted R2 of the linear fit"; ...
    "p_cross","f",resF,"p < 0.03",num17(pF),sF,"Spearman p"; ...
    "loro_min_cross","f",resF+" (LORO: Spearman r = 0.42-0.59)","0.42",num17(X.loro_min),sX,"smallest r when one area is left out (21-area support)"; ...
    "loro_max_cross","f",resF+" (LORO, as above)","0.59",num17(X.loro_max),sX,"largest r when one area is left out"; ...
    "p_spatial_cross","f",resF,"spatial p-value > 0.14",num17(X.p_spatial),sX,"spatial p: 20,000 Moran surrogates of the mouse S-F R2 map over the 5,420 target pixels, averaged into areas"; ...
    "r_cross_coupling","f","not cited","",num17(rC),sF,"Spearman r of mouse_sf_coupling (rank-based S-F coupling) and human_sf_r2, 21 areas"; ...
    "p_cross_coupling","f","not cited","",num17(pC),sF,"its Spearman p"; ...
    "p_spatial_cross_coupling","f","not cited","",num17(XC.p_spatial),sX,"its spatial p: 20,000 Moran surrogates of the coupling map (perm_target_dist_bi), averaged into areas"; ...
    "loro_min_cross_coupling","f","not cited","",num17(XC.loro_min),sX,"its smallest r when one area is left out"; ...
    "loro_max_cross_coupling","f","not cited","",num17(XC.loro_max),sX,"its largest r when one area is left out"];
numbers = array2table(numbers,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.fig6_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fc;fn;fd;ff;fX},[string(me);string(me);string(me);string(me);"scripts/process/cal_cross_species_robustness.m"]), ...
    'is',"Numbers cited with Figure 6, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(:,{'id','printed','value'}))
