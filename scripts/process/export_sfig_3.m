%% Figure S3 source data (L2): data/final/sfig3
% Pipeline rule sfig3; paths from sfc.paths (configs/paths.json). It writes
% the data drawn in Fig. S3 and the numbers of the Supplementary Text "SC
% Directionality and S-F Coupling", each file with a provenance sidecar
% <file>.json (sfc.write_manifest). make_sfig_3.m draws from these files.
% Panel b is a schematic.
%
%
% Files:
%   sfig3a_individual_maps.mat   target S-F coupling map of each mouse (a)
%   sfig3c_maps.mat              source and target maps of the three lines (c)
%   sfig3d_similarity.csv        Pearson r between the lines' maps (d)
%   sfig3_spatial_null.csv       the null of the source coupling against Gradients 1-2
%   sfig3_numbers.csv            the numbers of the Supplementary Text and the r
%                                printed on panel c, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/sc_fc_dist_rs.mat   calc_sc_fc_distance.m (rule sc_fc_dist)
%   data/interim/sc_fc_dist_cux.mat, sc_fc_dist_rbp.mat
%       calc_sc_fc_distance_layers.m (rule sc_fc_dist_layers)
%   data/interim/gradient_maps_rs.mat   make_grads.m (rule gradients)
%   data/interim/coupling_phenotype_reproduction.mat
%       cal_coupling_phenotype_inputs.m (rule phenotype_inputs): the seven
%       properties of Fig. 4 by area
%   data/interim/cortex_index.mat   make_cortex_parcellation.m
%   configs/local_coupling_subjects.csv   the mice, in the order of targetDistance
% Source S-F coupling is 1 - source_dist (rows of SC and FC, the 2,712
% ipsilateral pixels); target is 1 - target_dist (columns, 5,420 pixels).
% Against the gradients, the spatial p randomises the source coupling map
% (20,000 Moran surrogates, ipsilateral basis, seed 1234; the published
% perm_source_dist), as every spatial p of the study randomises the S-F map.
% R2 is the adjusted R2 of the linear fit (sfc.rsquared), as in Fig. 4.

P = sfc.paths();
outDir = fileparts(P.sfig3_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_3.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input
fDist = P.sc_fc_dist_rs; fCux = P.sc_fc_dist_cux; fRbp = P.sc_fc_dist_rbp;
D = load(fDist,'source_dist','target_dist','source_map','target_map','source_dist_area','target_dist_area','targetDistance');
I = load(P.cortex_index,'ipind','cpind','ipbar','cpbar','target_mask');
nIP = numel(I.ipind);

%% a: each mouse's target S-F coupling map, as drawn
scans = readtable(P.scan_table,'TextType','string');
mice = unique(scans.subject_id,'stable');
assert(numel(mice)==size(D.targetDistance,2),'mice and targetDistance columns differ');
im2 = zeros(114*114,numel(mice));
im2([I.ipind; I.cpind],:) = D.targetDistance;
im2 = rot90(sfc.imT(im2'),-1);
im2(im2==0) = nan;
maps = 1 - im2;
fa = P.sfig3_individual;
save(fa,'maps','mice')
sfc.write_manifest(fa,'producer',me,'inputs',made({fDist;P.scan_table;P.cortex_index},["scripts/process/calc_sc_fc_distance.m";"";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Fig. S3a: target S-F coupling map of each Camk2 mouse (its mean FC of two sessions against the group SC)", ...
    'legend',struct('maps',"114 x 114 x 14, as drawn (rot90 of the topview frame), NaN off the 5,420 target pixels",'mice',"mouse of each map"));

%% c: source and target maps of the three lines
C = load(fCux,'source_map_cux','target_map_cux','source_dist_cux','target_dist_cux');
R = load(fRbp,'source_map_rbp','target_map_rbp','source_dist_rbp','target_dist_rbp');
lineNames = ["Camk2","Cux2","Rbp4"];
source_maps = 1 - cat(3,D.source_map,C.source_map_cux,R.source_map_rbp);
target_maps = 1 - cat(3,D.target_map,C.target_map_cux,R.target_map_rbp);
fc = P.sfig3_maps;
save(fc,'source_maps','target_maps','lineNames')
sfc.write_manifest(fc,'producer',me,'inputs',made({fDist;fCux;fRbp},["scripts/process/calc_sc_fc_distance.m";"scripts/process/calc_sc_fc_distance_layers.m";"scripts/process/calc_sc_fc_distance_layers.m"]), ...
    'is',"Fig. S3c: source (rows: output SC) and target (columns: input SC) S-F coupling maps of the Camk2, Cux2 and Rbp4 lines", ...
    'legend',struct('source_maps',"114 x 114 x 3 (Camk2, Cux2, Rbp4), as drawn; NaN off the 2,712 ipsilateral pixels", ...
    'target_maps',"114 x 114 x 3, as drawn; NaN off the 5,420 target pixels",'lineNames',"the lines, in the order of the third dimension"));

%% d: similarity of the lines' maps
S3 = [D.source_dist(:) C.source_dist_cux(:) R.source_dist_rbp(:)];
T3 = [D.target_dist(:) C.target_dist_cux(:) R.target_dist_rbp(:)];
rS = corr(S3); rT = corr(T3);
[a,b] = ndgrid(1:3,1:3);
sim = table([repmat("source",9,1); repmat("target",9,1)],[lineNames(a(:))'; lineNames(a(:))'],[lineNames(b(:))'; lineNames(b(:))'], ...
    num17([rS(:); rT(:)]),'VariableNames',{'map','line_a','line_b','pearson_r'});
fd = P.sfig3_similarity;
writetable(sim,fd)
sfc.write_manifest(fd,'producer',me,'inputs',made({fDist;fCux;fRbp},["scripts/process/calc_sc_fc_distance.m";"scripts/process/calc_sc_fc_distance_layers.m";"scripts/process/calc_sc_fc_distance_layers.m"]), ...
    'is',"Fig. S3d: Pearson r between the S-F coupling maps of the three lines, source and target", ...
    'legend',struct('map',"source (2,712 pixels) or target (5,420 pixels)",'line_a',"row of the matrix",'line_b',"column", ...
    'pearson_r',"Pearson r of the two maps (the diagonal is 1)"));

%% numbers of the Supplementary Text
src = 1 - double(D.source_dist(:)); tgt = 1 - double(D.target_dist(:));
G = load(P.gradients_rs,'gvectfc');
g = G.gvectfc(1:nIP,1:2);
mem = sfc.moran_basis(sfc.pixel_coords(I.ipind,size(I.target_mask.bitmap)));
seed = 1234; nPerm = 20000;
[rG,pG,nullR] = sfc.moran_test(src,g,mem,nPerm,seed);   % randomises the source coupling
r2G = [sfc.rsquared(g(:,1),src) sfc.rsquared(g(:,2),src)];
null = table(num17(nullR(:,1)),num17(nullR(:,2)),'VariableNames',{'null_r_gradient1','null_r_gradient2'});
fn = P.sfig3_null;
writetable(null,fn)
sfc.write_manifest(fn,'producer',me,'inputs',made({fDist;P.gradients_rs;P.cortex_index},["scripts/process/calc_sc_fc_distance.m";"scripts/process/make_grads.m";"scripts/process/make_cortex_parcellation.m"]), ...
    'is',"Spatial null of the source S-F coupling against Gradients 1-2: Spearman r of each gradient with 20,000 Moran surrogates of the source coupling (2,712 pixels, ipsilateral basis, seed 1234)", ...
    'legend',struct('null_r_gradient1',"surrogate r, Gradient 1; spatial p = (1 + #{|null r| >= |r|}) / 20,001",'null_r_gradient2',"surrogate r, Gradient 2"));

E = load(P.phenotype_reproduction,'in'); in = E.in;
sa = 1 - double(D.source_dist_area(:)); ta = 1 - double(D.target_dist_area(:));
where = "Supplementary Text, 'SC Directionality and S-F Coupling'";
sD = "data/interim/sc_fc_dist_rs.mat"; sC = "data/final/sfig3/sfig3c_maps.mat"; sG = "data/final/sfig3/sfig3_spatial_null.csv";
rows = [ ...
    "r_source_target","c","Fig. S3c (Camk2, below the maps); "+where,"Pearson r = 0.84",num17(corr(src,tgt(1:nIP))),sC,"Pearson r of source and target coupling over the 2,712 ipsilateral pixels"; ...
    "r2_source_target","c",where,"R2 = 0.71",num17(sfc.rsquared(src,tgt(1:nIP))),sC,"adjusted R2 of the linear fit"; ...
    "r_gradient2","",where,"Spearman r = -0.65",num17(rG(2)),sG,"Spearman r of source coupling and Gradient 2"; ...
    "r2_gradient2","",where,"R2 = 0.40",num17(r2G(2)),sG,"adjusted R2 of the linear fit of source coupling on Gradient 2"; ...
    "p_gradient2","",where,"spatial p < 0.01",num17(pG(2)),sG,"spatial p, 20,000 Moran surrogates of the source coupling"; ...
    "r_gradient1","",where,"Spearman r = 0.16",num17(rG(1)),sG,"Spearman r of source coupling and Gradient 1"; ...
    "r2_gradient1","",where,"R2 = 0.02",num17(r2G(1)),sG,"adjusted R2, Gradient 1"; ...
    "p_gradient1","",where,"spatial p = 0.56",num17(pG(1)),sG,"spatial p, Gradient 1"; ...
    "r_source_target_area","",where,"Pearson r = 0.73",num17(corr(sa,ta)),sD,"Pearson r of source and target coupling over the 26 areas (target: both hemispheres)"; ...
    "r2_source_target_area","",where,"R2 = 0.51",num17(sfc.rsquared(sa,ta)),sD,"adjusted R2 of the linear fit over the 26 areas"];

% the r printed on panel c, for each line (requested 2026-11-09; the legacy
% project computed them in scripts_v2/script_sfig_3.m and script_fig_3.m)
%   hemispheres (above each target map): the target coupling averaged into the
%     26 areas, ipsilateral pixels by ipbar against contralateral pixels by
%     cpbar, as Fig. 3b's r_hemisphere (export_fig_3.m). The printed Cux2 and
%     Rbp4 values came from the legacy regionwise.m, which labelled the 2,712
%     ipsilateral pixels with cpbar (2,708 labels): 0.8935 and 0.7265 as
%     printed; ipbar gives 0.90 and 0.64. Camk2's 0.89 used ipbar.
%   source vs target (below the maps): the 2,712 ipsilateral pixels, as
%     r_source_target above (Camk2).
srcL = 1 - double([D.source_dist(:) C.source_dist_cux(:) R.source_dist_rbp(:)]);
tgtL = 1 - double([D.target_dist(:) C.target_dist_cux(:) R.target_dist_rbp(:)]);
areaMean = @(v,label) accumarray(label(:),v,[26 1],@(x) mean(x,'omitnan'));
lineFile = ["data/interim/sc_fc_dist_rs.mat","data/interim/sc_fc_dist_cux.mat","data/interim/sc_fc_dist_rbp.mat"];
printedHemi = ["r = 0.89","r = 0.90","r = 0.64"];   % the revised panel (2026-11-09)
submittedHemi = ["0.89","0.89","0.73"];
printedST = ["","r = 0.81","r = 0.81"];   % Camk2's is r_source_target
for L = 1:3
    rH = corr(areaMean(tgtL(1:nIP,L),I.ipbar),areaMean(tgtL(nIP+1:end,L),I.cpbar));
    rows = [rows; "r_hemispheres_"+lower(lineNames(L)),"c","Fig. S3c ("+lineNames(L)+", above the target map; revised 2026-11-09)",printedHemi(L),num17(rH),lineFile(L), ...
        "Pearson r of the target coupling's 26 area means, ipsilateral (ipbar) vs contralateral (cpbar); submitted: "+submittedHemi(L)]; %#ok<AGROW>
    if L > 1
        rows = [rows; "r_source_target_"+lower(lineNames(L)),"c","Fig. S3c ("+lineNames(L)+", below the maps)",printedST(L),num17(corr(srcL(:,L),tgtL(1:nIP,L))),lineFile(L), ...
            "Pearson r of source and target coupling over the 2,712 ipsilateral pixels"]; %#ok<AGROW>
    end
end
% d: the target-map similarities printed in the lower triangle (2026-11-09);
% the upper triangle (source maps) prints none
pairs = [2 1; 3 1; 3 2]; printedD = ["0.75","0.80","0.59"];
for k = 1:3
    rows = [rows; "r_similarity_target_"+lower(lineNames(pairs(k,1)))+"_"+lower(lineNames(pairs(k,2))),"d","Fig. S3d (lower triangle)",printedD(k), ...
        num17(rT(pairs(k,1),pairs(k,2))),"data/final/sfig3/sfig3d_similarity.csv","Pearson r of the two lines' target coupling maps (5,420 pixels)"]; %#ok<AGROW>
end
cited = struct('oligodendrocyte_density',["-0.59","R2 = 0.12","uncorrected p < 0.05"],'t1t2',["-0.38","R2 = 0.05","uncorrected p = 0.0758"], ...
    'psd95_intensity',["-0.51","R2 = 0.12","uncorrected p < 0.05"],'sap102_density',["-0.19","R2 = -0.06","uncorrected p = 0.4700"]);   % the revised text (2026-11-09)
for k = 1:numel(in.panels)
    ph = string(in.panels(k).phenotype);
    y = in.panels(k).value(:); ok = isfinite(y);
    [rs,ps] = corr(sa(ok),y(ok),'Type','Spearman');
    r2s = sfc.rsquared(sa(ok),y(ok));
    if isfield(cited,ph), pr = cited.(ph); pr(1) = "Spearman r = "+pr(1); w = where; else, pr = ["","",""]; w = "not cited"; end
    rows = [rows; ...
        "r_"+ph,in.panels(k).panel,w,pr(1),num17(rs),sD,"Spearman r of the areas' source coupling and "+ph+" (n = "+nnz(ok)+")"; ...
        "r2_"+ph,in.panels(k).panel,w,pr(2),num17(r2s),sD,"adjusted R2 of the linear fit"; ...
        "p_"+ph,in.panels(k).panel,w,pr(3),num17(ps),sD,"uncorrected p of the Spearman r"]; %#ok<AGROW>
end
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig3_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fDist;fCux;fRbp;P.cortex_index;fc;fn;P.phenotype_reproduction}, ...
    ["scripts/process/calc_sc_fc_distance.m";"scripts/process/calc_sc_fc_distance_layers.m";"scripts/process/calc_sc_fc_distance_layers.m"; ...
    "scripts/process/make_cortex_parcellation.m";string(me);string(me);"scripts/process/cal_coupling_phenotype_inputs.m"]), ...
    'is',"Numbers of the Supplementary Text on SC directionality and the r printed on Fig. S3c, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel of Fig. S3 or of Fig. 4 (properties)", ...
    'cited_in',"where it is printed: the supplement or the text on panel c",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(numbers.printed~="",{'id','printed','value'}))
