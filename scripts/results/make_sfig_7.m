% Supplementary figure 7: rank-based S-F coupling, linear S-F R2 and the augmented model
%
% Draws only from the source data in data/final/sfig7, written by
% scripts/process/export_sfig_7.m, and saves to figures/rebuilt/sfig7
% (2026-11-08). The numbers are in sfig7_numbers.csv; tests/validation_sfig_7.m
% checks them. Panel d plots the connections of Fig. 2c (the old script drew an
% unseeded sample). e-f: the augmented model includes distance and the colour
% ranges are e 0-0.9 (both maps) and f 0-0.3 since 2026-11-18 (set by the user).

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig7');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','sfig7');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24; its Fig. S6): ticks in; b 15 pt, axis 1.5 pt; d 17 pt,
% axis 1 pt, box on (legacy .fig files); the matrices of c framed
axops = sfc.axops_submitted(15,1.5);
A = load(fullfile(shared,'cortex_areas.mat'),'area_color');

%% A: S-F R2 (SC only), as published; the rank-based coupling map is not in the
% article, so the lines that draw it are commented out
M = load(fullfile(src,'sfig7a_maps.mat'));
plt.imsc(M.r2_map,'clim',[0,0.8],'cm',magma);
colorbar off;
sfc.savepng('fc_sc_regress_r2.png',gcf,figDir)
%plt.imsc(M.coupling_map,'clim',[0.4,0.95],'cm',magma);
%colorbar off;
%sfc.savepng('fc_sc_regress_target_map.png',gcf,figDir)

%% B: S-F R2 vs S-F coupling
B = readtable(fullfile(src,'sfig7b_coupling_r2.csv'));
clear ops
ops.fitLine = 1;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.corrType = 'none';
ops.sz = 16;
ops.cm = A.area_color(B.area_index,:);
plt.scatter(B.sf_coupling,B.sf_r2,ops)
plt.setAx(gca,axops);
% Axes as in the previous submission (its Fig. S6b; user, 2026-11-18): tight to
% the data, x from the lowest coupling to the highest, y from the fit line at
% the lowest coupling (-0.075) to the highest R2 (0.90), ticks 0.4:0.2:0.8 and
% 0:0.2:0.8. The fixed [0.2 1] x [0 0.8] (since 2026-11-04) cut off the 253 pixels
% with R2 above 0.8 and the lower end of the fit line.
fit = polyfit(B.sf_coupling,B.sf_r2,1);
xlim([min(B.sf_coupling),max(B.sf_coupling)]);
ylim([polyval(fit,min(B.sf_coupling)),max(B.sf_r2)]);
xticks(0.4:0.2:0.8); yticks(0:0.2:0.8);
xlabel('S-F coupling (Spearman r)'); ylabel('S-F coupling (S-F R^2)')
sfc.savepdf('sf_r2_vs_sf_dist.png',gcf,figDir)

%% C: the SC-derived features
if sfc.has_files('Fig. S7c', fullfile(src, 'sfig7c_features.mat'), 'it is made only by the pipeline (export_sfig_7.m) and not shipped')
    C = load(fullfile(src,'sfig7c_features.mat'));
    ops.cm = plasma;
    ops.clim = [1,10];
    ops.ticks = 'off';
    ops.showcb = false;
    h = plt.mat(C.euclidean_distance_mm,ops); % unit mm
    colorbar off
    box on   % framed, as submitted (the 2025 plt.mat drew the matrix in a framed image axes; 2026-11-24)
    sfc.savepng('euclidean_distance.png',gcf,figDir);

    ops.clim = [5,15];   % shortest paths since 2026-11-09 (0-15.7; was [5,25] for the direct edge, 0.04-26.8)
    h = plt.mat(C.path_length,ops);
    colorbar off
    box on   % framed, as submitted
    sfc.savepng('path_length.png',gcf,figDir);

    ops.clim = [0,5];
    h = plt.mat(1000*C.communicability,ops);
    colorbar off
    box on   % framed, as submitted
    sfc.savepng('communicability.png',gcf,figDir);
    clear C
end

%% E-F: augmented S-F R2 and its gain over SC alone
% colour ranges widened 2026-11-18 (user; e 0-0.9, f 0-0.3): with distance in the
% augmented model (since 2026-11-18) 53% of e's pixels and 24% of f's sat at the old
% tops 0.8 and 0.2.
% e's two maps share one colour bar, so its SC-only map (a's right map) is drawn
% again at e's range; a keeps 0-0.8.
plt.imsc(M.r2_map,'clim',[0,0.9],'cm',magma);
colorbar off;
sfc.savepng('fc_sc_regress_r2_panel_e.png',gcf,figDir)
E = load(fullfile(src,'sfig7ef_maps.mat'));
plt.imsc(E.r2_augmented_map,'clim',[0,0.9],'cm',magma);
colorbar off;
sfc.savepng('fc_sc_regress_r2_full_model.png',gcf,figDir)
plt.imsc(E.r2_gain_map,'clim',[0,0.3],'cm',magma);
colorbar off;
sfc.savepng('fc_sc_regress_r2_full_model_incremental.png',gcf,figDir)

%% D: global models, SC alone and augmented (statistics in sfig7_numbers.csv)
D = readtable(fullfile(src,'sfig7d_global.csv'));
axops = sfc.axops_submitted(17,1);
ops.sz = 8;
ops.cm = viridis(256);
ops.fitLine = 1;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.corrType = 'none';
ops.colorStyle = 'density';
ops.showcb = false;   % no colour bar, as published (section C set it in the script as run)
for model = ["sc_only","sc_augmented"]
    ops.fig = plt.fig(300);
    h = plt.scatter(D.fc,D.("predicted_"+model),ops);
    colorbar off
    ylim([0,1])
    xlim([0,1])
    plt.setAx(gca,axops);
    box on
    xticks(0:0.5:1); yticks(0:0.5:1)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
    if model=="sc_only", name = 'sc_vs_fc_global_base_model.pdf'; else, name = 'sc_vs_fc_global_full_model.pdf'; end
    xlabel('Real FC'); ylabel('Predicted FC')
    sfc.savepdf(name,gcf,figDir)
end
