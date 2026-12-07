% Script used to generate main figure 3
% Draws only from the source data in data/final/fig3 and data/final/shared,
% written by scripts/process/export_fig_3.m and export_connectivity.m, and
% saves the panels to figures/rebuilt/fig3. Panel a is a schematic.
% The layer scatter plots (Fig. S2) moved out with the old sections below
% panel g; they wait for Fig. S2.

%% get paths
sfc.get_paths;
src = fullfile(workpath.resfld,'fig3');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','fig3');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes in the submitted style (2026-11-24): ticks in, each panel's font and axis width
% (tests/axis_style_reference.csv). C and D are panels of the revision, drawn as the 2025
% plt.scatter drew the submitted scatters: 15 pt, axis 1.5 pt.
axops = sfc.axops_submitted(15,1.5);
C = load(fullfile(shared,'cortex_areas.mat'),'area_color');

%% B: pixel-wise S-F coupling map (r of the area means in fig3_numbers.csv)
Bm = load(fullfile(src,'fig3b_coupling_map.mat'),'coupling_map');
plt.imsc(Bm.coupling_map,'clim',[0.4 1],'cm',kindlmann); colorbar off;
sfc.savepng('sfc_target',gcf,figDir)

%% C: split-half analysis on S-F coupling (example split)
Sc = load(fullfile(src,'fig3c_split_half.mat'));
plt.imsc(Sc.map_a,'clim',[0.4 1],'cm',kindlmann);
colorbar off
sfc.savepng('split_halfA',gcf,figDir)

plt.imsc(Sc.map_b,'clim',[0.4 1],'cm',kindlmann);
colorbar off
sfc.savepng('split_halfB',gcf,figDir)

clear ops
ops.identityLine = 1;
ops.corrType = 'none';
ops.sz = 16;
ops.cm = C.area_color(Sc.target_area,:);
ops.fig = plt.fig([300,300]);
xlim([0 1]); ylim([0 1])
plt.scatter(Sc.coupling_a,Sc.coupling_b,ops)
plt.setAx(gca,axops);
xticks(0:0.5:1); yticks(0:0.5:1)   % both axes as the submitted scatters' sparse ticks (automatic y: 0:0.2:1); set so the export keeps them
xlabel('S-F coupling (half A)'); ylabel('S-F coupling (half B)')
sfc.savepdf('sfc_split_half_scatter',gcf,figDir)

%% D: LOSO analysis on S-F coupling (example held-out mouse)
% Since 2026-11-24 (user): held-out mouse M13 against the map of the other 13
% mice's averaged FC, drawn as C. New file names, so the assembled figure keeps
% the old panels (imsc-sfc_group, imsc-sfc_heldout, scatter-sfc_loso_scatter:
% the all-14 group map and the mean held-out map) until they are replaced there.
% The scatter keeps C's range, 0-1 (user, 2026-11-24): M13's 81 pixels below 0
% are not drawn.
Ld = load(fullfile(src,'fig3d_loso.mat'));
clear ops
plt.imsc(Ld.map_other13,'clim',[0.4 1],'cm',kindlmann);
colorbar off
sfc.savepng('sfc_loso_other13',gcf,figDir)

plt.imsc(Ld.map_heldout,'clim',[0.4 1],'cm',kindlmann);
colorbar off
sfc.savepng('sfc_loso_heldout_mouse',gcf,figDir)

ops.identityLine = 1;
ops.corrType = 'none';
ops.sz = 16;
ops.cm = C.area_color(Ld.target_area,:);
ops.fig = plt.fig([300,300]);
xlim([0 1]); ylim([0 1])
plt.scatter(Ld.coupling_other13,Ld.coupling_heldout,ops)
plt.setAx(gca,axops);
xticks(0:0.5:1); yticks(0:0.5:1)   % as c
xlabel('S-F coupling (group)'); ylabel('S-F coupling (held-out)')
sfc.savepdf('sfc_loso_example_scatter',gcf,figDir)

%% E: Pearson r between maps, split halves and LOSO
E = readtable(fullfile(src,'fig3e_map_agreement.csv'),'TextType','string');
axops = sfc.axops_submitted(17,1);   % a panel of the revision, as F beside it (submitted 3c: 17 pt, axis 1 pt)
clear ops
ops.faceColor = [187 187 187; 0 119 187]/255;
ops.edgeColor = ops.faceColor;
ops.faceAlpha = 0.3;
ops.edgeWidth = 2;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
ops.EBLineWidth = 2;
ops.dotSize = 20;
ops.fig = plt.fig([200,300]);
plt.bars({E.pearson_r(E.analysis=="split_half"),E.pearson_r(E.analysis=="loso")},ops);
ylim([0 1]); yticks(0:0.5:1)
% ylabel('Pearson r between coupling maps')  % left: split halves, right: LOSO vs the other 13 (since 2026-11-18)
plt.setAx(gca,axops);
yticks(0:0.5:1)
ylabel('Pearson r')
sfc.savepdf('sfc_pearson_comparison',gcf,figDir)

%% F: goodness of fit across the three lines (ANOVA in fig3_numbers.csv)
F = readtable(fullfile(src,'fig3f_layer_r2.csv'),'TextType','string');
axops = sfc.axops_submitted(17,1);   % as submitted (its 3c; legacy .fig and PNG: 17 pt, axis 1 pt)
clear ops
ops.faceColor = TolCM([1 3 4],:)/255;
ops.edgeColor = ops.faceColor;
ops.faceAlpha = 0.3;
ops.edgeWidth = 2;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
ops.EBLineWidth = 2;
% Dots as in the previous submission (user, 2026-11-17; error bars removed 2026-11-18,
% no sideways spread): each mouse an open grey circle, size 15, in one
% column. The current ezPlot spreads more than 5 unpaired points, so they
% are drawn here.
ops.showIdv = false;
ops.fig = plt.fig(300);
d = {F.r2(F.line=="Camk2a"),F.r2(F.line=="Cux2"),F.r2(F.line=="Rbp4")};
plt.bars(cellfun(@(x) x',d,'UniformOutput',false),ops);
hold on
xPos = xticks;   % the bar positions
for g = 1:numel(d)
    scatter(xPos(g)*ones(numel(d{g}),1),d{g},15,[0.4 0.4 0.4],'LineWidth',1)
end
hold off
plt.setAx(gca,axops);
yticks(0:0.2:0.6)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
ylabel('Single-subject R^2')
sfc.savepdf('linear_fit_r_squared_layers',gcf,figDir)

%% G: S-F coupling maps for each layer line
G = load(fullfile(src,'fig3g_layer_maps.mat'));
plt.imsc(G.map_cux,'clim',[0.4 1],'cm',kindlmann); colorbar off;
sfc.savepng('sfc_target_cux',gcf,figDir)

plt.imsc(G.map_rbp,'clim',[0.4 1],'cm',kindlmann); colorbar off;
sfc.savepng('sfc_target_rbp',gcf,figDir)
