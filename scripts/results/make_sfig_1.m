% Supplementary figure 1: robustness of the SC construction (panels d-f)
%
% Panels d-f draw only from the source data in data/final/sfig1, written by
% scripts/process/export_sfig_1.m, and save to figures/rebuilt/sfig1.
% The numbers are in sfig1_numbers.csv; tests/validation_sfig_1.m checks them.
% Panels a-c are in make_sfig_1_abc.m, unrun.
%
% Since 2026-11-25 the panels as assembled in sFig1.ai:
%   d  how similar the SC matrices of the 26 recipes are: the 325 pairs'
%      Spearman r, as a histogram (bars; lines as Fig. 1e until the user chose
%      bars, 2026-11-25)
%   e  the same for their S-F coupling maps (Pearson r)
%   f  the coupling maps of the recipe used and of no Gaussian kernel, as Fig. 3b
% Until then d was the recipes' global SC-FC correspondence (a scatter) and e the
% maps of Recipes A and B with their scatter.

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig1');
figDir = fullfile('figures','rebuilt','sfig1');
if ~exist(figDir,'dir'), mkdir(figDir); end

%% D-E: the 325 recipe pairs, histograms (bars)
% Bars, few bins (user, 2026-11-25: "let's use bar version. do not need too
% much bins"; lines as Fig. 1e before): 8 bins of 0.005 over r 0.96-1, the
% share of the 325 pairs in each. One distribution per panel, so bars: lines
% suit overlaid distributions (Fig. 1e), and here would put the last bin's
% point at r = 1. The two panels are compared together, so they share both
% axes (probability 0-1). Coloured (user, 2026-11-25): d blue (TolCM 1), e red
% (TolCM 5). Axes as Fig. 1e, the submitted panel of the same kind (a
% distribution of r): 16 pt, axis 1.5 pt, ticks in; no axis labels (set in the
% assembled figure).
Pr = readtable(fullfile(src,'sfig1de_recipe_pairs.csv'),'TextType','string');
cm = TolCM([1 5],:)/255;
edges = 0.96:0.005:1; edges(end) = 1;
panels = {Pr.sc_spearman_r,cm(1,:),'sc_recipe_similarity'; Pr.map_pearson_r,cm(2,:),'sfc_map_recipe_similarity'};
xlab = {{'Spearman r','of SC'},{'Pearson r of','S-F coupling map'}};
for k = 1:2
    clear ops
    ops.bins = edges;
    ops.normalization = 'probability';
    ops.faceColor = panels{k,2};
    ops.faceAlpha = 1;
    ops.edgeColor = [1 1 1];   % white edges keep the bins apart
    ops.edgeWidth = 1;
    ops.plotMedian = 0;
    ops.fig = plt.fig([300,300]);
    plt.hist(panels{k,1},ops);
    plt.setAx(gca,sfc.axops_submitted(16,1.5));
    xlim([0.96 1]); xticks([0.96 0.98 1]); ylim([0 1]); yticks(0:0.2:1)   % set so the export keeps them
    set(gca,'Layer','top')   % the axis over the bars' white edges (empty bins draw them on the x axis)
    xlabel(xlab{k}); ylabel('Probability')
    sfc.savepdf(panels{k,3},gcf,figDir)
end

%% F: the coupling maps of the recipe used and of no Gaussian kernel, as Fig. 3b
% Their Pearson r is map_used_no_kernel_r of sfig1_numbers.csv.
F = load(fullfile(src,'sfig1f_maps.mat'),'maps','map_label');
names = ["used","no_kernel"];
for j = 1:2
    plt.imsc(F.maps(:,:,j),'clim',[0.4 1],'cm',kindlmann); colorbar off;
    sfc.savepng("sfc_map_"+names(j),gcf,figDir)
end
