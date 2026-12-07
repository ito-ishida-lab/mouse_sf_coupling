% Supplementary figure 6: SC gradients and the split-half test of Fig. 6c
%
% Draws only from the source data in data/final/sfig6 and data/final/shared,
% written by scripts/process/export_sfig_6.m and export_connectivity.m, and
% saves to figures/rebuilt/sfig6 (2026-11-08). The numbers, with the
% r and spatial p printed on panels a and c (2026-11-09), are in
% sfig6_numbers.csv; tests/validation_sfig_6.m checks them. Panel d follows
% Fig. 6d (each mouse's pixels with a value; paired t-test). The old section G
% (T1w/T2w against oligodendrocyte density) is not part of the paper.

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig6');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','sfig6');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24; its Fig. S5): ticks in, each panel's font and axis width
% from the legacy .fig files: b 14 pt / 1 pt, c 15 / 1.5, d 13 / 1. Panels of the revision as the
% submitted panel of the same kind: e as d, f as c.
A = load(fullfile(shared,'cortex_areas.mat'),'area_color');

%% A: gradients of FC and SC
M = load(fullfile(src,'sfig6a_gradient_maps.mat'));
ops.layout = [1,3,0.1,0];
ops.cm = cmbkr(128);
ops.clim = [-7,7];
ops.fig = plt.fig([600,200]);
plt.montage(M.fc_maps,ops)
colorbar off
sfc.savepng('functional_gradient_ca_data_top3.png',gcf,figDir)

%%
ops.fig = plt.fig([600,200]);
plt.montage(M.sc_maps,ops)
colorbar off
sfc.savepng('structural_gradient_top3.png',gcf,figDir)

%% B: variance explained by the top 20 gradients
L = readtable(fullfile(src,'sfig6b_lambda.csv'),'TextType','string');
lamda = L{:,startsWith(L.Properties.VariableNames,"fc_")};
clear ops2
cm = [238 119 51;51 187 238]/255;
ops2.xTick = 1:20;
ops2.type = 'line';
ops2.lineWidth = 2;
ops2.lineColor = cm(1,:);
ops2.fig = plt.fig(300);
ops2.errorType = 'sd';
ops2.EBLineWidth = 2;
ops2.marker = 'o';
ops2.markerSize = 6;
plt.lines(lamda,ops2);
hold on
plot(1:20,L.sc,'LineWidth',2,'Color',cm(2,:),'Marker','o','MarkerSize',6)
box off
plt.setAx(gca,sfc.axops_submitted(14,1));
xticks(0:10:20); yticks(0:10:30)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('Grad. #'); ylabel('% Explained variance')
sfc.savepdf('gradient_lambda.pdf',gcf,figDir)

%% C: S-F coupling against SC Gradients 1-2
C = readtable(fullfile(src,'sfig6c_coupling_sc_gradients.csv'));
clear ops ops2
axops = sfc.axops_submitted(15,1.5);
ops.sz = 12;
ops.fitLine = true;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.corrType = 'none';
ops.showText = 0;
ops.fontSize = 15;
ops.cm = A.area_color(C.area_index,:);
for k = 1:2
    ops.fig = plt.fig([300,300]);
    h = plt.scatter(C.sf_coupling,C.("sc_gradient"+k),ops);
    ylim([-6,6])
    xlim([0.4,1])
    plt.setAx(gca,axops);
    xticks(0.4:0.2:1); yticks(-6:2:6)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
    xlabel('S-F coupling'); ylabel("SC-Grad." + k)
    sfc.savepdf(sprintf('scg%d_vs_scfc_dist.pdf',k),gcf,figDir);
end

%% D: each mouse's coupling against the SC gradients
D = readtable(fullfile(src,'sfig6d_individual_r2.csv'),'TextType','string');
cm = [51 187 238;0 153 136]/255;
ops.lineWidth = 2;
ops.alpha = 0.3;
ops.faceColor = cm;
ops.faceAlpha = 0.2;
ops.edgeColor = cm;
ops.edgeWidth = 2;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
% Dots as in the previous submission (its Fig. S5d; user, 2026-11-17; error bars removed 2026-11-18:
% no sideways spread, no pairing lines): each mouse an open
% grey circle, size 40, in one column, drawn here because the current
% ezPlot spreads more than 5 unpaired points.
ops.paring = false;
ops.showIdv = false;
ops.fig = plt.fig([250, 250]);
d = {D.r2_sc_gradient1,D.r2_sc_gradient2};
h = plt.bars(cellfun(@(x) x',d,'UniformOutput',false),ops);
hold on
xPos = xticks;   % the bar positions
for g = 1:2
    scatter(xPos(g)*ones(numel(d{g}),1),d{g},40,[0.4 0.4 0.4],'LineWidth',1)
end
hold off
plt.setAx(gca,sfc.axops_submitted(13,1));
yticks(0:0.1:0.5)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
ylabel('Single-subject R^2')
sfc.savepdf('scgrad_dist_rsquared.pdf',gcf,figDir)

%% F: example split: gradient 2 from one half against coupling from the other
F = readtable(fullfile(src,'sfig6f_example.csv'));
clear ops
ops.sz = 12;
ops.fitLine = true;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.corrType = 'none';
ops.showText = 0;
ops.fontSize = 15;
ops.cm = A.area_color(F.area_index,:);
ops.fig = plt.fig([300,300]);
plt.scatter(F.sf_coupling_half_b,F.gradient2_half_a,ops);
xlim([0.4,1])
ylim([-6,6])
plt.setAx(gca,axops);
xticks(0.4:0.2:1); yticks(-6:2:6)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('S-F coupling (half B)'); ylabel('FC-Grad.2 (half A)')
sfc.savepdf('gradient_coupling_split_example',gcf,figDir)

%% E: within vs cross, paired by half gradient; dashed line is the full sample
E = readtable(fullfile(src,'sfig6e_splits.csv'),'TextType','string');
fullSample = readtable(fullfile(workpath.resfld,'fig6','fig6c_coupling_gradients.csv'));   % the full sample, as Fig. 6c
cm = [187 187 187; 0 119 187; 204 51 17]/255; % within; cross G1; cross G2 (Fig. 6 colours)
for j = 1:2
    within = E.("rho_g"+j+"_within");
    cross = E.("rho_g"+j+"_cross");
    clear ops
    ops.faceColor = cm([1,j+1],:);
    ops.edgeColor = cm([1,j+1],:);
    ops.faceAlpha = 0.3;
    ops.edgeWidth = 2;
    ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
    ops.EBLineWidth = 2;
    ops.dotSize = 20;
    ops.paring = true;
    ops.fig = plt.fig([200,300]);
    plt.bars({within,cross},ops);
    hold on
    yline(corr(fullSample.sf_coupling,fullSample.("gradient"+j),'Type','Spearman'),'--','Color',[0.3 0.3 0.3],'LineWidth',1)   % full-sample r
    hold off
    ylim([-0.8,0.4])
    plt.setAx(gca,sfc.axops_submitted(13,1));
    yticks(-0.8:0.4:0.4) % automatic ticks drop 0.4 to floating-point error
    ylabel('Spearman r')
    sfc.savepdf(sprintf('gradient_coupling_split_g%d',j),gcf,figDir)
end
