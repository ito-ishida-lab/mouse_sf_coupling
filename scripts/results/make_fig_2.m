% Script used to generate main figure 2
% Draws only from the source data in data/final/fig2 and data/final/shared,
% written by scripts/process/export_fig_2.m and export_connectivity.m, and
% saves the panels to figures/rebuilt/fig2.

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'fig2');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','fig2');
if ~exist(figDir,'dir'), mkdir(figDir); end
axops = plt.setAx();

%% A: example SC maps
A = load(fullfile(src,'fig2a_example_maps.mat'));
for k = 1:numel(A.seeds)
    plt.imsc(log10(A.sc_maps(:,:,k)),'clim',[-5,-1],'cm',plasma)
    hold on
    scatter(A.seed_sc(k,1),A.seed_sc(k,2),90,[15,158,213]/255,"filled")
    colorbar off
    sfc.savepng(sprintf('example_acflt_pixel_ind_%d.png',A.seeds(k)), gcf, figDir)
end

%% A: example FC maps (mean of 28 sessions)
for k = 1:numel(A.seeds)
    dfmap1 = (1-A.edge).*A.fc_maps(:,:,k);
    dfmap1(dfmap1==0)=nan;
    plt.imsc(dfmap1,'clim',[0,1],'cm',plasma); colorbar off;
    hold on
    scatter(A.seed_fc(k,1),A.seed_fc(k,2),90,[15,158,213]/255,"filled")
    sfc.savepng(sprintf('example_fc_pixel_ind_%d.png',A.seeds(k)), gcf, figDir)
end

%% B: SC & FC matrix
if sfc.has_files('Fig. 2b', fullfile(shared, ["sc_matrix.mat", "fc_matrix.mat"]))   % Zenodo files (fetch_data)
    load(fullfile(shared,'sc_matrix.mat'),'sc')

    ops.fig = plt.fig([800,400]);
    ops.clim = [-5,-1];
    ops.cm = plasma(256);
    ops.ticks = 'off';
    h = plt.mat(log10(sc),ops);
    colorbar off;
    box on   % framed, as submitted (the 2025 plt.mat drew the matrix in a framed image axes; 2026-11-24)
    sfc.savepng('scmat.png', gcf, figDir)
    clear sc

    load(fullfile(shared,'fc_matrix.mat'),'fc_corrected')
    ops.fig = plt.fig([800,400]);
    ops.cm = plasma;
    ops.clim = [0,1];
    ops.ticks = 'off';
    h = plt.mat(fc_corrected, ops);
    colorbar off;
    box on   % framed, as submitted
    sfc.savepng('fcmat_df.png', gcf, figDir)
    clear fc_corrected
end

%% B: cortical area coloring
C = load(fullfile(shared,'cortex_areas.mat'));

% both hemispheres (area_color_map): not in the article, which shows the right
% hemisphere (below), so the lines that draw it are commented out
%im = zeros(size(C.area_map));
%for jj = 1:26
%    im(C.ipind(C.ipbar==jj)) = C.ipbar(C.ipbar==jj);
%    im(C.cpind(C.cpbar==jj)) = C.cpbar(C.cpbar==jj);
%end
%im(im==0) = nan;
%plt.imsc(rot90(im,-1),'clim',[1,26],'cm',C.area_color);
%colorbar off;
%sfc.savepng('area_color_map.png', gcf, figDir)

% right hemisphere, as published
im = zeros(size(C.area_map));
for jj = 1:26
    im(C.ipind(C.ipbar==jj)) = C.ipbar(C.ipbar==jj);
end
im(im==0) = nan;
plt.imsc(rot90(im,-1),'clim',[1,26],'cm',C.area_color);
colorbar off;
sfc.savepng('area_color_map_rh.png', gcf, figDir)

% colorbar
plt.im(repmat(C.cpbar,[1,200]))
colormap(C.area_color)
colorbar off;
sfc.savepng('area_bar.png', gcf, figDir)

% colorbar, equal length for each area
b = (repmat(1:26,[100,1]));
plt.im(repmat(b(:),[1,200]))
colormap(C.area_color)
colorbar off;
sfc.savepng('area_bar_eql.png', gcf, figDir)

%% C: SC-FC global correlation (the 5,000 plotted connections; statistics in fig2_numbers.csv)
E = readtable(fullfile(src,'fig2c_scatter_edges.csv'));
% Axes as submitted (2026-11-24): 17 pt (legacy script), axis 1 pt and box on (2025
% plt.scatter_density), ticks in. Since the rebuild FC is on y and SC on x (submitted: FC on x).
axops = sfc.axops_submitted(17,1);
ops.sz = 8;
ops.cm = viridis(256); % 256 levels, as published (without an argument it takes the current figure's colormap size)
ops.fitLine = 1;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.fontSize = 17;
ops.corrType = 'none';
ops.colorStyle = 'density';
ops.fig = plt.fig(300);
h = plt.scatter(E.log10_sc,E.fc_raw,ops);
plt.setAx(gca,axops)
box on;
colorbar off
ylim([0,1])
xlim([-12,0])
yticks(0:0.5:1)   % FC ticks as the submitted 2c (2026-11-24)
xlabel('log(SC)'); ylabel('FC (raw)')
sfc.savepdf('acfc_scatter_db', gcf, figDir)
%%
ops.sz = 8;
ops.cm = viridis(256);
ops.fitLine = 1;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.fontSize = 17;
ops.corrType = 'none';
ops.colorStyle = 'density';
ops.fig = plt.fig(300);
h = plt.scatter(E.log10_sc,E.fc_corrected,ops);
ylim([0,1])
xlim([-12,0])
colorbar off
plt.setAx(gca,axops)
box on;
yticks(0:0.5:1)   % FC ticks as the submitted 2c (2026-11-24)
xlabel('log(SC)'); ylabel('FC (corrected)')
sfc.savepdf('acfc_scatter_df', gcf, figDir)

%% D: SC-FC linear fitting, split-half cross validation
% Since 2026-11-19 (user): split-half R2 of FC = a + b*log10(SC), fitted on one
% half's mean FC (7 mice) and scored on the other half's, 20 partitions in both
% directions (40 paired dots), raw and corrected signal; each mouse's FC the mean
% of its two scans with missing FC set to 0, no z-score (cal_sc_fc_cv_forward.m,
% version fill; fig2d_split_half_r2.csv). Until then the z-scored leave-one-mouse-
% out R2 (fig2d_loso_r2.csv). The panel stands alone, so its y range is fitted
% to its scores (user's axis rule, 2026-11-18).
H = readtable(fullfile(src,'fig2d_split_half_r2.csv'));
clear ops
axops = sfc.axops_submitted(16,1);   % as submitted (legacy .fig: 16 pt, axis 1 pt, ticks in; 2026-11-24)
ops.fig = plt.fig([250,320]);
ops.faceColor = TolCM([1 5],:)/255;
ops.faceAlpha = 0.2;
ops.edgeColor = TolCM([1 5],:)/255;
ops.edgeWidth = 2;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
ops.paring = true;
ops.dotSize = 25;
ops.lineWidth = 2;
ops.alpha = 0.2;
h = plt.bars({H.r2_raw,H.r2_corrected},ops);
v = [H.r2_raw;H.r2_corrected;0];
ylim([min(v) max(v)] + [-1 1]*0.04*(max(v)-min(v)))   % fitted to the scores (signed: raw goes below 0)
plt.setAx(gca,axops);
set(gca,'FontSize',14,'LineWidth',1.5)
fprintf('Fig. 2d: split-half (40 directed scores) raw %.2f +/- %.2f, corrected %.2f +/- %.2f; corrected higher in %d of %d\n', ...
    mean(H.r2_raw),std(H.r2_raw),mean(H.r2_corrected),std(H.r2_corrected),nnz(H.r2_corrected>H.r2_raw),height(H));
ylabel('Split-half R^2')
sfc.savepdf('linear_fit_r_squared_cv', gcf, figDir)

%% E:  SC and FC profiles on EUD distance by hemisphere
P = readtable(fullfile(src,'fig2e_distance_profiles.csv'),'TextType','string');
hemisphere = ["Ipsilateral","Contralateral"];
colors = TolCM([2, 4], :) / 255;
% Axes in the submitted style (2026-11-24); a panel of the revision, so as the
% submitted line plot Fig. 1e: 16 pt, axis 1.5 pt, ticks in
axops = sfc.axops_submitted(16,1.5);

fig = plt.fig([300, 300]);
hold on
for h = 1:2
    Ph = P(P.hemisphere==hemisphere(h),:);
    x = Ph.distance_mm;
    y = Ph.mean_log10_sc;
    e = Ph.sem_log10_sc .* sqrt(Ph.n_edges); % ±1 SD
    fill([x; flipud(x)], [y + e; flipud(y - e)], colors(h, :), ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off')
    plot(x, y, '-o', 'Color', colors(h, :), ...
        'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', hemisphere(h))
end
plt.setAx(gca, axops)
xlabel('Distance (mm)'); ylabel('log(SC)')
sfc.savepdf('sc_fc_eud_profiles_hemisphere_sc', fig, figDir)

fig = plt.fig([300, 300]);
hold on
for h = 1:2
    Ph = P(P.hemisphere==hemisphere(h),:);
    x = Ph.distance_mm;
    y = Ph.mean_fc;
    e = Ph.sem_fc .* sqrt(Ph.n_edges); % ±1 SD
    fill([x; flipud(x)], [y + e; flipud(y - e)], colors(h, :), ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off')
    plot(x, y, '-o', 'Color', colors(h, :), ...
        'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', hemisphere(h))
end
plt.setAx(gca, axops)
ylim([0 1.2])   % the range drawn before the axis style changed (2026-11-24); automatic limits follow the font
xlabel('Distance (mm)'); ylabel('FC')
sfc.savepdf('sc_fc_eud_profiles_hemisphere_fc', fig, figDir)

%% F: SC-FC fitting on ipsilateral and contralateral connections
Pts = readtable(fullfile(src,'fig2f_points.csv'),'TextType','string');
Mdl = readtable(fullfile(src,'fig2f_models.csv'),'TextType','string');
% Axes in the submitted style (2026-11-24); panels of the revision, so as Fig. 2c
% (same axes): 17 pt, axis 1 pt, box on, ticks in
axops = sfc.axops_submitted(17,1);

% Raw FC against log10(SC): not in the article, so the lines that draw it are
% commented out; the loop still computes the fitted lines that view (1) draws.
%fig = plt.fig([300, 300]);
%hold on
xfit = cell(1, 2);
yfit = cell(1, 2);
for h = 1:2
    Ph = Pts(Pts.hemisphere==hemisphere(h),:);
    m = Mdl(Mdl.hemisphere==hemisphere(h),:);
%    scatter(Ph.log10_sc, Ph.fc_corrected, 6, colors(h, :), 'filled', ...
%        'MarkerFaceAlpha', 0.15, 'HandleVisibility', 'off')
    xfit{h} = linspace(prctile(Ph.log10_sc, 1), prctile(Ph.log10_sc, 99), 100);
    yfit{h} = m.intercept + m.slope_log10_sc * xfit{h} + m.slope_eud_mm * m.median_eud_mm;
end

% Draw fits last so both lines remain above the point clouds.
%for h = 1:2
%    plot(xfit{h}, yfit{h}, 'Color', colors(h, :), 'LineWidth', 2.5, ...
%        'DisplayName', hemisphere(h))
%end

%xlim([-12,0])
%ylim([0,1])

%plt.setAx(gca,axops);
%box on
%yticks(0:0.5:1)   % FC ticks as 2c
%xlabel('log(SC)'); ylabel('FC (corrected)')
%sfc.savepdf('sc_fc_ipsi_contra_fit', fig, figDir)
fprintf('Fig. 2f: R2 ipsilateral %.4f, contralateral %.4f\n',Mdl.r2(1),Mdl.r2(2));

% The article's Fig. 2f is view (1) below. The view above plots raw FC against
% log10(SC), while its lines and R2 come from the model with distance; SC and
% distance correlate (r about -0.6 ipsilateral, -0.4 contralateral over the
% plotted connections), so the raw clouds run steeper than the lines. It and
% view (2) were drawn beside (1) as alternatives (2026-11-17); the article does
% not use them, so the lines that draw them are commented out.
% (1) Partial residual: FC adjusted to the hemisphere's median distance,
%     FC - b_dist * (distance - median distance), against log10(SC). The
%     lines are those above; they fit these points (least-squares slope
%     b_SC), and the scatter around them is the model's residual.
fig = plt.fig([300, 300]);
hold on
for h = 1:2
    Ph = Pts(Pts.hemisphere==hemisphere(h),:);
    m = Mdl(Mdl.hemisphere==hemisphere(h),:);
    fcAdjusted = Ph.fc_corrected - m.slope_eud_mm * (Ph.eud_mm - m.median_eud_mm);
    scatter(Ph.log10_sc, fcAdjusted, 6, colors(h, :), 'filled', ...
        'MarkerFaceAlpha', 0.15, 'HandleVisibility', 'off')
end
for h = 1:2
    plot(xfit{h}, yfit{h}, 'Color', colors(h, :), 'LineWidth', 2.5, ...
        'DisplayName', hemisphere(h))
end
xlim([-12,0])
ylim([0,1])
plt.setAx(gca,axops);
box on
yticks(0:0.5:1)   % FC ticks as 2c
xlabel('log(SC)'); ylabel('FC (corrected)')
sfc.savepdf('sc_fc_ipsi_contra_fit_partial_residual', fig, figDir)

% (2) Predicted against observed FC (not in the article, commented out): the
%     model's prediction from log10(SC) and distance on x, the FC on y; the
%     scatter around the identity line (dashed) is what R2 measures.
%     Predictions run below 0 where SC is very weak, as the linear model
%     extrapolates.
%fig = plt.fig([300, 300]);
%hold on
%plot([-0.4,1],[-0.4,1],'k--','LineWidth',1,'HandleVisibility','off')
%for h = 1:2
%    Ph = Pts(Pts.hemisphere==hemisphere(h),:);
%    m = Mdl(Mdl.hemisphere==hemisphere(h),:);
%    fcPredicted = m.intercept + m.slope_log10_sc * Ph.log10_sc + m.slope_eud_mm * Ph.eud_mm;
%    scatter(fcPredicted, Ph.fc_corrected, 6, colors(h, :), 'filled', ...
%        'MarkerFaceAlpha', 0.15, 'DisplayName', hemisphere(h))
%end
%xlim([-0.4,1])
%ylim([0,1])
%plt.setAx(gca,axops);
%box on
%yticks(0:0.5:1)   % FC ticks as 2c
%xlabel('Predicted FC'); ylabel('FC (corrected)')
%sfc.savepdf('sc_fc_ipsi_contra_predicted_vs_observed', fig, figDir)
