% Main figure 6: S-F coupling followed a unimodal-to-transmodal gradient
%
% Draws only from the source data in data/final/fig6 and data/final/shared,
% written by scripts/process/export_fig_6.m and export_connectivity.m, and
% saves the panels to figures/rebuilt/fig6 (2026-11-08). The numbers
% cited with the figure (Spearman r, R2, spatial p, the paired t-test) are in
% fig6_numbers.csv; tests/validation_fig_6.m checks them. Corrections to the
% old script:
%   - 6c's spatial p is (1 + #{|null r| >= |r|}) / 20,001 with the published
%     surrogates (seed 1234): G2 0.0078; the old G2 line evaluated to 0, and
%     the panel's 0.0043 came from an earlier seed.
%   - 6d is tested with the paired t-test the legend names (the old line ran
%     a one-sample test on the 28 values together).
%   - 6f has 21 areas: VISrl takes PTLp's value, as in Fig. 4
%     (2026-10-01).
%   - 6d's y-axis is 0-0.5 (user, 2026-11-08).
%   - Style of the previous submission for 6d, 6e and 6f (2026-11-16/17;
%     see the sections).

%% get path
sfc.get_paths;
src = fullfile(workpath.resfld,'fig6');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','fig6');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24): ticks in, each panel's font and axis width from the
% legacy .fig files (tests/axis_style_reference.csv): b and c 15 pt / 1.5 pt, d 13 / 1, f 17 / 1.5
axops = sfc.axops_submitted(15,1.5);
A = load(fullfile(shared,'cortex_areas.mat'),'area_color','area_name');

%% A: FC gradient top 2
G = load(fullfile(src,'fig6a_gradient_maps.mat'),'gradient_maps');
ops.pos = [1,2,0.1,0];
ops.cm = cmbkr(128);
ops.clim = [-7,7];
ops.fig = plt.fig([400,200]);
plt.montage(G.gradient_maps,ops)
colorbar off
sfc.savepng('functional_gradient_ca_data_top2.png',gcf,figDir)

%% B: FC grad 1 vs grad 2
B = readtable(fullfile(src,'fig6b_gradient_space.csv'),'TextType','string');
cm1 = [B.color_r B.color_g B.color_b];
plt.fig([300,300]);
scatter(B.gradient1,B.gradient2,10,cm1,'filled')
plt.setAx(gca,axops)
xlim([-7,7])
ylim([-7,7])
xticks(-5:5:5); yticks(-5:5:5)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('Grad. 1'); ylabel('Grad. 2')
sfc.savepdf('gradient_area_scatter_fc',gcf,figDir)

%% replot the scatter as a cortical map
im = ones(114*114,3);
im(B.pixel,:) = cm1;
im = reshape(im,114,114,3);
plt.im(sfc.z2n(sfc.imRot(im,-1)));
colorbar off
sfc.savepng('gradient_area_map.png',gcf,figDir)

%% C: correlate S-F coupling with FC gradients (statistics in fig6_numbers.csv)
Cg = readtable(fullfile(src,'fig6c_coupling_gradients.csv'),'TextType','string');
ops.sz = 12;
ops.fitLine = true;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.corrType = 'none';
ops.showText = 0;
ops.fontSize = 15;
ops.fig = plt.fig([300,300]);
ops.cm = A.area_color(Cg.area_index,:);
plt.scatter(Cg.sf_coupling',Cg.gradient1',ops);
ylim([-7,7])
xlim([0.4,1])
plt.setAx(gca,axops)
xticks(0.4:0.2:1); yticks(-5:5:5)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('S-F coupling'); ylabel('Grad. 1')
sfc.savepdf('fcg1_vs_scfc_dist',gcf,figDir)
%%
ops.fig = plt.fig([300,300]);
h = plt.scatter(Cg.sf_coupling',Cg.gradient2',ops);
ylim([-5.5,6])
xlim([0.4,1])
plt.setAx(gca,axops)
xticks(0.4:0.2:1); yticks(-4:2:6)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('S-F coupling'); ylabel('Grad. 2')
sfc.savepdf('fcg2_vs_scfc_dist',gcf,figDir)

%% D: S-F coupling vs FC grad at individual level
Dm = readtable(fullfile(src,'fig6d_individual_r2.csv'),'TextType','string');
axops = sfc.axops_submitted(13,1);
fc1_dist_r2 = Dm.r2_gradient1';
fc2_dist_r2 = Dm.r2_gradient2';
% Style of the previous submission restored (2026-11-16): its
% colours (rows 3-4 of plt.getcm(4) in the 2025 ezPlot: orange, red), bars
% at 30% opacity with a width-2 outline, each mouse as an open grey circle
% (size 40) in one column, no lines pairing the mice, 250 px. The s.e. error
% bars added in 2026-10 stay (user, 2026-11-17). The current ezPlot spreads
% more than 5 points sideways unless they are paired, so the circles are
% drawn here.
cm = [238 119 51; 204 51 17]/255;
clear ops
ops.fig = plt.fig([250,250]);
ops.faceColor = cm;
ops.faceAlpha = 0.3;
ops.edgeColor = cm;
ops.edgeWidth = 2;
ops.fontSize = 13;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
ops.showIdv = false;
d = {fc1_dist_r2,fc2_dist_r2};
h = plt.bars(d,ops);
hold on
xPos = xticks;   % the bar positions
for g = 1:2
    scatter(xPos(g)*ones(numel(d{g}),1),d{g}(:),40,[0.4 0.4 0.4],'LineWidth',1)
end
hold off
plt.setAx(gca,axops)
ylim([0,0.5])   % two mice sit just below 0 (adjusted R2 -0.0003 and -0.00001)
ylabel('Single-subject R^2')
sfc.savepdf('fcgrad_dist_rsquared',gcf,figDir)

%% E: S-F coupling in human cortex (Collins et al., 2024), re-parcelled to the TransBrain atlas
% The panel is the isosurface of the 2 mm atlas volume, as in the previous
% submission (user, 2026-11-17: keep the previous version of 6e), with the
% colours corrected on 2026-11-12: each vertex takes its parcel's value. The
% submitted render showed half-values on 0.03-0.23 under a colour bar
% labelled 0-0.25; the parcel values on 0.06-0.46 give the same colours, and
% the colour bar now says so (user, 2026-11-17; from 2026-11-12 to 11-16 the
% range was 0.1-0.6, the span of the parcel values 0.107-0.600; values above
% 0.46 now show the top colour, as in the submitted panel).
crange = [0.06 0.46];
Hm = load(fullfile(src,'fig6e_human_sfc.mat'),'atlas','parcel_r2');
sfch = zeros(size(Hm.atlas));
for jj = 1:numel(Hm.parcel_r2)
    sfch(Hm.atlas==jj) = Hm.parcel_r2(jj);
end

v = isosurface(Hm.atlas>0,0.5,sfch);
% Each vertex lies halfway between an atlas voxel and an outside voxel (0), so
% the interpolated colour is half its parcel's S-F R2: doubled here, each vertex
% takes its parcel's value. Labels 106-127 (subcortical) have no value and stay
% 0, below the colour range.
v.facevertexcdata = 2*v.facevertexcdata;
cm = kindlmann(256);
plt.fig([600,430])
trisurf(v.faces,v.vertices(:,1),v.vertices(:,2),v.vertices(:,3), v.facevertexcdata, ...
    'edgecolor','none')
colormap(cm)
axis off; axis equal;
view(180,0)
clim(crange)
sfc.savepng('human_cortex_sfc_sideview.png',gcf,figDir)

view(0,0)
axis off; axis equal;
clim(crange)
sfc.savepng('human_cortex_sfc_sideview2.png',gcf,figDir)

plt.fig([410,430])
trisurf(v.faces,v.vertices(:,1),v.vertices(:,2),v.vertices(:,3), v.facevertexcdata, ...
    'edgecolor','none')
colormap(cm)
axis off
view(-90,90)
clim(crange)
sfc.savepng('human_cortex_sfc_topview.png',gcf,figDir)

%% F: compare translated human values with mouse data (21 areas)
Fx = readtable(fullfile(src,'fig6f_cross_species.csv'),'TextType','string');
r2_area = Fx.mouse_sf_r2';
sfr2 = Fx.human_sf_r2';
% Style of the previous submission restored (2026-11-16): opaque
% markers, pure red fit line of width 2.5, axes limited to the data range
% with axis square (2025 ezPlot); the 2026-11 script had fixed limits
% 0.2-0.75 and 0.1-0.75.
clear ops
axops = sfc.axops_submitted(17,1.5);
ops.sz = 56;
ops.fontSize = 17;
ops.fitLine = true;
ops.cm = A.area_color;
ops.corrType = 'none';
ops.fig = plt.fig([280,280]);
ops.identityLine = false;
ops.faceAlpha = 1;
ops.fitLineColor = [1 0 0];
ops.fitLineWidth = 2.5;
h = plt.scatter(r2_area,sfr2,ops);
hold on
plt.setAx(gca,axops)
ok = isfinite(r2_area) & isfinite(sfr2);
xlim([min(r2_area(ok)) max(r2_area(ok))]); ylim([min(sfr2(ok)) max(sfr2(ok))]); axis square
xticks([0.4 0.6]); yticks(0.2:0.2:0.6)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
text(r2_area,sfr2,Fx.acronym,'fontSize',8)   % the published version, with area labels
xlabel('Mouse'); ylabel('Human')
sfc.savepdf('sfc_human_vs_mouse_scatter_with_labels.pdf',gcf,figDir)
