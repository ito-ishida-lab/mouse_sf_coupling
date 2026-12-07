% Supplementary figure 4: spontaneous movements and S-F coupling
%
% Draws only from the source data in data/final/sfig4, written by
% scripts/process/export_sfig_4.m, and saves to figures/rebuilt/sfig4
% (2026-11-08). The numbers cited with the figure are in sfig4_numbers.csv;
% tests/validation_sfig_4.m checks them. Panel a is a video frame. Panel f's
% test is the paired t-test of the legend, two-sided (the old script ran it
% one-sided; both are in sfig4_numbers.csv).

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig4');
shared = fullfile(workpath.resfld,'shared');
figDir = fullfile('figures','rebuilt','sfig4');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24): f 14 pt, axis 1 pt, ticks in (legacy .fig); g, a panel of
% the revision, 15 pt and 1.5 pt as the 2025 plt.scatter
axops = sfc.axops_submitted(14,1);

%% B: example facepoint tracking data
B = load(fullfile(src,'sfig4b_face_movement.mat'));
clear ops
plt.fig([800,250])
ops.cm = flipud(gray);
ops.cb = 0;
ops.fs = 10;
ops.clim = [0,3];
h = sfc.raster(B.pdd,[0,3],ops);
hold on
plot(1:numel(B.pupil_diameter),78*(1-B.pupil_diameter/max(B.pupil_diameter)),'LineWidth',2,'Color','r')
sfc.savepng('example_facepoint.png',gcf,figDir)

%% C: time course, real Ca vs spont mov pred Ca
T = readtable(fullfile(src,'sfig4c_traces.csv'));
% ops carries over from panel to panel (until g), as in the published script
cm = [51 187 238;238 51 119]/255;
ops.fs = 5;
ops.cm = cm;
ops.lineWidth = 2;
ops.xAxisLocation = 'bottom';
plt.ts({[T.calcium_1 T.calcium_2],[T.predicted_1 T.predicted_2]},ops)
plt.scalebar;
legend off
plt.save(gcf,fullfile(figDir,'example_ts_vs_spm_pred_ts.png'))

%% D: cv r2map
D = load(fullfile(src,'sfig4d_cvr2_map.mat'),'cvr2_map');
plt.imsc(D.cvr2_map,'clim',[0,0.3],'cm',blackbody); colorbar off;
sfc.savepng('cvr2map.png',gcf,figDir)

%% E: residual minus full FC, as published (the full and the residual FC matrices are
% not in the article; the lines that draw them are commented out)
if sfc.has_files('Fig. S4e', fullfile(src, 'sfig4e_fc.mat'))   % a Zenodo file (fetch_data)
    E = load(fullfile(src,'sfig4e_fc.mat'));
%    ops.fig = plt.fig([800,400]);
%    ops.cm = plasma;
%    ops.clim = [0,1];
    % (ops.ticks stays: the difference matrix below uses it)
    ops.ticks = 'off';
%    h = plt.mat(E.fc_full,ops);
%    colorbar off;
%    box on   % framed, as submitted (the 2025 plt.mat drew the matrix in a framed image axes; 2026-11-24)
%    sfc.savepng('fcmat_spm_full.png',gcf,figDir)
%    % residual
%    ops.fig = plt.fig([800,400]);
%    ops.cm = plasma;
%    ops.clim = [0,1];
%    h = plt.mat(E.fc_residual,ops);
%    colorbar off;
%    box on   % framed, as submitted
%    sfc.savepng('fcmat_spm_residual.png',gcf,figDir)
    % residual minus full
    ops.fig = plt.fig([800,400]);
    ops.cm = cmbwr;
    ops.clim = [-0.1,0.1];
    h = plt.mat(E.fc_difference,ops);   % mean of each session's difference, as published
    colorbar off;
    box on   % framed, as submitted
    sfc.savepng('fcmat_spm_residual_minus_full.png',gcf,figDir)
    clear E
end

%% F: each session's R2, full and residual
R = readtable(fullfile(src,'sfig4f_r2.csv'),'TextType','string');
cm = [51 187 238;238 51 119]/255;
ops.fig = plt.fig([200,300]);
ops.cm = cm;
ops.errorType = 'none';   % no error bars in any bar plot (user, 2026-11-18: the previous submission had none)
ops.faceColor = cm;
ops.edgeColor = cm;
ops.edgeWidth = 2;
ops.faceAlpha = 0.2;
ops.paring = true;
ops.dotSize = 20;   % as published: the old script inherited it from a workspace ops (plt.bars default 15)
h = plt.bars({R.r2_full',R.r2_residual'},ops);
plt.setAx(gca,axops);
ylim([0,0.6])
yticks(0:0.2:0.6)   % as submitted (2026-11-24)
ylabel('R^2')
sfc.savepdf('spm_rsquare_before_after_correction.pdf',gcf,figDir)

%% G: S-F coupling maps, full vs residual
G = load(fullfile(src,'sfig4g_maps.mat'),'maps');
% no colour bars on the maps (user, 2026-11-17)
plt.imsc(G.maps(:,:,1),'clim',[0.4,1],'cm',kindlmann); colorbar off;
sfc.savepng('sc_fc_dist_spm_full.png',gcf,figDir)
plt.imsc(G.maps(:,:,2),'clim',[0.4,1],'cm',kindlmann); colorbar off;
sfc.savepng('sc_fc_dist_spm_residual.png',gcf,figDir)
%%
% Residual against full coupling, per pixel: not in the article (the panel prints
% the Pearson r of the two maps, from sfig4g_coupling.csv in sfig4_numbers.csv),
% so the lines that draw it are commented out.
%A = load(fullfile(shared,'cortex_areas.mat'),'area_color');
%Cp = readtable(fullfile(src,'sfig4g_coupling.csv'));
%clear ops
%ops.identityLine = 1;
%ops.corrType = 'none';
%ops.sz = 16;
%ops.cm = A.area_color(Cp.area_index,:);
%ops.fig = plt.fig([300,300]);
%xlim([0 1]); ylim([0 1])
%plt.scatter(Cp.coupling_residual,Cp.coupling_full,ops)
%plt.setAx(gca,sfc.axops_submitted(15,1.5))
%xticks(0:0.5:1); yticks(0:0.5:1)   % as Fig. 3c (2026-11-24); set so the export keeps them
%xlabel('S-F coupling (residual)'); ylabel('S-F coupling (full)')
%sfc.savepdf('sc_fc_dist_spm_residual_vs_full.pdf',gcf,figDir)

