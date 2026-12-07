% Script used to generate main figure 1
% Draws only from the source data in data/final/fig1, written by
% scripts/process/export_fig_1.m, and saves the panels to
% figures/rebuilt/fig1. Panel b is drawn by hand.

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'fig1');
figDir = fullfile('figures','rebuilt','fig1');
if ~exist(figDir,'dir'), mkdir(figDir); end

%% A: model projection density, 3D render (needs the desktop; under -batch the viewer renders blank frames)
A = load(fullfile(src,'fig1a_model_pd.mat'));
if usejava('desktop')
    for jj = 1:numel(A.experiment)
        h = sfc.ccfVol(A.volume(:,:,:,jj),A.brain);
        for side = ["right","top"]
            h.KeyPressFcn(h,struct('Key',char(extractBefore(side,2)))); % the r and t keys of sfc.ccfVol
            h.Position = [2000,100,500,400];
            drawnow
            f = getframe(h);
            figure; imshow(f.cdata)
            sfc.savepng(sprintf('modelprid_pd_%s_%s',A.experiment(jj),side),gcf,figDir)
        end
    end
end

%% A: plot the topview projected data
for jj = 1:numel(A.experiment)
    plt.imsc(log10(A.topview(:,:,jj)),'cm',plasma,'clim',[-5,-1])
    colorbar off
    sfc.savepng(sprintf('modelprid_topview_%s_right',A.experiment(jj)),gcf,figDir)
end

%% C: plot example timecource
T = readtable(fullfile(src,'fig1c_traces.csv'));
ts_db = T.raw_dff;
ts_df = T.corrected_dff;
ops.fs = 5;
ops.uX = 30;
ops.uY = 0.05;
ops.xGrid = 'off';
ops.dU = 0.015;
ops.cm = TolCM([1 5],:)/255;
h = plt.ts({ts_db,ts_df},ops);
plt.scalebar(ops)
axis tight % show the whole raw trace, as published (plt.ts clips at one trace step)
legend off
h.Position = [2000,100,600,140];
sfc.savepng('exp_ts_bef_aft_10min.png', gcf, figDir);
sfc.savesvg('exp_ts_bef_aft_10min.svg', gcf, figDir);
%%
trange = T.in_zoom==1;
h = plt.ts({ts_db(trange),ts_df(trange)},ops);
h.Position = [2000,100,600,90];
ops.uX = 5;
ops.uY = 0.05;
ops.dU = 0.02;
plt.scalebar(ops)
legend off
h.Position = [2000,100,600,140];
sfc.savepng('exp_ts_bef_aft_1min.png', gcf, figDir);
sfc.savesvg('exp_ts_bef_aft_1min.svg', gcf, figDir);

%% D: plot example FC map before and after correction (mean of 28 sessions)
D = load(fullfile(src,'fig1d_fc_maps.mat'));
maps = {D.raw,'example_fc_db5'; D.corrected,'example_fc_df5'};
for k = 1:2
    dfmap1 = (1-D.edge).*maps{k,1};
    dfmap1(dfmap1==0) = nan;
    plt.imsc(dfmap1,'clim',[0,1],'cm',plasma); colorbar off;
    hold on
    scatter(D.seed(2),D.seed(1),90,[15,158,213]/255,"filled")
    sfc.savepng(maps{k,2}, gcf, figDir)
end

%% E, inter-subject FC consistency with split half correlation
E = readtable(fullfile(src,'fig1e_split_half.csv'));
clear ops
cm = TolCM([1 5],:)/255;
% Axes as submitted (2026-11-24): 16 pt, axis 1.5 pt, ticks in (legacy .fig)
axops = sfc.axops_submitted(16,1.5);
h = plt.fig([300,300]);
% bins from 0.7: the raw split-half r span 0.72-0.92 (0.8 before the stale-db fix)
[c,cbin] = histcounts(E.r_raw,0.7:0.01:1,'Normalization','probability');
ops.lineWidth = 4;
ops.fontSize = 16;
ops.xTick = cbin(2:end)';
ops.lineColor = cm(1,:);
ops.fig = h;
hold on
h = plt.lines(c',ops);
[c,cbin] = histcounts(E.r_corrected,0.7:0.01:1,'Normalization','probability');
ops.lineColor = cm(2,:);
h = plt.lines(c',ops);
legend off
plt.setAx(gca,axops);
yticks(0:0.1:0.5)   % ticks as submitted, set so the exported file keeps them (2026-11-24)
xlabel('Split-half Corr.'); ylabel('Probability')
sfc.savepdf('fc_split_half_correlation_db_vs_df', gcf, figDir)

% test the difference with sign-rank test (fig1_numbers.csv)
[p,~,st] = signrank(E.r_corrected,E.r_raw,'method','approximate');
fprintf('split-half r: corrected %.4f +/- %.4f, raw %.4f +/- %.4f; signed-rank p %.3g (z %.1f)\n', ...
    mean(E.r_corrected),std(E.r_corrected),mean(E.r_raw),std(E.r_raw),p,st.zval)
