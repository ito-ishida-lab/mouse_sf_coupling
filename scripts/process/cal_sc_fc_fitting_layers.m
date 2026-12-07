%% SC-FC linear fitting across cortical layers (Camk2a, Cux2, Rbp4)
% Pipeline rule fitting_layers; paths from sfc.paths (configs/paths.json).
% For each mouse (mean of its two sessions, corrected signal) the adjusted R2
% of log10(SC) on FC over all connections; the R2 and Spearman r of the line's
% group mean; a one-way ANOVA of the per-mouse R2 across the three lines
% (Fig. 3f). Writes sc_fc_fitting_layers.mat.

P = sfc.paths();
load(P.scmat, 'scMat')
load(P.fcmat, 'fcMat_df')
load(P.fcmat_cux, 'fcMat_df_cux')
load(P.fcmat_rbp, 'fcMat_df_rbp')

y = log10(scMat(:));

%% Camk2a (14 subjects, 2 scans each)
fcMat = reshape(fcMat_df, 2712, 5420, 2, 14);
fcMat = squeeze(nanmean(fcMat, 3));
R2_camk = nan(1, 14);
for jj = 1:14
    X = fcMat(:, :, jj);
    mdl_df = fitlm(X(:), y);
    R2_camk(jj) = mdl_df.Rsquared.Adjusted;
end
X = nanmean(fcMat, 3);
mdl_df = fitlm(X(:), y);
r2_group_camk = mdl_df.Rsquared.Adjusted; % 0.4906
r_group_camk = corr(X(:), y, 'type', 'Spearman'); % 0.7152

%% Cux2 (7 subjects, 2 scans each)
fcMat = reshape(fcMat_df_cux, 2712, 5420, 2, 7);
fcMat = squeeze(nanmean(fcMat, 3));
R2_cux = nan(1, 7);
for jj = 1:7
    X = fcMat(:, :, jj);
    mdl_df = fitlm(X(:), y);
    R2_cux(jj) = mdl_df.Rsquared.Adjusted;
end
X = nanmean(fcMat, 3);
mdl_df = fitlm(X(:), y);
r2_group_cux = mdl_df.Rsquared.Adjusted; % 0.4391
r_group_cux = corr(X(:), y, 'type', 'Spearman'); % 0.6829

%% Rbp4 (5 subjects, 2 scans each)
fcMat = reshape(fcMat_df_rbp, 2712, 5420, 2, 5);
fcMat = squeeze(nanmean(fcMat, 3));
R2_rbp = nan(1, 5);
for jj = 1:5
    X = fcMat(:, :, jj);
    mdl_df = fitlm(X(:), y);
    R2_rbp(jj) = mdl_df.Rsquared.Adjusted;
end
X = nanmean(fcMat, 3);
mdl_df = fitlm(X(:), y);
r2_group_rbp = mdl_df.Rsquared.Adjusted; % 0.3950
r_group_rbp = corr(X(:), y, 'type', 'Spearman'); % 0.6407

%% One-way ANOVA across layers
group_idx = [zeros(1, numel(R2_camk)), ones(1, numel(R2_cux)), 2 * ones(1, numel(R2_rbp))];
[p_anova, tbl_anova, stats_anova] = anova1([R2_camk, R2_cux, R2_rbp], group_idx, 'off');

fprintf('Camk2a (n=%d): individual R2 = %.4f +/- %.4f, group R2 = %.4f, Spearman r = %.4f\n', ...
    numel(R2_camk), mean(R2_camk), std(R2_camk), r2_group_camk, r_group_camk);
fprintf('Cux2   (n=%d): individual R2 = %.4f +/- %.4f, group R2 = %.4f, Spearman r = %.4f\n', ...
    numel(R2_cux), mean(R2_cux), std(R2_cux), r2_group_cux, r_group_cux);
fprintf('Rbp4   (n=%d): individual R2 = %.4f +/- %.4f, group R2 = %.4f, Spearman r = %.4f\n', ...
    numel(R2_rbp), mean(R2_rbp), std(R2_rbp), r2_group_rbp, r_group_rbp);
fprintf('One-way ANOVA across layers: F(%d,%d) = %.4f, p = %.4g\n', ...
    tbl_anova{2, 3}, tbl_anova{3, 3}, tbl_anova{2, 5}, p_anova);

save(P.fitting_layers, ...
    'R2_camk', 'R2_cux', 'R2_rbp', ...
    'r2_group_camk', 'r2_group_cux', 'r2_group_rbp', ...
    'r_group_camk', 'r_group_cux', 'r_group_rbp', ...
    'p_anova', 'tbl_anova', 'stats_anova')

