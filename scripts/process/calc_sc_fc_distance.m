%% S-F distance maps of the resting state (pipeline rule sc_fc_dist)
% Paths from sfc.paths (configs/paths.json). The S-F distance of a pixel is
% 1 - Spearman r between its FC profile and the FC predicted from log10(SC)
% (the S-F coupling of Fig. 3 is 1 - distance). Writes sc_fc_dist_rs.mat in
% one save: group maps (source_*, target_*), their area means, per-mouse
% distances (sourceDistance, targetDistance) and their area means, and
% r2_source, r2_target copied from sf_r2_rs.mat (rule sf_r2).
% The layer part moved to calc_sc_fc_distance_layers.m, the forced-running
% part to calc_sc_fc_distance_fr.m (2026-11-08).
%
% How this relates to the Methods of the article: the article defines the
% S-F coupling of a target pixel as the Spearman r of its SC and FC columns.
% This script keeps the route of an earlier version of the analysis, the
% Spearman r of the FC and the FC predicted from log10(SC) by one linear fit
% over all pixel pairs (pdist2 "spearman" is 1 - that r). The two are equal:
% the prediction a + b*log10(SC) has b > 0 (b = 0.1035 for the group FC), so
% it increases with SC and ranks the sources of each column as SC does, and
% the Spearman r depends on the ranks only. docs/core_analysis.md computes
% the map directly as the Spearman r of SC and FC; it equals 1 - target_dist
% to about 1e-15. The regional coupling of the article, the mean coupling of
% an area's pixels, is 1 - target_dist_area, as the mean of 1 - d is 1 minus
% the mean of d.

P = sfc.paths();

%% SC-FC pixel-wise distance
load(P.fcmat, 'fcMat_df')
load(P.scmat, 'scMat')
load(P.cortex_index,'areaMap','cpind','ipind')
%%
% The population-averaged FC of the article (the mean over each mouse's two
% sessions, then over the 14 mice) equals this mean over the 28 sessions:
% they are two per mouse, with the same values missing in both.
fcMat = nanmean(fcMat_df,3);
mdl = fitlm(log10(scMat(:)),fcMat(:));
fcMat_pd = predict(mdl,log10(scMat(:)));
fcMat_pd = reshape(fcMat_pd,size(fcMat));

for jj = 1:size(fcMat_pd,1)
    d(jj) = pdist2(fcMat_pd(jj,:),fcMat(jj,:),"spearman");
end
im = zeros(size(areaMap));
im(ipind) = d;
im = rot90(im,-1);
im(im==0)=nan;
source_dist = d;
source_map = im;

for jj = 1:size(fcMat_pd,2)
    s(jj) = pdist2(fcMat_pd(:,jj)',fcMat(:,jj)',"spearman");
end
im2 = zeros(size(areaMap));
im2([ipind; cpind]) = s;
im2 = rot90(im2,-1);
im2(im2==0)=nan;
target_dist = s;
target_map = im2;

clear im im2 s d

%% region-wise distance
load(P.cortex_index, 'ipbar','cpbar')
source_dist_area = zeros(1,26);
target_dist_area = zeros(1,26);
target_dist_area_ips = zeros(1,26);


for jj = 1:26
    x = source_dist(ipbar==jj);
    source_dist_area(jj) = nanmean(x);
    x = target_dist([ipbar;cpbar]==jj);
    target_dist_area(jj) = nanmean(x);
    y = target_dist(1:2712);
    y = target_dist(ipbar==jj);
    target_dist_area_ips(jj) = nanmean(y);
end


%% SC-FC pixel-wise distance for individuals
fcMat_df = reshape(fcMat_df,2712,5420,2,14); % 2 scans for 14 subjects
fcMat_df = squeeze(mean(fcMat_df,3));
%%
for kk = 1:14
    fcMat = fcMat_df(:,:,kk);
    fcMat(isnan(fcMat)) = 0;
    mdl = fitlm(log10(scMat(:)),fcMat(:));
    fcMat_pd = predict(mdl,log10(scMat(:)));
    fcMat_pd = reshape(fcMat_pd,size(fcMat));

    for jj = 1:size(fcMat_pd,1)
        d(jj) = pdist2(fcMat_pd(jj,:),fcMat(jj,:),"spearman");
    end
    sourceDistance(:,kk) = d;

    for jj = 1:size(fcMat_pd,2)
        s(jj) = pdist2(fcMat_pd(:,jj)',fcMat(:,jj)',"spearman");
    end

    targetDistance(:,kk) = s;

end


%%  SC-FC region-wise distance for individuals
load(P.fcmat, 'fcMat_df')

%%
fcMat_df = squeeze(nanmean(reshape(fcMat_df,2712,5420,2,14),3)); % summerize data for each mouse
clear fcMat pacMat areaDist_source areaDist_source_vt
for kk = 1:14 % iterate each mouse
    fcMat = fcMat_df(:,:,kk);
    mdl_df = fitlm(log10(scMat(:)),fcMat(:));
    pfcMat = mdl_df.Fitted;
    pfcMat = reshape(pfcMat,size(scMat));
    fcMat(isnan(fcMat)) = 0;
    for jj = 1:size(pfcMat,1)
        s(jj) = pdist2(pfcMat(jj,:),fcMat(jj,:),"spearman");
    end
    for jj = 1:26
        sourceDist_area{jj}(kk) = nanmean(s(ipbar==jj)); % extract each area
    end
end

sourceDist_area_vt = cellfun(@nanmean,sourceDist_area);

ipcp = [ipbar;cpbar];
clear fcMat pacMat targetDist_area targetDist_area_vt
for kk = 1:14 % iterate each mouse
    fcMat = fcMat_df(:,:,kk);
    mdl_df = fitlm(log10(scMat(:)),fcMat(:));
    pfcMat = mdl_df.Fitted;
    pfcMat = reshape(pfcMat,size(scMat));
    fcMat(isnan(fcMat)) = 0;
    for jj = 1:size(pfcMat,2)
        s(jj) = pdist2(pfcMat(:,jj)',fcMat(:,jj)',"spearman");
    end
    for jj = 1:26
        targetDist_area{jj}(kk) = nanmean(s(ipcp==jj)); % extract each area
    end
end

targetDist_area_vt = cellfun(@nanmean,targetDist_area);
clear fcMat_df

%% local R2 maps (rule sf_r2)
load(P.sf_r2,'r2_source','r2_target')

save(P.sc_fc_dist_rs,'cpind','ipind','r2_source','r2_target', ...
    'sourceDist_area','sourceDist_area_vt','sourceDistance','source_dist', ...
    'source_dist_area','source_map','targetDist_area','targetDist_area_vt', ...
    'targetDistance','target_dist','target_dist_area','target_dist_area_ips','target_map')
