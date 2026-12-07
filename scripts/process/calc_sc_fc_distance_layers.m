%% S-F distance maps of the Cux2 and Rbp4 lines (pipeline rule sc_fc_dist_layers)
% Paths from sfc.paths (configs/paths.json). For the group-average FC of each
% line (mean of its sessions, corrected signal) the S-F distance of a pixel is
% 1 - Spearman r between its FC and SC profiles (rank-based, so the same as
% against the FC predicted from log10(SC)). Writes sc_fc_dist_cux.mat and
% sc_fc_dist_rbp.mat (source and target maps and vectors, ipind, cpind).
% Moved from calc_sc_fc_distance.m on 2026-11-08 unchanged apart from the paths.

P = sfc.paths();
load(P.scmat, 'scMat')
load(P.cortex_index,'areaMap','cpind','ipind')
%%
load(P.fcmat_cux, 'fcMat_df_cux')
load(P.fcmat_rbp, 'fcMat_df_rbp')

%% distance between the SC and FC for each layer
cuxMean = nanmean(fcMat_df_cux,3);
rbpMean = nanmean(fcMat_df_rbp,3);

for jj = 1:size(fcMat_df_cux,2)
    s(jj) = pdist2(cuxMean(:,jj)',scMat(:,jj)',"spearman");
end

im = zeros(size(areaMap));
im([ipind; cpind]) = s;
im = rot90(im,-1);
im(im==0)=nan;
target_map_cux = im;
target_dist_cux = s;

clear s
for jj = 1:size(fcMat_df_cux,1)
    s(jj) = pdist2(cuxMean(jj,:),scMat(jj,:),"spearman");
end

im = zeros(size(areaMap));
im(ipind) = s;
im = rot90(im,-1);
im(im==0)=nan;
source_map_cux = im;
source_dist_cux = s;

%%
for jj = 1:size(fcMat_df_rbp,2)
    s(jj) = pdist2(rbpMean(:,jj)',scMat(:,jj)',"spearman");
end
im = zeros(size(areaMap));
im([ipind; cpind]) = s;
im = rot90(im,-1);
im(im==0)=nan;
target_map_rbp = im;
target_dist_rbp = s;

clear s
for jj = 1:size(fcMat_df_rbp,1)
    s(jj) = pdist2(rbpMean(jj,:),scMat(jj,:),"spearman");
end

im = zeros(size(areaMap));
im(ipind) = s;
im = rot90(im,-1);
im(im==0)=nan;
source_map_rbp = im;
source_dist_rbp = s;


%%
save(P.sc_fc_dist_cux,'source_map_cux','source_dist_cux',...
    'target_map_cux','target_dist_cux','ipind','cpind')
save(P.sc_fc_dist_rbp,'source_map_rbp','source_dist_rbp',...
    'target_map_rbp','target_dist_rbp','ipind','cpind')
