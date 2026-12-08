%% Local linear R2 of FC on log10(SC) (pipeline rule sf_r2)
% Paths from sfc.paths (configs/paths.json). For the group-average FC of the
% corrected signal, mean(fcMat_df,3,'omitnan'), it fits FC = a + b*log10(SC)
% along each source row and each target column. Writes sf_r2_rs.mat:
%   r2_source  1 x 2712 adjusted R2 per source pixel
%   r2_target  1 x 5420 adjusted R2 per target pixel
% calc_sc_fc_distance.m copies both into sc_fc_dist_rs.mat. The
% forced-running part moved to calc_sc_fc_distance_fr.m.

P = sfc.paths();
load(P.scmat, 'scMat')
load(P.fcmat, 'fcMat_df')
%% linear fitting r2
% The population-averaged FC of the article (the mean over each mouse's two
% sessions, then over the 14 mice) equals this mean over the 28 sessions:
% they are two per mouse, with the same values missing in both.
fcMat = mean(fcMat_df,3,'omitnan');
clear fcMat_df

clear r2
for jj = 1:size(fcMat,1)
    mdl = fitlm(log10(scMat(jj,:)), fcMat(jj,:));
    r2(jj) = mdl.Rsquared.Adjusted;
end
r2_source = r2;

clear r2
for jj = 1:size(fcMat,2)
    mdl = fitlm(log10(scMat(:,jj)), fcMat(:,jj));
    r2(jj) = mdl.Rsquared.Adjusted;
end
r2_target = r2;
save(P.sf_r2,'r2_source','r2_target')
