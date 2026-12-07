%% S-F distance of the movement sessions, full and movement-free FC (pipeline rule sc_fc_dist_spm)
% Paths from sfc.paths (configs/paths.json). From fcmat_spm.mat (rule
% fcmat_movement): the group FC of the 18 sessions, full (fcMat) and residual
% after the movement model (fcMatx), each fitted on log10 SC and scored as in
% calc_sc_fc_distance.m (S-F distance = 1 - Spearman r of each pixel's FC
% profile and its fitted profile), and each session's R2 of FC on log10 SC.
% Writes sc_fc_dist_spm.mat in one save. Source of Fig. S4f-g
% (export_sfig_4.m).
% Since 2026-11-08 a pipeline rule; scMat is loaded (the old script took it
% from the workspace). Each session's R2 is the adjusted R2 of the fit,
% 1 - (1 - corr^2)(n - 1)/(n - 2) over its n complete connections (fitlm's
% Rsquared.Adjusted), as the revised Methods state (since 2026-11-12; the
% published Fig. S4f drew the ordinary corr^2, which differs by less than 1e-7
% over 14.7 million connections). n_full and n_res hold each session's n.

P = sfc.paths();
load(P.fcmat_spm, 'fcMat','fcMatx')
load(P.scmat, 'scMat')

fcMat_full = nanmean(fcMat,3);
fcMat_res = nanmean(fcMatx,3);
%%
x = nanmean(fcMat,3);
mdlc = fitlm(log10(scMat(:)),x(:));
x = nanmean(fcMatx,3);
mdlr = fitlm(log10(scMat(:)),x(:));

pfcMat_full = reshape(mdlc.Fitted,size(fcMat_full));
pfcMat_res = reshape(mdlr.Fitted,size(fcMat_full));

for jj = 1:size(fcMat_full,1)
dfull(jj) = pdist2(fcMat_full(jj,:),pfcMat_full(jj,:),"spearman");
end


for jj = 1:size(fcMat_full,2)
sfull(jj) = pdist2(fcMat_full(:,jj)',pfcMat_full(:,jj)',"spearman");
end

source_dist_full = dfull;
target_dist_full = sfull;


for jj = 1:size(fcMat_full,1)
dres(jj) = pdist2(fcMat_res(jj,:),pfcMat_res(jj,:),"spearman");
end

for jj = 1:size(fcMat_full,2)
sres(jj) = pdist2(fcMat_res(:,jj)',pfcMat_res(:,jj)',"spearman");
end

source_dist_res = dres;
target_dist_res = sres;


corr(dres',dfull','type','Pearson') % 0.9873
corr(sres',sfull','type','Pearson') % 0.9873

%% each session's R2 of FC on log10 SC, full and residual
logsc = log10(scMat(:));
nScan = size(fcMat,3);
r2full = zeros(1,nScan); r2res = r2full; n_full = r2full; n_res = r2full;
adjust = @(r2,n) 1 - (1-r2).*(n-1)./(n-2);   % one predictor
for jj = 1:nScan
    y = reshape(fcMat(:,:,jj),[],1); n_full(jj) = nnz(isfinite(logsc) & isfinite(y));
    r2full(jj) = adjust(corr(logsc,y,'rows','complete')^2,n_full(jj));
    y = reshape(fcMatx(:,:,jj),[],1); n_res(jj) = nnz(isfinite(logsc) & isfinite(y));
    r2res(jj) = adjust(corr(logsc,y,'rows','complete')^2,n_res(jj));
end

%%
save(P.sc_fc_dist_spm,'source_dist_full','target_dist_full','source_dist_res','target_dist_res','r2full','r2res','n_full','n_res')
