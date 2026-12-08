%% Functional and structural gradients (pipeline rule gradients)
% Paths from sfc.paths (configs/paths.json). Principal gradients (BrainSpace
% GradientMaps: normalized angle kernel, PCA, 3 components) of
%   - the group FC of the resting state (mean of the 28 corrected sessions,
%     fcMat_df; Fig. 6a-c): gmapfc (maps), gvectfc (5420 x 3, pixels ipind
%     then cpind) and gm_rs in gradient_maps_rs.mat;
%   - each mouse's FC (mean of its two sessions, NaN set to 0.0001; Fig. 6d):
%     GM_fc, in the same file;
%   - the SC matrix (gradient 1 sign-flipped; Fig. S6): gmapsc, gvectsc and
%     gm_sc in gradient_maps_sc.mat.
% gradient_maps_rs.mat also carries cm1, the hand-made colours of Fig. 6b
% (configs/gradient_colors.csv), so that the file keeps the variables it had.
% Each file is written in one save. The forced-running gradients moved to
% make_grads_fr.m (2026-11-08).

P = sfc.paths();
%% Gradient maps
load(P.scmat,'scMat')
load(P.fcmat, 'fcMat_df')
load(P.cortex_index,'areaMap','cpind','ipind')
%%
gm = GradientMaps('kernel','na','approach','pca','n_components',3);
% The population-averaged FC of the article (the mean over each mouse's two
% sessions, then over the 14 mice) equals this mean over the 28 sessions:
% they are two per mouse, with the same values missing in both.
fcMat = nanmean(fcMat_df,3);
% one row per target pixel (5,420), its FC with the 2,712 sources
gm_rs = gm.fit(fcMat');
gmaps = gm_rs.gradients{1};
im = zeros(114,114,3);
for jj = 1:3
    x = zeros(114,114);
    x([ipind; cpind]) = gmaps(:,jj);
    im(:,:,jj) = x;
end
gmapfc = rot90(im,-1);
gmapfc(gmapfc==0) = nan;
gvectfc = gmaps;
gvectfc(:,1) = gvectfc(:,1);

gm_sc = gm.fit(scMat');
gmaps = gm_sc.gradients{1};
im = zeros(114,114,3);
for jj = 1:3
    x = zeros(114,114);
    x([ipind; cpind]) = gmaps(:,jj);
    im(:,:,jj) = x;
end
gmapsc = rot90(im,-1);
gmapsc(gmapsc==0) = nan;
gmapsc(:,:,1) = -gmapsc(:,:,1);
gvectsc = gmaps;
gvectsc(:,1) = -gvectsc(:,1);
save(P.gradients_sc,"gmapsc","gvectsc","gm_sc")

%% Gradient maps for individuals
fcMat_df = reshape(fcMat_df,2712,5420,2,14); % 2 scans for 14 subjects
fcMat_df = squeeze(mean(fcMat_df,3));
gm = GradientMaps('kernel','na','approach','pca','n_components',3);
for jj = 1:14
    fcMat = fcMat_df(:,:,jj);
    fcMat(isnan(fcMat)) = 0.0001;
    gm1 = gm.fit(fcMat');
    GM_fc{jj} = gm1;
end

%% the colours of Fig. 6b, chosen by hand (one per pixel of gvectfc)
colors = readtable(P.gradient_colors);
assert(isequal(colors.pixel,double([ipind; cpind])),'gradient_colors.csv is not in the order of gvectfc');
cm1 = [colors.r colors.g colors.b];

save(P.gradients_rs,"gmapfc","gvectfc","gm_rs","GM_fc","cm1")
