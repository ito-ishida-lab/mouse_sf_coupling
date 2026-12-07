%% Moran spectral surrogates of the S-F coupling map (pipeline rule moran_surrogates)
% Paths from sfc.paths (configs/paths.json). 20,000 Moran spectral
% surrogates (singleton procedure, seed 1234) of the S-F distance map
% (1 - coupling):
%   perm_target_dist      target distance of the 2,712 ipsilateral pixels
%   perm_source_dist      source distance of the same pixels
%   perm_target_dist_bi   target distance over both hemispheres (5,420 pixels):
%                         target_dist_area averages a target pixel's distance
%                         over both hemispheres, so a null for an area-level
%                         statistic is randomised over the same 5,420 pixels
% with their bases mem (ipsilateral) and mem_bi (both hemispheres), inverse
% distance between pixel positions. Writes perm_sc_fc_dist.mat in one save.
% Since 2026-11-08 a pipeline rule; the surrogates of the FC gradients
% (perm_gvectfc.mat, the published Fig. 6c null) are left out, as Fig. 6c now
% randomises the coupling map, and so is the montage of examples.

P = sfc.paths();
seed = 1234;

load(P.cortex_index, 'target_mask','ipind','cpind')
load(P.sc_fc_dist_rs, 'target_dist','source_dist')
% Moran eigenvectors of the ipsilateral target pixels, weights 1/distance.
mem = sfc.moran_basis(sfc.pixel_coords(ipind,size(target_mask.bitmap)));
Y = sfc.moran_randomization(target_dist(1:2712)',mem,20000,'random_state',seed);
perm_target_dist = squeeze(Y);
Y = sfc.moran_randomization(source_dist(1:2712)',mem,20000,'random_state',seed);
perm_source_dist = squeeze(Y);

%% bilateral surrogates, over both hemispheres of the target support
mem_bi = sfc.moran_basis(sfc.pixel_coords([ipind;cpind],size(target_mask.bitmap)));
Y = sfc.moran_randomization(target_dist',mem_bi,20000,'random_state',seed);
perm_target_dist_bi = squeeze(Y);
clear Y

save(P.moran_surrogates,'perm_target_dist','perm_source_dist','mem','ipind','seed', ...
    'mem_bi','perm_target_dist_bi','cpind','-v7.3')
