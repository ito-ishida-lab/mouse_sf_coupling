% Supplementary figure 3: individual and direction-specific S-F coupling
%
% Draws only from the source data in data/final/sfig3, written by
% scripts/process/export_sfig_3.m, and saves to figures/rebuilt/sfig3
% (2026-11-08). The numbers of the Supplementary Text on SC directionality
% and the r printed on panel c (hemispheres, source vs target; 2026-11-09)
% are in sfig3_numbers.csv; tests/validation_sfig_3.m checks them. Panel b is
% a schematic.

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig3');
figDir = fullfile('figures','rebuilt','sfig3');
if ~exist(figDir,'dir'), mkdir(figDir); end

%% A: individual S-F coupling maps
A = load(fullfile(src,'sfig3a_individual_maps.mat'),'maps');
plt.fig;
ops.cm = kindlmann;
ops.clim = [0.4,1];
ops.pos = [3,5,0,0];
plt.montage(A.maps,ops);
colorbar off;
sfc.savepng('fc_sc_diff_target_individual',gcf,figDir)

%% C: source and target S-F coupling of the three lines
C = load(fullfile(src,'sfig3c_maps.mat'));
suffix = ["","_cux","_rbp"];
for L = 1:3
    plt.imsc(C.source_maps(:,:,L),'clim',[0.4 1],'cm',kindlmann); colorbar off;
    sfc.savepng("fc_sc_diff_source"+suffix(L),gcf,figDir)
    plt.imsc(C.target_maps(:,:,L),'clim',[0.4 1],'cm',kindlmann); colorbar off;
    sfc.savepng("fc_sc_diff_target"+suffix(L),gcf,figDir)
end

%% D: similarity between the lines' maps (the article shows the target maps)
T = readtable(fullfile(src,'sfig3d_similarity.csv'),'TextType','string');
clims = struct('source',[0.7 .9],'target',[0.4 .9]);
%for map = ["source","target"]
for map = "target"   % as published (the matrix of the source maps is not in the article)
    m = reshape(T.pearson_r(T.map==map),3,3);
    plt.mat(m)
    cm = viridis;
    cm(end,:) = [0.6,0.6,0.6];
    colormap(cm)
    clim(clims.(map))
    colorbar off
    % as submitted (legacy .fig; 2026-11-24): framed, ticks in with no length (the current
    % plt.mat draws them out, 0.02, without frame)
    set(gca,'Box','on','TickDir','in','TickLength',[0 0])
    sfc.savepng("pearson_sfd_"+map+"_camk_cux_rbp.png",gcf,figDir)
end

