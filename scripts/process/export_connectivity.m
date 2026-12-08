%% Shared connectivity data (L2): data/final/shared
% Pipeline rule shared; paths from sfc.paths (configs/paths.json). It writes
% the SC matrix, the group-mean FC matrices and the cortical area index that
% several figures draw from (Figures 2, 3 and 6), each with a provenance
% sidecar <file>.json (sfc.write_manifest).
%
%
% Files:
%   sc_matrix.mat     sc: projection density (PD) from each of the 2,712
%                     right-hemisphere source pixels (rows) to the 5,420 target
%                     pixels (columns: 2,712 ipsilateral, then 2,708 contralateral)
%   fc_matrix.mat     fc_corrected, fc_raw: FC between the same pixels, mean over
%                     the 28 sessions (14 mice x 2)
%   cortex_areas.mat  the pixel and Allen area of every row and column, area
%                     names and colours, and the area and edge maps
%
% fcMat_df and fcMat_db are read from fcmat.mat (3.3 GB each).
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs;
% L4 = source data):
%   scmat.mat         make_sc.m <- scmaps.mat, cortex_index.mat, topview_100.mat,
%                     source_mask.mat. Source pixel 819 takes the map of pixel
%                     818 (sind(819) = sind(818)).
%   scmaps.mat        make_projection_density_maps.m <- the Knox et al. (2018)
%                     model (L4: data/ambca_knox nodes.mat, weights.mat,
%                     source_mask.mat, target_mask.mat) and
%                     external/ccf_streamline/topview_100.mat (L4, ccf_streamlines)
%   fcmat.mat         make_fc.m <- the 28 resting-state sessions (L4, listed with
%                     their SHA-256 in configs/local_coupling_subjects.csv;
%                     df, db, CCFd, preprocessed outside this project),
%                     data/raw/ccfd_sim2full.mat, cortex_index.mat
%   cortex_index.mat  make_cortex_parcellation.m <- topview_100.mat,
%                     configs/area_colors.csv, configs/area_modules.json

P = sfc.paths();
outDir = fileparts(P.shared_sc);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_connectivity.m';
scmat = P.scmat;
fcmat = P.fcmat;
cortex = P.cortex_index;

%% SC matrix
S = load(scmat,'scMat','ipind','cpind');
sc = S.scMat;
ipind = S.ipind;
cpind = S.cpind;
assert(isequal(size(sc),[numel(ipind),numel(ipind)+numel(cpind)]),'scMat is not sources x (ipsilateral, contralateral) targets');
fS = P.shared_sc;
save(fS,'sc','ipind','cpind')
sfc.write_manifest(fS,'producer',me, ...
    'inputs',table(string(scmat),"scripts/process/make_sc.m",'VariableNames',{'path','made_by'}), ...
    'is',"SC matrix: Knox-model projection density between cortical pixels of the topview (2,712 sources x 5,420 targets)", ...
    'legend',struct('sc',"PD from each right-hemisphere source pixel (row) to each target pixel (column: 2,712 ipsilateral, then 2,708 contralateral); figures draw log10(sc)", ...
    'ipind',"linear index of each source / ipsilateral target pixel in the 114 x 114 map (rot90 of the topview frame; see cortex_areas.mat)", ...
    'cpind',"linear index of each contralateral target pixel"));
clear S sc

%% group-mean FC matrices
F = load(fcmat,'fcMat_df');
% The population-averaged FC of the article (the mean over each mouse's two
% sessions, then over the 14 mice) equals this mean over the 28 sessions:
% they are two per mouse, with the same values missing in both.
fc_corrected = mean(F.fcMat_df,3,'omitnan');
n_sessions = size(F.fcMat_df,3);
clear F
F = load(fcmat,'fcMat_db');
fc_raw = mean(F.fcMat_db,3,'omitnan');
clear F
fF = P.shared_fc;
save(fF,'fc_corrected','fc_raw','n_sessions')
sfc.write_manifest(fF,'producer',me, ...
    'inputs',table(string(fcmat),"scripts/process/make_fc.m",'VariableNames',{'path','made_by'}), ...
    'is',"FC matrices: Pearson r of dF/F between the pixels of sc_matrix.mat, mean over 28 sessions (14 mice x 2)", ...
    'legend',struct('fc_corrected',"FC of the 405-nm-corrected signal, same rows and columns as sc", ...
    'fc_raw',"FC of the raw 470-nm signal", ...
    'n_sessions',"sessions averaged (each mouse has 2, so this is also the mean of the mouse means)"));
clear fc_corrected fc_raw

%% cortical areas
C = load(cortex);
assert(isequal(C.ipind,ipind) && isequal(C.cpind,cpind),'cortex_index.mat and scmat.mat order pixels differently');
ipbar = C.ipbar;
cpbar = C.cpbar;
area_name = string(C.areaName);
area_color = C.areacm;
area_map = C.areaMap;
edge_map = C.edgeMap;
fA = P.shared_areas;
save(fA,'ipind','cpind','ipbar','cpbar','area_name','area_color','area_map','edge_map')
sfc.write_manifest(fA,'producer',me, ...
    'inputs',table(string(cortex),"scripts/process/make_cortex_parcellation.m",'VariableNames',{'path','made_by'}), ...
    'is',"Cortical pixels and Allen areas of the SC and FC matrices", ...
    'legend',struct('ipind',"pixel of each matrix row and of the first 2,712 columns (linear index, 114 x 114; draw with rot90(map,-1))", ...
    'cpind',"pixel of the last 2,708 columns",'ipbar',"area (1-26) of each ipind pixel",'cpbar',"area (1-26) of each cpind pixel", ...
    'area_name',"Allen acronym of areas 1-26",'area_color',"RGB colour of areas 1-26 (Fig. 2b)", ...
    'area_map',"area map of the 114 x 114 frame (its size sets the frame of ipind and cpind)",'edge_map',"area borders"));

