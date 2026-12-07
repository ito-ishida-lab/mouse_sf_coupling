%% FC of the movement sessions, full and movement-free (pipeline rule fcmat_movement)
% Paths from sfc.paths (configs/paths.json). For the 18 sessions with face
% video (configs/movement_scans.csv; 6 mice x 3), FC between the 2,712 seed
% pixels and the 5,420 target pixels from the corrected signal (df) and from
% its residual after the ridge model of orofacial movements and pupil (dx),
% and the model's cross-validated R2 map (spm_rigid.r2Map). Writes
% fcmat_spm.mat in one save: fcMat (full), fcMatx (residual), each
% 2,712 x 5,420 x 18; r2map (the R2 map of each session); scans.
% The ridge model ran in the legacy project (script_prepare_data.m,
% 2025-01-30) and appended df, dx, dp, spm_rigid and the example traces to
% each session file, which are inputs here. The FC is computed as there.
% Source of Fig. S4d-g (cal_sfc_full_vs_res.m, export_sfig_4.m).

P = sfc.paths();
load(P.cortex_index,'cpind','ipind')
scans = readtable(P.movement_scan_table,'TextType','string');
[~,name,ext] = fileparts(scans.source_path);
dataList = cellstr(fullfile(P.root.movement_sessions,name + ext));
nd = numel(dataList);

fcMat = zeros(numel(ipind),numel(ipind)+numel(cpind),nd);
fcMatx = fcMat;
r2map = [];   % takes the size of spm_rigid.r2Map
t0 = tic;
for jj = 1:nd
    load(dataList{jj},'df','dx','spm_rigid')

    dfcM = sfc.imT(sfc.imRot(df));
    fcMat(:,:,jj) = corr(dfcM(:,ipind),dfcM(:,[ipind;cpind]));

    dfcM = sfc.imT(sfc.imRot(dx));
    fcMatx(:,:,jj) = corr(dfcM(:,ipind),dfcM(:,[ipind;cpind]));

    r2map(:,:,jj) = spm_rigid.r2Map;
    sfc.loopdisp(dataList,jj,t0)
end
scans = scans.subject_id + "-" + scans.trial_id;
save(P.fcmat_spm,'fcMat','fcMatx','r2map','scans','-v7.3')
