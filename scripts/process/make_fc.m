%% FC matrices of the 28 resting-state sessions (pipeline rule fcmat)
% Paths from sfc.paths (configs/paths.json). For each session of the scan
% table (configs/local_coupling_subjects.csv; its SHA-256 is checked), the
% dF/F stacks are aligned to the CCF, resized to 114 x 114 and aligned to the
% full frame (ccfd_sim2full.mat), and the Pearson correlation of every source
% pixel (ipind) with every target pixel (ipind; cpind) is computed. Writes
% fcmat.mat (-v7.3; 3.3 GB per stack):
%   fcMat_df   corrected signal (df), 2,712 x 5,420 x 28 sessions
%   fcMat_db   raw 470-nm signal (db)
%   fcMat_dbf  raw signal band-passed 0.02-2 Hz
%   ipind, cpind, sessions (file names, scan-table order)
% The group mean is not stored: users take mean(fcMat_df,3,'omitnan').
% The Cux2 and Rbp4 part moved to make_fc_layers.m.

P = sfc.paths();
load(P.cortex_index,'ipind','cpind')
load(P.ccfd,'CCFdX')
scans = readtable(P.scan_table,'TextType','string');
[~,name,ext] = fileparts(scans.source_path);
sessions = name + ext;
dataList = fullfile(P.root.sessions,sessions);
nd = numel(dataList);
for jj = 1:nd
    assert(lower(sfc.coupling_validation('hash',dataList(jj)))==scans.source_sha256(jj), ...
        '%s differs from the scan table',dataList(jj));
end

%% calculate FC matrix
fcMat_df = zeros(size(ipind,1),size(ipind,1)+size(cpind,1),nd);
fcMat_db = zeros(size(ipind,1),size(ipind,1)+size(cpind,1),nd);
fcMat_dbf = zeros(size(ipind,1),size(ipind,1)+size(cpind,1),nd);

t0 = tic;
for jj = 1:nd
    load(dataList(jj),'df','db','CCFd')
    dfc = brainreg.alignToCCF(df,CCFd);
    dbc = brainreg.alignToCCF(db,CCFd);
    dfc = imresize(dfc,[114,114],'bilinear');
    dbc = imresize(dbc,[114,114],'bilinear');
    dfc = brainreg.alignToCCF(dfc,CCFdX);
    dbc = brainreg.alignToCCF(dbc,CCFdX);

    dbc(isnan(dbc)) = 0;
    dbc(isinf(dbc)) = 0;
    dfc(isnan(dfc)) = 0;
    dfc(isinf(dfc)) = 0;

    dfcM = sfc.imT(sfc.imRot(dfc));
    dfcS = dfcM(:,ipind);
    dfcB = dfcM(:,[ipind;cpind]);
    fcM = corr(dfcS,dfcB);
    fcMat_df(:,:,jj) = fcM;

    dfcM = sfc.imT(sfc.imRot(dbc));
    dfcS = dfcM(:,ipind);
    dfcB = dfcM(:,[ipind;cpind]);
    fcM = corr(dfcS,dfcB);
    fcMat_db(:,:,jj) = fcM;

    dbf = sfc.bpFilter(dbc,[0.02,2],5);
    dfcM = sfc.imT(sfc.imRot(dbf));
    dfcS = dfcM(:,ipind);
    dfcB = dfcM(:,[ipind;cpind]);
    fcM = corr(dfcS,dfcB);
    fcMat_dbf(:,:,jj) = fcM;

    sfc.loopdisp(cellstr(dataList),jj,t0)
end

save(P.fcmat,'cpind','ipind','sessions','fcMat_db','fcMat_dbf','fcMat_df','-v7.3')
