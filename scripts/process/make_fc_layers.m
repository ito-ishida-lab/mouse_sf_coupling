%% FC matrices of the Cux2 and Rbp4 lines (pipeline rule fcmat_layers)
% Paths from sfc.paths (configs/paths.json). For each session of the layer
% scan table (configs/layer_scans.csv; its SHA-256 is checked), the corrected
% dF/F stack is aligned as in make_fc.m (CCF, 114 x 114, full frame) and the
% Pearson correlation of every source pixel (ipind) with every target pixel
% (ipind; cpind) is computed. Writes (-v7.3):
%   fcmat_cux.mat   fcMat_df_cux, 2,712 x 5,420 x 14 sessions (7 mice)
%   fcmat_rbp.mat   fcMat_df_rbp, 2,712 x 5,420 x 10 sessions (5 mice)
%   each with ipind, cpind and sessions (file names, scan-table order)
% Only the corrected signal is kept (user review pending, 2026-11-08): the
% earlier files also held the raw (db) and band-passed raw stacks and
% fcmat_area_*, which nothing in the repository reads.

P = sfc.paths();
load(P.cortex_index,'ipind','cpind')
load(P.ccfd,'CCFdX')
scans = readtable(P.layer_scan_table,'TextType','string');
[~,name,ext] = fileparts(scans.source_path);
sessions = name + ext;
dataList = fullfile(P.root.layer_sessions,sessions);
nd = numel(dataList);
for jj = 1:nd
    assert(lower(sfc.coupling_validation('hash',dataList(jj)))==scans.source_sha256(jj), ...
        '%s differs from the scan table',dataList(jj));
end

%% calculate FC matrix
fcMat_df = zeros(size(ipind,1),size(ipind,1)+size(cpind,1),nd);

t0 = tic;
for jj = 1:nd
    load(dataList(jj),'df','CCFd')
    dfc = brainreg.alignToCCF(df,CCFd);
    dfc = imresize(dfc,[114,114],'bilinear');
    dfc = brainreg.alignToCCF(dfc,CCFdX);
    dfc(isnan(dfc)) = 0;
    dfc(isinf(dfc)) = 0;

    dfcM = sfc.imT(sfc.imRot(dfc));
    dfcS = dfcM(:,ipind);
    dfcB = dfcM(:,[ipind;cpind]);
    fcMat_df(:,:,jj) = corr(dfcS,dfcB);

    sfc.loopdisp(cellstr(dataList),jj,t0)
end

cux = scans.line=="Cux2";
rbp = scans.line=="Rbp4";
assert(nnz(cux)==14 && nnz(rbp)==10,'expected 14 Cux2 and 10 Rbp4 sessions');
fcMat_df_cux = fcMat_df(:,:,cux);
fcMat_df_rbp = fcMat_df(:,:,rbp);
clear fcMat_df
s = sessions; sessions = s(cux);
save(P.fcmat_cux,'cpind','ipind','sessions','fcMat_df_cux','-v7.3')
sessions = s(rbp);
save(P.fcmat_rbp,'cpind','ipind','sessions','fcMat_df_rbp','-v7.3')
