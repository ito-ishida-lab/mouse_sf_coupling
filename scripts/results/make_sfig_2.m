% Supplementary figure 2: FC of the Cux2 (layer 2/3) and Rbp4 (layer 5) lines
%
% Draws only from the source data in data/final/sfig2, written by
% scripts/process/export_sfig_2.m, and saves to figures/rebuilt/sfig2
% (2026-11-08); tests/validation_sfig_2.m checks it. The Camk2 row of panel a
% is Fig. 2a. As in Fig. 2, panel a's maps are the plain mean over sessions
% (they were bootstrap means without a fixed seed) with the seeds in the
% frame of the FC maps, and panel c plots the connections of Fig. 2c (the old
% script drew an unseeded sample).

%% get the paths
sfc.get_paths;
src = fullfile(workpath.resfld,'sfig2');
figDir = fullfile('figures','rebuilt','sfig2');
if ~exist(figDir,'dir'), mkdir(figDir); end
% Axes as submitted (2026-11-24): c as Fig. 2c, 17 pt (legacy script), axis 1 pt and
% box on (2025 plt.scatter_density), ticks in
axops = sfc.axops_submitted(17,1);

%% A: example FC maps of the Cux2 and Rbp4 lines
A = load(fullfile(src,'sfig2a_example_maps.mat'));
tag = ["cux","rbp"];
for L = 1:2
    for k = 1:numel(A.seeds)
        dfmap1 = (1-A.edge).*A.fc_maps(:,:,k,L);
        dfmap1(dfmap1==0)=nan;
        plt.imsc(dfmap1,'clim',[0,1],'cm',plasma); colorbar off;
        hold on
        scatter(A.seed_fc(k,1),A.seed_fc(k,2),90,[15,158,213]/255,"filled")
        sfc.savepng(sprintf('example_fc_%s_pixel_ind_%d',tag(L),A.seeds(k)),gcf,figDir)
    end
end

%% B: FC matrices of the Cux2 and Rbp4 lines
if sfc.has_files('Fig. S2b', fullfile(src, 'sfig2b_fc_matrices.mat'))   % a Zenodo file (fetch_data)
    B = load(fullfile(src,'sfig2b_fc_matrices.mat'));
    ops.cm = plasma;
    ops.clim = [0,1];
    ops.ticks = 'off';
    ops.fig = plt.fig([800,400]);
    h = plt.mat(B.fc_cux,ops);
    colorbar off;
    box on   % framed, as submitted (the 2025 plt.mat drew the matrix in a framed image axes; 2026-11-24)
    sfc.savepng('fcmat_df_cux.png',gcf,figDir)
    ops.fig = plt.fig([800,400]);
    h = plt.mat(B.fc_rbp,ops);
    colorbar off;
    box on   % framed, as submitted
    sfc.savepng('fcmat_df_rbp.png',gcf,figDir)
    clear B
end

%% C: layer-specific FC against the full SC (statistics in sfig2_numbers.csv)
E = readtable(fullfile(src,'sfig2c_scatter_edges.csv'));
clear ops
ops.sz = 8;
ops.cm = viridis(256);
ops.fitLine = 1;
ops.fitLineColor = [1 0 0];   % pure red, as every fit line of the paper (user, 2026-11-18)
ops.fontSize = 17;
ops.corrType = 'none';
ops.colorStyle = 'density';
ylab = {'FC (Cux2)','FC (Rbp4)'};
for L = 1:2
    ops.fig = plt.fig(300);
    h = plt.scatter(E.log10_sc,E.("fc_"+tag(L)),ops);
    plt.setAx(gca,axops)
    box on;
    colorbar off
    ylim([0,1])
    xlim([-12,0])
    yticks(0:0.5:1)   % FC ticks as the submitted S2c (2026-11-24)
    xlabel('log-SC(WT)'); ylabel(ylab{L})
    sfc.savepdf(sprintf('acfc_scatter_%s',tag(L)),gcf,figDir)
end
