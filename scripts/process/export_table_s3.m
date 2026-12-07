%% Table S3: summary of the robustness analysis of Fig. 4 (pipeline rule table_s3)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It writes one file,
% data/final/table_s3_robustness_summary.csv, from saved results, unrounded,
% and prints the table rounded as in the supplement.
%
%
% Columns and sources (one row per Fig. 4 panel, a-g):
%   n, r, p_uncorrected, p_spatial   coupling_phenotype_spatial_nulls.csv
%                                    (r_bilateral, p_uncorrected_published,
%                                    p_moran_bilateral)
%   loro_r_min, loro_r_max           coupling_phenotype_omission_sensitivity.csv,
%                                    Spearman rows
%   fdr_q                            BH over the seven uncorrected p
%   morans_i                         morans_i.csv: the phenotype's Moran's I on
%                                    ranks over the panel's areas
% Since 2026-11-12 the file has a provenance sidecar <file>.json
% (sfc.write_manifest).

P = sfc.paths();
outPath = P.table_s3;
label = dictionary("t1t2","T1w/T2w","oligodendrocyte_density","Oligo. density", ...
    "ei_neuron_ratio","E/I neuron ratio","psd95_intensity","PSD95 intensity", ...
    "sap102_density","SAP102 density","hierarchy_cc_iterated","Hierarchy score", ...
    "gene_pc1","Gene PC1");

nul = readtable(P.phenotype_spatial_nulls,'TextType','string');
om = readtable(P.phenotype_omission,'TextType','string');
om = om(om.statistic=="spearman_r",:);
mi = readtable(P.morans_i_csv,'TextType','string');
mi = mi(mi.level=="area",:);
assert(isequal(om.panel,nul.panel) && isequal(om.phenotype,nul.phenotype) && isequal(mi.map,nul.phenotype), ...
    'The three sources do not list the panels in the same order');
assert(isequal(om.n,nul.n) && isequal(mi.n,nul.n),'The three sources disagree on n');
assert(max(abs(om.theta-nul.r_bilateral))<1e-12,'The omission and null tables disagree on r');
[~,~,~,q] = sfc.fdr_bh(nul.p_uncorrected_published,0.05);

tableS3 = table(nul.panel,label(nul.phenotype),nul.n,nul.r_bilateral,om.loro_min,om.loro_max, ...
    nul.p_uncorrected_published,q(:),mi.morans_i,nul.p_moran_bilateral, ...
    'VariableNames',{'panel','phenotype','n','r','loro_r_min','loro_r_max', ...
    'p_uncorrected','fdr_q','morans_i','p_spatial'});
writetable(tableS3,outPath);
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});
sfc.write_manifest(outPath,'producer','scripts/process/export_table_s3.m', ...
    'inputs',made({P.phenotype_spatial_nulls;P.phenotype_omission;P.morans_i_csv}, ...
        ["scripts/process/cal_coupling_phenotype_nulls.m";"scripts/process/cal_coupling_phenotype_omission.m";"scripts/process/cal_morans_i.m"]), ...
    'is',"Table S3: robustness of the Fig. 4a-g associations, one row per panel, unrounded", ...
    'legend',struct('panel',"Fig. 4 panel (a-g)",'phenotype',"cortical property, as labelled in the supplement", ...
    'n',"areas in the correlation",'r',"Spearman r of S-F coupling (bilateral) and the property (r_bilateral of the spatial-null table)", ...
    'loro_r_min',"smallest r when one area is left out (Spearman rows of the omission table)",'loro_r_max',"largest r when one area is left out", ...
    'p_uncorrected',"uncorrected p of r (p_uncorrected_published)",'fdr_q',"Benjamini-Hochberg q over the seven uncorrected p", ...
    'morans_i',"Moran's I of the property on ranks over the panel's areas (morans_i.csv, area level)", ...
    'p_spatial',"spatial p from the bilateral Moran null (p_moran_bilateral of the spatial-null table)"));

fprintf('Table S3\nPanel | Phenotype | n | r | LORO-r min | LORO-r max | Uncorrected p | FDR-q | Moran''s I | Spatial p\n');
for k = 1:height(tableS3)
    t = tableS3(k,:);
    fprintf('%s | %s | %d | %.2f | %.2f | %.2f | %s | %.2f | %.2f | %.2f\n',t.panel,t.phenotype,t.n, ...
        t.r,t.loro_r_min,t.loro_r_max,p_text(t.p_uncorrected),t.fdr_q,t.morans_i,t.p_spatial);
end
fprintf('Wrote %s\n',outPath);

%% ------------------------------------------------------------------------
function s = p_text(p)
% Rounded as in the supplement: two decimals, or one significant digit below 0.01.
if p < 0.01
    s = sprintf('%.1g',p);
else
    s = sprintf('%.2f',p);
end
end
