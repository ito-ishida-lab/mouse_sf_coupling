%% Figure 4 source data (L2): data/final/fig4
% Pipeline rule fig4; paths from sfc.paths (configs/paths.json). It writes the
% data drawn in Figure 4 and the numbers the text cites with it, each file
% with a provenance sidecar <file>.json (sfc.write_manifest). make_fig_4.m
% draws from these files.
%
%
% Files:
%   fig4ag_values.csv   the 26 areas: S-F coupling and the seven properties of a-g
%   fig4h_genes.csv     each gene of panel h: Spearman r, R2 (ordinary and
%                       adjusted), p, FDR q
%   fig4_numbers.csv    the numbers the text cites with Figure 4, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/interim/coupling_phenotype_reproduction.mat  cal_coupling_phenotype_inputs.m
%       <- cortex_index.mat, sc_fc_dist_rs.mat and five files of data/raw (L4):
%       T1T2DataTables.mat, cell_density_ero_2018_sorted.xlsx,
%       synaptic_density_data.xlsx, hierarchy_summary_NoCreConf.xlsx and the
%       gene file below; the values by area name (panel f with VISrl, n = 25)
%   data/interim/sc_fc_dist_rs.mat   calc_sc_fc_distance.m (Fig. 3)
%   data/raw/PCAResults_bayesian_brainExpressed_scaledSigmoid_benCombo.mat (L4)
%   data/final/shared/cortex_areas.mat  export_connectivity.m
% Panels a-g: Spearman r and uncorrected p over the areas with a value; R2 is
% the adjusted R2 of the linear fit (sfc.rsquared); q is Benjamini-Hochberg
% over the seven panels. Panel h: each gene's Spearman r over the areas where
% the gene has a value (n, 21 to 23), its p by the t approximation (as
% published, see section h), BH across genes. Its x-axis is
% sign(r) * the ordinary R2 of the linear fit on the same values (user,
% 2026-11-08). The published analysis set a missing gene value to 0
% (sfc.n2z) before ranking, which changed r for the 27 genes with a missing
% value and put Mapk3 among the genes at q < 0.05 (74 then, 73 now); the user
% chose to drop the missing values on 2026-11-11. The published axis took
% |adjusted R2|, which folds the genes with a negative adjusted R2 outward; the
% adjusted R2 is kept, signed, as r2_adjusted. The gene atlas uses the older
% area names, so VISrl is looked up as PTLp.

P = sfc.paths();
outDir = fileparts(P.fig4_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_fig_4.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});

%% a-g: S-F coupling and the seven properties of each area
fRep = P.phenotype_reproduction; fDist = P.sc_fc_dist_rs; fA = P.shared_areas;
E = load(fRep,'in');
D = load(fDist,'target_dist_area');
A = load(fA,'area_name');
in = E.in;
assert(isequal(in.areaName(:),string(A.area_name(:))),'areas are not in cortex_areas.mat order');
% The regional S-F coupling of the article is the mean coupling of the
% area's pixels in both hemispheres. target_dist_area is their mean S-F
% distance (calc_sc_fc_distance.m), and 1 minus it is the same mean.
sf_coupling = 1 - double(D.target_dist_area(:));   % as the published make_fig_4.m
assert(max(abs(sf_coupling-in.coupling.bilateral))<=1e-12,'coupling differs from coupling_phenotype_reproduction.mat');
panels = string({in.panels.panel})';
phenotype = string({in.panels.phenotype})';
values = table((1:26)',in.areaName(:),in.module(:),num17(sf_coupling),'VariableNames',{'area_index','acronym','harris_module','sf_coupling'});
n = zeros(7,1); r = n; p = n; r2 = n;
for k = 1:7
    y = in.panels(k).value(:);
    values.(phenotype(k)) = num17(y);
    ok = isfinite(y);
    n(k) = nnz(ok);
    [r(k),p(k)] = corr(sf_coupling(ok),y(ok),'Type','Spearman');
    r2(k) = sfc.rsquared(sf_coupling(ok),y(ok));
end
[~,~,~,q] = sfc.fdr_bh(p,0.05);
fv = P.fig4_values;
writetable(values,fv)
sfc.write_manifest(fv,'producer',me, ...
    'inputs',made({fRep;fDist;fA},["scripts/process/cal_coupling_phenotype_inputs.m";"scripts/process/calc_sc_fc_distance.m";"scripts/process/export_connectivity.m"]), ...
    'is',"Fig. 4a-g: S-F coupling and seven cortical properties of the 26 areas (NaN: no value for the area)", ...
    'legend',struct('area_index',"row of the areas in cortex_areas.mat; the scatter colours each by its area_color", ...
    'acronym',"area (Allen CCFv3; VISrl's values in atlases on the older names are PTLp's)",'harris_module',"module of Harris et al. (2019)", ...
    'sf_coupling',"mean S-F coupling of the area's pixels, both hemispheres (1 - target_dist_area)", ...
    't1t2',"a: T1w/T2w ratio (Fulcher et al., 2019)",'oligodendrocyte_density',"b: oligodendrocytes per mm3 (Ero et al., 2018)", ...
    'ei_neuron_ratio',"c: excitatory / inhibitory neuron density (Ero et al., 2018)",'psd95_intensity',"d: PSD95 intensity (Zhu et al., 2018)", ...
    'sap102_density',"e: SAP102 puncta density (Zhu et al., 2018)",'hierarchy_cc_iterated',"f: hierarchy score, cortico-cortical, iterated (Harris et al., 2019)", ...
    'gene_pc1',"g: PC1 of the brain-expressed genes (Fulcher et al., 2019)"));

%% h: individual genes, each on the areas where it has a value
fGene = P.gene_pca;
G = load(fGene,'normalizedGeneData','structInfo','geneInfo');
geneArea = in.areaName(:);
geneArea(geneArea=="VISrl") = "PTLp";
[hasGene,xid] = ismember(lower(geneArea),lower(string(G.structInfo.acronym)));
assert(isequal(hasGene,isfinite(in.panels(7).value(:))),'gene areas differ from panel g');
gene = G.normalizedGeneData(xid(hasGene),:);
x = sf_coupling(hasGene);
nGene = size(gene,2);
ng = zeros(nGene,1); rg = nan(nGene,1); pg = rg; r2g = rg; r2a = rg;
for kk = 1:nGene
    ok = isfinite(gene(:,kk));
    ng(kk) = nnz(ok);
    rg(kk) = corr(gene(ok,kk),x(ok),'Type','Spearman');
    mdl = fitlm(gene(ok,kk),x(ok));
    r2g(kk) = mdl.Rsquared.Ordinary;
    r2a(kk) = mdl.Rsquared.Adjusted;   % sfc.rsquared
end
% p: the t approximation for every gene, as published. The published analysis
% passed all genes to corr at once; because some genes have tied values, corr
% then computes every gene's p by this approximation. A call per gene would
% switch the genes without ties to the Edgeworth series (AS 89), a different p
% for about 1,000 genes (57 genes at q < 0.05 instead of 73; log 2026-11-11).
pg = 2*tcdf(-abs(rg).*sqrt((ng-2)./(1-rg.^2)),ng-2);
[h,~,~,qg] = sfc.fdr_bh(pg,0.05);
genes = table(string(G.geneInfo.acronym(:)),string(G.geneInfo.name(:)),G.geneInfo.entrez_id(:), ...
    ng,num17(rg),num17(r2g),num17(r2a),num17(pg),num17(qg(:)),h(:), ...
    'VariableNames',{'symbol','name','entrez_id','n','r','r2','r2_adjusted','p','q','fdr'});
fh = P.fig4_genes;
writetable(genes,fh)
sfc.write_manifest(fh,'producer',me,'inputs',made({fGene;fRep;fDist},["";"scripts/process/cal_coupling_phenotype_inputs.m";"scripts/process/calc_sc_fc_distance.m"]), ...
    'is',sprintf("Fig. 4h: association of each of the %d genes with S-F coupling over the %d areas in the gene atlas",size(gene,2),nnz(hasGene)), ...
    'legend',struct('symbol',"gene symbol",'name',"gene name",'entrez_id',"Entrez ID", ...
    'n',"areas where the gene has a value (23 areas in the gene atlas)", ...
    'r',"Spearman r with S-F coupling over those n areas (a missing gene value is left out, not set to 0)", ...
    'r2',"ordinary R2 (squared Pearson r) of the linear fit on the same n areas; the volcano's x is sign(r) * r2", ...
    'r2_adjusted',"adjusted R2 of the same fit (sfc.rsquared), signed; the published volcano's x was sign(r) * |r2_adjusted|", ...
    'p',"uncorrected p of r, t approximation with n - 2 degrees of freedom (as published); the volcano's y is -log10(p)",'q',"Benjamini-Hochberg q across the genes", ...
    'fdr',"q < 0.05 (red in the volcano)"));

%% numbers cited with Figure 4
resA = "Results, Fig. 4a-f paragraph ('We found that the regional S-F coupling...')";
resG = "Results, Fig. 4g-h paragraph ('To further explore...')";
printedR = ["-0.53","-0.63","-0.66","-0.57","-0.51","0.14","0.49"];
printedR2 = ["0.21","0.21","0.29","0.15","0.18","-0.02","0.21"];
printedQ = ["< 0.05","< 0.01","< 0.01","< 0.05","> 0.05","> 0.05","< 0.05"];   % the revised text (fixed cut-offs, 2026-11-11)
printedN = ["23","22","22","16","16","25","23"];
rows = strings(0,7);
for k = 1:7
    where = resA; if panels(k)=="g", where = resG; end
    src = "data/final/fig4/fig4ag_values.csv";
    rows = [rows; ...
        "n_"+panels(k),panels(k),"legend 4"+panels(k),"n = "+printedN(k),num17(n(k)),src,"areas with a value of "+phenotype(k); ...
        "r_"+panels(k),panels(k),where,"Spearman r = "+printedR(k),num17(r(k)),src,"Spearman r of sf_coupling and "+phenotype(k); ...
        "r2_"+panels(k),panels(k),where,"R2 = "+printedR2(k),num17(r2(k)),src,"adjusted R2 of the linear fit (sfc.rsquared)"; ...
        "q_"+panels(k),panels(k),where,"FDR-q "+printedQ(k),num17(q(k)),src,"Benjamini-Hochberg q over the seven panels' uncorrected Spearman p"; ...
        "p_"+panels(k),panels(k),"not cited","",num17(p(k)),src,"uncorrected Spearman p"]; %#ok<AGROW>
end
srcG = "data/final/fig4/fig4h_genes.csv";
rows = [rows; ...
    "n_genes","h",resG+"; legend 4g","1,055 genes",num17(size(gene,2)),srcG,"genes"; ...
    "n_gene_areas","h","not cited","",num17(nnz(hasGene)),srcG,"areas in the gene atlas"; ...
    "n_genes_missing","h","not cited","",num17(nnz(ng<nnz(hasGene))),srcG,"genes without a value in some area (scored on n < 23 areas)"; ...
    "n_gene_areas_min","h","not cited","",num17(min(ng)),srcG,"fewest areas of a gene"; ...
    "n_genes_fdr","h",resG,"73 genes (10 + 63)",num17(nnz(h)),srcG,"genes with q < 0.05"; ...
    "n_genes_fdr_positive","h",resG,"10 genes that were positively correlated",num17(nnz(h & rg>0)),srcG,"of them with r > 0"; ...
    "n_genes_fdr_negative","h",resG,"63 genes that were negatively correlated",num17(nnz(h & rg<0)),srcG,"of them with r < 0"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.fig4_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fv;fh},[string(me);string(me)]), ...
    'is',"Numbers cited with Figure 4, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));

disp(numbers(numbers.printed~="",{'id','printed','value'}))
