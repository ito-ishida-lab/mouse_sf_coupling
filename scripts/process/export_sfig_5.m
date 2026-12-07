%% Figure S5 source data (L2): data/final/sfig5
% Pipeline rule sfig5; paths from sfc.paths (configs/paths.json). It writes
% the gene data drawn in Fig. S5c-e and the numbers cited with Fig. S5, each
% file with a provenance sidecar <file>.json (sfc.write_manifest).
% make_sfig_5.m draws panels a-b from Table S1 (table_s1_source_data.xlsx,
% sheets coverage_FigS5a and loro_FigS5b), so that the figure and the table
% cannot disagree, and panels c-e from sfig5cde_genes.csv.
%
%
% Files:
%   sfig5cde_genes.csv   each of the 1,055 genes as drawn in c-e
%   sfig5_numbers.csv    the numbers cited with Fig. S5, unrounded
%
% Lineage of the inputs (rules of the Snakefile; producer <- its inputs):
%   data/final/fig4/fig4h_genes.csv   export_fig_4.m (rule fig4): r, ordinary
%       R2, p, q of Fig. 4h, each gene over the areas where it has a value
%   data/final/table_s2_gene_associations.xlsx   export_table_s2.m (rule
%       table_s2) <- fig4h_genes.csv and the gene nulls (rule phenotype_nulls):
%       the spatial p of the same r
%   data/final/table_s1_source_data.xlsx   export_table_s1.m (rule table_s1):
%       coverage and LORO / bootstrap of panels a-b
%   data/interim/coupling_phenotype_omission_genes.mat
%       cal_coupling_phenotype_omission.m (rule phenotype_omission): the
%       bootstrap's number of resamples
% Panel c is Fig. 4h as rebuilt on 2026-11-08 (x: sign(r) * ordinary R2);
% panel d has the spatial p on y; the published c-d had |adjusted R2| on x,
% and d the gene null before its fix for the 27 genes with a missing area.
% Since 2026-11-11 r and p leave a missing gene value out instead of setting
% it to 0, so c, d and e use one r (73 genes at q < 0.05, published 74).

P = sfc.paths();
outDir = fileparts(P.sfig5_numbers);
if ~exist(outDir,'dir'), mkdir(outDir); end
me = 'scripts/process/export_sfig_5.m';
num17 = @(x) compose("%.17g",x);   % write doubles so that they read back exactly
made = @(paths,scripts) table(reshape(string(paths),[],1),reshape(string(scripts),[],1),'VariableNames',{'path','made_by'});   % a char path is one input

%% c-e: the genes as drawn
G = readtable(P.fig4_genes,'TextType','string');
T = readtable(P.table_s2,'Sheet','genes','TextType','string');
[ok,at] = ismember(G.symbol,T.symbol);
assert(all(ok) && max(abs(T.r(at)-G.r))<=1e-12 && max(abs(T.p(at)-G.p))<=1e-12,'Table S2 and fig4h_genes.csv disagree');
pSpatial = T.p_spatial(at);
[~,~,~,qSpatial] = sfc.fdr_bh(pSpatial,0.05);
named = ["Prox1","Gal","Gria1","Gabra3","Slc17a7","Pclo"];   % the genes named in the Results
genes = table(G.symbol,num17(G.r),num17(sign(G.r).*G.r2),num17(G.p),num17(pSpatial),G.fdr==1,ismember(G.symbol,named), ...
    'VariableNames',{'symbol','r','x','p','p_spatial','fdr','named'});
fg = P.sfig5_genes;
writetable(genes,fg)
sfc.write_manifest(fg,'producer',me,'inputs',made({P.fig4_genes;P.table_s2},["scripts/process/export_fig_4.m";"scripts/process/export_table_s2.m"]), ...
    'is',"Fig. S5c-e: each of the 1,055 genes of Fig. 4h with its uncorrected and spatial p", ...
    'legend',struct('symbol',"gene symbol",'r',"Spearman r of Fig. 4h (areas with a value); its sign colours e", ...
    'x',"sign(r) * ordinary R2, the x of c and d",'p',"uncorrected p (y of c: -log10 p; x of e)", ...
    'p_spatial',"spatial p of r (y of d and e: -log10 p)",'fdr',"q < 0.05 in Fig. 4h (red in c-d, coloured in e)", ...
    'named',"named in the Results and labelled in e"));

%% numbers cited with Fig. S5
cov = readtable(P.table_s1,'Sheet','coverage_FigS5a','TextType','string','VariableNamingRule','preserve');
O = load(P.phenotype_omission_genes,'provenance');
pNamed = pSpatial(ismember(G.symbol,named));
rhoP = corr(G.p,pSpatial,'type','Spearman');   % rank agreement of the two p (tied ranks averaged)
whereR = "Results, Fig. S5 sentence ('As for single gene analysis...')";
sG = "data/final/sfig5/sfig5cde_genes.csv"; sT = "data/final/table_s1_source_data.xlsx";
rows = [ ...
    "n_genes_spatial_05","d",whereR,"112 genes",num17(nnz(pSpatial<0.05)),sG,"genes with spatial p < 0.05"; ...
    "n_genes_spatial_q05","e",whereR+" ('none of these genes survived a further FDR correction')","",num17(nnz(qSpatial<0.05)),sG,"genes with spatial q < 0.05 (BH over the 1,055 spatial p)"; ...
    "min_q_spatial","e","not cited","",num17(min(qSpatial)),sG,"smallest spatial q"; ...
    "rank_corr_p_spatial","e",whereR+" ('the spatial p-values generally preserved the same rank as the uncorrected p-values'; added 2026-11-10)","ρ = 0.94",num17(rhoP),sG,"Spearman correlation of p and p_spatial over the 1,055 genes"; ...
    "n_genes_fdr","c","legend S5d-e","73 genes",num17(nnz(genes.fdr)),sG,"genes at q < 0.05 in Fig. 4h"; ...
    "n_areas_min","a","legend S5a","n = 16",num17(min(cov.n)),sT,"fewest areas of a dataset"; ...
    "n_areas_max","a","legend S5a","25 out of 26",num17(max(cov.n)),sT,"most areas of a dataset"; ...
    "n_boot","b","legend S5b","10,000 resamples",num17(O.provenance.n_boot),"data/interim/coupling_phenotype_omission_genes.mat","bootstrap resamples"; ...
    "named_p_spatial_min","e","","spatial p = 0.001",num17(min(pNamed)),sG,"smallest spatial p of the six named genes"; ...
    "named_p_spatial_max","e","","0.015",num17(max(pNamed)),sG,"largest spatial p of the six named genes"];
numbers = array2table(rows,'VariableNames',{'id','panel','cited_in','printed','value','source','what'});
fN = P.sfig5_numbers;
writetable(numbers,fN)
sfc.write_manifest(fN,'producer',me,'inputs',made({fg;P.table_s1;P.phenotype_omission_genes},[string(me);"scripts/process/export_table_s1.m";"scripts/process/cal_coupling_phenotype_omission.m"]), ...
    'is',"Numbers cited with Fig. S5, unrounded, with where they are cited and as printed", ...
    'legend',struct('id',"name of the number",'panel',"panel it belongs to", ...
    'cited_in',"where the manuscript or the supplement cites it",'printed',"as printed", ...
    'value',"the value, unrounded",'source',"file it is computed from",'what',"how it is computed"));
disp(numbers(:,{'id','printed','value'}))
