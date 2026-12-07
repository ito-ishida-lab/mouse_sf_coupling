%% Figure 4 spatial nulls and multiplicity (pipeline rule phenotype_nulls)
% Paths from sfc.paths (configs/paths.json). It reads the published Moran
% surrogates (perm_sc_fc_dist.mat, rule moran_surrogates), summarises them
% into areas, scores every panel and gene against them, applies
% Benjamini-Hochberg, and writes the artifacts. A pipeline rule since
% 2026-11-08.
%
% These numbers are reported and nothing is claimed from them (scheme decision
% 3). The associations are exploratory; the job here is to make the
% corrected p-values correct, not to make them decisive.
%
% The primary null randomises the pixel-level coupling map over all 5420 target
% pixels and averages each surrogate into areas by [ipbar;cpbar] -- exactly how
% target_dist_area is built -- so the null tests the statistic the figure
% reports. Three sensitivities are reported alongside: the ipsilateral null,
% which is the published Figure 5d surrogate set reused unchanged; an area-level
% null over 26 centroids; and a phenotype-randomised variant.
%
% Writes:
%   data/final/coupling_phenotype_spatial_nulls.csv
%   data/final/coupling_phenotype_gene_nulls.csv
%   data/interim/coupling_phenotype_surrogates.mat

P = sfc.paths();
nPerm = 20000;
publishedSeed = 1234;   % both saved surrogate sets carry this seed
areaSeed = 20260914;    % the area-level and phenotype-randomised sensitivities

started = tic;
E1 = load(P.phenotype_reproduction,'in');
in = E1.in;
idx = load(P.cortex_index,'ipind','cpind','ipbar','cpbar','target_mask');
dist = load(P.sc_fc_dist_rs,'target_dist','target_dist_area','target_dist_area_ips');
surrogateFile = P.moran_surrogates;
saved = load(surrogateFile,'mem','seed');

ipind = double(idx.ipind(:));
ipbar = double(idx.ipbar(:));
nArea = 26;
nPixel = numel(ipind);

%% Oracle 1: the weight matrix is the one behind Figures 5d and 6c
% cal_moran_permutation.m built it with pdist2 on pixel subscripts. Rebuilding
% it through sfc.get_euclidean_distance must give the same matrix, or this
% analysis is using a different null than the published figures.
Wref = sfc.inverse_distance_weights(sfc.pixel_coords(ipind,size(idx.target_mask.bitmap)));
Dnew = sfc.get_euclidean_distance(ipind,ipind,[114 114]); Dnew(Dnew == 0) = Inf;
weightDifference = max(abs(Wref - 1./Dnew),[],'all');
assert(weightDifference == 0,'weight matrices differ by %.3g',weightDifference);
clear Wref Dnew

%% Primary null: bilateral, built the way target_dist_area is built
cpind = double(idx.cpind(:));
cpbar = double(idx.cpbar(:));
allind = [ipind; cpind];
allbar = [ipbar; cpbar];
observedAll = double(dist.target_dist(:));
assert(numel(observedAll) == numel(allind),'target_dist does not match the target support');

Mb = sfc.area_mean_matrix(allbar,nArea);
reproducedBilateral = Mb*observedAll;
areaDifference = max(abs(reproducedBilateral - double(dist.target_dist_area(:))));
assert(areaDifference < 1e-12,'bilateral area operator differs by %.3g',areaDifference);

couplingObservedBilateral = 1 - reproducedBilateral;
% Cross-check against E1's independently built coupling vector.
e1Difference = max(abs(couplingObservedBilateral - in.coupling.bilateral));
assert(e1Difference < 1e-12,'bilateral coupling differs from E1 by %.3g',e1Difference);

% The surrogates themselves are built by scripts/process/cal_moran_permutation.m
% and read here, exactly as the published ipsilateral set is. Building them in
% this script as well would put two recipes for the same object in the tree.
bi = load(surrogateFile,'perm_target_dist_bi');
assert(isequal(size(bi.perm_target_dist_bi),[numel(allind) nPerm]), ...
    'bilateral surrogate stack is %s, expected [%d %d]', ...
    mat2str(size(bi.perm_target_dist_bi)),numel(allind),nPerm);

% Oracle 2: Moran randomisation preserves the observed map's first two moments.
meanDrift = max(abs(mean(bi.perm_target_dist_bi,1) - mean(observedAll)));
sdDrift = max(abs(std(bi.perm_target_dist_bi,0,1) - std(observedAll)));
assert(meanDrift < 1e-10 && sdDrift < 1e-10, ...
    'bilateral surrogates do not preserve mean/sd: %.3g / %.3g',meanDrift,sdDrift);

couplingNullBilateral = 1 - (Mb*bi.perm_target_dist_bi);
clear bi

%% Sensitivity null 1: the published ipsilateral surrogate set, reused
assert(saved.seed == publishedSeed,'saved seed is %d',saved.seed);
assert(size(saved.mem,1) == nPixel,'saved eigenvectors do not match the pixel support');
observedIpsi = observedAll(1:nPixel);
Yi = squeeze(sfc.moran_randomization(observedIpsi,saved.mem,nPerm,'random_state',publishedSeed));
assert(isequal(size(Yi),[nPixel nPerm]),'ipsilateral surrogate stack has the wrong shape');

Mi = sfc.area_mean_matrix(ipbar,nArea);
reproducedIpsi = Mi*observedIpsi;
ipsiDifference = max(abs(reproducedIpsi - double(dist.target_dist_area_ips(:))));
assert(ipsiDifference < 1e-12,'ipsilateral area operator differs by %.3g',ipsiDifference);
couplingObservedIpsi = 1 - reproducedIpsi;
couplingNullIpsi = 1 - (Mi*Yi);
clear Yi

%% Area-level sensitivity machinery: 26 centroids
centroid = sfc.area_centroids(ipind,ipbar,nArea,size(idx.target_mask.bitmap));
memArea = sfc.moran_basis(centroid);
couplingNullArea = squeeze(sfc.moran_randomization(couplingObservedBilateral,memArea,nPerm, ...
    'random_state',areaSeed));

%% Panels
rows = cell(numel(in.panels),1);
for k = 1:numel(in.panels)
    p = in.panels(k);
    take = isfinite(p.value) & isfinite(couplingObservedBilateral);
    y = p.value(take);

    r_primary = sfc.spearman_stack(couplingObservedBilateral(take),y);
    r_ipsi = sfc.spearman_stack(couplingObservedIpsi(take),y);

    nullPrimary = sfc.spearman_stack(couplingNullBilateral(take,:),y);
    nullIpsi = sfc.spearman_stack(couplingNullIpsi(take,:),y);
    nullArea = sfc.spearman_stack(couplingNullArea(take,:),y);
    % Phenotype-randomised variant: hold coupling fixed, randomise the phenotype
    % on the area-level geometry. The phenotype exists only at area level, so
    % this is necessarily the coarser null.
    phenoNull = squeeze(sfc.moran_randomization(y,sfc.subset_mem(memArea,take),nPerm, ...
        'random_state',areaSeed));
    nullPheno = sfc.spearman_stack(phenoNull,couplingObservedBilateral(take));

    % Oracle 4: record what the published estimator would have returned on the
    % same surrogates, so the difference is a number rather than an assertion.
    kExceed = sum(abs(nullPrimary(:)) >= abs(r_primary));
    pLegacy = 1 - mean(abs(r_primary) > abs(nullPrimary(:)));

    rows{k} = table(string(p.panel),string(p.phenotype),sum(take), ...
        r_primary,r_ipsi,r_ipsi - r_primary, ...
        sfc.perm_pvalue(r_primary,nullPrimary(:)), ...
        sfc.perm_pvalue(r_ipsi,nullIpsi(:)), ...
        sfc.perm_pvalue(r_primary,nullArea(:)), ...
        sfc.perm_pvalue(r_primary,nullPheno(:)), p.p, ...
        pLegacy,kExceed,pLegacy == 0, ...
        'VariableNames',{'panel','phenotype','n','r_bilateral','r_ipsilateral', ...
        'support_gap','p_moran_bilateral','p_moran_ipsilateral','p_moran_area', ...
        'p_phenotype_randomised','p_uncorrected_published','p_legacy_estimator', ...
        'n_surrogates_exceeding','legacy_would_return_zero'});
end
panels = vertcat(rows{:});

[~,~,~,q] = sfc.fdr_bh(panels.p_moran_bilateral,0.05);
panels.q_fdr_panels = q(:);
disp(panels(:,{'panel','n','r_bilateral','r_ipsilateral','support_gap', ...
    'p_moran_bilateral','p_moran_ipsilateral','p_moran_area', ...
    'p_phenotype_randomised','q_fdr_panels'}))

csvPath = P.phenotype_spatial_nulls;
writetable(panels,csvPath);
fprintf('Wrote %s\n',csvPath);

%% Genes
G = load(P.gene_pca, ...
    'normalizedGeneData','geneInfo');
panelG = in.panels(7);
support = find(isfinite(panelG.value) & isfinite(couplingObservedBilateral));
geneRows = panelG.source_row(support);
assert(all(isfinite(geneRows)),'every supported area must map to a gene row');
geneMatrix = G.normalizedGeneData(geneRows,:);
nGene = size(geneMatrix,2);
nonFinite = sum(~isfinite(geneMatrix),'all');

couplingG = couplingObservedBilateral(support);
nullG = couplingNullBilateral(support,:);

% The published volcano zero-fills gene values through sfc.n2z before ranking,
% which turns a missing measurement into a value at the bottom of the rank
% order. Both arms are computed so the effect is a reported number.
%
% Genes carrying a missing value are scored on their complete cases rather than
% allowed to propagate NaN. An earlier version of this script let the NaN
% through, which silently produced no r and no p for those genes at all while a
% NaN-ignoring max reported the zero-fill effect as zero.
r_asis = nan(nGene,1); r_zerofilled = nan(nGene,1); p_gene = nan(nGene,1);
nAreaGene = zeros(nGene,1);
rankNull = tiedrank(nullG);
rankCoupling = tiedrank(couplingG);
complete = ~any(~isfinite(geneMatrix),1);

% Fast path: genes with no missing value all share the same 23-area support.
fullIdx = find(complete);
chunk = 100;
for a = 1:chunk:numel(fullIdx)
    b = min(a+chunk-1,numel(fullIdx));
    cols = fullIdx(a:b);
    block = geneMatrix(:,cols);
    rb = corr(tiedrank(block),rankCoupling);
    r_asis(cols) = rb;
    r_zerofilled(cols) = corr(tiedrank(sfc.n2z(block)),rankCoupling);
    nAreaGene(cols) = size(geneMatrix,1);
    nullR = corr(rankNull,tiedrank(block));
    for j = 1:numel(cols)
        p_gene(cols(j)) = sfc.perm_pvalue(rb(j),nullR(:,j));
    end
end

% Slow path: each affected gene has its own support, so it gets its own null.
affected = find(~complete);
for g = affected(:)'
    keepArea = isfinite(geneMatrix(:,g));
    nAreaGene(g) = sum(keepArea);
    if nAreaGene(g) < 3, continue, end
    rg = corr(tiedrank(geneMatrix(keepArea,g)),tiedrank(couplingG(keepArea)));
    r_asis(g) = rg;
    r_zerofilled(g) = corr(tiedrank(sfc.n2z(geneMatrix(:,g))),rankCoupling);
    % Each surrogate against the gene, as in the fast path. Until 2026-11-08
    % this correlated the surrogates with couplingG, so these genes were tested
    % against the coupling map's own null (found by validation_table_s2).
    nullSub = corr(tiedrank(nullG(keepArea,:)),tiedrank(geneMatrix(keepArea,g)));
    p_gene(g) = sfc.perm_pvalue(rg,nullSub(:));
end

[~,~,~,qGene] = sfc.fdr_bh(p_gene,0.05);
genes = table(string(G.geneInfo.acronym),nAreaGene,r_asis,r_zerofilled, ...
    r_asis - r_zerofilled,p_gene,qGene(:), ...
    'VariableNames',{'symbol','n_areas','spearman_r','spearman_r_zerofilled', ...
    'zerofill_effect','p_moran_pixel','q_fdr_genes'});

genePath = P.gene_nulls;
writetable(genes,genePath);
fprintf(['Genes %d | %d with a missing value (%d NaN entries) | scored %d\n' ...
    'zero-fill changes r for %d genes, max |change| %.4f | q<0.05: %d\n'], ...
    nGene,numel(affected),nonFinite,sum(isfinite(genes.spearman_r)), ...
    sum(abs(genes.zerofill_effect) > 1e-12), ...
    max([abs(genes.zerofill_effect(isfinite(genes.zerofill_effect))); 0]), ...
    sum(genes.q_fdr_genes < 0.05));
fprintf('Wrote %s\n',genePath);

%% Provenance
provenance.weight_matrix_difference = weightDifference;
provenance.surrogate_mean_drift = meanDrift;
provenance.surrogate_sd_drift = sdDrift;
provenance.area_operator_difference = areaDifference;
provenance.ipsilateral_operator_difference = ipsiDifference;
provenance.e1_coupling_difference = e1Difference;
provenance.n_perm = nPerm;
provenance.surrogate_seed = publishedSeed;
provenance.surrogate_builder = "scripts/process/cal_moran_permutation.m";
provenance.area_null_seed = areaSeed;
provenance.e1_sha256 = sfc.coupling_validation('hash',P.phenotype_reproduction);
provenance.surrogate_source_sha256 = sfc.coupling_validation('hash',P.moran_surrogates);
provenance.producer = "scripts/process/cal_coupling_phenotype_nulls.m";
provenance.producer_sha256 = sfc.coupling_validation('hash','scripts/process/cal_coupling_phenotype_nulls.m');
provenance.matlab_version = string(version);
provenance.written = string(datetime('now','Format','yyyy-MM-dd''T''HH:mm'));

matPath = P.phenotype_surrogates;
save(matPath,'panels','genes','couplingNullBilateral','provenance','-v7.3')
fprintf('Wrote %s\nDone in %.1f s\n',matPath,toc(started));
