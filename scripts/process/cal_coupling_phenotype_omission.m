%% Figure 4 omission sensitivity: how much each association depends on which
%% areas were available (pipeline rule phenotype_omission)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It reads E1's verified artifact, applies
% sfc.loro and sfc.area_bootstrap to all seven panels under two statistics, and
% computes the per-gene omission range. It writes only new file names.
%
% This is the primary robustness statement. It reports
% sensitivity to the available data, not inference about a population: the 26
% cortical areas are close to the complete set in the imaged field, not a sample
% drawn from one.
%
% Writes:
%   data/final/coupling_phenotype_omission_sensitivity.csv   one row per panel and statistic
%
% Column naming is <method>_<quantity>. The methods are loro and bootstrap;
% there is no separate "jackknife" prefix, because the jackknife interval is
% computed from the same leave-one-region-out refits as loro_range and is not a
% second method. Suffixes: min/max/range are the observed extremes and spread of
% the refits; interval_lo/interval_hi are interval endpoints; se is a standard
% error, reported for both methods on the statistic's own scale so the two are
% directly comparable.
%   data/interim/coupling_phenotype_omission_genes.mat       per-gene omission ranges

P = sfc.paths();
seed = 20260908;
nBoot = 10000;

started = tic;
E1 = load(P.phenotype_reproduction,'in');
in = E1.in;
coupling = in.coupling.bilateral;
nPanel = numel(in.panels);

%% Statistics
% Spearman is the published statistic. The adjusted R-squared is reported beside
% it in the figure and is Pearson-based, so it carries leverage the rank
% statistic bounds; both are scored so the report can say which is which.
%
% The closed form for the adjusted R-squared of a simple linear regression is
% used because the bootstrap calls it 10000 times per panel and fitlm is far too
% slow for that. Its equality with sfc.rsquared is asserted per panel below
% rather than assumed.
spearman_fun = @(a,b) corr(a,b,'type','Spearman');
adjr2_fun = @(a,b) adjusted_r2(a,b);

stats = struct( ...
    'name',{"spearman_r","adjusted_r2"}, ...
    'fun',{spearman_fun,adjr2_fun}, ...
    'transform',{"fisher","none"});

%% Panels
rows = cell(nPanel*numel(stats),1);
r = 0;
for k = 1:nPanel
    p = in.panels(k);
    y = p.value;

    take = isfinite(y) & isfinite(coupling);
    assert(sum(take) == p.n,'Panel %s: n is %d here but E1 recorded %d', ...
        p.panel,sum(take),p.n);
    assert(abs(adjusted_r2(coupling(take),y(take)) - sfc.rsquared(coupling(take),y(take))) < 1e-12, ...
        'Panel %s: the closed-form adjusted R-squared disagrees with sfc.rsquared',p.panel);

    for s = 1:numel(stats)
        L = sfc.loro(coupling,y,stats(s).fun,'transform',stats(s).transform);
        B = sfc.area_bootstrap(coupling,y,stats(s).fun,'seed',seed,'n_boot',nBoot);

        assert(L.n == p.n,'Panel %s: loro retained %d pairs, expected %d',p.panel,L.n,p.n);
        assert(numel(L.theta_omitted) == p.n,'one refit per retained area');

        r = r + 1;
        rows{r} = table(string(p.panel),string(p.phenotype),stats(s).name,p.n, ...
            L.theta, ...
            min(L.theta_omitted),max(L.theta_omitted),L.range, ...
            L.se_natural,L.interval(1),L.interval(2),L.transform, ...
            B.se,B.interval(1),B.interval(2), ...
            B.n_degenerate,B.expected_distinct,B.mean_distinct, ...
            L.most_influential,in.areaName(L.most_influential), ...
            L.influence(L.retained == L.most_influential), ...
            'VariableNames',{'panel','phenotype','statistic','n','theta', ...
            'loro_min','loro_max','loro_range', ...
            'loro_se','loro_interval_lo','loro_interval_hi','loro_transform', ...
            'bootstrap_se','bootstrap_interval_lo','bootstrap_interval_hi', ...
            'bootstrap_degenerate','bootstrap_expected_distinct','bootstrap_mean_distinct', ...
            'most_influential_area','most_influential_acronym','most_influential_effect'});
    end
end
panels = vertcat(rows{:});
disp(panels(:,{'panel','statistic','n','theta','loro_range', ...
    'bootstrap_expected_distinct','bootstrap_mean_distinct','most_influential_acronym'}))

csvPath = P.phenotype_omission;
writetable(panels,csvPath);
fprintf('Wrote %s\n',csvPath);

%% Genes
% The gene matrix is not part of E1's values table, so it is loaded here and
% checksummed. Its support is asserted equal to panel g's inclusion set, so the
% gene arm cannot silently score a different set of areas than the panel does.
genePath = P.gene_pca;
G = load(genePath,'normalizedGeneData','geneInfo');
panelG = in.panels(7);
support = find(isfinite(panelG.value) & isfinite(coupling));
assert(numel(support) == panelG.n,'gene support does not match panel g');
geneRows = panelG.source_row(support);
assert(all(isfinite(geneRows)),'every supported area must map to a gene row');

geneMatrix = G.normalizedGeneData(geneRows,:);
nGene = size(geneMatrix,2);
couplingG = coupling(support);

geneRange = nan(nGene,1);
geneTheta = nan(nGene,1);
geneWorst = nan(nGene,1);
for g = 1:nGene
    L = sfc.loro(couplingG,geneMatrix(:,g),spearman_fun,'transform',"fisher");
    geneTheta(g) = L.theta;
    geneRange(g) = L.range;
    if isfinite(L.most_influential)
        geneWorst(g) = support(L.most_influential);
    end
end

genes = table(string(G.geneInfo.acronym),geneTheta,geneRange,geneWorst, ...
    'VariableNames',{'symbol','spearman_r','loro_range','most_influential_area'});
fprintf('Genes scored: %d | median LORO range %.4f | max %.4f\n', ...
    nGene,median(geneRange,'omitnan'),max(geneRange));

%% Provenance and artifact
provenance.e1_artifact = P.phenotype_reproduction;
provenance.e1_sha256 = sfc.coupling_validation('hash',provenance.e1_artifact);
provenance.gene_source_sha256 = sfc.coupling_validation('hash',genePath);
provenance.producer = "scripts/process/cal_coupling_phenotype_omission.m";
provenance.producer_sha256 = sfc.coupling_validation('hash','scripts/process/cal_coupling_phenotype_omission.m');
provenance.seed = seed;
provenance.n_boot = nBoot;
provenance.matlab_version = string(version);
provenance.written = string(datetime('now','Format','yyyy-MM-dd''T''HH:mm'));

matPath = P.phenotype_omission_genes;
save(matPath,'genes','panels','provenance','-v7.3')
fprintf('Wrote %s\nDone in %.1f s\n',matPath,toc(started));

%% ------------------------------------------------------------------------
function v = adjusted_r2(x,y)
% Adjusted R-squared of a simple linear regression with an intercept. For one
% predictor this is 1-(1-r^2)(n-1)/(n-2) with r the Pearson correlation, which
% is what fitlm reports and what sfc.rsquared returns.
n = numel(x);
if n < 3
    v = NaN;
    return
end
r = corr(x,y);
v = 1 - (1-r^2)*(n-1)/(n-2);
end
