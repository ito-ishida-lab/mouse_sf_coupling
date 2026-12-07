%% Cross-species robustness: Figure 6f under a spatial null and area omission
% Paths from sfc.paths (configs/paths.json). It does one thing: score the Figure 6f
% association between mouse S-F R2 and TransBrain-translated human S-F R2
% (Collins et al., 2024) under spatial nulls, leave-one-region-out and an area
% bootstrap. Writes cross_species_robustness.mat and cross_species_robustness.csv
% and nothing else.
%
%
% Two supports:
%   published20  the 20 areas make_fig_6.m matches by name
%   ptlp21       also gives VISrl the PTLp value, as Figure 4 and the Methods do
%                (primary, chosen by the user)
% Two mouse statistics: S-F R2 (Figure 6f, like-for-like with the human R2) and
% the rank-based coupling (the manuscript's main metric), as a sensitivity.
%
% The human values come from the external TransBrain tool, which cannot be
% rerun on surrogates here, so every null randomises the mouse side:
%   primary      Moran spectral surrogates of the pixel-level mouse map over the
%                5420 bilateral target pixels, built exactly as the published
%                coupling surrogates (mem_bi, seed 1234, 20000), averaged into
%                areas the way the figure averages the observed map
%   area_mouse   Moran surrogates of the 26 mouse area values on area centroids,
%                as E4's area-level sensitivity
%   area_human   Moran surrogates of the human vector on the same basis,
%                subset to the support, as E4's phenotype-randomised variant
% p = (1 + k)/(1 + n), two-sided (sfc.perm_pvalue).
%
% Saved layout:
%   scores      one row per support and statistic
%   nulls       struct of null r vectors, one field per row and null
%   influence   struct of LORO and bootstrap outputs, one field per row
%   oracle      reproduction, surrogate fidelity and known-answer values
%   provenance  input hashes, script hash, seeds, MATLAB version, timestamp

P = sfc.paths();   % a pipeline rule (cross_species) since 2026-11-08

nPerm = 20000;
publishedSeed = 1234;
seed = 20261001;
nBoot = 10000;
nArea = 26;
hash = @(p) sfc.coupling_validation('hash',p);
started = tic;

paths = struct('transbrain',P.human2mouse_sfc_r2,'distance',P.sc_fc_dist_rs, ...
    'index',P.cortex_index,'surrogates',P.moran_surrogates);
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
for f = string(fieldnames(paths))'
    assert(isfile(paths.(f)),'Missing input %s',paths.(f));
    hashes = [hashes;{string(paths.(f)),string(hash(paths.(f)))}]; %#ok<AGROW>
end

%% Inputs
idx = load(paths.index,'ipbar','cpbar','ipind','areaName','target_mask');
areaName = string(idx.areaName(:));
allbar = double([idx.ipbar(:); idx.cpbar(:)]);
D = load(paths.distance,'r2_target','target_dist');
pixel.sf_r2 = double(D.r2_target(:));
pixel.rank_coupling = 1 - double(D.target_dist(:));
assert(numel(pixel.sf_r2)==numel(allbar) && all(isfinite(pixel.sf_r2)),'S-F R2 map does not match the target support');
Mb = sfc.area_mean_matrix(allbar,nArea);
area.sf_r2 = Mb*pixel.sf_r2;
area.rank_coupling = Mb*pixel.rank_coupling;
% make_fig_6 averages with a nanmean loop; the operator must give the same values.
loopMean = arrayfun(@(a) mean(pixel.sf_r2(allbar==a),'omitnan'),(1:nArea)');
assert(max(abs(loopMean-area.sf_r2))<1e-12,'Area operator differs from make_fig_6');

tb = readtable(paths.transbrain,'TextType','string');
tbName = tb{:,1};
human.published20 = nan(nArea,1);
for k = 1:numel(tbName)
    hit = strcmpi(areaName,tbName(k));
    if any(hit), human.published20(hit) = tb.sfcr2(k); end
end
human.ptlp21 = human.published20;
assert(isnan(human.ptlp21(areaName=="VISrl")),'VISrl was already matched');
human.ptlp21(areaName=="VISrl") = tb.sfcr2(tbName=="PTLp");
supports = ["published20","ptlp21"];
for s = supports
    fprintf('%s: %d areas; unmatched: %s\n',s,nnz(isfinite(human.(s))), ...
        strjoin(areaName(~isfinite(human.(s))),', '));
end

%% Oracle 1: reproduce Figure 6f
take = isfinite(human.published20);
[r0,p0] = corr(human.published20(take),area.sf_r2(take),'Type','Spearman');
oracle.reproduction = [r0 p0 nnz(take)];
fprintf('Oracle 1: published support r %.4f, parametric p %.4f, n %d (make_fig_6: 0.4947, 0.0281)\n',r0,p0,nnz(take));
assert(abs(r0-0.4947)<1e-4 && abs(p0-0.0281)<1e-4,'Figure 6f does not reproduce');

%% Oracle 2: the surrogate generator is the published one
S = load(paths.surrogates,'mem_bi','perm_target_dist_bi','seed');
assert(S.seed==publishedSeed,'Saved surrogates carry seed %d',S.seed);
check = squeeze(sfc.moran_randomization(double(D.target_dist(:)),S.mem_bi,nPerm,'random_state',publishedSeed));
oracle.surrogate_max_difference = max(abs(check-S.perm_target_dist_bi),[],'all');
fprintf('Oracle 2a: regenerated coupling surrogates vs published, max |difference| %.3g\n',oracle.surrogate_max_difference);
assert(oracle.surrogate_max_difference==0,'The surrogate generator is not the published construction');
nullArea.rank_coupling = 1 - Mb*check;          % the published coupling set, in areas
clear check
Y = squeeze(sfc.moran_randomization(pixel.sf_r2,S.mem_bi,nPerm,'random_state',publishedSeed));
oracle.moment_drift = [max(abs(mean(Y,1)-mean(pixel.sf_r2))), max(abs(std(Y,0,1)-std(pixel.sf_r2)))];
fprintf('Oracle 2b: S-F R2 surrogates keep mean / sd to %.3g / %.3g\n',oracle.moment_drift);
assert(all(oracle.moment_drift<1e-10),'S-F R2 surrogates do not keep mean and sd');
nullArea.sf_r2 = Mb*Y;
clear Y S

%% Area-level basis, as E4 builds it (26 centroids of the ipsilateral pixels)
centroid = sfc.area_centroids(idx.ipind,idx.ipbar,nArea,size(idx.target_mask.bitmap));
memArea = sfc.moran_basis(centroid);

%% Oracle 3: the primary null under known answers (primary support, S-F R2)
take = isfinite(human.ptlp21);
x = area.sf_r2(take);
nullX = nullArea.sf_r2(take,:);
rng(seed,'twister');
synthetic = (x-mean(x))/std(x) + 0.3*randn(nnz(take),1);
oracle.known_correlated_p = sfc.perm_pvalue(sfc.spearman_stack(x,synthetic),sfc.spearman_stack(nullX,synthetic));
H0 = randn(nnz(take),500);
pIndependent = zeros(500,1);
for k = 1:500
    pIndependent(k) = sfc.perm_pvalue(sfc.spearman_stack(x,H0(:,k)),sfc.spearman_stack(nullX,H0(:,k)));
end
oracle.known_independent = [mean(pIndependent<0.05), median(pIndependent)];
fprintf('Oracle 3: correlated synthetic p %.4f | independent vectors: p<0.05 in %.3f, median p %.3f\n', ...
    oracle.known_correlated_p,oracle.known_independent);
assert(oracle.known_correlated_p<0.05,'The null misses a known association');
assert(oracle.known_independent(1)>=0.02 && oracle.known_independent(1)<=0.09 && ...
    oracle.known_independent(2)>=0.4 && oracle.known_independent(2)<=0.6, ...
    'The null is miscalibrated for independent vectors');

%% Scoring
spearmanFun = @(a,b) corr(a,b,'Type','Spearman');
rows = {};
nulls = struct();
influence = struct();
for s = supports
    take = isfinite(human.(s));
    h = human.(s)(take);
    for stat = ["sf_r2","rank_coupling"]
        x = area.(stat)(take);
        [r,pPar] = corr(x,h,'Type','Spearman');
        assert(abs(r-sfc.spearman_stack(x,h))<1e-12,'Rank route disagrees with corr');
        nPrimary = sfc.spearman_stack(nullArea.(stat)(take,:),h);
        mouseSurr = squeeze(sfc.moran_randomization(area.(stat),memArea,nPerm,'random_state',seed));
        nMouse = sfc.spearman_stack(mouseSurr(take,:),h);
        humanSurr = squeeze(sfc.moran_randomization(h,sfc.subset_mem(memArea,take),nPerm,'random_state',seed));
        nHuman = sfc.spearman_stack(humanSurr,x);
        L = sfc.loro(x,h,spearmanFun,'transform',"fisher");
        B = sfc.area_bootstrap(x,h,spearmanFun,'seed',seed,'n_boot',nBoot);
        name = s+"_"+stat;
        nulls.(name) = struct('primary',nPrimary,'area_mouse',nMouse,'area_human',nHuman);
        influence.(name) = struct('loro',L,'bootstrap',B);
        % L indexes x and h, which are already restricted to the support.
        tk = find(take);
        assert(isequal(L.retained(:),(1:nnz(take))'),'LORO dropped a pair');
        rows{end+1} = table(s,stat,nnz(take),r,pPar, ...
            sfc.perm_pvalue(r,nPrimary),std(nPrimary),sfc.perm_pvalue(r,nMouse),sfc.perm_pvalue(r,nHuman), ...
            min(L.theta_omitted),max(L.theta_omitted),L.range,all(sign(L.theta_omitted)==sign(r)), ...
            areaName(tk(L.most_influential)),L.theta_omitted(L.most_influential), ...
            B.interval(1),B.interval(2),B.se,B.n_degenerate, ...
            'VariableNames',{'support','statistic','n','r','p_parametric', ...
            'p_spatial','null_sd','p_area_mouse','p_area_human', ...
            'loro_min','loro_max','loro_range','loro_sign_kept', ...
            'most_influential','r_without_most_influential', ...
            'bootstrap_lo','bootstrap_hi','bootstrap_se','bootstrap_degenerate'}); %#ok<SAGROW>
    end
end
scores = vertcat(rows{:});

%% Save
provenance = struct('script','scripts/process/cal_cross_species_robustness.m', ...
    'script_sha256',hash('scripts/process/cal_cross_species_robustness.m'), ...
    'inputs',hashes,'published_seed',publishedSeed,'seed',seed,'n_perm',nPerm,'n_boot',nBoot, ...
    'matlab',version,'created',string(datetime('now','TimeZone','Asia/Tokyo')));
save(P.cross_species_mat,'scores','nulls','influence','oracle','human','area','provenance');
writetable(scores,P.cross_species);
disp(scores)
fprintf('Saved cross_species_robustness in %.1f min\n',toc(started)/60);

