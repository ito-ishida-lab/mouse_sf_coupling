%% Gradient-coupling splits: gradient from one half of the animals, coupling from the other (pipeline rule gradient_splits)
% Paths from sfc.paths (configs/paths.json). It does one thing: on the same 20 seeded
% balanced 7/7 animal partitions as cal_local_coupling_splits, derive the FC
% gradients from one half and the local coupling map from the other, and
% correlate them over the 2712 ipsilateral target pixels exactly as Figure 6c
% does. Each half gradient is also correlated with the coupling map of its own
% half, so the gap between the two measures what sharing animals adds at the
% same sample size. Writes gradient_coupling_splits.mat and nothing else.
%
% Gradients follow make_grads: fit(FC') embeds the 5420 target pixels, because
% BrainSpace treats rows as seeds, using the normalized-angle kernel, PCA and
% three components. A half keeps its own component order; only each
% component's sign is set to agree with the published gradient, and a sign flip
% cannot change the size of any correlation. As a sensitivity, the half
% component that best matches each published one is also scored. Coupling is
% 1 - target prediction distance with the model fitted and observed on the same
% half, so in a cross-half row no animal contributes to both maps. Only the SC
% template is shared, as it is in every analysis.
%
% The spatial null is the one behind Figure 6c: Moran spectral surrogates of
% the coupling map on the ipsilateral eigenvectors, seed 1234, 20000 draws,
% scored with the (1+k)/(1+n) estimator of sfc.perm_pvalue; each half's map
% gets its own surrogates. Since 2026-11-08 a pipeline rule, and the null
% randomises the coupling map instead of the gradient (the user's Fig. 6c
% decision: every spatial p randomises the S-F map); the full-sample surrogates
% must equal perm_target_dist of perm_sc_fc_dist.mat (rule moran_surrogates).
%
% Saved layout (all indexing is at most two levels deep):
%   stats       40-row table, one row per half gradient. Rows 1:20 take the
%               gradient from half A, rows 21:40 from half B. "cross" columns
%               pair it with the other half's coupling map, "within" columns
%               with its own half's map. Rows k and k+20 share a partition.
%   summary     2-row table, one row per gradient (G1, G2), summarising stats
%               against the recomputed full-sample Figure 6c association
%   reference   1-row table of the full-sample association and every
%               reproduction error
%   gradient    struct of 5420 x 40 matrices g1, g2, g3 (sign aligned);
%               column k belongs to stats row k
%   coupling    5420 x 40; column k is the map of the half that row k's
%               gradient came from, so row k's cross map is column k+20 (k<=20)
%               or k-20 (k>20)
%   membership  20 x 14 logical; true marks the animals in half A
%   provenance  input hashes, script hash, seeds, MATLAB version, timestamp

P = sfc.paths();

seed = 20260907;      % partitions, as in cal_local_coupling_splits
nullSeed = 1234;      % surrogates, as in cal_moran_permutation
nPerm = 20000;
nSplit = 20;
nComponent = 3;
started = tic;
hash = @(p) sfc.coupling_validation('hash',p);

fprintf('Loading inputs\n');
in = sfc.coupling_inputs(P);
nSubject = numel(in.subject_ids);
nTarget = numel(in.target_index);
% Target pixels are [ipind; cpind]; Figure 6c reads the first, ipsilateral,
% block of both the gradient and the coupling map.
nIpsi = numel(in.source_index);
assert(isequal(in.target_index(1:nIpsi),in.source_index),'Target pixels do not start with the ipsilateral block');
ipsi = 1:nIpsi;

published = struct('gradient',P.gradients_rs,'distance',P.sc_fc_dist_rs, ...
    'null',P.moran_surrogates,'splits',P.local_coupling_splits);
hashes = in.hashes;
for f = string(fieldnames(published))'
    hashes = [hashes;{string(published.(f)),string(hash(published.(f)))}]; %#ok<AGROW>
end
saved = load(published.gradient,'gvectfc');
savedDistance = load(published.distance,'target_dist');
savedNull = load(published.null,'mem','ipind','seed','perm_target_dist');
savedSplits = load(published.splits,'membership','target');
assert(isequal(size(saved.gvectfc),[nTarget nComponent]),'Published gradient has the wrong shape');
assert(isequal(savedNull.ipind(:),in.target_index(ipsi)) && savedNull.seed==nullSeed, ...
    'Published Moran eigenvectors belong to other pixels or another seed');

%% Full-sample reference: reproduce the published Figure 6c inputs
fprintf('Reproducing the full-sample gradient and coupling map\n');
[fullGradient,fullLambda] = fc_gradient(in.groupFC,nComponent);
gradientError = max(abs(fullGradient-saved.gvectfc),[],'all');
assert(gradientError<=1e-10,'make_grads recipe does not reproduce the published gradient');

e = sfc.coupling_evaluate(in,in.groupFC,in.groupFC);
fullCoupling = 1-e.target.prediction_distance;
couplingError = max(abs(fullCoupling-(1-savedDistance.target_dist(:))));
assert(couplingError<=1e-12,'Full-sample coupling map does not match target_dist');
clear e

ref = struct();
[rho,p,surrogate] = spatial_association(saved.gvectfc(ipsi,1:2),fullCoupling(ipsi), ...
    savedNull.mem,nPerm,nullSeed);
ref.surrogate_max_error = max(abs(surrogate-(1-double(savedNull.perm_target_dist))),[],'all');
assert(ref.surrogate_max_error<=1e-10,'The coupling surrogates of perm_sc_fc_dist.mat are not reproduced');
for j = 1:2
    ref.("rho_g"+j) = rho(j);
    ref.("p_g"+j) = p(j);
end
clear surrogate
savedNull = rmfield(savedNull,'perm_target_dist');
reference = struct2table(ref);
reference.gradient_max_error = gradientError;
reference.coupling_max_error = couplingError;
reference.lambda = fullLambda(1:nComponent)';
fprintf('Full sample: G1 rho %+.4f (p %.4f), G2 rho %+.4f (p %.4f)\n', ...
    ref.rho_g1,ref.p_g1,ref.rho_g2,ref.p_g2);

%% Splits: one gradient and one coupling map per half
membership = sfc.coupling_validation('partitions',nSubject,nSplit,seed);
assert(isequal(membership,savedSplits.membership), ...
    'Partitions differ from those in local_coupling_splits.mat');

gradient = struct('g1',nan(nTarget,2*nSplit),'g2',nan(nTarget,2*nSplit),'g3',nan(nTarget,2*nSplit));
coupling = nan(nTarget,2*nSplit);
lambda = nan(2*nSplit,nComponent);
referenceR = nan(2*nSplit,nComponent);
bestMatch = nan(2*nSplit,nComponent);
splitCouplingError = nan(2*nSplit,1);
for k = 1:nSplit
    for half = 1:2
        row = k+(half-1)*nSplit;
        inHalf = membership(k,:); if half==2, inHalf = ~inHalf; end
        halfFC = mean(in.subjectFC(:,:,inHalf),3,'omitnan');

        [g,l] = fc_gradient(halfFC,nComponent);
        [g,r] = align_signs(g,saved.gvectfc);
        for j = 1:nComponent, gradient.("g"+j)(:,row) = g(:,j); end
        lambda(row,:) = l(1:nComponent)';
        referenceR(row,:) = diag(r)';
        [~,bestMatch(row,:)] = max(abs(r),[],1);

        e = sfc.coupling_evaluate(in,halfFC,halfFC);
        coupling(:,row) = 1-e.target.prediction_distance;
        % local_coupling_splits observed this same half against the other
        % half's fit; by the rank identity the map must not change.
        other = row+nSplit*(1-2*(half-1));
        splitCouplingError(row) = max(abs(coupling(:,row)- ...
            (1-savedSplits.target.prediction_distance(:,other))));
    end
    fprintf('Split %02d/%d built, elapsed %.1f min\n',k,nSplit,toc(started)/60);
end
clear halfFC e g l r
assert(max(splitCouplingError)<=1e-10, ...
    'Half coupling maps differ from those in local_coupling_splits.mat');
partner = [nSplit+1:2*nSplit,1:nSplit]';

%% Score every half gradient against its own and the other half's map
% Each coupling map has its own surrogate set (the same seed for every map).
score = struct();
for j = 1:2
    for name = ["rho","p"]
        for pairing = ["within","cross","cross_matched"]
            score.(name+"_g"+j+"_"+pairing) = nan(2*nSplit,1);
        end
    end
    for row = 1:2*nSplit
        g = gradient.("g"+j)(ipsi,row);
        [rho,p] = spatial_association(g,coupling(ipsi,row),savedNull.mem,nPerm,nullSeed);
        score.("rho_g"+j+"_within")(row) = rho;
        score.("p_g"+j+"_within")(row) = p;
        [rho,p] = spatial_association(g,coupling(ipsi,partner(row)),savedNull.mem,nPerm,nullSeed);
        score.("rho_g"+j+"_cross")(row) = rho;
        score.("p_g"+j+"_cross")(row) = p;
        % Sensitivity: the half component that best matches the published one.
        if bestMatch(row,j)==j
            score.("rho_g"+j+"_cross_matched")(row) = rho;   % the cross pairing just above
            score.("p_g"+j+"_cross_matched")(row) = p;
        else
            candidate = gradient.("g"+bestMatch(row,j))(:,row);
            matched = candidate*sign(corr(candidate,saved.gvectfc(:,j)));
            [rho,p] = spatial_association(matched(ipsi),coupling(ipsi,partner(row)),savedNull.mem,nPerm,nullSeed);
            score.("rho_g"+j+"_cross_matched")(row) = rho;
            score.("p_g"+j+"_cross_matched")(row) = p;
        end
    end
    fprintf('G%d scored, elapsed %.1f min\n',j,toc(started)/60);
end

gradientAnimals = strings(2*nSplit,1);
for row = 1:2*nSplit
    if row<=nSplit, mask = membership(row,:); else, mask = ~membership(row-nSplit,:); end
    gradientAnimals(row) = join(in.subject_ids(mask),"+");
end
stats = [table((1:2*nSplit)',repmat((1:nSplit)',2,1), ...
    [repmat("A",nSplit,1);repmat("B",nSplit,1)], ...
    [repmat("B",nSplit,1);repmat("A",nSplit,1)],gradientAnimals, ...
    lambda,referenceR,bestMatch,all(bestMatch==1:nComponent,2),splitCouplingError, ...
    'VariableNames',{'fit','split','gradient_half','coupling_half','gradient_animals', ...
    'lambda','reference_r','best_match','order_matches','coupling_vs_splits_max_error'}), ...
    struct2table(score)];

summary = summarise(stats,ref);

helpers = ["src/+sfc/coupling_evaluate.m";"src/+sfc/moran_randomization.m"; ...
    "src/+sfc/perm_pvalue.m";"external/BrainSpace/matlab/@GradientMaps/fit.m"; ...
    "external/BrainSpace/matlab/@GradientMaps/GradientMaps.m"];
helperHashes = strings(size(helpers));
for k = 1:numel(helpers), helperHashes(k) = hash(char(helpers(k))); end
provenance = struct('script','scripts/process/cal_gradient_coupling_splits.m', ...
    'script_sha256',hash('scripts/process/cal_gradient_coupling_splits.m'), ...
    'helpers',table(helpers,helperHashes,'VariableNames',{'path','sha256'}), ...
    'inputs',hashes,'seed',seed,'null_seed',nullSeed,'n_perm',nPerm,'n_splits',nSplit, ...
    'matlab',version,'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'aggregation','equal subject weighting after averaging the two scans per animal', ...
    'alignment','own component order; sign set to agree with the published gradient', ...
    'design_note','overlapping resamples of the same 14 animals, not independent replications');

save(P.gradient_splits, ...
    'stats','summary','reference','gradient','coupling','membership','provenance','-v7.3');
disp(summary)
fprintf('Saved gradient_coupling_splits.mat in %.1f min\n',toc(started)/60);

%% Local functions

function [g,lambda] = fc_gradient(fc,nComponent)
% The make_grads recipe. BrainSpace treats rows as seeds, so passing fc'
% embeds the target pixels by the similarity of their FC with the sources.
assert(all(isfinite(fc),'all'),'Gradients need a fully observed FC map');
gm = GradientMaps('kernel','na','approach','pca','n_components',nComponent);
gm = gm.fit(fc');
g = gm.gradients{1};
lambda = gm.lambda{1};
end

function [g,r] = align_signs(g,reference)
% Keep the half's own component order and flip each component to agree with
% the same-numbered published component. r is half (rows) by published
% (columns), after the flip.
r = corr(g,reference);
s = sign(diag(r))';
assert(all(s~=0),'A half component is uncorrelated with its published one');
g = g.*s;
r = r.*s';
end

function [rho,p,surrogate] = spatial_association(g,map,mem,nPerm,seed)
% Spearman rho between each column of g (gradients) and one coupling map, with
% a two-sided p from Moran spectral surrogates of the coupling map, as in
% Figure 6c since 2026-11-08.
assert(all(isfinite(g),'all') && all(isfinite(map)),'Maps must be fully observed');
[rho,p,~,surrogate] = sfc.moran_test(map,g,mem,nPerm,seed);
check = corr(g,map,'Type','Spearman')';
assert(max(abs(rho-check))<=1e-12,'Rank correlation disagrees with corr');
end

function out = summarise(stats,ref)
% Descriptive only: the 40 rows are overlapping resamples of 14 animals, so
% their spread is not a confidence interval.
rows = cell(2,1);
for j = 1:2
    within = stats.("rho_g"+j+"_within");
    cross = stats.("rho_g"+j+"_cross");
    gap = within-cross;
    rows{j} = table("G"+j,ref.("rho_g"+j),ref.("p_g"+j), ...
        median(within),min(within),max(within), ...
        median(cross),min(cross),max(cross), ...
        median(gap),min(gap),max(gap), ...
        nnz(sign(cross)==sign(ref.("rho_g"+j))),max(stats.("p_g"+j+"_cross")), ...
        nnz(stats.("p_g"+j+"_cross")<0.05),nnz(stats.order_matches), ...
        median(stats.("rho_g"+j+"_cross_matched")),height(stats), ...
        'VariableNames',{'gradient','full_rho','full_p', ...
        'within_median','within_min','within_max', ...
        'cross_median','cross_min','cross_max', ...
        'gap_median','gap_min','gap_max', ...
        'cross_same_sign','cross_p_max','cross_p_below_05','order_matches', ...
        'cross_matched_median','n_rows'});
end
out = vertcat(rows{:});
end
