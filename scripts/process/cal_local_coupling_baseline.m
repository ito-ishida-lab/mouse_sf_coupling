%% Local coupling baseline: reproduce the saved resting-state local statistics
% Pipeline rule local_coupling_baseline; paths from sfc.paths
% (configs/paths.json). It does one thing: fit FC = a + b*log10(SC)
% on the group average of all 28 scans, rebuild the saved source and target
% profile statistics from that fit, and check them against the checksummed
% legacy vectors (sc_fc_dist_rs.mat, sf_r2_rs.mat; in the pipeline the files
% of rules sc_fc_dist and sf_r2). Writes local_coupling_baseline.mat and
% nothing else.
%
% Saved layout (all indexing is at most two levels deep):
%   stats     1-row table of the fit, the in-sample score and every
%             reproduction error
%   source    struct of 2712 x 1 vectors, one entry per source profile
%   target    struct of 5420 x 1 vectors, one entry per target profile
%   grid      struct with sc and prediction on a fixed 101-point SC support
%   provenance  input hashes, script hash, MATLAB version, timestamp
%
% In each direction store: pixel_index and area place the profile on the flat
% map; rho, pearson, adjusted_r2, slope and n are the local statistics on the
% matched finite pairs; prediction_distance is 1 - Spearman(predicted, FC);
% legacy_distance repeats the original whole-profile pdist2 calculation; and
% saved_distance and saved_adjusted_r2 are the checksummed reference vectors.

P = sfc.paths();
started = tic;
fprintf('Loading inputs\n');
in = sfc.coupling_inputs(P);
legacy = load(P.sc_fc_dist_rs);
legacyR2 = load(P.sf_r2);

fprintf('Fitting the full group and rebuilding the local maps\n');
e = sfc.coupling_evaluate(in,in.groupFC,in.groupFC);
predicted = e.intercept+e.slope*in.x;

store = struct('source',[],'target',[]);
check = struct();
for direction = ["source","target"]
    if direction=="source"
        s = order_fields(e.source,in.source_index,in.source_area);
        a = predicted; b = in.groupFC;
    else
        s = order_fields(e.target,in.target_index,in.target_area);
        a = predicted'; b = in.groupFC';
    end
    % The legacy vectors came from pdist2 on the predicted values, profile by
    % profile. Recompute that exactly rather than trusting the identity.
    s.legacy_distance = nan(size(a,1),1);
    for j = 1:size(a,1), s.legacy_distance(j) = pdist2(a(j,:),b(j,:),'spearman'); end
    s.saved_distance = legacy.(direction+"_dist")(:);
    s.saved_adjusted_r2 = legacyR2.("r2_"+direction)(:);
    complete = all(isfinite(a)&isfinite(b),2);
    identity = 1-sign(e.slope)*s.rho;

    % The rank identity is built from SC ranks alone, not from last-bit
    % predicted values, so it reproduces the saved vectors independently of
    % which least-squares estimator produced them.
    assert(isequal(isnan(identity),isnan(s.saved_distance)) && ...
        max(abs(identity-s.saved_distance),[],'omitnan')<=1e-12, ...
        'Saved %s distance not reproduced',direction);
    assert(isequal(isnan(s.adjusted_r2),isnan(s.saved_adjusted_r2)) && ...
        max(abs(s.adjusted_r2-s.saved_adjusted_r2),[],'omitnan')<=1e-10, ...
        'Saved %s R2 not reproduced',direction);
    assert(max(abs(s.adjusted_r2-legacy.("r2_"+direction)(:)),[],'omitnan')<=1e-10, ...
        'Appended %s R2 not reproduced',direction);
    % Distances recomputed from this fit's own predictions agree except where
    % the affine map merges adjacent SC values in double precision. Count those
    % profiles rather than absorbing them into a tolerance.
    tieError = abs(s.legacy_distance-identity);
    assert(isequal(isnan(s.legacy_distance),isnan(identity)),'%s distance mask changed',direction);
    assert(max(tieError(complete),[],'omitnan')<=1e-6,'%s distance beyond tie merging',direction);
    assert(all(isnan(s.legacy_distance(~complete))),'%s missing-profile policy changed',direction);

    store.(direction) = s;
    check.(direction+"_legacy_max_error") = max(abs(identity-s.saved_distance),[],'omitnan');
    check.(direction+"_r2_max_error") = max(abs(s.adjusted_r2-s.saved_adjusted_r2),[],'omitnan');
    check.(direction+"_tie_max_error") = max(tieError,[],'omitnan');
    check.(direction+"_tie_profiles") = nnz(tieError>1e-12);
    check.(direction+"_rho_r2_pearson") = corr(1-identity,s.adjusted_r2,'Rows','complete');
end
source = store.source;
target = store.target;

% in_sample_r2 is the fit scored on the very data it was fitted to. It is NOT
% comparable to the held-out scores in local_coupling_loso.mat.
stats = table("full_group",numel(in.subject_ids),height(in.meta),e.n_pairs, ...
    e.intercept,e.slope,e.qr_max_error,e.signed_r2,e.rmse,e.pearson, ...
    e.merged_sc_pairs,numel(in.sorted_sc), ...
    in.group_fc_max_difference,in.aggregation_max_difference,in.aggregation_mask_difference, ...
    check.source_legacy_max_error,check.target_legacy_max_error, ...
    check.source_r2_max_error,check.target_r2_max_error, ...
    check.source_tie_max_error,check.target_tie_max_error, ...
    check.source_tie_profiles,check.target_tie_profiles, ...
    check.source_rho_r2_pearson,check.target_rho_r2_pearson, ...
    'VariableNames',{'fit_set','n_subjects','n_scans','n_pairs','intercept','slope', ...
    'qr_max_error','in_sample_r2','in_sample_rmse','in_sample_pearson', ...
    'merged_sc_pairs','unique_sc_values','group_fc_max_difference', ...
    'aggregation_max_difference','aggregation_mask_difference', ...
    'source_legacy_max_error','target_legacy_max_error', ...
    'source_r2_max_error','target_r2_max_error', ...
    'source_tie_max_error','target_tie_max_error', ...
    'source_tie_profiles','target_tie_profiles', ...
    'source_rho_r2_pearson','target_rho_r2_pearson'});

grid = struct('sc',in.grid_sc,'prediction',e.grid_prediction);
provenance = struct('script','scripts/process/cal_local_coupling_baseline.m', ...
    'script_sha256',sfc.coupling_validation('hash','scripts/process/cal_local_coupling_baseline.m'), ...
    'helper_sha256',sfc.coupling_validation('hash','src/+sfc/coupling_evaluate.m'), ...
    'inputs',in.hashes,'legacy_distance_file','sc_fc_dist_rs.mat', ...
    'legacy_r2_file','sf_r2_rs.mat','matlab',version, ...
    'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'aggregation','scan-weighted mean of all 28 scans, matching the legacy group average', ...
    'score_note','in_sample_r2 is fitted and scored on the same map; it is not a prediction score');

save(P.local_coupling_baseline, ...
    'stats','source','target','grid','provenance','-v7.3');
disp(stats(:,{'intercept','slope','in_sample_r2','source_legacy_max_error', ...
    'target_legacy_max_error','source_tie_profiles','merged_sc_pairs'}))
fprintf('Saved local_coupling_baseline.mat in %.1f min\n',toc(started)/60);

%% Local functions

function s = order_fields(p,index,area)
% Same field order as the LOSO and split files, so the three read alike.
s.pixel_index = index;
s.area = area;
for f = ["rho","pearson","adjusted_r2","slope","n","prediction_distance"]
    s.(f) = p.(f);
end
end
