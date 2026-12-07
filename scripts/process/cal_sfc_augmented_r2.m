%% Augmented local S-F R2: make_sfig_7 sections C and E, seeded and saved (pipeline rule sfc_augmented)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It does one thing: rebuild the SC-derived
% predictors of make_sfig_6 section C, fit the per-profile nested-CV ridge
% models of section E with sfc.run_rect_sfc_cv, and save the result. Writes
% sfc_augmented_r2.mat and nothing else.
%
% Profiles are the 5420 target pixels, as in the published coupling map. Models
% per profile: SC, EUD (distance alone), PLinv, Cst, and COMBINED = SC + EUD +
% PLinv + Cst. COMBINED includes distance since 2026-11-18 (the
% SC-augmented model includes distance everywhere, as Fig. S7d's global model);
% before, it was
% SC + PLinv + Cst. Folds are random, so the global stream is seeded here; the
% published panels came from an unseeded run.
% Path length (PL, PLinv = 1/PL) since 2026-11-09 (user decision): shortest
% paths on the directed SC graph that may pass through other source pixels
% (sfc.sc_shortest_paths). The published panels used sfc.sc_path_length,
% whose graph linked sources to targets only, so its "path" was the direct
% edge, -log(SC / max SC); comparison in cal_sfc_augmented_r2_shortest_paths.m.
%
% Saved layout:
%   R           the run_rect_sfc_cv output (seed_R2 and seed_R per model,
%               delta_R2 against SC, options)
%   summary     one row per model: mean +/- sd of the per-profile R2, overall
%               and by target hemisphere, plus the gain over SC
%   check       oracle results: SC arm vs the verified adjusted R2 map, and the
%               seeded-determinism check
%   provenance  input hashes, script hash, seed, MATLAB version, timestamp

P = sfc.paths();

seed = 20260924;
hash = @(p) sfc.coupling_validation('hash',p);
started = tic;

paths = {P.scmat,P.fcmat,P.cortex_index,P.local_coupling_baseline};
hashes = table(string(paths(:)),strings(numel(paths),1),'VariableNames',{'path','sha256'});
for k = 1:numel(paths), hashes.sha256(k) = hash(paths{k}); end

%% Section C: SC-derived predictors, exactly as make_sfig_6
load(P.scmat,'scMat')
load(P.cortex_index,'ipind','cpind')
SC = log10(scMat);
SC = SC - min(SC(:));
EUD = sfc.get_euclidean_distance(ipind,[ipind;cpind],[114,114]);
PL = sfc.sc_shortest_paths(scMat);   % since 2026-11-09; was sfc.sc_path_length (direct edge)
CM = sfc.sc_communicability(scMat);
fprintf('Predictors built, elapsed %.1f min\n',toc(started)/60);

%% Section E: FC and the per-profile models
load(P.fcmat,'fcMat_df')
FC = nanmean(fcMat_df,3);
clear fcMat_df

% Oracle 2 first, on a small subset: identical seeds must give identical results.
sub = 1:50;
rng(seed,'twister'); a = sfc.run_rect_sfc_cv(SC(:,sub)',EUD(:,sub)',PL(:,sub)',CM(:,sub)',FC(:,sub)');
rng(seed,'twister'); b = sfc.run_rect_sfc_cv(SC(:,sub)',EUD(:,sub)',PL(:,sub)',CM(:,sub)',FC(:,sub)');
check.seeded_identical = isequaln(a.seed_R2,b.seed_R2);
assert(check.seeded_identical,'run_rect_sfc_cv is not deterministic under a fixed seed');
clear a b

rng(seed,'twister');
R = sfc.run_rect_sfc_cv(SC',EUD',PL',CM',FC');
fprintf('Models fitted, elapsed %.1f min\n',toc(started)/60);
% Every model must be one value per profile. An unallocated field once grew
% as a row and expanded its delta into a profile-by-profile matrix.
nProfile = size(FC,2);
assert(all(structfun(@(v) isequal(size(v),[nProfile 1]),R.seed_R2)) && ...
    height(R.delta_R2)==nProfile && width(R.delta_R2)==numel(R.model_names)-1 && ...
    all(varfun(@(v) size(v,2),R.delta_R2,'OutputFormat','uniform')==1), ...
    'run_rect_sfc_cv returned a field that is not one column per profile');

%% Oracle 1: the SC arm against the verified in-sample adjusted R2 map
base = load(paths{4},'target');
ok = isfinite(R.seed_R2.SC) & isfinite(base.target.adjusted_r2);
check.sc_vs_adjusted_r2_pearson = corr(R.seed_R2.SC(ok),base.target.adjusted_r2(ok));
check.sc_minus_adjusted_r2_mean = mean(R.seed_R2.SC(ok)-base.target.adjusted_r2(ok));
check.sc_minus_adjusted_r2_sd = std(R.seed_R2.SC(ok)-base.target.adjusted_r2(ok));
check.n_profiles = nnz(ok);
assert(check.sc_vs_adjusted_r2_pearson>=0.95, ...
    'SC arm disagrees with the verified adjusted R2 map (r = %.3f)',check.sc_vs_adjusted_r2_pearson);

%% Summary: per-profile R2 by model, overall and by target hemisphere
nIpsi = numel(ipind);
hemi = {1:numel(ipind)+numel(cpind), 1:nIpsi, nIpsi+1:nIpsi+numel(cpind)};
models = string(fieldnames(R.seed_R2))';
rows = cell(numel(models),1);
for m = 1:numel(models)
    v = R.seed_R2.(models(m));
    g = v - R.seed_R2.SC;
    stat = zeros(1,12);
    for h = 1:3
        stat((h-1)*4+(1:4)) = [mean(v(hemi{h}),'omitnan'),std(v(hemi{h}),'omitnan'), ...
            mean(g(hemi{h}),'omitnan'),std(g(hemi{h}),'omitnan')];
    end
    rows{m} = [table(models(m),corr(v,R.seed_R2.SC,'Rows','complete'),mean(g>0), ...
        'VariableNames',{'model','map_r_with_sc','fraction_gain_positive'}), ...
        array2table(stat,'VariableNames',{'r2_mean','r2_sd','gain_mean','gain_sd', ...
        'ipsi_r2_mean','ipsi_r2_sd','ipsi_gain_mean','ipsi_gain_sd', ...
        'contra_r2_mean','contra_r2_sd','contra_gain_mean','contra_gain_sd'})];
end
summary = vertcat(rows{:});

provenance = struct('script','scripts/process/cal_sfc_augmented_r2.m', ...
    'script_sha256',hash('scripts/process/cal_sfc_augmented_r2.m'), ...
    'helper_sha256',[string(hash('src/+sfc/run_rect_sfc_cv.m')) string(hash('src/+sfc/sc_shortest_paths.m')) string(hash('src/+sfc/sc_communicability.m'))], ...
    'inputs',hashes,'seed',seed,'matlab',version, ...
    'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'profiles','5420 target pixels ([ipind; cpind]); each profile spans the 2712 sources', ...
    'combined','SC + EUD + PLinv + Cst (distance included since 2026-11-18)');

save(P.sfc_augmented,'R','summary','check','provenance');
disp(check)
disp(summary)
fprintf('Saved sfc_augmented_r2.mat in %.1f min\n',toc(started)/60);
