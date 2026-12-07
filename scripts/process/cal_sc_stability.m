%% Structural-connectivity recipe stability (pipeline rule sc_recipes)
% Paths from sfc.paths (configs/paths.json). Rebuilds the SC from the Knox
% model for 26 recipes (top-view aggregation, Gaussian width and centre along
% the streamline, or no kernel) and scores each against the group FC on a
% fixed sample of edges. Writes sc_stability.mat in one save; scmaps.mat and
% scmat.mat are left unchanged. Source of Fig. S1d (export_sfig_1.m).
% Since 2026-11-08 a pipeline rule: the group FC is mean(fcMat_df,3,'omitnan'),
% as in calc_sc_fc_distance.m; the per-recipe checkpoints and the diagnostic
% plot are dropped.

P = sfc.paths();

% Baseline recipe from make_projection_density_maps.m.
baseline = struct('tp_mode', 'sum', 'kernel', 'gaussian', ...
    'sigma', 10, 'center', 'midpoint');

% Gaussian centre is measured along the source-to-surface path. `surface`
% places the Gaussian maximum at path position 0; `uniform` omits the kernel.
tpModes = {'sum', 'mean'};
gaussianSigma = [5, 10, 20];
gaussianCenters = {'surface', 'quarter', 'midpoint', 'three_quarter'};
metricSampleSize = 200000; % common edge sample: keeps ranking computations tractable

load(P.scmat, 'scMat')
load(P.fcmat, 'fcMat_df')
fcMat = mean(fcMat_df, 3, 'omitnan'); clear fcMat_df
load(P.cortex_index, 'ipind', 'cpind')
tpd = load(P.topview);
load(P.knox_nodes, 'nodes')
load(P.knox_weights, 'weights')
smask = load(P.knox_source_mask);
tmask = load(P.knox_target_mask);

assert(isequal(size(scMat), size(fcMat)), 'Baseline SC and group-average FC must match.');
[sourceID, targetIndex] = source_target_index(tpd, smask, ipind, cpind);

% Evaluate a common, fixed set of valid entries. The same edges are used for
% every variant so ranking differences are attributable to the recipe.
baseLogSC = log10(scMat);
valid = isfinite(baseLogSC) & isfinite(fcMat);
rng(20260905, 'twister')
sample = find(valid);
sample = sample(randperm(numel(sample), min(metricSampleSize, numel(sample))));

recipe = make_recipe_grid(tpModes, gaussianSigma, gaussianCenters, baseline);
result = table('Size', [height(recipe), 10], ...
    'VariableTypes', {'string','string','double','string','double','double','double','double','double','double'}, ...
    'VariableNames', {'tp_mode','kernel','sigma_px','center','sc_baseline_rho', ...
    'sc_fc_rho','sc_fc_adjusted_r2','baseline_max_abs_error','finite_fraction','runtime_min'});
% Keep each metric row self-describing in the checkpoint and final tables.
% (This also makes the CSV independently interpretable.)
result(:, {'tp_mode', 'kernel', 'sigma_px', 'center'}) = recipe;

for r = 1:height(recipe)
    fprintf('Starting condition %d/%d: %s | %s | sigma=%g | center=%s\n', ...
        r, height(recipe), recipe.tp_mode(r), recipe.kernel(r), recipe.sigma_px(r), recipe.center(r));
    tic
    scVariant = make_sc_variant(recipe(r, :), tpd, sourceID, targetIndex, ...
        smask, tmask, weights, nodes);
    logSC = log10(scVariant);
    finite = isfinite(logSC) & isfinite(fcMat);
    assert(isequal(size(scVariant), size(scMat)), 'Variant SC shape changed.');
    assert(all(scVariant(isfinite(scVariant)) >= 0), 'Variant SC contains negative values.');

    use = sample(isfinite(logSC(sample)) & isfinite(baseLogSC(sample)) & isfinite(fcMat(sample)));
    result.sc_baseline_rho(r) = corr(baseLogSC(use), logSC(use), 'Type', 'Spearman');
    result.sc_fc_rho(r) = corr(logSC(use), fcMat(use), 'Type', 'Spearman');
    result.sc_fc_adjusted_r2(r) = adjusted_r2(logSC(use), fcMat(use));
    result.baseline_max_abs_error(r) = max(abs(scVariant(valid) - scMat(valid)), [], 'omitnan');
    result.finite_fraction(r) = nnz(finite) / numel(finite);
    result.runtime_min(r) = toc / 60;
    fprintf('Finished condition %d/%d in %.1f min\n', r, height(recipe), result.runtime_min(r));
end

% Oracle: the first grid row is the exact saved baseline recipe.
assert(result.baseline_max_abs_error(1) < 1e-12, ...
    'Baseline reconstruction did not reproduce saved scMat.');

stability = struct('baseline', baseline, 'recipe', recipe, 'result', result, ...
    'metric_sample_size', numel(sample), 'metric_sample_seed', 20260905);
save(P.sc_stability, 'stability', '-v7.3')
disp(result)

function recipe = make_recipe_grid(tpModes, sigma, centers, baseline)
    recipe = table(string(baseline.tp_mode), string(baseline.kernel), baseline.sigma, ...
        string(baseline.center), 'VariableNames', {'tp_mode','kernel','sigma_px','center'});
    for m = 1:numel(tpModes)
        for s = sigma
            for c = 1:numel(centers)
                if strcmp(tpModes{m}, baseline.tp_mode) && s == baseline.sigma && ...
                        strcmp(centers{c}, baseline.center)
                    continue
                end
                candidate = {string(tpModes{m}), "gaussian", s, string(centers{c})};
                recipe = [recipe; cell2table(candidate, 'VariableNames', recipe.Properties.VariableNames)]; %#ok<AGROW>
            end
        end
        recipe = [recipe; {string(tpModes{m}), "uniform", NaN, "none"}]; %#ok<AGROW>
    end
end

function [sourceID, targetIndex] = source_target_index(tpd, smask, ipind, cpind)
    flat = double(rot90(tpd.lookupView, -1)) + 1;
    mask = topview_project(smask.vol_bi, tpd, 'mean') > 0;
    flat = mask .* flat; % legacy source_flatmap definition
    sourceID = flat(flat ~= 0);
    pixelLocation = zeros(numel(sourceID), 1);
    for i = 1:numel(sourceID), pixelLocation(i) = find(flat == sourceID(i), 1); end
    sourceMap = zeros(132, 114);
    sourceMap(pixelLocation) = 1:numel(sourceID);
    sourceMap = rot90(sourceMap(4:117, :));
    sourceRow = sourceMap(ipind);
    sourceRow(819) = sourceRow(818); % legacy correction in make_sc.m
    sourceID = sourceID(sourceRow);
    targetIndex = [ipind; cpind];
end

function sc = make_sc_variant(recipe, tpd, sourceID, targetIndex, smask, tmask, weights, nodes)
    sc = nan(numel(sourceID), numel(targetIndex));
    for i = 1:numel(sourceID)
        path = tpd.paths(:, sourceID(i)) + 1; path(path == 1) = [];
        injection = zeros(tpd.sizes);
        injection(path) = path_weights(numel(path), recipe);
        injection = permute(injection, [3, 2, 1]);
        targetWeight = injection(smask.ind) * weights * nodes;
        volume = zeros(tmask.shape); volume(tmask.ind) = targetWeight;
        flat = topview_project(volume, tpd, recipe.tp_mode);
        flat(52, [45, 70]) = flat(53, [45, 70]);
        flat(flat == 0) = NaN; flat(tpd.edgeMap) = NaN;
        flat = sfc.imRot(flat(4:117, :));
        sc(i, :) = flat(targetIndex);
    end
end

function weight = path_weights(n, recipe)
    if recipe.kernel == "uniform", weight = ones(n, 1) / n; return; end
    position = -n:2:n-1;
    switch recipe.center
        case 'surface', shift = -n;
        case 'quarter', shift = -n / 2;
        case 'midpoint', shift = 0;
        case 'three_quarter', shift = n / 2;
    end
    weight = exp(-((position - shift).^2) / (2 * recipe.sigma_px^2));
    weight = weight / sum(weight);
end

function r2 = adjusted_r2(x, y)
    beta = [ones(numel(x), 1), x] \ y;
    residual = y - [ones(numel(x), 1), x] * beta;
    r2 = 1 - (sum(residual.^2) / (numel(x) - 2)) / (sum((y - mean(y)).^2) / (numel(x) - 1));
end
