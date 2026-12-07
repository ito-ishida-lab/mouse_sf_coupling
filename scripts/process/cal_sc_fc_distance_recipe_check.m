%% Confirm SC--FC profile distance for the recipe-screen extremes (pipeline rule sc_recipe_check)
% Paths from sfc.paths (configs/paths.json). It follows the resting-state,
% group-average calculation in calc_sc_fc_distance.m exactly, but writes a
% separate validation artifact and never overwrites scmat.mat or sc_fc_dist_rs.mat.
% Recipe B of Fig. S1e (export_sfig_1.m) is the recipe with the largest
% adjusted R2 in sc_stability.mat (rule sc_recipes), the highest point of Fig.
% S1d. Recipe A is the recipe with the smallest Spearman r with FC, the
% leftmost point (screen row 8; user, 2026-11-18). Until 2026-11-18 Recipe A
% was the smallest adjusted R2 (row 2, 0.4794; row 8 is 0.4796), but the
% assembled panel's label pointed at row 8, the point readers see as the
% extreme.
% Since 2026-11-08 a pipeline rule; the diagnostic plot is dropped.

P = sfc.paths();

% Select the extremes before calculating profile distance. This avoids using
% profile distance itself to choose the two recipes.
stabilityData = load(P.sc_stability, 'stability');
screen = stabilityData.stability.result;
[~, bestRow] = max(screen.sc_fc_adjusted_r2);   % Recipe B: highest in Fig. S1d
[~, worstRow] = min(screen.sc_fc_rho);           % Recipe A: leftmost (since 2026-11-18; was min adjusted R2)
assert(bestRow ~= worstRow, 'The recipe screen did not identify two extremes.');

% This is the exact resting-state FC input and group average used by the
% reference script (calc_sc_fc_distance.m).
load(P.fcmat, 'fcMat_df')
fcMat = mean(fcMat_df, 3, 'omitnan'); clear fcMat_df
load(P.scmat, 'scMat')
load(P.cortex_index, 'areaMap', 'ipind', 'cpind')
legacy = load(P.sc_fc_dist_rs, 'source_dist', 'target_dist');
assert(isequal(size(scMat), size(fcMat)), 'SC and resting-state FC dimensions differ.');

% Independent oracle: this implementation must first reproduce the existing
% profile-distance vectors for the unchanged baseline matrix.
fprintf('Checking the saved baseline profile distance...\n')
baselineDistance = profile_distance(scMat, fcMat, areaMap, ipind, cpind);
sourceError = max(abs(baselineDistance.source_dist(:) - legacy.source_dist(:)), [], 'omitnan');
targetError = max(abs(baselineDistance.target_dist(:) - legacy.target_dist(:)), [], 'omitnan');
assert(sourceError < 1e-12 && targetError < 1e-12, ...
    'Baseline profile distance differs from sc_fc_dist_rs.mat.');
fprintf('Baseline control passed (source %.3g; target %.3g).\n', sourceError, targetError)

% Reconstruct only the two selected SC recipes.
tpd = load(P.topview);
load(P.knox_nodes, 'nodes')
load(P.knox_weights, 'weights')
smask = load(P.knox_source_mask);
tmask = load(P.knox_target_mask);
[sourceID, targetIndex] = source_target_index(tpd, smask, ipind, cpind);

labels = ["baseline", "best", "worst"];
rows = [NaN, bestRow, worstRow];
distance = repmat(struct('label', "", 'recipe', table, 'source_dist', [], ...
    'source_map', [], 'target_dist', [], 'target_map', []), 3, 1);
distance(1).label = labels(1);
distance(1).recipe = table("sum", "gaussian", 10, "midpoint", ...
    'VariableNames', {'tp_mode', 'kernel', 'sigma_px', 'center'});
distance(1) = copy_distance(distance(1), baselineDistance);

for i = 2:3
    recipe = stabilityData.stability.recipe(rows(i), :);
    fprintf('Starting %s recipe: %s | %s | sigma=%g | center=%s\n', ...
        labels(i), recipe.tp_mode, recipe.kernel, recipe.sigma_px, recipe.center)
    tic
    scVariant = make_sc_variant(recipe, tpd, sourceID, targetIndex, smask, tmask, weights, nodes);
    assert(isequal(size(scVariant), size(scMat)), 'Recipe changed the SC matrix dimensions.');
    assert(all(isfinite(log10(scVariant)), 'all'), 'Recipe SC contains nonpositive or nonfinite entries.');
    distance(i).label = labels(i);
    distance(i).recipe = recipe;
    distance(i) = copy_distance(distance(i), profile_distance(scVariant, fcMat, areaMap, ipind, cpind));
    fprintf('Finished %s recipe in %.1f min.\n', labels(i), toc / 60)
end

summary = distance_summary(distance, screen, bestRow, worstRow);
reference_check = struct('source_max_abs_error', sourceError, ...
    'target_max_abs_error', targetError, 'legacy_file', 'sc_fc_dist_rs.mat');
validation = struct('selection_metric', 'best: largest sc_fc_adjusted_r2; worst: smallest sc_fc_rho (since 2026-11-18)', ...
    'selected_screen_rows', [bestRow, worstRow], 'reference_check', reference_check, ...
    'summary', summary, 'distance', distance);
save(P.sc_recipe_check, 'validation', '-v7.3')
disp(summary)

function out = profile_distance(sc, fc, areaMap, ipind, cpind)
% Exact group-level source/target profile distance from calc_sc_fc_distance.m.
mdl = fitlm(log10(sc(:)), fc(:));
predicted = reshape(predict(mdl, log10(sc(:))), size(sc));

sourceDist = nan(size(sc, 1), 1);
for j = 1:size(predicted, 1)
    sourceDist(j) = pdist2(predicted(j, :), fc(j, :), 'spearman');
end
targetDist = nan(size(sc, 2), 1);
for j = 1:size(predicted, 2)
    targetDist(j) = pdist2(predicted(:, j)', fc(:, j)', 'spearman');
end

sourceMap = zeros(size(areaMap));
sourceMap(ipind) = sourceDist;
sourceMap = rot90(sourceMap, -1); sourceMap(sourceMap == 0) = NaN;
targetMap = zeros(size(areaMap));
targetMap([ipind; cpind]) = targetDist;
targetMap = rot90(targetMap, -1); targetMap(targetMap == 0) = NaN;

out = struct('source_dist', sourceDist, 'source_map', sourceMap, ...
    'target_dist', targetDist, 'target_map', targetMap);
end

function item = copy_distance(item, values)
item.source_dist = values.source_dist;
item.source_map = values.source_map;
item.target_dist = values.target_dist;
item.target_map = values.target_map;
end

function summary = distance_summary(distance, screen, bestRow, worstRow)
n = numel(distance);
tpMode = strings(n, 1); kernel = strings(n, 1); sigma = nan(n, 1); center = strings(n, 1);
screenR2 = nan(n, 1);
for i = 1:n
    tpMode(i) = distance(i).recipe.tp_mode;
    kernel(i) = distance(i).recipe.kernel;
    sigma(i) = distance(i).recipe.sigma_px;
    center(i) = distance(i).recipe.center;
end
screenR2(2:3) = screen.sc_fc_adjusted_r2([bestRow, worstRow]);
summary = table(string({distance.label})', tpMode, kernel, sigma, center, screenR2, ...
    cellfun(@(x) mean(x, 'omitnan'), {distance.source_dist})', ...
    cellfun(@(x) median(x, 'omitnan'), {distance.source_dist})', ...
    cellfun(@(x) mean(x, 'omitnan'), {distance.target_dist})', ...
    cellfun(@(x) median(x, 'omitnan'), {distance.target_dist})', ...
    'VariableNames', {'condition', 'tp_mode', 'kernel', 'sigma_px', 'center', ...
    'screen_adjusted_r2', 'source_distance_mean', 'source_distance_median', ...
    'target_distance_mean', 'target_distance_median'});
end

function [sourceID, targetIndex] = source_target_index(tpd, smask, ipind, cpind)
flat = double(rot90(tpd.lookupView, -1)) + 1;
mask = topview_project(smask.vol_bi, tpd, 'mean') > 0;
flat = mask .* flat;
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
    otherwise, error('Unknown Gaussian centre: %s', recipe.center)
end
weight = exp(-((position - shift).^2) / (2 * recipe.sigma_px^2));
weight = weight / sum(weight);
end
