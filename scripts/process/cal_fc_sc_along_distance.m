%% SC-FC correspondence along Euclidean distance (pipeline rule eud_hemisphere)
% Paths from sfc.paths (configs/paths.json). fcMat is the group-average FC
% matrix of the corrected signal, mean(fcMat_df,3,'omitnan'). Writes
% sc_fc_eud_hemisphere_summary.mat (profiles by distance and hemisphere, the
% distance-adjusted model of each hemisphere, the SC x hemisphere permutation
% test) and its overview panel (png, pdf).

P = sfc.paths();
load(P.scmat, 'scMat')
load(P.fcmat, 'fcMat_df')
fcMat = mean(fcMat_df, 3, 'omitnan');
clear fcMat_df
load(P.cortex_index, 'ipind', 'cpind')

nIP = numel(ipind);
assert(isequal(size(scMat), size(fcMat), [nIP, nIP + numel(cpind)]), ...
    'scMat and fcMat must be 2712-by-5420 source-by-target matrices.');

SC = log10(scMat);
EUD = 0.1 * sfc.get_euclidean_distance(ipind, [ipind; cpind], [114, 114]); % mm
assert(all(isfinite(EUD), 'all') && all(EUD >= 0, 'all'), 'EUD must be finite and non-negative.');
%%
hemisphere = {"Ipsilateral", "Contralateral"};
columns = {1:nIP, nIP + (1:numel(cpind))};
colors = [0.14, 0.47, 0.74; 0.84, 0.37, 0.20];
binWidth = 0.5; % mm
minimumBinFraction = 0.002; % retain bins with at least 0.2% of valid edges
plotSampleSize = 10000; % edges per retained bin for plt.lines SD shading

for h = 1:2
    valid{h} = isfinite(SC(:, columns{h})) & isfinite(fcMat(:, columns{h})); %#ok<SAGROW>
    profile{h} = distance_profile(EUD(:, columns{h}), SC(:, columns{h}), ...
        fcMat(:, columns{h}), valid{h}, binWidth, minimumBinFraction); %#ok<SAGROW>
end
pooledValid = isfinite(SC) & isfinite(fcMat);
pooled = distance_profile(EUD, SC, fcMat, pooledValid, binWidth, minimumBinFraction);

targetStats = target_statistics(SC, EUD, fcMat);
coefficient = [coefficients_from_targets(targetStats, columns{1}), ...
    coefficients_from_targets(targetStats, columns{2})];
interaction = [coefficient(2, 2) - coefficient(2, 1); ...
    coefficient(3, 2) - coefficient(3, 1)];
nPermutation = 1000;
rng(20260904, 'twister')
permutedSCInteraction = nan(nPermutation, 1);
for p = 1:nPermutation
    order = randperm(size(SC, 2));
    betaIP = coefficients_from_targets(targetStats, order(1:nIP));
    betaCP = coefficients_from_targets(targetStats, order(nIP+1:end));
    permutedSCInteraction(p) = betaCP(2) - betaIP(2);
end
permutationP = (1 + sum(abs(permutedSCInteraction) >= abs(interaction(1)))) / (nPermutation + 1);

rng(20260904, 'twister')
for h = 1:2
    scShade{h} = sampled_bin_values(EUD(:, columns{h}), SC(:, columns{h}), valid{h}, profile{h}, plotSampleSize); %#ok<SAGROW>
    fcShade{h} = sampled_bin_values(EUD(:, columns{h}), fcMat(:, columns{h}), valid{h}, profile{h}, plotSampleSize); %#ok<SAGROW>
end
pooledSCShade = sampled_bin_values(EUD, SC, pooledValid, pooled, plotSampleSize);
pooledFCShade = sampled_bin_values(EUD, fcMat, pooledValid, pooled, plotSampleSize);

summary = struct( ...
    'description', 'Group-average FC (fcMat) by target hemisphere', ...
    'hemisphere', {hemisphere}, ...
    'profile', {profile}, ...
    'pooled_profile', pooled, ...
    'linear_model', struct('formula', 'FC = intercept + SC + EUD + hemisphere + SC:hemisphere + EUD:hemisphere', ...
        'coefficients', coefficient, ...
        'sc_slope_difference_contralateral_minus_ipsilateral', interaction(1), ...
        'eud_slope_difference_contralateral_minus_ipsilateral', interaction(2), ...
        'permutation_count', nPermutation, 'permutation_seed', 20260904, ...
        'permutation_p_sc_by_hemisphere', permutationP, ...
        'permuted_sc_by_hemisphere', permutedSCInteraction), ...
    'validation', struct('ipsilateral_edge_count', nnz(valid{1}), ...
        'contralateral_edge_count', nnz(valid{2}), ...
        'pooled_edge_count', nnz(pooledValid), ...
        'ipsilateral_eud_range_mm', [min(EUD(:, columns{1}), [], 'all'), max(EUD(:, columns{1}), [], 'all')], ...
        'contralateral_eud_range_mm', [min(EUD(:, columns{2}), [], 'all'), max(EUD(:, columns{2}), [], 'all')]));
summary.profile_rule = struct('minimum_bin_fraction', minimumBinFraction, ...
    'minimum_bin_count_ipsilateral', ceil(minimumBinFraction * nnz(valid{1})), ...
    'minimum_bin_count_contralateral', ceil(minimumBinFraction * nnz(valid{2})), ...
    'sd_shade_sample_per_bin', plotSampleSize, 'sd_shade_seed', 20260904);

save(P.eud_summary, 'summary', '-v7.3')

fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100, 100, 1280, 760]);
t = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile(t, 1); plot_profile(pooled, pooledSCShade, [0.2, 0.2, 0.2])
xlabel('Euclidean distance (mm)'); ylabel('log_{10}(SC)'); title('A  Pooled structural connectivity')
nexttile(t, 2); plot_profile(pooled, pooledFCShade, [0.2, 0.2, 0.2])
xlabel('Euclidean distance (mm)'); ylabel('Functional connectivity'); title('B  Pooled functional connectivity')
nexttile(t, 3); plot_hemisphere_profiles(profile, scShade, colors, hemisphere)
xlabel('Euclidean distance (mm)'); ylabel('log_{10}(SC)'); title('C  Structural connectivity by target hemisphere')
nexttile(t, 4); plot_hemisphere_profiles(profile, fcShade, colors, hemisphere)
xlabel('Euclidean distance (mm)'); ylabel('Functional connectivity'); title('D  Functional connectivity by target hemisphere')

nexttile(t, 5); hold on
for h = 1:2
    sample = random_sample(find(valid{h}), 20000);
    x = SC(:, columns{h}); y = fcMat(:, columns{h}); d = EUD(:, columns{h});
    scatter(x(sample), y(sample), 5, colors(h, :), 'filled', ...
        'MarkerFaceAlpha', 0.08, 'HandleVisibility', 'off')
    xline = linspace(prctile(x(sample), 1), prctile(x(sample), 99), 100);
    plot(xline, coefficient(1, h) + coefficient(2, h) * xline + coefficient(3, h) * median(d(valid{h})), ...
        'Color', colors(h, :), 'LineWidth', 2.5, 'DisplayName', hemisphere{h})
end
xlabel('log_{10}(SC)'); ylabel('FC'); title('E  SC-FC relationship (EUD held at median)'); legend('Location', 'best')

nexttile(t, 6)
bar(interaction(1), 0.65, 'FaceColor', colors(2, :));
set(gca, 'XTick', 1, 'XTickLabel', {'SC × contralateral'});
ylabel('Difference in FC change per log_{10}(SC)')
yline(0, 'k-'); title(sprintf('F  β_{SC×H} = %.3g; permutation p = %.3g', interaction(1), permutationP))

sgtitle('SC-FC correspondence along Euclidean distance')
exportgraphics(fig, P.eud_panel_png, 'Resolution', 300)
exportgraphics(fig, P.eud_panel_pdf, 'ContentType', 'vector')
if isgraphics(fig), close(fig); end

function profile = distance_profile(distance, sc, fc, valid, width, minimumFraction)
    edge = floor(min(distance, [], 'all') / width) * width : width : ceil(max(distance, [], 'all') / width) * width;
    bin = discretize(distance(valid), edge);
    center = edge(1:end-1)' + width / 2;
    count = accumarray(bin, 1, [numel(center), 1]);
    keep = count >= minimumFraction * nnz(valid);
    [meanSC, semSC] = bin_mean_sem(sc(valid), bin, numel(count));
    [meanFC, semFC] = bin_mean_sem(fc(valid), bin, numel(count));
    profile.distance_mm = center(keep);
    profile.count = count(keep);
    profile.mean_sc = meanSC(keep); profile.sem_sc = semSC(keep);
    profile.mean_fc = meanFC(keep); profile.sem_fc = semFC(keep);
    profile.bin_edges_mm = edge;
    profile.bin_index = find(keep);
end

function [meanValue, semValue] = bin_mean_sem(value, bin, nBin)
    count = accumarray(bin, 1, [nBin, 1]);
    meanValue = accumarray(bin, value, [nBin, 1], @mean, NaN);
    sd = accumarray(bin, value, [nBin, 1], @std, NaN);
    semValue = sd ./ sqrt(count);
end

function stats = target_statistics(sc, eud, fc)
    nTarget = size(sc, 2);
    stats.xtx = zeros(3, 3, nTarget);
    stats.xty = zeros(3, nTarget);
    for target = 1:nTarget
        valid = isfinite(sc(:, target)) & isfinite(eud(:, target)) & isfinite(fc(:, target));
        X = [ones(nnz(valid), 1), sc(valid, target), eud(valid, target)];
        stats.xtx(:, :, target) = X' * X;
        stats.xty(:, target) = X' * fc(valid, target);
    end
end

function coefficient = coefficients_from_targets(stats, target)
    coefficient = sum(stats.xtx(:, :, target), 3) \ sum(stats.xty(:, target), 2);
end

function values = sampled_bin_values(distance, value, valid, profile, n)
    bin = discretize(distance(valid), profile.bin_edges_mm);
    value = value(valid);
    values = nan(numel(profile.bin_index), n);
    for i = 1:numel(profile.bin_index)
        inBin = value(bin == profile.bin_index(i));
        values(i, :) = inBin(randperm(numel(inBin), n));
    end
end

function sample = random_sample(index, n)
    sample = index(randperm(numel(index), min(n, numel(index))));
end

function plot_profile(profile, values, color)
    % Matches plt.lines(..., 'errorType','sd', 'style','shade') while
    % preserving the caller's tiled axes (plt.lines changes the current figure).
    meanValue = mean(values, 2);
    sdValue = std(values, 0, 2);
    x = profile.distance_mm;
    fill([x; flipud(x)], [meanValue + sdValue; flipud(meanValue - sdValue)], color, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off')
    hold on
    plot(x, meanValue, '-o', 'Color', color, 'MarkerFaceColor', color, ...
        'LineWidth', 2.5, 'MarkerSize', 5, 'HandleVisibility', 'off')
    box off
end

function plot_hemisphere_profiles(profile, values, colors, hemisphere)
    hold on
    for h = 1:2
        plot_profile(profile{h}, values{h}, colors(h, :))
        plot(nan, nan, '-o', 'Color', colors(h, :), 'MarkerFaceColor', colors(h, :), ...
            'LineWidth', 2.5, 'DisplayName', hemisphere{h})
    end
    legend('Location', 'best'); box off
end
