function out = area_bootstrap(x,y,statfun,opts)
%AREA_BOOTSTRAP Resample cortical areas with replacement.
%   OUT = SFC.AREA_BOOTSTRAP(X,Y,STATFUN) filters to finite pairs, then draws
%   OPTS.n_boot resamples of n areas with replacement and recomputes STATFUN on
%   each. OUT contains
%
%     interval       percentile interval [lo hi]
%     se             standard deviation of the resampled statistics
%     distribution   the resampled statistics, undefined ones removed
%     n_boot         resamples drawn
%     n_degenerate   resamples whose statistic was undefined
%     expected_distinct  n*(1-(1-1/n)^n), distinct areas a resample should hold
%     mean_distinct      the measured average, over the resamples actually drawn
%     n              retained pairs
%     seed           the seed used
%     reason         "" when defined, else why it is not
%
%   OUT = SFC.AREA_BOOTSTRAP(...,OPTS) takes OPTS.seed (default 20260908),
%   OPTS.n_boot (default 10000) and OPTS.alpha (default 0.05).
%
%   A resample of n areas contains only about 63% distinct areas, so at small n
%   many resamples cannot support the statistic at all. Those are counted in
%   n_degenerate and excluded from the interval rather than quietly folded in;
%   a large count means the interval rests on fewer areas than n suggests and
%   the caller is expected to report that.
%
%   This interval is not calibrated coverage. It treats the cortical areas as an
%   exchangeable sample, which they are not: they are spatially dependent and
%   close to the complete set of areas in the imaged field. Report it as
%   resampling sensitivity, never as a confidence interval.
%
%   The random stream is seeded locally and the entry state restored on exit, so
%   calling this does not disturb the caller's stream.
%
%   See also SFC.LORO.
arguments
    x (:,1) double
    y (:,1) double
    statfun function_handle
    opts.seed (1,1) double = 20260908
    opts.n_boot (1,1) double {mustBeInteger,mustBePositive} = 10000
    opts.alpha (1,1) double {mustBePositive} = 0.05
end
assert(numel(x) == numel(y),'area_bootstrap:sizeMismatch', ...
    '%d x values but %d y values',numel(x),numel(y));

keep = isfinite(x) & isfinite(y);
xs = x(keep);
ys = y(keep);
n = numel(xs);

out.n = n;
out.n_boot = opts.n_boot;
out.seed = opts.seed;
out.reason = "";

% A resample of n areas draws n indices with replacement, so it holds fewer than
% n distinct areas. The count is a property of the draw, not of the data:
% n*(1-(1-1/n)^n), which tends to 0.632n and sits slightly above it at finite n.
% Reporting it says how many areas an interval actually rests on.
if n >= 1
    out.expected_distinct = n*(1-(1-1/n)^n);
else
    out.expected_distinct = NaN;
end
out.mean_distinct = NaN;

if n < 3
    out.interval = [NaN NaN];
    out.se = NaN;
    out.distribution = [];
    out.n_degenerate = opts.n_boot;
    out.reason = sprintf('only %d finite pairs',n);
    return
end

entry = rng();
restore = onCleanup(@() rng(entry));
rng(opts.seed,'twister');

% Degeneracy is decided by the statistic, not by inspecting the resample: a
% resample of identical values is undefined for a correlation and perfectly
% well defined for a mean. Warnings are silenced for the loop because a
% correlation on a constant resample is an expected outcome here, not a
% surprise worth ten thousand messages.
warnState = warning('off','all');
restoreWarn = onCleanup(@() warning(warnState));

draws = nan(opts.n_boot,1);
distinct = zeros(opts.n_boot,1);
for b = 1:opts.n_boot
    pick = randi(n,n,1);
    distinct(b) = numel(unique(pick));
    try
        value = statfun(xs(pick),ys(pick));
    catch
        continue
    end
    if isscalar(value) && isnumeric(value) && isfinite(value)
        draws(b) = double(value);
    end
end
out.mean_distinct = mean(distinct);

ok = isfinite(draws);
out.distribution = draws(ok);
out.n_degenerate = sum(~ok);
if isempty(out.distribution)
    out.interval = [NaN NaN];
    out.se = NaN;
    out.reason = "every resample was degenerate";
    return
end
out.se = std(out.distribution);
out.interval = prctile(out.distribution,[100*opts.alpha/2, 100*(1-opts.alpha/2)]);
end
