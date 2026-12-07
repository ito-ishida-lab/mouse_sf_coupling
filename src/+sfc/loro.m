function out = loro(x,y,statfun,opts)
%LORO Leave-one-region-out sensitivity of a paired statistic.
%   OUT = SFC.LORO(X,Y,STATFUN) filters X and Y to their finite pairs, computes
%   STATFUN on all of them, then recomputes it with each retained pair omitted
%   in turn. OUT contains
%
%     retained                 indices of the finite pairs, in X/Y index space
%     theta                    the statistic on all retained pairs
%     theta_omitted            n x 1, the statistic with each pair left out
%     range                    max - min of theta_omitted
%     influence                theta_omitted - theta, per retained pair
%     most_influential         index (in X/Y space) of the largest |influence|
%     pseudo                   jackknife pseudo-values on the transform scale
%     estimate_bias_corrected  mean of the pseudo-values, back-transformed
%     se                       jackknife standard error on the transform scale
%     se_natural               the same, on the statistic's own scale
%     interval                 [lo hi], back-transformed
%     n                        number of retained pairs
%     reason                   "" when defined, else why it is not
%
%   OUT = SFC.LORO(...,OPTS) takes OPTS.transform, "fisher" or "none"
%   (default "fisher"), and OPTS.alpha (default 0.05). The interval is formed
%   from pseudo-values on the transform scale with a t quantile on n-1 degrees
%   of freedom, then back-transformed. Fisher-z is right for a correlation and
%   wrong for an adjusted R-squared, so the caller chooses rather than the
%   function assuming.
%
%   The interval summarises how far the statistic moves when the set of
%   available regions changes. It is not calibrated coverage: cortical areas are
%   spatially dependent and the jackknife does not account for that. Report it
%   as omission sensitivity, never as a confidence interval.
%
%   STATFUN is a handle @(x,y) scalar, so different statistics travel one code
%   path rather than drifting apart in separate implementations. A statistic
%   that is undefined on the data returns NaN with a reason rather than raising.
%
%   See also SFC.AREA_BOOTSTRAP.
arguments
    x (:,1) double
    y (:,1) double
    statfun function_handle
    opts.transform (1,1) string {mustBeMember(opts.transform,["fisher","none"])} = "fisher"
    opts.alpha (1,1) double {mustBePositive} = 0.05
end
assert(numel(x) == numel(y),'loro:sizeMismatch', ...
    '%d x values but %d y values',numel(x),numel(y));

keep = isfinite(x) & isfinite(y);
out.retained = find(keep);
xs = x(keep);
ys = y(keep);
n = numel(xs);
out.n = n;
out.reason = "";

[fwd,inv] = transform_pair(opts.transform);

% Needing at least three pairs is a property of the jackknife, not of the
% statistic: omitting one of two leaves a single point and no spread to
% estimate. Whether the statistic itself is defined is left to the statistic.
if n < 3
    out = undefined(out,n,sprintf('only %d finite pairs',n));
    return
end

theta = evaluate(statfun,xs,ys);
if ~isfinite(theta)
    out = undefined(out,n,'the statistic is not finite on the full sample');
    return
end

theta_omitted = nan(n,1);
for k = 1:n
    take = true(n,1);
    take(k) = false;
    theta_omitted(k) = evaluate(statfun,xs(take),ys(take));
end

out.theta = theta;
out.theta_omitted = theta_omitted;
out.range = max(theta_omitted) - min(theta_omitted);
out.influence = theta_omitted - theta;
[~, worst] = max(abs(out.influence));
out.most_influential = out.retained(worst);
out.n_undefined_omissions = sum(~isfinite(theta_omitted));

% Jackknife on the transform scale.
zt = fwd(theta);
zo = fwd(theta_omitted);
out.pseudo = n*zt - (n-1)*zo;
ok = isfinite(out.pseudo);
m = sum(ok);
pseudoMean = mean(out.pseudo(ok));
out.estimate_bias_corrected = inv(pseudoMean);
out.se = std(out.pseudo(ok))/sqrt(m);
half = tinv(1-opts.alpha/2,m-1)*out.se;
out.interval = inv([pseudoMean-half, pseudoMean+half]);
out.transform = opts.transform;

% The same jackknife standard error on the statistic's own scale. The interval
% is built on the transform scale because that behaves better near +-1, but an
% SE reported next to a bootstrap SE will be read as comparable with it, and a
% Fisher-z SE is not comparable with one in correlation units. Under
% transform "none" this equals out.se exactly.
tOk = theta_omitted(isfinite(theta_omitted));
mt = numel(tOk);
out.se_natural = sqrt((mt-1)/mt*sum((tOk-mean(tOk)).^2));
end

function value = evaluate(statfun,x,y)
% A statistic that is undefined on this sample yields NaN, whether it returns
% NaN, returns a non-scalar, or raises. Deciding degeneracy here rather than by
% inspecting the data keeps the function statistic-agnostic: a constant sample
% is undefined for a correlation and perfectly well defined for a mean.
try
    v = statfun(x,y);
catch
    value = NaN;
    return
end
if isscalar(v) && isnumeric(v) && isfinite(v)
    value = double(v);
else
    value = NaN;
end
end

function out = undefined(out,n,reason)
out.theta = NaN;
out.theta_omitted = nan(n,1);
out.range = NaN;
out.influence = nan(n,1);
out.most_influential = NaN;
out.n_undefined_omissions = n;
out.pseudo = nan(n,1);
out.estimate_bias_corrected = NaN;
out.se = NaN;
out.se_natural = NaN;
out.interval = [NaN NaN];
out.transform = "none";
out.reason = string(reason);
end

function [fwd,inv] = transform_pair(name)
switch name
    case "fisher"
        fwd = @(v) atanh(max(min(v,1-eps),-1+eps));
        inv = @tanh;
    otherwise
        fwd = @(v) v;
        inv = @(v) v;
end
end
