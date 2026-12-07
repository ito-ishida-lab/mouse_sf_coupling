function out = partial_assoc(x,y,Z,opts)
%PARTIAL_ASSOC Rank association between X and Y after removing covariates Z.
%   OUT = SFC.PARTIAL_ASSOC(X,Y,Z) returns the partial Spearman association of
%   X and Y controlling for the columns of Z. X, Y and Z are reduced to their
%   complete cases, X, Y and each continuous covariate are rank transformed,
%   both sides are residualised on the covariate block with an intercept, and
%   the residuals are correlated.
%
%     out.rho           the partial association
%     out.n             complete cases used
%     out.n_covariates  columns of Z
%     out.df            n - n_covariates - 2
%     out.rho_raw       the Spearman association with no covariate removed
%     out.retained      indices of the complete cases, in input index space
%     out.reason        "" when defined, else why the partial is not
%
%   OUT = SFC.PARTIAL_ASSOC(...,'indicator',MASK) marks covariate columns that
%   are 0/1 group indicators, which are left untransformed; continuous columns
%   are ranked. Default is all continuous.
%
%   An empty Z returns the plain Spearman correlation, so the same function
%   serves the uncontrolled and controlled cases and the two cannot drift apart.
%
%   Partialling out a block of group indicators is algebraically identical to
%   centring the ranks within each group, so a categorical control needs no
%   separate code path here.
%
%   With one continuous covariate the result equals the recursive form
%   (r_xy - r_xz*r_yz)/sqrt((1-r_xz^2)(1-r_yz^2)) on Spearman correlations, and
%   that identity is asserted in tests/test_coupling_phenotype_covariates.m.
%
%   See also SFC.MODULE_DUMMIES, SFC.LORO.
arguments
    x (:,1) double
    y (:,1) double
    Z double
    opts.indicator logical = logical.empty(1,0)
end
n0 = numel(x);
assert(numel(y) == n0,'partial_assoc:sizeMismatch', ...
    '%d x values but %d y values',n0,numel(y));
if isempty(Z)
    Z = zeros(n0,0);
end
assert(size(Z,1) == n0,'partial_assoc:covariateRows', ...
    'Z has %d rows, expected %d',size(Z,1),n0);

k = size(Z,2);
indicator = opts.indicator;
if isempty(indicator)
    indicator = false(1,k);
end
assert(numel(indicator) == k,'partial_assoc:indicatorLength', ...
    'indicator mask has %d entries for %d covariates',numel(indicator),k);

keep = isfinite(x) & isfinite(y);
if k > 0
    keep = keep & all(isfinite(Z),2);
end
out.retained = find(keep);
xs = x(keep);
ys = y(keep);
Zs = Z(keep,:);
n = numel(xs);

out.n = n;
out.n_covariates = k;
out.df = n - k - 2;
out.reason = "";

if n < k + 3
    out.rho = NaN;
    out.rho_raw = NaN;
    out.reason = sprintf('%d complete cases for %d covariates',n,k);
    return
end

rx = tiedrank(xs);
ry = tiedrank(ys);
out.rho_raw = corr(rx,ry);

if k == 0
    out.rho = out.rho_raw;
    return
end

% Rank the continuous covariates; leave indicators as they are. Ranking a 0/1
% column would rescale it without changing the space it spans, but it would
% also make a degenerate all-zero or all-one column silently look informative.
Zr = Zs;
for c = 1:k
    if ~indicator(c)
        Zr(:,c) = tiedrank(Zs(:,c));
    end
end

design = [ones(n,1), Zr];
ex = rx - design*(design\rx);
ey = ry - design*(design\ry);

% If the covariate block explains either side essentially completely, the
% partial is 0/0 and undefined. The comparison has to be relative to the
% original spread: a perfect fit leaves residuals around 1e-15 rather than
% exactly zero, and two such residual vectors can still correlate at 1.0,
% which would report perfect partial association where there is no information
% left at all.
tol = 1e-10;
if std(ex) < tol*std(rx) || std(ey) < tol*std(ry)
    out.rho = NaN;
    out.reason = "the covariates explain one side completely; the partial is undefined";
    return
end
out.rho = corr(ex,ey);
end
