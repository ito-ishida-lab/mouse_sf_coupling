function out = module_dummies(labels,minSize)
%MODULE_DUMMIES Indicator columns for modules large enough to control for.
%   OUT = SFC.MODULE_DUMMIES(LABELS,MINSIZE) keeps only the modules holding at
%   least MINSIZE areas and returns
%
%     out.keep              numel(LABELS) x 1 logical, areas in a kept module
%     out.retained_modules  the module names kept, sorted
%     out.dropped_modules   the module names dropped, sorted
%     out.n_retained        number of retained areas
%     out.dummies           n_retained x (numel(retained)-1) indicators
%
%   The indicator block omits one module as the reference level, so together
%   with an intercept it is full rank.
%
%   A module holding one area carries no within-module variance. Kept
%   (MINSIZE = 1), its own indicator fits that area exactly: the area adds one
%   to n and one covariate, so df is unchanged, and it still enters a rank
%   analysis through the ranks of the other areas. Dropped (MINSIZE > 1), it
%   is excluded and reported in dropped_modules. Which is wanted is the
%   caller's choice; the Table S4 control keeps every module (2026-11-10).
%
%   Errors if fewer than two modules survive, since controlling for a single
%   group removes the variation entirely.
%
%   See also SFC.PARTIAL_ASSOC.
arguments
    labels (:,1) string
    minSize (1,1) double {mustBeInteger,mustBePositive} = 3
end

[names,~,idx] = unique(labels);
counts = accumarray(idx,1);
bigEnough = counts >= minSize;

out.retained_modules = sort(names(bigEnough));
out.dropped_modules = sort(names(~bigEnough));
out.keep = ismember(labels,out.retained_modules);
out.n_retained = sum(out.keep);

assert(numel(out.retained_modules) >= 2,'module_dummies:tooFewModules', ...
    'Only %d module reaches %d areas; a single group leaves nothing to control for.', ...
    numel(out.retained_modules),minSize);

kept = labels(out.keep);
levels = out.retained_modules;
D = false(out.n_retained,numel(levels));
for c = 1:numel(levels)
    D(:,c) = kept == levels(c);
end
out.dummies = double(D(:,2:end));   % first level is the reference
end
