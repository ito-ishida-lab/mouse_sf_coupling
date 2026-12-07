function M = area_mean_matrix(labels,nArea)
%AREA_MEAN_MATRIX Operator that averages pixel values within each area.
%   M = SFC.AREA_MEAN_MATRIX(LABELS,NAREA) returns an NAREA x numel(LABELS)
%   sparse matrix such that M*V is the area-wise mean of the pixel vector V, and
%   M*S does the same for every column of a stack S of maps at once.
%
%   This exists for speed: summarising ten thousand surrogate maps by one matrix
%   multiply replaces a quarter of a million loop iterations. It is deliberately
%   the same reduction SFC.AREA_MEAN performs, and tests assert the two
%   agree, so the surrogates and the observed map are summarised identically
%   rather than merely similarly.
%
%   An area with no pixels gives a row of NaN, so M*V is NaN for that area,
%   matching SFC.AREA_MEAN. A zero row would instead produce a value of
%   zero, which in a coupling map is a legitimate number and would enter a
%   correlation as data.
%
%   Pixels whose label falls outside 1..NAREA contribute to nothing, matching
%   the labels==j indexing the published area summaries use.
%
%   NaN values inside V are not handled here: a stack of Moran surrogates is
%   finite everywhere by construction. Use SFC.AREA_MEAN where missing
%   pixels are possible.
%
%   See also SFC.AREA_MEAN.
arguments
    labels (:,1) double
    nArea (1,1) double {mustBeInteger,mustBePositive}
end
nPixel = numel(labels);
valid = labels >= 1 & labels <= nArea;

rows = labels(valid);
cols = find(valid);
counts = accumarray(rows,1,[nArea 1]);

weights = 1./counts(rows);
M = sparse(rows,cols,weights,nArea,nPixel);

empty = counts == 0;
if any(empty)
    M = full(M);
    M(empty,:) = NaN;
end
end
