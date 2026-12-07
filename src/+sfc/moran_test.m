function [r,p,null,surrogates] = moran_test(x,Y,mem,nPerm,seed,opts)
%MORAN_TEST Correlation of a map with others, against Moran spectral surrogates.
%   [R,P,NULL,SURROGATES] = SFC.MORAN_TEST(X,Y,MEM,NPERM,SEED) correlates the
%   map X (n x 1) with each column of Y (n x k), randomises X with Moran
%   spectral randomisation on the eigenvectors MEM (NPERM surrogates, singleton
%   procedure, random_state SEED), correlates every surrogate with every column
%   of Y, and returns
%
%     R           1 x k observed correlations
%     P           1 x k two-sided p, (1 + #{|null| >= |r|}) / (1 + NPERM)
%     NULL        NPERM x k surrogate correlations
%     SURROGATES  n x NPERM surrogate maps of X
%
%   Only X is randomised. To randomise each map in turn, call it twice with the
%   arguments swapped. All columns of Y share one surrogate set, which is what
%   repeated per-map calls with the same seed would draw.
%
%   SFC.MORAN_TEST(...,'Type','Pearson') uses Pearson instead of the default
%   Spearman. Spearman ranks both sides and takes their Pearson correlation
%   (SFC.SPEARMAN_STACK).
%
%   A column of Y with missing values gives NaN in R and P for that column.
%
%   See also SFC.MORAN_BASIS, SFC.MORAN_RANDOMIZATION, SFC.PERM_PVALUE.
arguments
    x (:,1) double
    Y double
    mem double
    nPerm (1,1) double {mustBeInteger,mustBePositive}
    seed (1,1) double
    opts.Type (1,1) string {mustBeMember(opts.Type,["Spearman","Pearson"])} = "Spearman"
end
n = numel(x);
assert(size(Y,1)==n,'moran_test:sizeMismatch','Y has %d rows but x has %d',size(Y,1),n);
assert(size(mem,1)==n,'moran_test:basisMismatch','MEM has %d rows but x has %d',size(mem,1),n);
assert(all(isfinite(x)),'moran_test:nonFinite','x must be finite');

surrogates = reshape(sfc.moran_randomization(x,mem,nPerm,'random_state',seed),n,nPerm);
if opts.Type=="Spearman"
    rankedY = tiedrank(Y);
    r = corr(tiedrank(x),rankedY);
    null = corr(tiedrank(surrogates),rankedY);
else
    r = corr(x,Y);
    null = corr(surrogates,Y);
end
p = nan(size(r));
for k = 1:numel(r)
    p(k) = sfc.perm_pvalue(r(k),null(:,k));
end
end
