function r = spearman_stack(S,y)
%SPEARMAN_STACK Spearman correlation of every column of S with every column of y.
%   R = SFC.SPEARMAN_STACK(S,Y) ranks both sides (TIEDRANK, columnwise) and
%   takes their Pearson correlation, which is the Spearman correlation. R is
%   size(S,2) x size(Y,2). One call handles 20,000 surrogates at once, far
%   faster than corr(...,'Type','Spearman') column by column.
%
%   With column vectors it is the Spearman rho of two maps.
%
%   See also SFC.MORAN_TEST.
r = corr(tiedrank(S),tiedrank(y));
end
