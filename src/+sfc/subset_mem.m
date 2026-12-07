function m = subset_mem(mem,take)
%SUBSET_MEM Rows of a Moran basis for a subset of its points.
%   M = SFC.SUBSET_MEM(MEM,TAKE) keeps the rows TAKE of MEM and drops the
%   eigenvectors that become constant on them.
%
%   This is not the Moran basis of the subset: its columns are no longer
%   orthonormal, and building the basis on the subset's own positions
%   (SFC.MORAN_BASIS) gives a different null. The project uses it only for E4's
%   phenotype-randomised sensitivity, a coarser variant labelled as such.
%
%   See also SFC.MORAN_BASIS.
m = mem(take,:);
m = m(:,std(m,0,1) > 0);
end
