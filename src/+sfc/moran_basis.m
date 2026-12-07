function [mem,W] = moran_basis(coords)
%MORAN_BASIS Moran eigenvectors from inverse-distance weights between points.
%   [MEM,W] = SFC.MORAN_BASIS(COORDS) builds W = 1/distance between the rows
%   of COORDS (n x d: pixel subscripts or area centroids) with a zero diagonal,
%   and returns the Moran eigenvectors of W from SFC.COMPUTE_MEM, sorted from
%   the broadest pattern. This is the basis behind every Moran spectral null in
%   the project (cal_moran_permutation.m and the area-level nulls).
%
%   Two distinct points at the same position are an error (their weight would
%   be infinite); the loose code this replaces gave them weight zero silently.
%
%   See also SFC.PIXEL_COORDS, SFC.AREA_CENTROIDS, SFC.MORAN_TEST.
W = sfc.inverse_distance_weights(coords);
mem = sfc.compute_mem(W);
end
