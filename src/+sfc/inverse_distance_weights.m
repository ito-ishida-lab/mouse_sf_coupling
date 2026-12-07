function W = inverse_distance_weights(coords)
%INVERSE_DISTANCE_WEIGHTS Spatial weights as inverse Euclidean distance.
%   W = SFC.INVERSE_DISTANCE_WEIGHTS(COORDS) returns the n x n matrix with
%   W(i,j) = 1/|coords(i,:) - coords(j,:)| and a zero diagonal. COORDS is n x d
%   (pixel subscripts, area centroids, ...). This is the weight matrix behind
%   the project's Moran eigenvectors (cal_moran_permutation.m) and Moran's I.
%
%   Coincident points other than the diagonal are an error: their weight would
%   be infinite.
%
%   See also SFC.MORANS_I, SFC.COMPUTE_MEM.
arguments
    coords double
end
assert(all(isfinite(coords),'all'),'inverse_distance_weights:nonFinite', ...
    'coordinates must be finite');
D = pdist2(coords,coords);
n = size(coords,1);
D(1:n+1:end) = Inf;
assert(all(D(:)>0),'inverse_distance_weights:coincident', ...
    'two different points share a location');
W = 1./D;
end
