function centroid = area_centroids(ind,labels,nArea,maskSize)
%AREA_CENTROIDS Flat-map centroid of each area.
%   CENTROID = SFC.AREA_CENTROIDS(IND,LABELS,NAREA,MASKSIZE) returns the
%   NAREA x 2 [row col] mean position of the pixels IND carrying each area
%   label 1..NAREA. The project uses the ipsilateral pixels (ipind, ipbar) on
%   the 114 x 114 flat map. An area with no pixel is an error.
%
%   See also SFC.PIXEL_COORDS, SFC.MORAN_BASIS.
arguments
    ind {mustBeNumeric}
    labels {mustBeNumeric}
    nArea (1,1) double {mustBeInteger,mustBePositive}
    maskSize (1,2) double
end
labels = double(labels(:));
assert(numel(labels)==numel(ind),'area_centroids:sizeMismatch', ...
    '%d labels for %d pixels',numel(labels),numel(ind));
p = sfc.pixel_coords(ind,maskSize);
centroid = zeros(nArea,2);
for a = 1:nArea
    m = labels==a;
    assert(any(m),'area_centroids:emptyArea','Area %d has no pixel',a);
    centroid(a,:) = [mean(p(m,1)), mean(p(m,2))];
end
end
