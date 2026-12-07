function coords = pixel_coords(ind,maskSize)
%PIXEL_COORDS Row and column of flat-map pixels.
%   COORDS = SFC.PIXEL_COORDS(IND,MASKSIZE) returns the n x 2 [row col]
%   subscripts, as doubles, of the linear indices IND in an image of size
%   MASKSIZE (for example size(target_mask.bitmap)). These are the positions
%   behind the project's pixel-level Moran eigenvectors.
%
%   See also SFC.AREA_CENTROIDS, SFC.MORAN_BASIS.
arguments
    ind {mustBeNumeric}
    maskSize (1,2) double
end
[r,c] = ind2sub(maskSize,double(ind(:)));
coords = [r c];
end
