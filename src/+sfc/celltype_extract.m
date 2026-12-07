function [vectors,processed] = celltype_extract(maps,meta,opts)
%CELLTYPE_EXTRACT Cell-type flat maps to vectors on the imaged target pixels.
%   [VECTORS,PROCESSED] = SFC.CELLTYPE_EXTRACT(MAPS,META) takes saved cell-type
%   flat maps (132 x 114 x k, depth sums of per-voxel cell fractions, as in
%   data/raw/cell_type_*.mat) and returns VECTORS (k x numel(META.ipind)), the
%   value of each map on the imaged-hemisphere target pixels, and PROCESSED
%   (114 x 114 x k), the maps after every step below.
%
%   META has fields cortexMask (132 x 114), ipind (target pixel indices in the
%   114 x 114 frame after rotation), and, for the 'mean' and 'proportion'
%   projections, columnLength (SFC.TOPVIEW_COLUMN_LENGTH) and allCells (the
%   all-cells map). Steps, in the order of SFC.PREP_CELLTYPE_DATA:
%
%     1. projection   'sum' (as saved), 'mean' = sum / column length, or
%                     'proportion' = sum / all-cells sum (fraction of the cells
%                     in the column); a zero denominator gives NaN
%     2. crop rows 4:117 and copy pixels (49,71) -> (49,70), (49,44) -> (49,45)
%     3. NaN outside the cortex mask
%     4. SFC.NAN_AWARE_SMOOTH, sigma 1 pixel (opts.Sigma)
%     5. z-score over the valid pixels
%     6. hemisphere   'own' (as is), 'mirror' (left-right flip: each pixel takes
%                     its mirror pixel's value), or 'legacy_sum' (NaN -> 0, then
%                     the map plus its flip, as SFC.PREP_CELLTYPE_DATA does for
%                     the Zhuang atlas)
%     7. rotate and take META.ipind
%
%   Options: 'Projection' ("sum"), 'Hemisphere' ("own"), 'Sigma' (1).
%
%   See also SFC.TOPVIEW_COLUMN_LENGTH, SFC.CELLTYPE_CORRECT_NT, SFC.PREP_CELLTYPE_DATA.
arguments
    maps double
    meta struct
    opts.Projection (1,1) string {mustBeMember(opts.Projection,["sum","mean","proportion"])} = "sum"
    opts.Hemisphere (1,1) string {mustBeMember(opts.Hemisphere,["own","mirror","legacy_sum"])} = "own"
    opts.Sigma (1,1) double = 1
end
assert(size(maps,1)==132 && size(maps,2)==114,'celltype_extract:size','Maps must be 132 x 114 x k');
k = size(maps,3);

switch opts.Projection
    case "mean"
        denom = meta.columnLength;
    case "proportion"
        denom = meta.allCells;
    otherwise
        denom = [];
end
if ~isempty(denom)
    assert(isequal(size(denom),[132 114]),'celltype_extract:denominator','Denominator must be 132 x 114');
    denom(denom<=0) = NaN;
    maps = maps./denom;
end

maps = maps(4:117,:,:);
maps(49,70,:) = maps(49,71,:);
maps(49,45,:) = maps(49,44,:);
mask = logical(meta.cortexMask(4:117,:));

processed = zeros(size(maps));
nPix = size(maps,1)*size(maps,2);
vectors = zeros(k,numel(meta.ipind));
for j = 1:k
    im = maps(:,:,j);
    im(~mask) = NaN;
    im = sfc.nan_aware_smooth(im,opts.Sigma);
    x = im(~isnan(im));
    if ~isempty(x)
        s = std(x);
        if s==0, im = im-mean(x); else, im = (im-mean(x))/s; end
    end
    switch opts.Hemisphere
        case "mirror"
            im = fliplr(im);
        case "legacy_sum"
            im(isnan(im)) = 0;
            im = im + fliplr(im);
    end
    processed(:,:,j) = im;
    v = reshape(rot90(im,1),1,nPix);
    vectors(j,:) = v(meta.ipind);
end
end
