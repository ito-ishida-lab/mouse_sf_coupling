function out = area_mean(values,labels,nArea)
%AREA_MEAN Average pixel values within each cortical area.
%   OUT = SFC.AREA_MEAN(VALUES,LABELS,NAREA) returns
%
%     out.mean  NAREA x 1 mean of the finite VALUES whose LABEL is that area,
%               NaN for an area with no finite value
%     out.n     NAREA x 1 count of finite values behind each mean
%
%   This reproduces the nanmean-over-area-pixels summary that produced
%   target_dist_area in calc_sc_fc_distance.m. Labels outside 1..NAREA
%   contribute to nothing, matching the labels==j indexing there.
%
%   An area with no finite value is NaN and never zero: zero is a legitimate
%   coupling value, so substituting it would put a fabricated number into a
%   correlation rather than excluding the area.
%
%   See also SFC.COUPLING_PHENOTYPE_INPUTS.
arguments
    values (:,1) double
    labels (:,1) double
    nArea (1,1) double {mustBeInteger,mustBePositive}
end
assert(numel(values) == numel(labels),'area_mean:sizeMismatch', ...
    '%d values but %d labels',numel(values),numel(labels));

out.mean = nan(nArea,1);
out.n = zeros(nArea,1);
for area = 1:nArea
    take = labels == area & isfinite(values);
    out.n(area) = sum(take);
    if out.n(area) > 0
        out.mean(area) = mean(values(take));
    end
end
end
