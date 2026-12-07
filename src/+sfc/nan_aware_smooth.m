function out = nan_aware_smooth(in,sigma)
%NAN_AWARE_SMOOTH Gaussian smoothing that ignores NaN pixels.
%   OUT = SFC.NAN_AWARE_SMOOTH(IN,SIGMA) smooths the 2-D map IN with a Gaussian
%   of SIGMA pixels by normalised convolution: NaN pixels contribute nothing,
%   values near them are averaged over the valid neighbours only, and NaN
%   pixels stay NaN. Same as the local helper of SFC.PREP_CELLTYPE_DATA.
valid = ~isnan(in);
filled = in;
filled(~valid) = 0;
smoothed = imgaussfilt(filled,sigma);
weight = imgaussfilt(double(valid),sigma);
out = smoothed./(weight + eps);
out(~valid) = nan;
end
