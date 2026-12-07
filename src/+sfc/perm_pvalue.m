function p = perm_pvalue(r_obs,r_null)
%PERM_PVALUE Two-sided permutation p-value from a null distribution.
%   P = SFC.PERM_PVALUE(R_OBS,R_NULL) returns
%
%       p = (1 + #{|r_null| >= |r_obs|}) / (1 + numel(r_null))
%
%   the standard finite-permutation estimator. The test is on magnitude, so the
%   sign of R_OBS does not affect the result.
%
%   The +1 in both places is not cosmetic. Without it an observed value beyond
%   every surrogate returns exactly zero, which no finite permutation set can
%   support: with n surrogates the strongest statement available is p <= 1/(n+1).
%   SFC.MORAN_MAP_CORR, which produced the published Figure 5d p-values,
%   computes the uncorrected form and does return zero in that case.
%
%   Non-finite surrogate values are dropped and the denominator reduced
%   accordingly, so a null distribution containing undefined draws reports a
%   p-value based on the draws that actually exist rather than counting the
%   others as evidence.
%
%   Returns NaN if R_OBS is not finite or no usable surrogate remains.
%
%   See also SFC.MORAN_RANDOMIZATION, SFC.MORAN_MAP_CORR.
arguments
    r_obs (1,1) double
    r_null (:,1) double
end
usable = r_null(isfinite(r_null));
n = numel(usable);
if ~isfinite(r_obs) || n == 0
    p = NaN;
    return
end
k = sum(abs(usable) >= abs(r_obs));
p = (1 + k)/(1 + n);
end
