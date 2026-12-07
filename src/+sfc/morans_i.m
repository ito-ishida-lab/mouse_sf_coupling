function I = morans_i(x,W)
%MORANS_I Moran's I spatial autocorrelation of one or more maps.
%   I = SFC.MORANS_I(X,W) returns Moran's I of each column of X under the
%   spatial weight matrix W:
%
%       I = (n / sum(W(:))) * (z' * W * z) / (z' * z),    z = x - mean(x)
%
%   X is n x k (one map per column) and W is n x n, non-negative, with a zero
%   diagonal (for example SFC.INVERSE_DISTANCE_WEIGHTS). I is 1 x k.
%
%   I near -1/(n-1) means no spatial structure; positive values mean nearby
%   locations have similar values (a smooth map); negative values mean nearby
%   locations differ. I is unchanged by adding a constant to a map or scaling
%   it by a non-zero factor.
%
%   A column with zero variance has no defined I and returns NaN. Columns are
%   processed in blocks, so X may hold many surrogate maps.
%
%   See also SFC.INVERSE_DISTANCE_WEIGHTS, SFC.COMPUTE_MEM.
arguments
    x double
    W double
end
n = size(x,1);
assert(isequal(size(W),[n n]),'morans_i:sizeMismatch', ...
    'W is %s but x has %d rows',mat2str(size(W)),n);
assert(all(isfinite(x),'all'),'morans_i:nonFinite','x must be finite');
assert(all(isfinite(W),'all') && all(W(:)>=0),'morans_i:badWeights', ...
    'W must be finite and non-negative');
assert(all(diag(W)==0),'morans_i:diagonal','W must have a zero diagonal');
s0 = sum(W(:));
assert(s0>0,'morans_i:emptyWeights','W has no positive weight');

k = size(x,2);
I = nan(1,k);
block = 1000;
for c0 = 1:block:k
    cols = c0:min(k,c0+block-1);
    z = x(:,cols) - mean(x(:,cols),1);
    num = sum(z.*(W*z),1);
    den = sum(z.^2,1);
    ok = den>0;
    I(cols(ok)) = (n/s0)*num(ok)./den(ok);
end
end
