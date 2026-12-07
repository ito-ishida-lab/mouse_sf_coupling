function out = ridge_block_cv(X,y,blocks,lambdas)
%RIDGE_BLOCK_CV Ridge regression with leave-one-block-out cross-validation.
%   OUT = SFC.RIDGE_BLOCK_CV(X,Y,BLOCKS) predicts Y (n x 1) from X (n x p),
%   holding out one block (for example one cortical area) at a time, for every
%   ridge penalty in LAMBDAS (default logspace(-2,4,50)). Each fold fits
%   ridge(zscore(y_train), X_train, lambda, 0), as SFC.RIDGE_CELL_TYPE does.
%   Pixels whose block is 0 or NaN are dropped.
%
%   OUT has, per lambda:
%     published  adjusted R2 of a line fitted to the held-out predictions
%                (SFC.RSQUARED(y,prediction)), the metric SFC.RIDGE_CELL_TYPE
%                reports. It is scale-free: a squared correlation, not an
%                out-of-sample R2.
%     spearman   Spearman r of y and the held-out predictions
%     heldout    1 - SSE/SST on y's own scale, each fold's z-unit prediction
%                converted back with that fold's training mean and SD
%   and lambdas, the kept rows (valid), the z-unit held-out predictions
%   (prediction_z, n_valid x n_lambda) and those on y's scale
%   (prediction, n_valid x n_lambda).
%
%   See also SFC.RIDGE_CELL_TYPE.
arguments
    X double
    y (:,1) double
    blocks (:,1) double
    lambdas (1,:) double = logspace(-2,4,50)
end
assert(size(X,1)==numel(y) && numel(blocks)==numel(y),'ridge_block_cv:sizeMismatch','X, y and blocks disagree in rows');
valid = blocks>0 & ~isnan(blocks);
X = X(valid,:); y = y(valid); blocks = blocks(valid);
assert(all(isfinite(X),'all') && all(isfinite(y)),'ridge_block_cv:nonFinite','X and y must be finite on valid rows');

regions = unique(blocks);
nL = numel(lambdas);
predZ = zeros(numel(y),nL);
pred = zeros(numel(y),nL);
for i = 1:numel(regions)
    test = blocks==regions(i);
    train = ~test;
    mu = mean(y(train)); sd = std(y(train));
    B = ridge((y(train)-mu)/sd,X(train,:),lambdas,0);
    fold = B(1,:) + X(test,:)*B(2:end,:);
    predZ(test,:) = fold;
    pred(test,:) = mu + sd*fold;
end

out.lambdas = lambdas;
out.valid = valid;
out.prediction_z = predZ;
out.prediction = pred;
out.published = zeros(1,nL);
out.spearman = zeros(1,nL);
out.heldout = zeros(1,nL);
sst = sum((y-mean(y)).^2);
for j = 1:nL
    out.published(j) = sfc.rsquared(y,predZ(:,j));
    out.spearman(j) = corr(y,predZ(:,j),'Type','Spearman');
    out.heldout(j) = 1 - sum((y-pred(:,j)).^2)/sst;
end
end
