function e = coupling_evaluate(in,trainFC,testFC)
%COUPLING_EVALUATE Fit FC = a + b*log10(SC) on one FC map and score another.
%   E = SFC.COUPLING_EVALUATE(IN,TRAINFC,TESTFC) fits the global linear model
%   on TRAINFC only, then scores its predictions against TESTFC. IN is the
%   struct returned by SFC.COUPLING_INPUTS. Pass the same map twice for an
%   in-sample fit.
%
%   The returned struct is flat apart from one field per direction:
%
%     e.intercept e.slope e.n_pairs e.qr_max_error   the fit
%     e.merged_sc_pairs e.min_positive_step          affine rank census
%     e.grid_prediction                              prediction on in.grid_sc
%     e.n_scored e.signed_r2 e.rmse e.pearson        held-out score
%     e.constant_r2 e.train_map_r2                   the two reference scores
%     e.source e.target                              local profile statistics
%     e.source_identity_max_error                    rank identity check
%     e.target_identity_max_error
%
%   e.source and e.target each hold rho, pearson, adjusted_r2, slope, n and
%   prediction_distance as column vectors, one entry per profile, computed on
%   the matched finite pairs that were also scored.
%
%   Scoring, the local maps and the rank identity all use exactly the same
%   finite support: pairs where log10 SC, the training map and the test map
%   are all finite. TESTFC never influences the fit.
%
%   See also SFC.COUPLING_INPUTS, SFC.COUPLING_VALIDATION.
v = @sfc.coupling_validation;
assert(isequal(size(in.x),size(trainFC),size(testFC)),'Map sizes differ');

model = v('fit',in.x,trainFC);
% An independent centred QR solution. Centring improves conditioning, and the
% route shares no arithmetic with the centred-sum production formula.
ok = isfinite(in.x)&isfinite(trainFC); xx = in.x(ok); yy = trainFC(ok);
mx = mean(xx); [q,r] = qr([ones(numel(xx),1),xx-mx],0); coef = r\(q'*yy);
expected = [coef(1)-coef(2)*mx;coef(2)];
assert(all(abs(model.beta-expected)<=1e-10*max(1,abs(expected))), ...
    'Production and QR coefficients disagree beyond tolerance');
clear ok xx yy q r
e.intercept = model.beta(1);
e.slope = model.beta(2);
e.n_pairs = model.n;
e.qr_max_error = max(abs(model.beta-expected));

% A nonzero-slope affine map cannot reorder distinct values, but in double
% precision it can merge adjacent ones. Inversions fail; merges are counted so
% the rank identity is reported with its floating-point caveat.
assert(model.beta(2)~=0,'Zero slope: rank prediction is undefined');
transformed = model.beta(1)+model.beta(2)*in.sorted_sc;
assert(all(isfinite(transformed)),'Affine prediction is not finite');
step = sign(model.beta(2))*diff(transformed);
assert(all(step>=0),'Floating-point affine prediction inverted ranks');
e.merged_sc_pairs = nnz(step==0);
e.min_positive_step = min([step(step>0);Inf]);
clear transformed step
e.grid_prediction = v('predict',model,in.grid_sc);

prediction = v('predict',model,in.x);
score = v('score',testFC,prediction,trainFC,model.training_mean);
e.n_scored = score.n;
e.signed_r2 = score.r2;
e.rmse = score.rmse;
e.pearson = score.pearson;
e.constant_r2 = score.constant_r2;
e.train_map_r2 = score.train_map_r2;

testFC(~(isfinite(in.x)&isfinite(testFC)&isfinite(trainFC))) = NaN;
observedProfiles = v('profiles',in.x,testFC);
% Rank the predicted values themselves rather than asserting the theorem.
predictedProfiles = v('profiles',prediction,testFC);
for direction = ["source","target"]
    a = observedProfiles.(direction); b = predictedProfiles.(direction);
    assert(isequal(a.n,b.n),'Prediction and SC profiles used different pairs');
    identity = 1-sign(model.beta(2))*a.rho;
    distance = 1-b.rho;
    assert(isequaln(isnan(distance),isnan(identity)),'Profile distance mask mismatch');
    gap = abs(distance-identity);
    assert(max(gap,[],'omitnan')<=1e-6,'Signed-slope rank identity violated');
    a.prediction_distance = distance;
    e.(direction) = a;
    e.(direction+"_identity_max_error") = max(gap,[],'omitnan');
end
end
