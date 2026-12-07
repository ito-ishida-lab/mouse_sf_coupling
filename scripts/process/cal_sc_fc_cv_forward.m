%% Forward cross-validation of the SC-to-FC model, raw and corrected signals
% Pipeline rule cv_forward; paths from sfc.paths (configs/paths.json). It does
% one thing: score how well
% FC = a + b*log10(SC), fitted on some mice, predicts the FC of others, for the
% raw (fcMat_db) and the corrected (fcMat_df) calcium signal. This replaces the
% reversed cvR2 of cal_sc_fc_fitting.m behind Figure 2d.
% Writes sc_fc_cv_forward.mat, sc_fc_cv_forward.csv and
% sc_fc_cv_forward_7fold.csv and nothing else.
%
% Each mouse's FC map is z-scored over its finite connections (mean 0, SD 1)
% before fitting and scoring, so the score measures how well SC predicts the
% pattern of FC rather than each mouse's overall FC level; the score is the
% signed 1 - SSE/SST (user decision, 2026-11-08). Without the normalization,
% mice whose raw FC is near-uniformly high (M18, M19, M27) scored -7.5, -23.8
% and -2.5 from the level difference alone.
% Before 2026-11-08 the published score was |1 - SSE/SST| without
% normalization, on a raw stack built from a stale db.
%
% Since 2026-11-19 it also scores the version "fill" (user): each mouse's FC
% the mean of its two scans with missing FC set to 0, no z-score. Figure 2d
% shows its split-half scores (export_fig_2.m); the z-scored results are kept
% for an additional analysis outside the paper.
%
%
% It is an independent implementation of the scoring in sfc.coupling_evaluate:
%   per-mouse FC   mean of the mouse's two scans (omitnan), scan-table order,
%                  then z-scored over its finite connections
%   fit            ordinary least squares on finite pairs of the training mean
%   score          1 - SSE/SST (signed), on edges finite in the observed,
%                  predicted and training maps
% Before the normalization it was tied to the verified results of
% cal_local_coupling_loso.m and cal_local_coupling_splits.m (difference 0 on
% 2026-10-02); the pipeline step no longer reads them.
%   loso        14 folds: train on 13 mice, test on the held-out mouse
%   7-fold      7 folds of two test mice, the assignment of cal_sc_fc_fitting.m
%               (seed 20260820); the test map is the pair's mean FC
%   split-half  the 20 saved 7/7 partitions (configs/split_half_partitions.csv,
%               from cal_local_coupling_splits.m), each half predicting the other, on
%               edges common to both halves (40 fits)
%
% Saved layout:
%   loso        14-row table: held-out mouse, R2 for raw and corrected
%   kfold7      7-row table: the two test mice, R2 for raw and corrected
%   splits      40-row table: partition, direction, R2 for raw and corrected
%   loso_fill, kfold7_fill, splits_fill   the same for the version fill
%   oracle      paired t-test p values (z-scored version)
%   provenance  input hashes, script hash, MATLAB version, timestamp

P = sfc.paths();
hash = @(p) sfc.coupling_validation('hash',p);
started = tic;

paths = struct('sc',P.scmat,'fc',P.fcmat,'subjects',P.scan_table,'splits',P.split_partitions);
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
for f = string(fieldnames(paths))'
    assert(isfile(paths.(f)),'Missing input %s',paths.(f));
    hashes = [hashes;{string(paths.(f)),string(hash(paths.(f)))}]; %#ok<AGROW>
end

S = load(paths.sc,'scMat'); x = log10(double(S.scMat)); clear S
meta = readtable(paths.subjects,'TextType','string');
ids = unique(meta.subject_id,'stable');
nMouse = numel(ids);
partitions = readtable(paths.splits);
assert(isequal(string(partitions.Properties.VariableNames(2:end)),ids(:)'),'Partition columns differ from the scan table mice');
membership = logical(partitions{:,2:end});
nSplit = size(membership,1);

% 7-fold: two test mice per fold, the fold assignment of cal_sc_fc_fitting.m
% (seed 20260820), so each fold holds out the same pair as the original
% analysis. The test map is the two mice's mean FC.
rngState = rng;
rng(20260820,'twister');
cvp7 = cvpartition(nMouse,'KFold',7);
rng(rngState);
fold7 = false(7,nMouse);
for j = 1:7, fold7(j,:) = test(cvp7,j)'; end
assert(all(sum(fold7,2)==2) && all(sum(fold7,1)==1),'The 7 folds do not hold out each mouse once, two per fold');

signals = ["df","db"];          % corrected, raw
label = dictionary("df","corrected","db","raw");
lose = struct(); halves = struct(); seven = struct();
loseF = struct(); halvesF = struct(); sevenF = struct();   % version fill (since 2026-11-19)
for sig = signals
    L = load(paths.fc,"fcMat_"+sig); stack = double(L.("fcMat_"+sig)); clear L
    assert(size(stack,3)==height(meta),'FC stack does not match the scan table');
    mouseFC = nan([size(x) nMouse]); mouseFill = nan([size(x) nMouse]);
    for k = 1:nMouse
        scans = find(meta.subject_id==ids(k));       % rows of the scan table, as sfc.coupling_inputs
        assert(numel(scans)==2,'Mouse %s does not have two scans',ids(k));
        m = mean(stack(:,:,scans),3,'omitnan');
        v = m(isfinite(m));
        mouseFC(:,:,k) = (m - mean(v))/std(v);       % z-score over the mouse's finite connections
        m(isnan(m)) = 0;                             % fill: missing FC set to 0, no z-score
        mouseFill(:,:,k) = m;
    end
    clear stack

    [lose.(sig),halves.(sig),seven.(sig)] = score_schemes(x,mouseFC,membership,fold7);
    clear mouseFC
    [loseF.(sig),halvesF.(sig),sevenF.(sig)] = score_schemes(x,mouseFill,membership,fold7);
    clear mouseFill

    r2 = lose.(sig); r27 = seven.(sig); r2s = halves.(sig);
    fprintf('%s z-scored: LOSO %.2f +/- %.2f (median %.2f, min %.2f) | 7-fold %.2f +/- %.2f | split-half %.2f +/- %.2f | elapsed %.1f min\n', ...
        label(sig),mean(r2),std(r2),median(r2),min(r2),mean(r27),std(r27),mean(r2s),std(r2s),toc(started)/60);
    r2 = loseF.(sig); r27 = sevenF.(sig); r2s = halvesF.(sig);
    fprintf('%s fill: LOSO %.2f +/- %.2f (median %.2f, min %.2f) | 7-fold %.2f +/- %.2f | split-half %.2f +/- %.2f\n', ...
        label(sig),mean(r2),std(r2),median(r2),min(r2),mean(r27),std(r27),mean(r2s),std(r2s));
end

loso = table(ids(:),lose.db,lose.df,'VariableNames',{'held_out','r2_raw','r2_corrected'});
splits = table(repmat((1:nSplit)',2,1),[repmat("A",nSplit,1);repmat("B",nSplit,1)], ...
    halves.db,halves.df,'VariableNames',{'partition','fitted_half','r2_raw','r2_corrected'});
testMice = strings(7,1);
for j = 1:7, testMice(j) = join(ids(fold7(j,:)),"+"); end
kfold7 = table((1:7)',testMice,seven.db,seven.df,'VariableNames',{'fold','test_mice','r2_raw','r2_corrected'});
loso_fill = table(ids(:),loseF.db,loseF.df,'VariableNames',{'held_out','r2_raw','r2_corrected'});
splits_fill = table(repmat((1:nSplit)',2,1),[repmat("A",nSplit,1);repmat("B",nSplit,1)], ...
    halvesF.db,halvesF.df,'VariableNames',{'partition','fitted_half','r2_raw','r2_corrected'});
kfold7_fill = table((1:7)',testMice,sevenF.db,sevenF.df,'VariableNames',{'fold','test_mice','r2_raw','r2_corrected'});
[~,p7] = ttest(kfold7.r2_raw,kfold7.r2_corrected);
oracle.paired_p_7fold = p7;
fprintf('7-fold, raw vs corrected, paired t-test across folds: p %.3g\n',p7);
keep = loso.held_out~="M19";
[~,pAll] = ttest(loso.r2_raw,loso.r2_corrected);
[~,pNo19] = ttest(loso.r2_raw(keep),loso.r2_corrected(keep));
oracle.paired_p = [pAll pNo19];
fprintf('Raw vs corrected, paired t-test across mice: p %.3g (all 14), %.3g (without M19)\n',pAll,pNo19);

provenance = struct('script','scripts/process/cal_sc_fc_cv_forward.m', ...
    'script_sha256',hash('scripts/process/cal_sc_fc_cv_forward.m'), ...
    'inputs',hashes,'matlab',version,'created',string(datetime('now','TimeZone','Asia/Tokyo')), ...
    'score_note','signed held-out R2 (1 - SSE/SST); each mouse''s FC z-scored over its finite connections; FC predicted from log10(SC); no Fisher transform');
save(P.cv_forward,'loso','kfold7','splits','loso_fill','kfold7_fill','splits_fill','oracle','provenance');
writetable(loso,P.cv_forward_csv);
writetable(kfold7,P.cv_forward_7fold_csv);
disp(loso)
disp(kfold7)
fprintf('Saved sc_fc_cv_forward in %.1f min\n',toc(started)/60);

%% Local functions

function [r2,r2s,r27] = score_schemes(x,mouseFC,membership,fold7)
% LOSO (14), split-half (2 x 20) and 7-fold (7) signed R2 of one version of the per-mouse FC
nMouse = size(mouseFC,3); nSplit = size(membership,1);
r2 = nan(nMouse,1);
for k = 1:nMouse
    train = mean(mouseFC(:,:,setdiff(1:nMouse,k)),3,'omitnan');
    r2(k) = heldout_r2(x,train,mouseFC(:,:,k));
end
r2s = nan(2*nSplit,1);
for k = 1:nSplit
    meanA = mean(mouseFC(:,:,membership(k,:)),3,'omitnan');
    meanB = mean(mouseFC(:,:,~membership(k,:)),3,'omitnan');
    % Each half is fitted on all its finite edges and scored on the edges
    % common to both halves, as cal_local_coupling_splits does.
    common = isfinite(x) & isfinite(meanA) & isfinite(meanB);
    testA = meanA; testA(~common) = NaN;
    testB = meanB; testB(~common) = NaN;
    r2s(k) = heldout_r2(x,meanA,testB);          % A predicts B
    r2s(k+nSplit) = heldout_r2(x,meanB,testA);   % B predicts A
end
r27 = nan(7,1);
for j = 1:7
    train = mean(mouseFC(:,:,~fold7(j,:)),3,'omitnan');
    r27(j) = heldout_r2(x,train,mean(mouseFC(:,:,fold7(j,:)),3,'omitnan'));
end
end

function r2 = heldout_r2(x,train,test)
% Fit test-independent FC = a + b*x on the training map, predict, and score the
% held-out map with a signed R2 on edges finite in all three maps.
fit = isfinite(x) & isfinite(train);
X = [ones(nnz(fit),1), x(fit)];
coef = X \ train(fit);
prediction = coef(1) + coef(2)*x;
ok = isfinite(test) & isfinite(prediction) & isfinite(train);
y = test(ok);
r2 = 1 - sum((y-prediction(ok)).^2)/sum((y-mean(y)).^2);
end
