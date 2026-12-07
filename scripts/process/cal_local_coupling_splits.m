%% Local coupling splits: fit on one half of the animals, observe the other
% Pipeline rule local_coupling_splits; paths from sfc.paths
% (configs/paths.json). It does one thing: draw 20 seeded balanced
% 7/7 animal partitions, fit FC = a + b*log10(SC) on each half in turn, and
% compare the two independently observed local maps. Both scans of an animal
% stay together and no animal is ever in both halves. Writes
% local_coupling_splits.mat and nothing else.
%
% Saved layout (all indexing is at most two levels deep):
%   stats       40-row table, one row per fit. Rows 1:20 are fitted on half A
%               and scored on half B; rows 21:40 are the reverse.
%   comparison  20-row table, one row per partition, comparing the two halves
%   source      struct of 2712 x 40 matrices; column k belongs to stats row k,
%               plus pixel_difference as 2712 x 20, one column per partition
%   target      struct of 5420 x 40 matrices, plus 5420 x 20 pixel_difference
%   grid        struct with sc (101 x 1) and prediction (101 x 40)
%   membership  20 x 14 logical; true marks the animals in half A
%   provenance  input hashes, script hash, seed, MATLAB version, timestamp

P = sfc.paths();
seed = 20260907;
nSplit = 20;
started = tic;
fprintf('Loading inputs\n');
in = sfc.coupling_inputs(P);
nSubject = numel(in.subject_ids);

membership = sfc.coupling_validation('partitions',nSubject,nSplit,seed);
assert(all(sum(membership,2)==nSubject/2),'Partitions are not balanced');
assert(size(unique(membership,'rows'),1)==nSplit,'Partitions are not unique');

aFits = cell(nSplit,1); bFits = cell(nSplit,1);
commonEdges = zeros(nSplit,1);
for k = 1:nSplit
    inA = membership(k,:); inB = ~inA;
    meanA = mean(in.subjectFC(:,:,inA),3,'omitnan');
    meanB = mean(in.subjectFC(:,:,inB),3,'omitnan');
    % Both directions are compared on identical observed edges.
    common = isfinite(in.x)&isfinite(meanA)&isfinite(meanB);
    commonEdges(k) = nnz(common);
    testA = meanA; testA(~common) = NaN;
    testB = meanB; testB(~common) = NaN;
    aFits{k} = sfc.coupling_evaluate(in,meanA,testB);
    bFits{k} = sfc.coupling_evaluate(in,meanB,testA);
    fprintf('Split %02d/%d: A->B R2 %+.5f, B->A R2 %+.5f, elapsed %.1f min\n', ...
        k,nSplit,aFits{k}.signed_r2,bFits{k}.signed_r2,toc(started)/60);
end
e = [[aFits{:}],[bFits{:}]];
clear aFits bFits meanA meanB testA testB common

fittedAnimals = strings(2*nSplit,1);
for k = 1:2*nSplit
    if k<=nSplit, mask = membership(k,:); else, mask = ~membership(k-nSplit,:); end
    fittedAnimals(k) = join(in.subject_ids(mask),"+");
end
stats = table((1:2*nSplit)',repmat((1:nSplit)',2,1), ...
    [repmat("A",nSplit,1);repmat("B",nSplit,1)], ...
    [repmat("B",nSplit,1);repmat("A",nSplit,1)],fittedAnimals, ...
    [e.n_pairs]',[e.intercept]',[e.slope]',[e.qr_max_error]', ...
    [e.n_scored]',[e.signed_r2]',[e.rmse]',[e.pearson]', ...
    [e.constant_r2]',[e.train_map_r2]',[e.merged_sc_pairs]', ...
    [e.source_identity_max_error]',[e.target_identity_max_error]', ...
    'VariableNames',{'fit','split','fitted_half','tested_half','fitted_animals', ...
    'n_pairs','intercept','slope','qr_max_error','n_scored','signed_r2','rmse', ...
    'pearson','constant_r2','train_map_r2','merged_sc_pairs', ...
    'source_identity_max_error','target_identity_max_error'});

source = stack_profiles(e,'source',in.source_index,in.source_area,nSplit);
target = stack_profiles(e,'target',in.target_index,in.target_area,nSplit);

comparison = table((1:nSplit)',commonEdges, ...
    map_agreement(source,nSplit),map_error(source), ...
    map_agreement(target,nSplit),map_error(target), ...
    area_agreement(source,nSplit),area_agreement(target,nSplit), ...
    'VariableNames',{'split','common_edges','source_map_rho','source_map_mae', ...
    'target_map_rho','target_map_mae','source_area_rho','target_area_rho'});

grid = struct('sc',in.grid_sc,'prediction',[e.grid_prediction]);
provenance = struct('script','scripts/process/cal_local_coupling_splits.m', ...
    'script_sha256',sfc.coupling_validation('hash','scripts/process/cal_local_coupling_splits.m'), ...
    'helper_sha256',sfc.coupling_validation('hash','src/+sfc/coupling_evaluate.m'), ...
    'inputs',in.hashes,'seed',seed,'n_splits',nSplit,'matlab',version, ...
    'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'aggregation','equal subject weighting after averaging the two scans per animal', ...
    'design_note','overlapping resamples of the same 14 animals, not independent replications');

save(P.local_coupling_splits, ...
    'stats','comparison','source','target','grid','membership','provenance','-v7.3');
disp(comparison)
fprintf('Saved local_coupling_splits.mat in %.1f min\n',toc(started)/60);

%% Local functions

function out = stack_profiles(e,direction,index,area,nSplit)
% One matrix per statistic, profiles down the rows and fits across the columns,
% plus the per-pixel difference between the two independently observed halves.
out.pixel_index = index;
out.area = area;
p = [e.(direction)];
for f = ["rho","pearson","adjusted_r2","slope","n","prediction_distance"]
    out.(f) = [p.(f)];
end
out.pixel_difference = out.rho(:,nSplit+1:end)-out.rho(:,1:nSplit);
end

function v = map_agreement(store,nSplit)
v = nan(nSplit,1);
for k = 1:nSplit
    v(k) = corr(store.rho(:,nSplit+k),store.rho(:,k),'Type','Spearman','Rows','complete');
end
end

function v = map_error(store)
v = mean(abs(store.pixel_difference),1,'omitnan')';
end

function v = area_agreement(store,nSplit)
% Area summaries are derived from the stored per-pixel area labels, so nothing
% extra has to be saved for them.
v = nan(nSplit,1);
for k = 1:nSplit
    a = area_means(store.rho(:,k),store.area);
    b = area_means(store.rho(:,nSplit+k),store.area);
    ok = isfinite(a)&isfinite(b);
    v(k) = corr(a(ok),b(ok),'Type','Spearman');
end
end

function m = area_means(values,area)
labels = unique(area(isfinite(area)));
m = nan(numel(labels),1);
for j = 1:numel(labels)
    m(j) = mean(values(area==labels(j)),'omitnan');
end
end
