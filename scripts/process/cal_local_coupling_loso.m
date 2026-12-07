%% Local coupling LOSO: predict each held-out animal's FC from SC
% Pipeline rule local_coupling_loso; paths from sfc.paths
% (configs/paths.json). It does one thing: for each of the 14 mice,
% fit FC = a + b*log10(SC) on the other 13 animals' mean FC and score the
% prediction against the held-out animal. Both scans of an animal are held out
% together. It also keeps the coupling map of the 13 training animals of each
% fold (reference; Fig. 3e). Writes local_coupling_loso.mat and nothing else.
%
% Saved layout (all indexing is at most two levels deep):
%   stats     14-row table, one row per fold, in held-out animal order
%   source    struct of 2712 x 14 matrices; column k belongs to stats row k
%   target    struct of 5420 x 14 matrices; column k belongs to stats row k
%   grid      struct with sc (101 x 1) and prediction (101 x 14)
%   training  14 x 14 logical; row k is true for the animals fitted in fold k
%   reference struct with source (2712 x 14) and target (5420 x 14) structs of
%             rho and n: the S-F coupling map of the 13 training animals of
%             fold k, Spearman r of log10 SC and their mean FC (FC averaged
%             first, not the 13 single-animal maps averaged), on the same pairs
%             as the held-out map (SC, training and held-out FC all finite), as
%             the split halves share one set of pairs. Fig. 3e compares
%             target.rho with it (since 2026-11-18; before, with the all-14
%             group map)
%   provenance  input hashes, script hash, MATLAB version, timestamp

P = sfc.paths();
started = tic;
fprintf('Loading inputs\n');
in = sfc.coupling_inputs(P);
nSubject = numel(in.subject_ids);

training = false(nSubject);
folds = cell(nSubject,1);
refs = cell(nSubject,1);
for held = 1:nSubject
    training(held,:) = true; training(held,held) = false;
    assert(~training(held,held) && nnz(training(held,:))==nSubject-1,'fold %d is not leave-one-out',held);
    trainFC = mean(in.subjectFC(:,:,training(held,:)),3,'omitnan');
    folds{held} = sfc.coupling_evaluate(in,trainFC,in.subjectFC(:,:,held));
    % the 13-mouse map on the held-out map's pairs (trainFC is NaN where the
    % held-out FC is), so both maps of a fold rank the same connections
    refFC = trainFC; refFC(~isfinite(in.subjectFC(:,:,held))) = NaN;
    refs{held} = sfc.coupling_validation('profiles',in.x,refFC);
    assert(isequal(refs{held}.target.n,folds{held}.target.n) && isequal(refs{held}.source.n,folds{held}.source.n), ...
        'fold %d: the reference and held-out maps use different pairs',held);
    fprintf('Fold %02d/%d %s: signed R2 %+.5f on %d edges, elapsed %.1f min\n', ...
        held,nSubject,in.subject_ids(held),folds{held}.signed_r2, ...
        folds{held}.n_scored,toc(started)/60);
end
e = [folds{:}];
clear folds trainFC

stats = table((1:nSubject)',in.subject_ids(:),sum(training,2), ...
    [e.n_pairs]',[e.intercept]',[e.slope]',[e.qr_max_error]', ...
    [e.n_scored]',[e.signed_r2]',[e.rmse]',[e.pearson]', ...
    [e.constant_r2]',[e.train_map_r2]',[e.merged_sc_pairs]', ...
    [e.source_identity_max_error]',[e.target_identity_max_error]', ...
    'VariableNames',{'fold','held_out','n_train_subjects','n_pairs','intercept', ...
    'slope','qr_max_error','n_scored','signed_r2','rmse','pearson', ...
    'constant_r2','train_map_r2','merged_sc_pairs', ...
    'source_identity_max_error','target_identity_max_error'});

source = stack_profiles(e,'source',in.source_index,in.source_area);
target = stack_profiles(e,'target',in.target_index,in.target_area);
grid = struct('sc',in.grid_sc,'prediction',[e.grid_prediction]);
r = [refs{:}]; rs = [r.source]; rt = [r.target];
reference = struct('source',struct('pixel_index',in.source_index,'area',in.source_area,'rho',[rs.rho],'n',[rs.n]), ...
    'target',struct('pixel_index',in.target_index,'area',in.target_area,'rho',[rt.rho],'n',[rt.n]));
clear refs r rs rt
provenance = struct('script','scripts/process/cal_local_coupling_loso.m', ...
    'script_sha256',sfc.coupling_validation('hash','scripts/process/cal_local_coupling_loso.m'), ...
    'helper_sha256',sfc.coupling_validation('hash','src/+sfc/coupling_evaluate.m'), ...
    'inputs',in.hashes,'matlab',version, ...
    'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'aggregation','equal subject weighting after averaging the two scans per animal', ...
    'score_note','signed_r2 is held out; constant_r2 and train_map_r2 are the two reference predictors on the same edges', ...
    'reference_note','reference: coupling map of the 13 training animals'' mean FC on the held-out map''s pairs, per fold (since 2026-11-18)');

save(P.local_coupling_loso, ...
    'stats','source','target','grid','training','reference','provenance','-v7.3');
disp(stats(:,{'held_out','slope','n_scored','signed_r2','rmse','train_map_r2'}))
fprintf('Saved local_coupling_loso.mat in %.1f min\n',toc(started)/60);

%% Local functions

function out = stack_profiles(e,direction,index,area)
% One matrix per statistic, profiles down the rows and fits across the columns.
out.pixel_index = index;
out.area = area;
p = [e.(direction)];
for f = ["rho","pearson","adjusted_r2","slope","n","prediction_distance"]
    out.(f) = [p.(f)];
end
end
