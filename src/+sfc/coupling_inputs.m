function in = coupling_inputs(datfld,metadata)
%COUPLING_INPUTS Load and check the inputs shared by the local coupling scripts.
%   IN = SFC.COUPLING_INPUTS(DATFLD,METADATA) reads the SC matrix, the 28-scan
%   FC stack, the cortex index and the scan metadata table, checks them, and
%   returns everything the local coupling analyses need:
%
%     in.x             log10 SC, nSource x nTarget
%     in.subjectFC     per-subject mean FC, nSource x nTarget x 14
%     in.groupFC       scan-weighted mean over all 28 scans (legacy aggregation)
%     in.subject_ids   14 x 1 string
%     in.meta          28-row scan table
%     in.source_index  flat-map index of each source profile (nSource x 1)
%     in.source_area   area label of each source profile
%     in.target_index  flat-map index of each target profile (nTarget x 1)
%     in.target_area   area label of each target profile
%     in.map_size      size of the flat cortical map
%     in.sorted_sc     unique log10 SC values, ascending
%     in.grid_sc       101 quantile points of the SC support
%     in.hashes        table of input paths and SHA-256 checksums
%     in.group_fc_max_difference     scan mean vs the saved group fcMat
%     in.aggregation_max_difference  scan- vs subject-weighted group mean
%     in.aggregation_mask_difference number of pixels whose missingness differs
%
%   Inputs are checksummed before use and are never modified. Subject identity
%   comes from METADATA, never from the shape of the FC stack.
%
%   IN = SFC.COUPLING_INPUTS(P) takes the paths of the pipeline (P =
%   sfc.paths(): P.scmat, P.fcmat, P.cortex_index, P.scan_table). The
%   pipeline's fcmat.mat holds no group mean fcMat; group_fc_max_difference is
%   then NaN (the tie is checked only when fcMat exists).
%
%   See also SFC.COUPLING_EVALUATE, SFC.COUPLING_VALIDATION.
arguments
    datfld
    metadata (1,:) char = ''
end
hash = @(p) sfc.coupling_validation('hash',p);
if isstruct(datfld)
    paths = {datfld.scmat,datfld.fcmat,datfld.cortex_index,datfld.scan_table};
    metadata = paths{4};
else
    paths = {fullfile(datfld,'scmat.mat'),fullfile(datfld,'fcmat.mat'), ...
        fullfile(datfld,'cortex_index.mat'),metadata};
end
in.hashes = table(string(paths(:)),strings(numel(paths),1), ...
    'VariableNames',{'path','sha256'});
for k = 1:numel(paths)
    assert(isfile(paths{k}),'Missing input %s',paths{k});
    in.hashes.sha256(k) = hash(paths{k});
end

meta = readtable(metadata,'TextType','string');
assert(isequal(meta.scan_index(:),(1:height(meta))'),'scan_index must be 1..N in order');
subject_ids = unique(meta.subject_id,'stable');
assert(numel(unique(meta.source_path))==height(meta),'Scan source paths are not unique');

idx = load(paths{3});
sc = load(paths{1},'scMat'); scMat = double(sc.scMat); clear sc
nSource = numel(idx.ipind); nTarget = numel(idx.ipind)+numel(idx.cpind);
assert(isequal(size(scMat),[nSource nTarget]),'SC does not match the cortex index');
assert(numel(unique([idx.ipind;idx.cpind]))==nTarget,'Target indices are not unique');
assert(isreal(scMat) && all(isfinite(scMat)&scMat>0,'all'),'SC must be positive and finite');

w = whos('-file',paths{2});
hasGroup = ismember('fcMat',{w.name});
if hasGroup
    loaded = load(paths{2},'fcMat_df','fcMat');
else
    loaded = load(paths{2},'fcMat_df');
end
assert(isequal(size(loaded.fcMat_df),[nSource nTarget height(meta)]),'FC stack has the wrong shape');
assert(isreal(loaded.fcMat_df) && ~any(isinf(loaded.fcMat_df),'all'),'FC must be real and finite or NaN');
finite = loaded.fcMat_df(isfinite(loaded.fcMat_df));
assert(all(abs(finite)<=1+1e-10),'FC values fall outside the correlation range'); clear finite

in.x = log10(scMat); clear scMat
in.groupFC = mean(loaded.fcMat_df,3,'omitnan');
% The saved legacy distance and R2 vectors were built from nanmean(fcMat_df,3).
% Reproducing that matrix exactly ties this FC stack to those saved outputs.
if hasGroup
    in.group_fc_max_difference = max(abs(in.groupFC-loaded.fcMat),[],'all','omitnan');
    assert(isequaln(isnan(in.groupFC),isnan(loaded.fcMat)) && ...
        in.group_fc_max_difference<=1e-12,'Scan-mean FC differs from the saved group fcMat');
else
    in.group_fc_max_difference = NaN;
end

in.subjectFC = nan([size(in.x) numel(subject_ids)]);
for k = 1:numel(subject_ids)
    scans = find(meta.subject_id==subject_ids(k));
    assert(numel(scans)==2 && numel(unique(meta.trial_id(scans)))==2, ...
        'Subject %s does not have exactly two distinct scans',subject_ids(k));
    in.subjectFC(:,:,k) = mean(loaded.fcMat_df(:,:,scans),3,'omitnan');
end
clear loaded

% Equal subject weighting is what the held-out analyses use; record how far it
% sits from the scan weighting the legacy group average used.
subjectMean = mean(in.subjectFC,3,'omitnan');
in.aggregation_max_difference = max(abs(in.groupFC-subjectMean),[],'all','omitnan');
in.aggregation_mask_difference = nnz(isfinite(in.groupFC)~=isfinite(subjectMean));

in.subject_ids = subject_ids;
in.meta = meta;
in.source_index = idx.ipind(:);
in.source_area = idx.ipbar(:);
in.target_index = [idx.ipind(:);idx.cpind(:)];
in.target_area = [idx.ipbar(:);idx.cpbar(:)];
in.map_size = size(idx.areaMap);
in.sorted_sc = unique(in.x(:));
in.grid_sc = in.sorted_sc(round(linspace(1,numel(in.sorted_sc),101)));
end
