function in = coupling_phenotype_inputs(rawfld,datfld)
%COUPLING_PHENOTYPE_INPUTS Rebuild every Figure 4 phenotype vector by name, with provenance.
%   IN = SFC.COUPLING_PHENOTYPE_INPUTS(RAWFLD,DATFLD) checksums the sources, re-establishes
%   the cortex_index structure, rebuilds both coupling summaries, and resolves
%   all seven phenotypes by acronym over the *whole* of each source table.
%
%   This is the independent arm of the phenotype input check. It differs from
%   SFC.COUPLING_PHENOTYPE_PUBLISHED in exactly the ways that matter: it matches by name
%   rather than by row position, it scans every row of every source rather than
%   a hardcoded prefix, it derives which areas are absent rather than hardcoding
%   their indices, and it never mutates the area list mid-run. Where the two
%   agree, the published number is confirmed. Where they disagree, the
%   disagreement is the finding.
%
%   Returns
%     in.hashes        table of input paths and SHA-256 checksums
%     in.areaName      26 x 1 string, in.module 26 x 1 string
%     in.coupling      struct: bilateral, ipsilateral, contralateral (26 x 1)
%     in.reproduction  max abs difference of each against the saved vector
%     in.left_right    Spearman and Pearson agreement of the two hemispheres
%     in.panels        struct array, one per panel, with value, status,
%                      source_row, n, r, p, adjusted_r2 and rows scanned
%
%   See also SFC.AREA_LOOKUP, SFC.AREA_MEAN, SFC.MODULE_LABELS.
arguments
    rawfld (1,:) char
    datfld (1,:) char
end

hash = @(p) sfc.coupling_validation('hash',p);
paths = { ...
    fullfile(datfld,'cortex_index.mat'), ...
    fullfile(datfld,'sc_fc_dist_rs.mat'), ...
    fullfile(rawfld,'T1T2DataTables.mat'), ...
    fullfile(rawfld,'cell_density_ero_2018_sorted.xlsx'), ...
    fullfile(rawfld,'synaptic_density_data.xlsx'), ...
    fullfile(rawfld,'hierarchy_summary_NoCreConf.xlsx'), ...
    fullfile(rawfld,'PCAResults_bayesian_brainExpressed_scaledSigmoid_benCombo.mat')};
in.hashes = table(string(paths(:)),strings(numel(paths),1), ...
    'VariableNames',{'path','sha256'});
for k = 1:numel(paths)
    assert(isfile(paths{k}),'coupling_phenotype_inputs:missingInput','Missing input %s',paths{k});
    in.hashes.sha256(k) = hash(paths{k});
end

% --- cortex index, re-established from scratch ----------------------------
idx = load(paths{1});
nArea = 26;
in.areaName = string(idx.areaName(:));
assert(numel(in.areaName) == nArea,'coupling_phenotype_inputs:areaCount', ...
    'Expected %d areas, found %d',nArea,numel(in.areaName));
assert(numel(unique(lower(in.areaName))) == nArea,'coupling_phenotype_inputs:areaNotUnique', ...
    'Area acronyms are not unique');
ipind = double(idx.ipind(:)); cpind = double(idx.cpind(:));
ipbar = double(idx.ipbar(:)); cpbar = double(idx.cpbar(:));
assert(numel(unique([ipind;cpind])) == numel(ipind)+numel(cpind), ...
    'coupling_phenotype_inputs:pixelNotUnique','Ipsilateral and contralateral pixels overlap');
assert(numel(ipbar) == numel(ipind) && numel(cpbar) == numel(cpind), ...
    'coupling_phenotype_inputs:barLength','Area labels do not match the pixel index lengths');
assert(all(ipbar >= 1 & ipbar <= nArea) && all(cpbar >= 1 & cpbar <= nArea), ...
    'coupling_phenotype_inputs:barRange','Area labels fall outside 1..%d',nArea);
assert(all(ismember([ipind;cpind],1:numel(idx.areaMap))), ...
    'coupling_phenotype_inputs:pixelRange','Pixel indices fall outside the area map');
in.module = sfc.module_labels(idx.module,in.areaName);
[u,~,g] = unique(in.module);
in.module_sizes = table(u,accumarray(g,1),'VariableNames',{'module','n'});
in.index_summary = table(numel(ipind),numel(cpind),nArea, ...
    'VariableNames',{'n_ipsilateral','n_contralateral','n_area'});

% --- coupling summaries ---------------------------------------------------
dist = load(paths{2},'target_dist','target_dist_area','target_dist_area_ips');
td = double(dist.target_dist(:));
assert(numel(td) == numel(ipind)+numel(cpind),'coupling_phenotype_inputs:distLength', ...
    'target_dist has %d entries, expected %d',numel(td),numel(ipind)+numel(cpind));
bilateral = sfc.area_mean(td,[ipbar;cpbar],nArea);
ipsi = sfc.area_mean(td(1:numel(ipind)),ipbar,nArea);
contra = sfc.area_mean(td(numel(ipind)+1:end),cpbar,nArea);

in.coupling.bilateral = 1 - bilateral.mean;
in.coupling.ipsilateral = 1 - ipsi.mean;
in.coupling.contralateral = 1 - contra.mean;
in.coupling.n_pixels_bilateral = bilateral.n;

in.reproduction = table( ...
    max(abs(bilateral.mean - double(dist.target_dist_area(:)))), ...
    max(abs(ipsi.mean - double(dist.target_dist_area_ips(:)))), ...
    'VariableNames',{'bilateral_max_difference','ipsilateral_max_difference'});

in.left_right = table( ...
    corr(in.coupling.ipsilateral,in.coupling.contralateral,'type','Spearman'), ...
    corr(in.coupling.ipsilateral,in.coupling.contralateral,'type','Pearson'), ...
    'VariableNames',{'spearman','pearson'});

% --- phenotypes, resolved by name over the whole of each source -----------
coupling = in.coupling.bilateral;
ptlp = struct('target','VISrl','source','PTLp');   % the published substitution

T = load(paths{3},'T1T2Table');
in.panels(1) = build('a','t1t2', ...
    sfc.area_lookup(T.T1T2Table.acronym,T.T1T2Table.T1T2,in.areaName,ptlp), ...
    coupling,height(T.T1T2Table),40);

% Sanitized readtable names throughout, matching what the published script
% indexes, so the two arms differ only in how rows are selected.
cdtb = readtable(paths{4});
roi = string(cdtb.ROI);
in.panels(2) = build('b','oligodendrocyte_density', ...
    sfc.area_lookup(roi,cdtb.Oligodendrocytes,in.areaName), ...
    coupling,height(cdtb),height(cdtb));
in.panels(3) = build('c','ei_neuron_ratio', ...
    sfc.area_lookup(roi,cdtb.Excitatory./cdtb.Inhibitory,in.areaName), ...
    coupling,height(cdtb),height(cdtb));
% Oracle 2: the positional indexing panels b and c rely on is only valid if the
% sheet's row order is the area order. Counted, not assumed.
in.positional_alignment_mismatches = sum(strtrim(lower(roi)) ~= strtrim(lower(in.areaName)));

tb = readtable(paths{5});
sub = erase(string(tb.Subregion),"'");
% PSD95 intensity is the first marker block; SAP102 density is the second.
in.panels(4) = build('d','psd95_intensity', ...
    sfc.area_lookup(sub,tb.Intensity_AU_,in.areaName,ptlp), ...
    coupling,height(tb),41);
in.panels(5) = build('e','sap102_density', ...
    sfc.area_lookup(sub,tb.Density_punctaNumberPer100Um2__1,in.areaName,ptlp), ...
    coupling,height(tb),41);

tbH = readtable(paths{6},'Sheet','hierarchy_all_regions');
in.panels(6) = build('f','hierarchy_cc_iterated', ...
    sfc.area_lookup(string(tbH.areas),tbH.CCIterated,in.areaName), ...
    coupling,height(tbH),61);

P = load(paths{7},'score','structInfo');
in.panels(7) = build('g','gene_pc1', ...
    sfc.area_lookup(P.structInfo.acronym,P.score(:,1),in.areaName,ptlp), ...
    coupling,height(P.structInfo),26);
end

function s = build(letter,phenotype,look,coupling,rowsTotal,rowsScannedByLegacy)
take = isfinite(look.value) & isfinite(coupling);
s.panel = letter;
s.phenotype = phenotype;
s.value = look.value;
s.status = look.status;
s.source_row = look.source_row;
s.n = sum(take);
s.included = find(take)';
s.excluded = find(~take)';
s.source_rows_total = rowsTotal;
s.source_rows_scanned_by_legacy = rowsScannedByLegacy;
if s.n >= 3
    [s.r,s.p] = corr(coupling(take),look.value(take),'type','Spearman');
    s.adjusted_r2 = sfc.rsquared(coupling(take),look.value(take));
else
    s.r = NaN; s.p = NaN; s.adjusted_r2 = NaN;
end
end
