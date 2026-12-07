function out = coupling_phenotype_published(rawfld,datfld)
%COUPLING_PHENOTYPE_PUBLISHED Reproduce the Figure 4 panel computations as published.
%   OUT = SFC.COUPLING_PHENOTYPE_PUBLISHED(RAWFLD,DATFLD) is a line-by-line transcription
%   of the panel computations in scripts/results/make_fig_4.m with all plotting
%   and saving removed. It deliberately preserves every quirk of that script,
%   because its job is to say what the published numbers are, not what they
%   ought to be:
%
%     * panels b and c index the cell-density sheet positionally
%     * panels d and e scan only rows 1:41 of a 119-row sheet
%     * panel f scans rows 1:61
%     * panel g removes hardcoded area indices [21 22 26]
%     * areaName{25} is mutated to 'PTLp' before panel b, so panels b to g see
%       a different area list than panel a does
%
%   make_fig_4.m itself is never run: it calls sfc.savepdf, which would
%   overwrite the published panels under outputs/figures/panels.
%
%   OUT is a struct array, one entry per panel, with fields panel, phenotype,
%   value (26 x 1, NaN where absent), n, r, p, adjusted_r2, and the published
%   r/p/adjusted_r2 recorded in that script's comments. A transcription that
%   does not reproduce the published values is wrong and must not be used as a
%   reference; SFC.FIG4_LEGACY_CHECK applies that gate.
%
%   See also SFC.FIG4_LEGACY_CHECK, SFC.COUPLING_PHENOTYPE_INPUTS.
arguments
    rawfld (1,:) char
    datfld (1,:) char
end

idx = load(fullfile(datfld,'cortex_index.mat'),'areaName','areaID');
dist = load(fullfile(datfld,'sc_fc_dist_rs.mat'),'target_dist_area');

areaName = idx.areaName;          % panel a sees the unmutated list
areaID = idx.areaID;
sf_coupling = 1 - dist.target_dist_area';

% --- panel a: T1w/T2w -----------------------------------------------------
T = load(fullfile(rawfld,'T1T2DataTables.mat'),'T1T2Table');
T1T2Table = T.T1T2Table;
t1t2 = nan(1,26);
for kk = 1:40
    id = areaID(find(strcmpi(areaName,T1T2Table.acronym(kk)))); %#ok<FNDSB>
    if isempty(id), continue, end
    t1t2(strcmpi(areaName,T1T2Table.acronym(kk))) = T1T2Table.T1T2(kk);
end
t1t2(25) = T1T2Table.T1T2(1);     % PTLp -> VISrl
out(1) = panel('a','t1t2',t1t2(:),sf_coupling,-0.5316,0.0100,0.2115);

% --- the mutation the published script performs before panel b ------------
areaName{25} = 'PTLp';

% --- panels b and c: cell density, indexed positionally -------------------
cdtb = readtable(fullfile(rawfld,'cell_density_ero_2018_sorted.xlsx'));
keep = ~isnan(cdtb.Neurons);
oligo = nan(26,1); oligo(keep) = cdtb.Oligodendrocytes(keep);
ei = nan(26,1);    ei(keep) = cdtb.Excitatory(keep)./cdtb.Inhibitory(keep);
out(2) = panel('b','oligodendrocyte_density',oligo,sf_coupling,-0.6285,0.0022,0.2135);
out(3) = panel('c','ei_neuron_ratio',ei,sf_coupling,-0.6567,0.0012,0.2911);

% --- panels d and e: synaptic markers, rows 1:41 only ---------------------
tb = readtable(fullfile(rawfld,'synaptic_density_data.xlsx'));
psd95 = nan(1,26);
sap102 = nan(1,26);
for kk = 1:41
    acronym = tb.Subregion{kk}(2:end-1);
    id = areaID(find(strcmpi(areaName,acronym))); %#ok<FNDSB>
    if isempty(id), continue, end
    psd95(strcmpi(areaName,acronym)) = tb.Intensity_AU_(kk);
    sap102(strcmpi(areaName,acronym)) = tb.Density_punctaNumberPer100Um2__1(kk);
end
psd95(25) = tb.Intensity_AU_(27);                         % PTLp -> VISrl
sap102(25) = tb.Density_punctaNumberPer100Um2__1(27);
out(4) = panel('d','psd95_intensity',psd95(:),sf_coupling,-0.5735,0.0224,0.1527);
out(5) = panel('e','sap102_density',sap102(:),sf_coupling,-0.5118,0.0450,0.1843);

% --- panel f: hierarchy score, rows 1:61 ----------------------------------
tbH = readtable(fullfile(rawfld,'hierarchy_summary_NoCreConf.xlsx'), ...
    'Sheet','hierarchy_all_regions');
cc = nan(1,26);
for kk = 1:61
    id = areaID(find(strcmpi(areaName,tbH.areas{kk}))); %#ok<FNDSB>
    if isempty(id), continue, end
    cc(strcmpi(areaName,tbH.areas{kk})) = tbH.CCIterated(kk);
end
out(6) = panel('f','hierarchy_cc_iterated',cc(:),sf_coupling,0.1643,0.4411,0.0153);

% --- panel g: gene PC1, with the hardcoded [21 22 26] removal -------------
P = load(fullfile(rawfld,'PCAResults_bayesian_brainExpressed_scaledSigmoid_benCombo.mat'), ...
    'score','structInfo');
xid = [];
found = false(26,1);
for kk = 1:26
    id = find(strcmpi(P.structInfo.acronym,areaName(kk)));
    if isempty(id), continue, end
    found(kk) = true;
    xid = [xid; id]; %#ok<AGROW>
end
gene_coupling = sf_coupling;
gene_coupling([21 22 26]) = [];
pc1 = P.score(xid,1);
% Placed back onto the 26-area frame for the values table. The published code
% never forms this vector; it correlates the 23-long pair directly.
pc1_full = nan(26,1);
dropped = false(26,1); dropped([21 22 26]) = true;
pc1_full(~dropped) = pc1;
out(7) = panel('g','gene_pc1',pc1_full,sf_coupling,0.4872,0.0196,0.2054);
out(7).n = numel(gene_coupling);
[out(7).r,out(7).p] = corr(pc1,gene_coupling,'type','Spearman');
out(7).adjusted_r2 = sfc.rsquared(pc1,gene_coupling);
out(7).hardcoded_removal = find(dropped)';
out(7).lookup_absent = find(~found)';
end

function s = panel(letter,phenotype,value,coupling,r_pub,p_pub,r2_pub)
take = ~isnan(value);
s.panel = letter;
s.phenotype = phenotype;
s.value = value;
s.n = sum(take);
[s.r,s.p] = corr(coupling(take),value(take),'type','Spearman');
s.adjusted_r2 = sfc.rsquared(coupling(take),value(take));
s.published_r = r_pub;
s.published_p = p_pub;
s.published_adjusted_r2 = r2_pub;
s.hardcoded_removal = [];
s.lookup_absent = [];
end
