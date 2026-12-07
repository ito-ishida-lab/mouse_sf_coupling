%% Table S1: source data of Fig. 4a-g, Fig. 6f, Fig. S5a and Fig. S5b (pipeline rule table_s1)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It writes one workbook,
% data/final/table_s1_source_data.xlsx, from saved results, and leaves the old
% table (coupling_phenotype_values_by_area.csv) untouched.
%
%
% Sheets:
%   README                what each sheet and column holds
%   values_by_area        the old table's columns, then the two Fig. 6f columns
%   coverage_FigS5a       per dataset and area: available, use PTLp, missing data
%   loro_FigS5b           per dataset: r, LORO min/max, most influential area,
%                         bootstrap s.e. and 95% interval
%   loro_by_area_FigS5b   r with each area left out
%
% Fig. 6f uses the 21-area support (VISrl takes the PTLp value), as the
% manuscript and make_fig_6 do, and is the last row of the coverage and LORO
% sheets. Only the per-area LORO r is recomputed (sfc.loro, as
% cal_coupling_phenotype_omission does); the pipeline saves its summary only.
% Since 2026-11-12 the workbook has a provenance sidecar <file>.json
% (sfc.write_manifest); its legend repeats the README sheet.

P = sfc.paths();
hash = @(p) sfc.coupling_validation('hash',p);
outPath = P.table_s1;
nArea = 26;

paths = struct( ...
    'values',P.phenotype_values, ...
    'coverage',P.phenotype_coverage, ...
    'omission',P.phenotype_omission, ...
    'reproduction',P.phenotype_reproduction, ...
    'cross_csv',P.cross_species, ...
    'cross_mat',P.cross_species_mat);
before = structfun(@(p) string(hash(p)),paths,'UniformOutput',false);

%% Fig. 4a-g: the old table, unchanged
values = readtable(paths.values,'TextType','string');
assert(height(values)==nArea && isequal(values.area_index,(1:nArea)'),'Old table is not one row per area');
E1 = load(paths.reproduction,'in');
in = E1.in;
panels = table(string({in.panels.panel})',string({in.panels.phenotype})', ...
    'VariableNames',{'panel','dataset'});
assert(isequal(panels.dataset',string(values.Properties.VariableNames(6:12))), ...
    'Panel order differs from the old table columns');

%% Fig. 6f: mouse S-F R2 and TransBrain-translated human S-F R2
X = load(paths.cross_mat,'human','area','influence','provenance');
% The saved analysis must have been built from the inputs as they are now.
for k = 1:height(X.provenance.inputs)
    p = X.provenance.inputs.path(k);
    assert(string(hash(p))==X.provenance.inputs.sha256(k),'%s changed since cross_species_robustness was built',p);
end
values.mouse_sf_r2 = X.area.sf_r2(:);
values.human_sf_r2_transbrain = X.human.ptlp21(:);
cross = readtable(paths.cross_csv,'TextType','string');
cross = cross(cross.support=="ptlp21" & cross.statistic=="sf_r2",:);
take6 = isfinite(values.human_sf_r2_transbrain);
assert(nnz(take6)==cross.n,'Fig. 6f support differs from the saved analysis');

%% Fig. S5a: coverage
coverage = readtable(paths.coverage,'TextType','string');
label = dictionary("matched","available","substituted","use PTLp", ...
    "missing_value","missing data","absent","missing data");
acronym = values.acronym';
status = strings(height(panels)+1,nArea);
for k = 1:height(panels)
    for a = 1:nArea
        hit = coverage.panel==panels.panel(k) & coverage.area_index==a;
        assert(nnz(hit)==1,'panel %s area %d appears %d times',panels.panel(k),a,nnz(hit));
        status(k,a) = label(coverage.status(hit));
    end
end
tb = readtable(P.human2mouse_sfc_r2,'TextType','string');
byName = ismember(lower(acronym),lower(tb{:,1}));
status(end,:) = "missing data";
status(end,byName) = "available";
status(end,acronym=="VISrl") = "use PTLp";
assert(isequal(status(end,:)~="missing data",take6'),'Fig. 6f coverage differs from its values');
dataset = [panels.dataset; "human_sf_r2_transbrain"];
panel = [panels.panel; "6f"];
n = sum(status~="missing data",2);
coverageSheet = [table(panel,dataset,n), array2table(status,'VariableNames',cellstr(acronym))];

%% Fig. S5b: LORO and bootstrap
omission = readtable(paths.omission,'TextType','string');
omission = omission(omission.statistic=="spearman_r",:);
assert(isequal(omission.panel,panels.panel),'Omission rows are not in panel order');
spearmanFun = @(a,b) corr(a,b,'Type','Spearman');
coupling = in.coupling.bilateral(:);
byArea = nan(nArea,height(panels)+1);
for k = 1:height(panels)
    L = sfc.loro(coupling,in.panels(k).value(:),spearmanFun,'transform',"fisher");
    assert(abs(L.theta-omission.theta(k))<1e-12 && abs(min(L.theta_omitted)-omission.loro_min(k))<1e-12 && ...
        abs(max(L.theta_omitted)-omission.loro_max(k))<1e-12 && L.most_influential==omission.most_influential_area(k), ...
        'Panel %s: LORO differs from the saved omission table',panels.panel(k));
    byArea(L.retained,k) = L.theta_omitted;
end
L6 = X.influence.ptlp21_sf_r2.loro;
byArea(take6,end) = L6.theta_omitted;
B6 = X.influence.ptlp21_sf_r2.bootstrap;

loroSheet = table(panel,dataset,n, ...
    [omission.theta; cross.r], ...
    [omission.loro_min; cross.loro_min], ...
    [omission.loro_max; cross.loro_max], ...
    [omission.most_influential_acronym; cross.most_influential], ...
    [omission.theta+omission.most_influential_effect; cross.r_without_most_influential], ...
    [omission.bootstrap_se; cross.bootstrap_se], ...
    [omission.bootstrap_interval_lo; cross.bootstrap_lo], ...
    [omission.bootstrap_interval_hi; cross.bootstrap_hi], ...
    'VariableNames',{'panel','dataset','n','spearman_r','loro_min','loro_max', ...
    'most_influential_area','r_without_most_influential', ...
    'bootstrap_se','bootstrap_ci95_lo','bootstrap_ci95_hi'});
assert(isequal(loroSheet.n,[omission.n; cross.n]),'Coverage n differs from the LORO n');
assert(abs(B6.se-cross.bootstrap_se)<1e-12,'Fig. 6f bootstrap differs from the saved table');
byAreaSheet = [values(:,{'area_index','acronym'}), ...
    array2table(byArea,'VariableNames',cellstr(panel+"_"+dataset))];

%% README
readme = { ...
    'sheet','column','description'; ...
    'values_by_area','','One row per cortical area. Source data of Fig. 4a-g (columns area_index to gene_pc1, identical to the previous Table S1) and Fig. 6f (the last two columns). Blank: no value for that area.'; ...
    'values_by_area','area_index','Area order used in all figures (1-26).'; ...
    'values_by_area','acronym','Allen CCFv3 acronym.'; ...
    'values_by_area','harris_module','Cortical module of Harris et al. (2019).'; ...
    'values_by_area','sf_coupling_bilateral','S-F coupling (rank-based) averaged over the area''s pixels in both hemispheres; x-axis of Fig. 4a-g.'; ...
    'values_by_area','sf_coupling_ipsilateral','The same, ipsilateral pixels only; not plotted.'; ...
    'values_by_area','t1t2','T1w/T2w ratio, Fulcher et al. (2019); Fig. 4a.'; ...
    'values_by_area','oligodendrocyte_density','Oligodendrocyte density, Ero et al. (2018); Fig. 4b.'; ...
    'values_by_area','ei_neuron_ratio','Excitatory / inhibitory neuron density ratio, Ero et al. (2018); Fig. 4c.'; ...
    'values_by_area','psd95_intensity','PSD95 intensity, Zhu et al. (2018); Fig. 4d.'; ...
    'values_by_area','sap102_density','SAP102 density, Zhu et al. (2018); Fig. 4e.'; ...
    'values_by_area','hierarchy_cc_iterated','Anatomical hierarchy score, Harris et al. (2019); Fig. 4f.'; ...
    'values_by_area','gene_pc1','First principal component of 1,055 brain-enriched genes, Fulcher et al. (2019); Fig. 4g.'; ...
    'values_by_area','mouse_sf_r2','Mouse S-F R2 (adjusted R2 of FC on log10 SC, per target pixel) averaged over the area''s pixels in both hemispheres; x-axis of Fig. 6f.'; ...
    'values_by_area','human_sf_r2_transbrain','Human S-F R2 (Collins et al., 2024) translated to the mouse cortex with TransBrain (Huang et al., 2026); VISrl takes the PTLp value; y-axis of Fig. 6f.'; ...
    'coverage_FigS5a','','One row per dataset (Fig. 4a-g, then Fig. 6f), one column per area, as drawn in Fig. S5a: available, use PTLp (the PTLp value of the older parcellation assigned to VISrl), or missing data. n: areas used in the correlation.'; ...
    'loro_FigS5b','','One row per dataset. spearman_r: Spearman r over all n areas. loro_min, loro_max: range of r over leave-one-region-out (LORO) refits (Fig. S5b, blue). most_influential_area: the area whose omission changes r most; r_without_most_influential: r without it. bootstrap_se and bootstrap_ci95_lo/hi: standard error and 95% percentile interval of r over 10,000 area bootstrap resamples (Fig. S5b, orange; box drawn at r +/- s.e.).'; ...
    'loro_by_area_FigS5b','','r with each area left out, one column per dataset. Blank: the area is not in that dataset''s n.'};

%% Write
if isfile(outPath), delete(outPath), end
writecell(readme,outPath,'Sheet','README');
writetable(values,outPath,'Sheet','values_by_area');
writetable(coverageSheet,outPath,'Sheet','coverage_FigS5a');
writetable(loroSheet,outPath,'Sheet','loro_FigS5b');
writetable(byAreaSheet,outPath,'Sheet','loro_by_area_FigS5b');

after = structfun(@(p) string(hash(p)),paths,'UniformOutput',false);
assert(isequal(before,after),'An input changed while the table was written');

%% provenance sidecar
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});
readmeLegend = struct();
for k = 2:size(readme,1)
    name = readme{k,2}; if isempty(name), name = readme{k,1}; end
    readmeLegend.(name) = string(readme{k,3});
end
sfc.write_manifest(outPath,'producer','scripts/process/export_table_s1.m', ...
    'inputs',made({P.phenotype_values;P.phenotype_coverage;P.phenotype_omission;P.phenotype_reproduction; ...
        P.cross_species;P.cross_species_mat;P.human2mouse_sfc_r2}, ...
        ["scripts/process/cal_coupling_phenotype_inputs.m";"scripts/process/cal_coupling_phenotype_inputs.m"; ...
        "scripts/process/cal_coupling_phenotype_omission.m";"scripts/process/cal_coupling_phenotype_inputs.m"; ...
        "scripts/process/cal_cross_species_robustness.m";"scripts/process/cal_cross_species_robustness.m";""]), ...
    'is',"Table S1: source data of Fig. 4a-g, Fig. 6f, Fig. S5a and Fig. S5b (sheets README, values_by_area, coverage_FigS5a, loro_FigS5b, loro_by_area_FigS5b)", ...
    'legend',readmeLegend);
disp(loroSheet)
fprintf('Wrote %s (sha256 %s)\n',outPath,hash(outPath));
