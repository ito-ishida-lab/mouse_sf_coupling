%% Figure 4 covariate controls (pipeline rule phenotype_covariates)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It builds three covariates, runs the
% myelination controls and the driver checks, and writes the artifacts. It reads
% E1's verified vectors and writes only new file names.
%
% Tests, for panels a (T1w/T2w) and b
% (oligodendrocyte density): does the negative association survive control for
% cortical system, distance, or functional gradient, and is it driven by
% particular cortical regions.
%
% Cortical grouping has ONE source throughout: the Harris 2019 modules stored as
% `module` in cortex_index.mat. The covariate control (within-module centring)
% uses every module, including `lateral`, which holds only TEa in the imaged
% field (user decision, 2026-11-10: "we do not have to remove, so we do not
% remove"). TEa's own indicator fits it exactly, so it adds one area and one
% covariate and leaves df unchanged; it enters only through the ranks of the
% other areas. Until 2026-11-10 modules under three areas were excluded, which
% dropped TEa and made n one smaller. The driver checks (drop one module and
% refit) take the
% modules of at least three areas, so `lateral` is not removed on its own; the
% leave-one-region-out analysis removes every single area. For the visual,
% somatosensory and retrosplenial areas: under Harris the
% somatosensory areas sit in `somatomotor` together with MOp and MOs, and the
% retrosplenial areas sit in `medial` together with VISa, VISam and VISpm. The
% report states that mapping rather than implying the named families were
% dropped exactly.
%
% Every row records the association on its own subset with no covariate
% (rho_subset_raw) alongside the controlled one (rho_partial), because the
% module control and the driver checks each drop areas. Comparing a partial
% against the full-coverage association would confound the covariate's effect
% with the change in which areas contribute.
%
% Writes:
%   data/final/coupling_phenotype_covariate_controls.csv
%   data/interim/coupling_phenotype_covariates.mat

P = sfc.paths();
minControlModuleSize = 1;   % every module is controlled for, TEa's included
minDriverModuleSize = 3;    % modules removed in turn by the driver checks

started = tic;
E1 = load(P.phenotype_reproduction,'in');
in = E1.in;
idx = load(P.cortex_index,'ipind','cpind','ipbar','cpbar');
grad = load(P.gradients_rs,'gvectfc');

coupling = in.coupling.bilateral;
nArea = 26;
targetLabels = double([idx.ipbar(:); idx.cpbar(:)]);

%% Covariate 1: mean connection distance per area
% Coupling is a target-profile statistic, so each target pixel's distance
% summary is the mean over its column of the source-by-target distance matrix.
% Areas are then formed by the same reduction that produced the coupling vector.
EUD = 0.1 * sfc.get_euclidean_distance(double(idx.ipind), ...
    double([idx.ipind; idx.cpind]), [114 114]);          % mm
assert(size(EUD,2) == numel(targetLabels),'distance matrix does not match the target support');
perTarget = mean(EUD,1)';
distanceArea = sfc.area_mean(perTarget,targetLabels,nArea);
clear EUD

%% Covariate 2: FC gradient, on the same target support
gvectfc = grad.gvectfc;
assert(size(gvectfc,1) == numel(targetLabels), ...
    'gvectfc has %d rows, expected %d',size(gvectfc,1),numel(targetLabels));
grad1Area = sfc.area_mean(gvectfc(:,1),targetLabels,nArea);
grad2Area = sfc.area_mean(gvectfc(:,2),targetLabels,nArea);

%% Covariate 3: Harris modules
md = sfc.module_dummies(in.module,minControlModuleSize);
drv = sfc.module_dummies(in.module,minDriverModuleSize);
assert(all(md.keep) && isempty(md.dropped_modules), ...
    'the module control must keep every area');

covariates.distance_mm = distanceArea.mean;
covariates.gradient1 = grad1Area.mean;
covariates.gradient2 = grad2Area.mean;
covariates.module = in.module;
covariates.module_keep = md.keep;
covariates.retained_modules = md.retained_modules;
covariates.dropped_modules = md.dropped_modules;
covariates.driver_modules = drv.retained_modules;
covariates.module_sizes_in_field = groupcounts(in.module);

assert(numel(covariates.distance_mm) == nArea && numel(covariates.gradient2) == nArea, ...
    'covariates must be defined on the 26-area index');
assert(all(isfinite(covariates.distance_mm)),'connection distance has gaps');
assert(all(isfinite(covariates.gradient2)),'gradient 2 has gaps');

fprintf('Connection distance %.2f-%.2f mm | gradient2 %.2f-%.2f | modules controlled %s | removed in turn %s\n', ...
    min(covariates.distance_mm),max(covariates.distance_mm), ...
    min(covariates.gradient2),max(covariates.gradient2), ...
    strjoin(covariates.retained_modules,','),strjoin(covariates.driver_modules,','));

%% Driver groups: one per Harris module of at least three areas
% These are not a second definition of cortical grouping: the same Harris
% modules, minus those too small to remove as a group.
%
% `lateral` is excluded by the at-least-three rule, leaving TEa in no driver
% group. That is deliberate and harmless: a single area is already covered by
% E2's leave-one-region-out, which drops every area in turn.
%
% Two modules are smaller here than in the Harris definition because the imaged
% field does not reach every member: `medial` holds 5 of 6 (RSPv absent) and
% `aud` holds 3 of 4 (AUDv absent).
clear groups
for g = drv.retained_modules'
    groups.("module_" + g) = sort(in.areaName(in.module == g))';
end
groupNames = string(fieldnames(groups))';

grouped = strings(1,0);
for g = groupNames
    grouped = [grouped, groups.(g)]; %#ok<AGROW>
end
assert(numel(grouped) == numel(unique(grouped)),'driver groups overlap');
assert(isempty(setxor(grouped,in.areaName(drv.keep))), ...
    'driver groups do not cover exactly the areas of the modules of at least three areas');
untestedAreas = sort(in.areaName(~drv.keep))';
fprintf('Driver groups: %s | untested areas: %s\n', ...
    strjoin(groupNames,','),strjoin(untestedAreas,','));

%% Controls, for the two myelination panels
panelIdx = [1 2];
rows = {};
for k = panelIdx
    p = in.panels(k);
    y = p.value;
    reference = sfc.partial_assoc(coupling,y,zeros(nArea,0));

    rows{end+1} = row(p,'none',reference,reference,""); %#ok<SAGROW>

    d = sfc.partial_assoc(coupling,y,covariates.distance_mm);
    rows{end+1} = row(p,'distance',d,reference,"mean connection distance, mm"); %#ok<SAGROW>

    g2 = sfc.partial_assoc(coupling,y,covariates.gradient2);
    rows{end+1} = row(p,'gradient2',g2,reference, ...
        "shares FC data with coupling; not independent evidence"); %#ok<SAGROW>

    % Every module keeps at least one area with data, so the indicator block
    % with an intercept is full rank and df = n - covariates - 2 holds.
    keep = md.keep;
    assert(isempty(setdiff(md.retained_modules,in.module(keep & isfinite(y)))), ...
        'panel %s: a module has no area with data',p.panel);
    m = sfc.partial_assoc(coupling(keep),y(keep),md.dummies, ...
        'indicator',true(1,size(md.dummies,2)));
    rows{end+1} = row(p,'module',m,reference, ...
        "within-module; every module, lateral = TEa alone"); %#ok<SAGROW>

    Zj = [covariates.distance_mm(keep), covariates.gradient2(keep), md.dummies];
    indj = [false, false, true(1,size(md.dummies,2))];
    j = sfc.partial_assoc(coupling(keep),y(keep),Zj,'indicator',indj);
    rows{end+1} = row(p,'all_three',j,reference,"distance + gradient2 + module"); %#ok<SAGROW>

    for g = groupNames
        drop = ismember(in.areaName,groups.(g));
        sub = sfc.partial_assoc(coupling(~drop),y(~drop),zeros(sum(~drop),0));
        rows{end+1} = row(p,"drop_"+g,sub,reference, ...
            "dropped: " + strjoin(groups.(g),",")); %#ok<SAGROW>
    end
end
controls = vertcat(rows{:});
disp(controls(:,{'panel','control','n','df','rho_subset_raw','rho_partial','rho_reference'}))

csvPath = P.phenotype_covariates_csv;
writetable(controls,csvPath);
fprintf('Wrote %s\n',csvPath);

%% Provenance and artifact
provenance.e1_artifact = P.phenotype_reproduction;
provenance.e1_sha256 = sfc.coupling_validation('hash',provenance.e1_artifact);
provenance.gradient_sha256 = sfc.coupling_validation('hash',P.gradients_rs);
provenance.producer = "scripts/process/cal_coupling_phenotype_covariates.m";
provenance.producer_sha256 = sfc.coupling_validation('hash','scripts/process/cal_coupling_phenotype_covariates.m');
provenance.min_control_module_size = minControlModuleSize;
provenance.min_driver_module_size = minDriverModuleSize;
provenance.matlab_version = string(version);
provenance.written = string(datetime('now','Format','yyyy-MM-dd''T''HH:mm'));

matPath = P.phenotype_covariates;
save(matPath,'covariates','controls','groups','untestedAreas','provenance','-v7.3')
fprintf('Wrote %s\nDone in %.1f s\n',matPath,toc(started));

%% ------------------------------------------------------------------------
function t = row(p,control,out,reference,note)
t = table(string(p.panel),string(p.phenotype),string(control), ...
    out.n,out.df,out.n_covariates, ...
    out.rho_raw,out.rho,reference.rho,out.rho - out.rho_raw, ...
    string(note),string(out.reason), ...
    'VariableNames',{'panel','phenotype','control','n','df','n_covariates', ...
    'rho_subset_raw','rho_partial','rho_reference','effect_of_covariate', ...
    'note','reason'});
end
