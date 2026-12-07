%% Table S4: partial correlations between the myelination measures and S-F coupling (pipeline rule table_s4)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08).
% It writes one file, data/final/table_s4_partial_correlations.csv, from the
% saved covariate controls, unrounded, and prints the table rounded as in the
% supplement.
%
%
% One row per control, in the supplement's order. r is the partial Spearman r
% of S-F coupling with T1w/T2w (panel a) or oligodendrocyte density (panel b);
% n is the areas used; delta_r is r minus the uncontrolled r on all areas.
% Since 2026-11-24 the table has seven rows: the cortical-system
% control (module indicators in the partial regression) and the all-three
% control that contains it were removed from the supplement, so they
% are not written here. cal_coupling_phenotype_covariates.m still computes
% both.
% Since 2026-11-12 the file has a provenance sidecar <file>.json
% (sfc.write_manifest).

P = sfc.paths();
outPath = P.table_s4;
controls = readtable(P.phenotype_covariates_csv,'TextType','string');
C = load(P.phenotype_covariates,'provenance');
assert(string(C.provenance.e1_sha256)==string(sfc.coupling_validation('hash',P.phenotype_reproduction)), ...
    'The covariate controls were built from an older coupling_phenotype_reproduction.mat');

key = ["none";"distance";"gradient2"; ...
    "drop_module_visual";"drop_module_somatomotor";"drop_module_medial";"drop_module_aud"];
control = ["None";"Connection distance";"FC Gradient 2"; ...
    "w/o visual module";"w/o somatomotor module";"w/o medial module";"w/o auditory module"];
r = nan(numel(key),2); n = nan(numel(key),2); dr = nan(numel(key),2);
note = strings(numel(key),1);
for p = 1:2
    sub = controls(controls.panel==char('a'+p-1),:);
    for k = 1:numel(key)
        row = sub(sub.control==key(k),:);
        assert(height(row)==1,'Expected one %s row for panel %s',key(k),char('a'+p-1));
        r(k,p) = row.rho_partial;
        n(k,p) = row.n;
        dr(k,p) = row.rho_partial - row.rho_reference;
        if p==1, note(k) = row.note; else, assert(note(k)==row.note,'Panels a and b differ in %s',key(k)); end
    end
end

tableS4 = table(control,key,r(:,1),n(:,1),r(:,2),n(:,2),dr(:,1),dr(:,2),note, ...
    'VariableNames',{'control','control_key','t1t2_r','t1t2_n','oligodendrocyte_r','oligodendrocyte_n', ...
    't1t2_delta_r','oligodendrocyte_delta_r','note'});
writetable(tableS4,outPath);
made = @(paths,scripts) table(string(paths(:)),string(scripts(:)),'VariableNames',{'path','made_by'});
sfc.write_manifest(outPath,'producer','scripts/process/export_table_s4.m', ...
    'inputs',made({P.phenotype_covariates_csv;P.phenotype_covariates;P.phenotype_reproduction}, ...
        ["scripts/process/cal_coupling_phenotype_covariates.m";"scripts/process/cal_coupling_phenotype_covariates.m";"scripts/process/cal_coupling_phenotype_inputs.m"]), ...
    'is',"Table S4: partial Spearman correlations of S-F coupling with T1w/T2w (Fig. 4a) and oligodendrocyte density (Fig. 4b) under each control, unrounded", ...
    'legend',struct('control',"control, as labelled in the supplement",'control_key',"its key in the covariate-control table", ...
    't1t2_r',"partial Spearman r with T1w/T2w",'t1t2_n',"areas used",'oligodendrocyte_r',"partial Spearman r with oligodendrocyte density", ...
    'oligodendrocyte_n',"areas used",'t1t2_delta_r',"t1t2_r minus the uncontrolled r on all areas", ...
    'oligodendrocyte_delta_r',"oligodendrocyte_r minus the uncontrolled r on all areas",'note',"note of the covariate-control table"));

fprintf('Table S4\nControl | T1w/T2w r (n) | Oligo. r (n) | delta r T1w/T2w | delta r Oligo.\n');
for k = 1:height(tableS4)
    t = tableS4(k,:);
    if k==1
        fprintf('%s | %.2f (%d) | %.2f (%d) | - | -\n',t.control,t.t1t2_r,t.t1t2_n,t.oligodendrocyte_r,t.oligodendrocyte_n);
    else
        % Rounding first, then adding 0, prints a change that rounds to zero as
        % +0.00, as the supplement does, rather than -0.00.
        fprintf('%s | %.2f (%d) | %.2f (%d) | %+.2f | %+.2f\n',t.control,t.t1t2_r,t.t1t2_n, ...
            t.oligodendrocyte_r,t.oligodendrocyte_n,round(t.t1t2_delta_r,2)+0,round(t.oligodendrocyte_delta_r,2)+0);
    end
end
fprintf('Wrote %s\n',outPath);
