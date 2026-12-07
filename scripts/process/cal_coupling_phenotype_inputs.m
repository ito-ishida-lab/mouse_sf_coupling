%% Figure 4 input integrity: publish the per-area phenotype values
% Pipeline rule phenotype_inputs; paths from sfc.paths (configs/paths.json):
% the raw sources in data/raw, cortex_index.mat and sc_fc_dist_rs.mat in the
% interim folder. It rebuilds every Figure 4 phenotype vector
% by acronym, compares it against a transcription of the published computation,
% and writes the supplementary tables. It reads raw and interim data and writes
% only new file names; nothing existing is modified.
%
% Panel f includes VISrl, which the published figure omitted.
%
% Writes:
%   data/final/coupling_phenotype_values_by_area.csv   26 rows, one per area
%   data/final/coupling_phenotype_region_coverage.csv            long form, area x dataset
%   data/interim/coupling_phenotype_reproduction.mat       vectors, both arms, provenance

P = sfc.paths();
rawfld = P.root.raw;        % read only
datfld = P.root.interim;

started = tic;
fprintf('Rebuilding Figure 4 inputs by name\n');
in = sfc.coupling_phenotype_inputs(rawfld,datfld);
fprintf('Transcribing the published computation\n');
legacy = sfc.coupling_phenotype_published(rawfld,datfld);

%% Compare the two arms, panel by panel
nPanel = numel(in.panels);
comparison = table('Size',[nPanel 9], ...
    'VariableTypes',{'string','string','double','double','double','double','double','double','string'}, ...
    'VariableNames',{'panel','phenotype','n_reconstructed','n_published', ...
    'r_reconstructed','r_published','max_value_difference','p_reconstructed','verdict'});
for k = 1:nPanel
    both = isfinite(in.panels(k).value) & isfinite(legacy(k).value);
    comparison.panel(k) = string(in.panels(k).panel);
    comparison.phenotype(k) = string(in.panels(k).phenotype);
    comparison.n_reconstructed(k) = in.panels(k).n;
    comparison.n_published(k) = legacy(k).n;
    comparison.r_reconstructed(k) = in.panels(k).r;
    comparison.r_published(k) = legacy(k).r;
    comparison.max_value_difference(k) = max([abs(in.panels(k).value(both) - legacy(k).value(both)); 0]);
    comparison.p_reconstructed(k) = in.panels(k).p;
    if in.panels(k).n == legacy(k).n && comparison.max_value_difference(k) < 1e-10
        comparison.verdict(k) = "reproduced";
    else
        comparison.verdict(k) = "differs";
    end
end
disp(comparison)

% Every shared value must agree regardless of which panels differ in coverage:
% a value disagreement would mean a wrong number, not a missing area.
assert(max(comparison.max_value_difference) < 1e-10, ...
    'A phenotype value disagrees between the two arms; this is not a coverage difference');

% Panel f is the one approved coverage difference. Any other is unapproved and
% must stop the run rather than reach the published table.
approved = comparison.panel == "f";
assert(all(comparison.verdict(~approved) == "reproduced"), ...
    'Unapproved panel differs from the published computation: %s', ...
    strjoin(comparison.panel(~approved & comparison.verdict ~= "reproduced"),', '));

%% Values table: one row per cortical area
values = table((1:26)',in.areaName,in.module, ...
    in.coupling.bilateral,in.coupling.ipsilateral, ...
    in.panels(1).value,in.panels(2).value,in.panels(3).value, ...
    in.panels(4).value,in.panels(5).value,in.panels(6).value,in.panels(7).value, ...
    'VariableNames',{'area_index','acronym','harris_module', ...
    'sf_coupling_bilateral','sf_coupling_ipsilateral', ...
    't1t2','oligodendrocyte_density','ei_neuron_ratio', ...
    'psd95_intensity','sap102_density','hierarchy_cc_iterated','gene_pc1'});

valuesPath = P.phenotype_values;
write_csv_blank_for_nan(values,valuesPath);
fprintf('Wrote %s\n',valuesPath);

%% Coverage table: long form, one row per area and dataset
rows = cell(nPanel,1);
for k = 1:nPanel
    p = in.panels(k);
    included = isfinite(p.value) & isfinite(in.coupling.bilateral);
    note = strings(26,1);
    note(p.status == "substituted") = "value taken from PTLp";
    note(p.status == "absent") = "acronym not present in source";
    note(p.status == "missing_value") = "present in source, no value recorded";
    if p.panel == "f"
        note(25) = "restored: published figure omitted this area";
    end
    rows{k} = table((1:26)',in.areaName,in.module, ...
        repmat(string(p.panel),26,1),repmat(string(p.phenotype),26,1), ...
        p.status,p.source_row,p.value,included,note, ...
        'VariableNames',{'area_index','acronym','harris_module','panel', ...
        'dataset','status','source_row','value','included_in_correlation','note'});
end
coverage = vertcat(rows{:});
coveragePath = P.phenotype_coverage;
write_csv_blank_for_nan(coverage,coveragePath);
fprintf('Wrote %s\n',coveragePath);

%% Provenance and the retained artifact
provenance.inputs = in.hashes;
provenance.producer = "scripts/process/cal_coupling_phenotype_inputs.m";
provenance.producer_sha256 = sfc.coupling_validation('hash','scripts/process/cal_coupling_phenotype_inputs.m');
provenance.matlab_version = string(version);
provenance.written = string(datetime('now','Format','yyyy-MM-dd''T''HH:mm'));
provenance.panel_f_decision = "2026-09-08: panel f includes VISrl, which the published figure omitted";

matPath = P.phenotype_reproduction;
save(matPath,'in','legacy','comparison','values','coverage','provenance','-v7.3')
fprintf('Wrote %s\nDone in %.1f s\n',matPath,toc(started));

%% ------------------------------------------------------------------------
function write_csv_blank_for_nan(tbl,path)
% Write a table as CSV with NaN rendered as an empty cell rather than "NaN".
% Empty means "no value for this area in this dataset"; a literal NaN reads as
% data in some tools, and zero would be a legitimate value in these columns.
% Numeric precision is %.12g, which round-trips these values and preserves the
% ranks a Spearman correlation depends on.
fid = fopen(path,'w');
assert(fid > 0,'Cannot open %s for writing',path);
closer = onCleanup(@() fclose(fid));
names = tbl.Properties.VariableNames;
fprintf(fid,'%s\n',strjoin(names,','));
for r = 1:height(tbl)
    cells = cell(1,numel(names));
    for c = 1:numel(names)
        v = tbl.(names{c})(r);
        if isnumeric(v) || islogical(v)
            if isnan(double(v))
                cells{c} = '';
            else
                cells{c} = sprintf('%.12g',double(v));
            end
        else
            cells{c} = char(string(v));
        end
    end
    fprintf(fid,'%s\n',strjoin(cells,','));
end
end
