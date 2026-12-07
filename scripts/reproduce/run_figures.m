function T = run_figures(names)
%RUN_FIGURES Draw the figure panels from the source data in data/final.
%   run_figures() runs the 13 figure scripts (scripts/results/make_fig_1..6,
%   make_sfig_1..7); each writes its panels to figures/rebuilt/<figure>.
%   run_figures(["fig_3","sfig_6"]) runs those only.
%
%   Figs. 2b, S2b and S4e also need files of the Zenodo record: run
%   fetch_data first. Without them, the script skips that panel with a
%   warning and draws the others. Fig. S7c is always skipped: its features
%   are made only by the pipeline (export_sfig_7.m) and are not shipped. A
%   figure that fails is reported and the others still run.
%
%   T = run_figures(...) returns a table: figure, status ("drawn", "drawn,
%   panels skipped" or "failed"), seconds, message (the panels skipped, or the
%   error).
arguments
    names (1,:) string = ["fig_" + (1:6), "sfig_" + (1:7)]
end
setup_sfc();
T = table('Size',[0 4],'VariableTypes',["string","string","double","string"], ...
    'VariableNames',["figure","status","seconds","message"]);
cleanup = onCleanup(@() rmappdata_if(groot, 'sfcSkipped'));
for n = names
    setappdata(groot, 'sfcSkipped', strings(0, 1));   % sfc.has_files notes each panel skipped here
    t = tic;
    try
        run_one("make_" + n);
        skipped = getappdata(groot, 'sfcSkipped');
        if isempty(skipped)
            T(end+1,:) = {n, "drawn", toc(t), ""}; %#ok<AGROW>
        else
            T(end+1,:) = {n, "drawn, panels skipped", toc(t), join(skipped, "; ")}; %#ok<AGROW>
        end
    catch err
        T(end+1,:) = {n, "failed", toc(t), string(err.message)}; %#ok<AGROW>
    end
    fprintf('%s: %s (%.0f s) %s\n', n, T.status(end), T.seconds(end), T.message(end));
    close all
end
end

function run_one(script)
% each figure script runs in a workspace of its own
close all
run(script)
end

function rmappdata_if(h, name)
if isappdata(h, name)
    rmappdata(h, name)
end
end
