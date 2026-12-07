function ok = has_files(panel, files, hint)
%HAS_FILES True when every file exists; otherwise warn that the panel is skipped.
%   ok = sfc.has_files(panel, files) guards a figure panel that is drawn from
%   files this repository does not hold. When one is missing it warns
%   (sfc:needsInput) and returns false, and the figure script skips that
%   panel and draws the others; run_figures lists the panels skipped.
%   hint says how to get the files (default: "run fetch_data", for the files
%   of the Zenodo record).
%
%   Example (scripts/results/make_sfig_4.m):
%     if sfc.has_files('Fig. S4e', fullfile(src, 'sfig4e_fc.mat'))
%         ... draw the panel ...
%     end
%
%   Written for this repository (2026-12-07): the scripts as run for the
%   article had all their inputs.
arguments
    panel (1,1) string
    files string
    hint (1,1) string = "run fetch_data"
end
missing = files(~isfile(files));
ok = isempty(missing);
if ok
    return
end
[~, name, ext] = fileparts(missing);
msg = sprintf('%s skipped: %s not found (%s)', panel, strjoin(name + ext, ', '), hint);
warning('sfc:needsInput', '%s', msg)
if isappdata(groot, 'sfcSkipped')   % set by run_figures while it runs
    setappdata(groot, 'sfcSkipped', [getappdata(groot, 'sfcSkipped'); string(msg)])
end
end
