function [T, ok] = check_figures(opts)
%CHECK_FIGURES Compare the redrawn panels with the published ones.
%   [T, ok] = check_figures() compares each PNG of figures/<figure>/ (the
%   panels as published) with the PNG of the same name that run_figures wrote
%   to figures/rebuilt/<figure>/. A panel passes when the two images
%   have the same size and are identical, or differ in at most 0.01% of their
%   values: dense scatter plots differ by up to about 0.003% between two
%   drawings of the same data, because MATLAB does not render thousands of
%   overlapping markers identically every time. ok is true when every
%   published panel of the figures checked was drawn and passes, apart from
%   the panels whose input is missing.
%
%   A drawn PNG without a published one is counted as "no reference" and
%   does not affect ok (the figure scripts here draw only published panels).
%
%   Some panels are drawn from files this repository does not hold ("needs"
%   in figures/<figure>/panels.json): Figs. 2b, S2b and S4e from files of the
%   Zenodo record (fetch_data), Fig. S7c from features that only the pipeline
%   makes. When such a file is missing, the figure script skips the panel,
%   and it is counted as "input missing"; it does not affect ok.
%
%   T has one row per panel: figure, file, status ("identical", "within
%   tolerance", "differs", "size differs", "not drawn", "input missing", or
%   "no reference" for a drawn PNG without a published one), n_values,
%   n_differ.
%
%   check_figures('Figures', ["fig_3","sfig_6"]) checks those figures only
%   (as run_figures names them). 'Reference' and 'Drawn' give other folders;
%   'Tolerance' another fraction of values.
arguments
    opts.Reference (1,1) string = "figures"
    opts.Drawn (1,1) string = fullfile("figures","rebuilt")
    opts.Tolerance (1,1) double = 1e-4
    opts.Figures (1,:) string = string.empty
end
ref = list_png(opts.Reference);
needs = panel_needs(opts.Reference);
drawn = list_png(opts.Drawn);
if ~isempty(opts.Figures)
    keep = erase(opts.Figures, "_");                 % "fig_3" -> "fig3"
    ref = ref(ismember(extractBefore(ref, "/"), keep));
    drawn = drawn(ismember(extractBefore(drawn, "/"), keep));
end
T = table('Size',[0 5],'VariableTypes',["string","string","string","double","double"], ...
    'VariableNames',["figure","file","status","n_values","n_differ"]);
for k = 1:numel(ref)
    [fig, file] = split_rel(ref(k));
    d = fullfile(opts.Drawn, ref(k));
    if ~isfile(d)
        s = "not drawn";
        if isKey(needs, ref(k)) && ~all(isfile(needs(ref(k))))
            s = "input missing";
        end
        T(end+1,:) = {fig, file, s, NaN, NaN}; %#ok<AGROW>
        continue
    end
    a = read_rgb(fullfile(opts.Reference, ref(k)));
    b = read_rgb(d);
    if ~isequal(size(a), size(b))
        T(end+1,:) = {fig, file, "size differs", numel(a), NaN}; %#ok<AGROW>
        continue
    end
    n = nnz(a ~= b);
    if n == 0
        s = "identical";
    elseif n <= opts.Tolerance * numel(a)
        s = "within tolerance";
    else
        s = "differs";
    end
    T(end+1,:) = {fig, file, s, numel(a), n}; %#ok<AGROW>
end
for x = setdiff(drawn, ref)'
    [fig, file] = split_rel(x);
    T(end+1,:) = {fig, file, "no reference", NaN, NaN}; %#ok<AGROW>
end
pub = ~ismember(T.status, ["no reference", "input missing"]);
ok = all(ismember(T.status(pub), ["identical", "within tolerance"]));
[g, s] = findgroups(T.status);
counts = splitapply(@numel, T.status, g);
fprintf('check_figures: %s\n', join(compose("%d %s", counts, s), ", "));
for k = find(~ismember(T.status, ["identical", "no reference", "input missing"]))'
    fprintf('  %s/%s: %s (%g of %g values differ)\n', T.figure(k), T.file(k), T.status(k), T.n_differ(k), T.n_values(k));
end
for k = find(T.status == "input missing")'
    fprintf('  %s/%s: not checked, input missing (%s)\n', T.figure(k), T.file(k), join(needs(T.figure(k) + "/" + T.file(k)), ", "));
end
if ok, disp('check_figures: PASS'), else, disp('check_figures: FAIL'), end
end

function m = panel_needs(root)
% the files each panel needs that this repository does not hold ("needs" in root/<figure>/panels.json),
% keyed "<figure>/<file>.png"; the paths are relative to the repository folder
m = containers.Map('KeyType', 'char', 'ValueType', 'any');
for f = dir(fullfile(root, '*', 'panels.json'))'
    [~, fig] = fileparts(f.folder);
    J = jsondecode(fileread(fullfile(f.folder, f.name)));
    P = J.png;
    if ~iscell(P), P = num2cell(P); end
    for k = 1:numel(P)
        if isfield(P{k}, 'needs')
            m([fig '/' P{k}.file]) = string(P{k}.needs);
        end
    end
end
end

function rel = list_png(root)
% PNGs one level down (root/<figure>/<file>.png), as "<figure>/<file>.png"
f = dir(fullfile(root, '*', '*.png'));
rel = strings(numel(f), 1);
for k = 1:numel(f)
    [~, fig] = fileparts(f(k).folder);
    rel(k) = string(fig) + "/" + string(f(k).name);
end
rel = sort(rel);
end

function [fig, file] = split_rel(rel)
fig = extractBefore(rel, "/");
file = extractAfter(rel, "/");
end

function x = read_rgb(file)
[x, map] = imread(file);
if ~isempty(map)
    x = uint8(round(255 * ind2rgb(x, map)));
end
end
