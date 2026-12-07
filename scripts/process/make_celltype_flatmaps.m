%% Cell-type flat maps of the two ABC atlases, from their cell tables
% Pipeline rule celltype_flatmaps; paths from sfc.paths (configs/paths.json).
%
% Replaces the saved maps of data/raw (cell_type_Zhuang-ABAC-all.mat,
% cell_type_MERFISH-C57BL6J-638850.mat), made by the legacy
% script_fig_sc_cell_type.m, with the same recipe and exact category matching:
%   - categories: class, subclass and neurotransmitter labels of the WMB-10X
%     cells with region_of_interest_order <= 13 (sfc.celltype_categories), as
%     the legacy lists;
%   - per atlas (Zhuang-ABAC-all with weights Gaus1_250225.mat,
%     MERFISH-C57BL6J-638850 with Gaus4_250222.mat; data/raw/abc_metadata and
%     data/raw/abc_interpolation, from the ABC atlas through
%     abc_atlas_access): for each category, the local fraction of cells
%     whose label equals it (single-precision indicator interpolated with the
%     saved weights, as sfc.abc_interp), summed along each top-view column
%     (topview_project 'sum'): sfc.celltype_flatmaps;
%   - the all-cells map is built explicitly (every cell). The legacy script
%     had it only as the empty neurotransmitter name, which matched every cell
%     by substring; here the empty name is exact: the cells without a
%     neurotransmitter label.
% Checks: the weights index the rows of each cell table (alignment within the
% kernel range); classes and exact neurotransmitters (empty label included)
% each partition all cells.
% Writes the two files of config keys celltype_flat_zhuang and
% celltype_flat_merfish (data/interim) and nothing else.
%
% Saved layout of each file (names as in the legacy files):
%   class_map, subclass_map, nt_map   132 x 114 x categories, column sums of
%                       cell fractions; nt_map(:,:,k) for ctx_neurotransmitter(k),
%                       exact ("" = no neurotransmitter label)
%   all_cells           132 x 114, every cell (column length where covered)
%   ctx_class, ctx_subclass, ctx_neurotransmitter   category names (cellstr)
%   edgeMap, cortexMask, areaMap      from topview_100.mat, as the legacy files
%   atlas, interpolation (weights file settings, alignment), checks, provenance

P = sfc.paths();
started = tic;
workers = 8;            % parallel slab reads of the weights (results do not depend on it)
inputs = struct('categories',P.abc_wmb10x_cells,'topview',P.topview, ...
    'zhuang_cells',P.abc_zhuang_cells,'zhuang_weights',P.abc_zhuang_weights, ...
    'merfish_cells',P.abc_merfish_cells,'merfish_weights',P.abc_merfish_weights);
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
for f = string(fieldnames(inputs))'
    assert(isfile(inputs.(f)),'Missing input %s',inputs.(f));
    hashes = [hashes; {string(inputs.(f)), sfc.sha256(inputs.(f))}]; %#ok<AGROW>
end
code = ["scripts/process/make_celltype_flatmaps.m";"src/+sfc/celltype_flatmaps.m"; ...
    "src/+sfc/abc_cell_table.m";"src/+sfc/celltype_categories.m";string(which('topview_project'))];
codeHashes = table(code,arrayfun(@(p) sfc.sha256(p),code),'VariableNames',{'path','sha256'});
fprintf('Inputs hashed (%.1f min)\n',toc(started)/60);

cats = sfc.celltype_categories(inputs.categories);
fprintf('Categories (%d cortical WMB-10X cells): %d classes, %d subclasses, %d neurotransmitters (%.1f min)\n', ...
    cats.n_cells,numel(cats.class),numel(cats.subclass),numel(cats.neurotransmitter),toc(started)/60);
tpd = load(inputs.topview);

atlases = [ ...
    struct('atlas',"Zhuang-ABAC-all",'cells',inputs.zhuang_cells,'weights',inputs.zhuang_weights,'out',P.celltype_flat_zhuang), ...
    struct('atlas',"MERFISH-C57BL6J-638850",'cells',inputs.merfish_cells,'weights',inputs.merfish_weights,'out',P.celltype_flat_merfish)];
for a = atlases
    cells = sfc.abc_cell_table(a.cells);
    fprintf('%s: %d cells read (%.1f min)\n',a.atlas,cells.n,toc(started)/60);
    o = sfc.celltype_flatmaps(cells,a.weights,cats,tpd,'Match',"exact",'Workers',workers);
    clear cells
    interpolation = struct('weights',a.weights,'max_distance',o.max_distance,'min_points',o.min_points, ...
        'sigma',o.sigma,'voxels_with_weights',o.voxels_with_weights,'max_cell_index',o.max_cell_index, ...
        'alignment_voxels',o.alignment);
    fprintf('  interpolated in %.1f min: %d voxels with weights; alignment x %.3f, y %.3f, z %.3f voxels (range %g)\n', ...
        o.seconds/60,o.voxels_with_weights,o.alignment,o.max_distance);
    assert(all(o.alignment <= o.max_distance + 1e-9),'%s: the weights do not index this cell table',a.atlas);

    class_map = o.exact.class_map; subclass_map = o.exact.subclass_map; nt_map = o.exact.nt_map;
    all_cells = o.all_cells;
    ctx_class = cellstr(cats.class); ctx_subclass = cellstr(cats.subclass);
    ctx_neurotransmitter = cellstr(cats.neurotransmitter);
    edgeMap = tpd.edgeMap; cortexMask = tpd.cortexMask; areaMap = tpd.areaMap;
    atlas = a.atlas;

    % Checks: classes and exact neurotransmitters partition the cortical
    % cells; the class lists cover only cortical classes, so their share of
    % all cells can fall below 1 where other cells lie in the column.
    scale = max(all_cells,[],'all');
    covered = all_cells > 0;
    classShare = sum(class_map,3)./all_cells;
    checks = struct('nt_partition_max_relative',max(abs(sum(nt_map,3)-all_cells),[],'all')/scale, ...
        'nt_min',min(nt_map,[],'all'),'class_share_min',min(classShare(covered)), ...
        'class_share_median',median(classShare(covered)),'class_excess_max_relative',max(sum(class_map,3)-all_cells,[],'all')/scale);
    fprintf('  checks: neurotransmitters partition all cells to %.3g (relative); minimum %.3g; class share median %.4f, min %.4f, excess %.3g\n', ...
        checks.nt_partition_max_relative,checks.nt_min,checks.class_share_median,checks.class_share_min,checks.class_excess_max_relative);
    assert(checks.nt_partition_max_relative <= 1e-6 && checks.nt_min >= 0 && checks.class_excess_max_relative <= 1e-6, ...
        '%s: the maps are inconsistent',a.atlas);

    provenance = struct('script','scripts/process/make_celltype_flatmaps.m','inputs',hashes,'code',codeHashes, ...
        'matlab',version,'created',string(datetime('now','TimeZone','Asia/Tokyo')));
    save(a.out,'class_map','subclass_map','nt_map','all_cells','ctx_class','ctx_subclass','ctx_neurotransmitter', ...
        'edgeMap','cortexMask','areaMap','atlas','interpolation','checks','provenance');
    fprintf('  saved %s (%.1f min)\n',a.out,toc(started)/60);
end
fprintf('Saved the cell-type flat maps in %.1f min\n',toc(started)/60);
