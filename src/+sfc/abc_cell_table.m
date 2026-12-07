function cells = abc_cell_table(file)
%ABC_CELL_TABLE Cell-type labels and CCF coordinates of an ABC atlas cell table.
%   CELLS = SFC.ABC_CELL_TABLE(FILE) reads cell_metadata_extended.csv of an ABC
%   atlas dataset (data/raw/abc_metadata/<dataset>/...) in
%   file order, which is the order the interpolation weights index:
%
%     CELLS.labels.<level>  string column: the distinct labels of class,
%                           subclass and neurotransmitter; labels(1) is "",
%                           the cells with an empty field
%     CELLS.codes           cells x 3 (class, subclass, neurotransmitter):
%                           each cell's index into labels
%     CELLS.x, .y, .z       CCF coordinates in 100 um voxels (x_ccf etc. x 10,
%                           as script_interpolate_data_20250220.m)
%     CELLS.n               number of cells
%
%   Labels are read as text with readtable's defaults (surrounding white space
%   trimmed), as the legacy script read them.
%
%   See also SFC.CELLTYPE_FLATMAPS, SFC.CELLTYPE_CATEGORIES.
levels = ["class","subclass","neurotransmitter"];
opts = detectImportOptions(file);
need = [cellstr(levels),{'x_ccf','y_ccf','z_ccf'}];
assert(all(ismember(need,opts.VariableNames)),'abc_cell_table:columns','%s lacks a needed column',file);
opts.SelectedVariableNames = need;
opts = setvartype(opts,cellstr(levels),'categorical');
opts = setvartype(opts,{'x_ccf','y_ccf','z_ccf'},'double');
T = readtable(file,opts);
cells = struct();
cells.n = height(T);
cells.codes = zeros(cells.n,numel(levels),'uint16');
for l = 1:numel(levels)
    c = T.(levels(l));
    labels = string(categories(c));
    assert(~any(labels==""),'abc_cell_table:empty','An empty category in %s',levels(l));
    code = double(c);                 % undefined (empty field) -> NaN
    code(isnan(code)) = 0;
    cells.labels.(levels(l)) = ["";labels(:)];
    cells.codes(:,l) = uint16(code + 1);
end
cells.x = T.x_ccf*10; cells.y = T.y_ccf*10; cells.z = T.z_ccf*10;
end
