function cats = celltype_categories(file,maxOrder)
%CELLTYPE_CATEGORIES Cortical cell-type categories from the WMB-10X cell metadata.
%   CATS = SFC.CELLTYPE_CATEGORIES(FILE) reads
%   WMB-10X\20241115\views\cell_metadata_with_cluster_annotation.csv and
%   returns, for the cells with region_of_interest_order <= 13 (the cortical
%   regions of interest), the distinct class, subclass and neurotransmitter
%   labels: CATS.class, CATS.subclass, CATS.neurotransmitter, string column
%   vectors sorted as unique() sorts a cell array of character vectors, ""
%   (no neurotransmitter) included. This is the legacy script's list
%   (script_fig_sc_cell_type.m: unique(G.class(G.region_of_interest_order<=13))).
%   CATS.n_cells is the number of cortical cells.
%   CATS = SFC.CELLTYPE_CATEGORIES(FILE,MAXORDER) uses another cut-off.
%
%   See also SFC.CELLTYPE_FLATMAPS.
arguments
    file {mustBeTextScalar}
    maxOrder (1,1) double = 13
end
levels = ["class","subclass","neurotransmitter"];
opts = detectImportOptions(file);
need = [cellstr(levels),{'region_of_interest_order'}];
assert(all(ismember(need,opts.VariableNames)),'celltype_categories:columns','%s lacks a needed column',file);
opts.SelectedVariableNames = need;
opts = setvartype(opts,cellstr(levels),'categorical');
opts = setvartype(opts,{'region_of_interest_order'},'double');
T = readtable(file,opts);
inCortex = T.region_of_interest_order <= maxOrder;
cats = struct();
for lev = levels
    s = string(T.(lev)(inCortex));
    s(ismissing(s)) = "";
    cats.(lev) = string(unique(cellstr(unique(s))));   % unique() of the cellstr, as the legacy list
    cats.(lev) = cats.(lev)(:);
end
cats.n_cells = nnz(inCortex);
end
