function out = celltype_flatmaps(cells,weightsFile,categories,tpd,opts)
%CELLTYPE_FLATMAPS Cell-type flat maps of an ABC atlas from its cells and interpolation weights.
%   OUT = SFC.CELLTYPE_FLATMAPS(CELLS,WEIGHTSFILE,CATEGORIES,TPD) returns, for
%   each category, the top-view flat map (132 x 114) of the local fraction of
%   cells of that category, summed along each projection column: the recipe
%   of the legacy script that made data/raw/cell_type_*.mat
%   (script_fig_sc_cell_type.m), with exact category matching by default.
%
%   CELLS        the atlas's cell table (SFC.ABC_CELL_TABLE): label codes and
%                label lists per level, and CCF coordinates
%   WEIGHTSFILE  the atlas's interpolation weights (data/raw/abc_interpolation/
%                <atlas>-interpolate/*.mat: per voxel, the cells in
%                range R and their normalised weights W; W is NaN where fewer
%                than the minimum number of cells are in range)
%   CATEGORIES   struct with string column vectors class, subclass and
%                neurotransmitter (SFC.CELLTYPE_CATEGORIES); "" is a category
%   TPD          topview_100.mat, loaded
%
%   Per category and voxel, as SFC.ABC_INTERP with a single-precision 0/1
%   indicator: the sum, in single precision, of the weights of the cells in
%   range that belong to the category; voxels without weights are 0. Each
%   volume is then projected with TOPVIEW_PROJECT(...,'sum'), every voxel of
%   the projection column included. All categories are computed in one pass
%   over the weights, read slab by slab: per voxel, the column sums of the
%   (cells in range x categories) matrix of weights times indicators equal
%   the legacy per-category sums bit for bit (tests/test_celltype_flatmaps.m).
%
%   Options:
%     'Match'     "exact" (default): a cell belongs to a category if its label
%                 equals the name ("" = an empty label); "contains": if its
%                 label contains the name, the legacy matching (the empty name
%                 then matches every cell). Both may be given in one call.
%     'SlabSize'  x-planes of the weights read at a time (6)
%     'Workers'   parallel workers reading and computing slabs (0: serial);
%                 the result does not depend on it
%
%   OUT.<match>.class_map, .subclass_map, .nt_map  132 x 114 x categories, in
%                 the order of CATEGORIES, for each match mode
%   OUT.all_cells 132 x 114 (the flat-map size), every cell
%   OUT.alignment largest |interpolated cell coordinate - voxel coordinate|
%                 per axis (voxels) over the voxels with weights; within the
%                 kernel range only if the weights index this cell table
%   OUT.max_distance, .min_points, .sigma   of the weights file
%   OUT.voxels_with_weights, .max_cell_index, .seconds
%   OUT.same_as   with both modes: per level and category, whether exact and
%                 contains matching select the same labels
%
%   See also SFC.ABC_INTERP, SFC.ABC_CELL_TABLE, SFC.CELLTYPE_CATEGORIES,
%   TOPVIEW_PROJECT.
arguments
    cells struct
    weightsFile {mustBeTextScalar}
    categories struct
    tpd struct
    opts.Match string {mustBeMember(opts.Match,["exact","contains"])} = "exact"
    opts.SlabSize (1,1) double {mustBePositive,mustBeInteger} = 6
    opts.Workers (1,1) double {mustBeNonnegative,mustBeInteger} = 0
end
started = tic;
levels = ["class","subclass","neurotransmitter"];
mapName = struct('class',"class_map",'subclass',"subclass_map",'neurotransmitter',"nt_map");
modes = unique(opts.Match,'stable');

% Membership of each label in each requested map, per level; the all-cells
% map is an extra column of the first level. Identical columns are
% interpolated once.
member = cell(1,numel(levels)); target = struct(); sameAs = table();
for l = 1:numel(levels)
    lev = levels(l);
    labels = cells.labels.(lev);                      % labels(1) = "" (empty field)
    names = categories.(lev)(:);
    cols = false(numel(labels),0);
    for mo = modes
        M = false(numel(labels),numel(names));
        for k = 1:numel(names)
            % (contains with several patterns would test "any of them")
            if mo=="exact", M(:,k) = labels(:)==names(k); else, M(:,k) = contains(labels(:),names(k)); end
        end
        target.(mo).(lev) = size(cols,2) + (1:numel(names));
        cols = [cols, M]; %#ok<AGROW>
    end
    if numel(modes)==2
        same = all(cols(:,target.exact.(lev))==cols(:,target.contains.(lev)),1)';
        sameAs = [sameAs; table(repmat(lev,numel(names),1),names,same, ...
            'VariableNames',{'level','name','exact_equals_contains'})]; %#ok<AGROW>
    end
    if l==1
        allCol = size(cols,2) + 1;
        cols = [cols, true(numel(labels),1)]; %#ok<AGROW>
    end
    [u,~,back] = unique(cols','rows','stable');
    member{l} = u';
    target.back.(lev) = back(:)';
end
nCols = cellfun(@(x) size(x,2),member);
offset = [0 cumsum(nCols)];
K = offset(end);
codes = cells.codes;                                  % cells x levels, into labels
coords = [cells.x(:), cells.y(:), cells.z(:)];        % CCF voxels (100 um)

% Interpolation, slab by slab.
m = matfile(weightsFile);
xGrid = m.xGrid; yGrid = m.yGrid; zGrid = m.zGrid;
sz = [numel(xGrid) numel(yGrid) numel(zGrid)];
starts = 1:opts.SlabSize:sz(1);
slabs = arrayfun(@(x0) x0:min(sz(1),x0+opts.SlabSize-1),starts,'UniformOutput',false);
res = cell(1,numel(slabs));
file = char(weightsFile);
if opts.Workers > 0
    pool = gcp('nocreate');
    if isempty(pool) || pool.NumWorkers ~= opts.Workers
        delete(pool); parpool('Processes',opts.Workers);
    end
    parfor s = 1:numel(slabs)
        res{s} = interp_slab(file,slabs{s},sz,member,offset,codes,coords);
    end
else
    for s = 1:numel(slabs)
        res{s} = interp_slab(file,slabs{s},sz,member,offset,codes,coords);
    end
end
vol = zeros([sz K],'single'); cvol = zeros([sz 3]); hasW = false(sz); maxCell = 0;
for s = 1:numel(slabs)
    xs = slabs{s};
    vol(xs,:,:,:) = res{s}.vol; cvol(xs,:,:,:) = res{s}.coord; hasW(xs,:,:) = res{s}.has;
    maxCell = max(maxCell,res{s}.maxCell);
end
clear res
assert(maxCell<=size(codes,1),'celltype_flatmaps:rows', ...
    'The weights index cell %d; the table has %d cells',maxCell,size(codes,1));

% Alignment: each voxel's interpolated cell coordinate against the voxel.
[gx,gy,gz] = ndgrid(xGrid,yGrid,zGrid);
grid = {gx,gy,gz};
alignment = zeros(1,3);
for c = 1:3
    d = abs(cvol(:,:,:,c)-grid{c});
    alignment(c) = max(d(hasW));
end

% Projection: 'sum' along each top-view column, in double, as the legacy maps.
for k = 1:K
    f = topview_project(double(vol(:,:,:,k)),tpd,'sum');
    if k==1, flat = zeros([size(f) K]); end
    flat(:,:,k) = f;
end

out = struct();
for mo = modes
    for l = 1:numel(levels)
        lev = levels(l);
        cols = offset(l) + target.back.(lev)(target.(mo).(lev));
        out.(mo).(mapName.(lev)) = flat(:,:,cols);
    end
end
out.all_cells = flat(:,:,offset(1) + target.back.class(allCol));
out.alignment = alignment;
out.max_distance = m.maxDist; out.min_points = m.minPoints; out.sigma = m.sigma;
out.voxels_with_weights = nnz(hasW);
out.max_cell_index = maxCell;
out.same_as = sameAs;
out.seconds = toc(started);
end

function r = interp_slab(file,xs,sz,member,offset,codes,coords)
% Interpolate the indicators of every map (and the cell coordinates) on the
% x-planes xs of the weights.
m = matfile(file);
W = m.W(xs,:,:); R = m.R(xs,:,:);
K = offset(end);
nv = numel(W);
vals = zeros(nv,K,'single');
cv = zeros(nv,3);
has = false(nv,1);
maxCell = 0;
for i = 1:nv
    w = W{i};
    % sfc.abc_interp computes a voxel only if "~isnan(W)" holds, i.e. W is
    % not empty and no weight is NaN; other voxels stay 0.
    if isempty(w) || any(isnan(w(:))), continue, end
    r = R{i};
    maxCell = max(maxCell,max(r));
    ws = single(w(:));
    for l = 1:numel(member)
        vals(i,offset(l)+1:offset(l+1)) = sum(ws .* member{l}(codes(r,l),:),1);
    end
    cv(i,:) = sum(w(:) .* coords(r,:),1);
    has(i) = true;
end
r = struct('vol',reshape(vals,[numel(xs) sz(2:3) K]),'coord',reshape(cv,[numel(xs) sz(2:3) 3]), ...
    'has',reshape(has,[numel(xs) sz(2:3)]),'maxCell',maxCell);
end
