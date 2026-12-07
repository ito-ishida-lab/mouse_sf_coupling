%% Cell-type vectors on the imaged target pixels, from the cell-type flat maps
% Pipeline rule celltype_maps; paths from sfc.paths (configs/paths.json).
% For each atlas (Zhuang-ABCA,
% primary; MERFISH-C57BL6J-638850, replication):
%   - flat maps from make_celltype_flatmaps.m (rule celltype_flatmaps; since
%     2026-11-17),
%     built from the ABC atlas cell tables with exact categories. Until then
%     the saved maps of data/raw were read and their neurotransmitter maps
%     corrected for substring matching (sfc.celltype_correct_nt).
%   - neurotransmitters: the named categories; the cells without a
%     neurotransmitter label are dropped. The all-cells map is the
%     denominator of 'proportion'.
%   - coverage rule: a map is kept if it has at least 10 non-zero pixels in
%     the 132 x 114 map. On the legacy maps the rule reproduces the saved
%     filters (check_celltype_flatmaps.m, oracle 2; until 2026-11-17 asserted
%     here); it is applied to the exact neurotransmitter maps.
%   - projections: 'sum' (as saved, primary), 'mean' (sum / voxels per
%     column) and 'proportion' (sum / all-cells sum).
%   - hemisphere: Zhuang covers only the hemisphere opposite the imaging, so
%     its maps are mirrored onto the imaged pixels ('mirror'). MERFISH covers
%     both: 'own' is primary, and 'mirror' is kept to test the mirror.
%   - checks (oracle 3): class maps sum to the all-cells map; corrected
%     neurotransmitter maps are non-negative; the named neurotransmitter maps
%     sum to no more than all cells.
% Writes data/interim/celltype_maps.mat and nothing else.
%
% Saved layout:
%   categories  one row per atlas x kept map: atlas, level (class, subclass,
%               neurotransmitter), label, non-zero pixels
%   vectors     struct atlas -> projection -> hemisphere: maps x 2712 values on
%               cortex_index ipind (rows follow categories for that atlas)
%   processed   struct atlas -> 114 x 114 x maps, 'sum' with the atlas's
%               primary hemisphere, for figures
%   nanCount    table: atlas, projection, hemisphere, NaN entries on the target
%   checks      partition, non-negativity, mirror agreement (MERFISH)
%   provenance  input hashes, script hash, MATLAB version, timestamp

P = sfc.paths();
started = tic;
hash = @(p) sfc.coupling_validation('hash',p);
atlases = ["Zhuang-ABAC-all","MERFISH-C57BL6J-638850"];
primaryHemisphere = struct('Zhuang_ABAC_all',"mirror",'MERFISH_C57BL6J_638850',"own");
projections = ["sum","mean","proportion"];
minPixels = 10;

paths = struct('index',P.cortex_index,'zhuang',P.celltype_flat_zhuang, ...
    'merfish',P.celltype_flat_merfish,'topview',P.topview);
tpdPath = paths.topview;
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
for f = string(fieldnames(paths))'
    assert(isfile(paths.(f)),'Missing input %s',paths.(f));
    hashes = [hashes;{string(paths.(f)),string(hash(paths.(f)))}]; %#ok<AGROW>
end
idx = load(paths.index,'ipind');
ipind = double(idx.ipind(:));
L = sfc.topview_column_length(load(tpdPath));

categories = table();
vectors = struct(); processed = struct();
nanCount = table(); checks = struct();
for a = 1:numel(atlases)
    atlas = atlases(a); key = matlab.lang.makeValidName(atlas);
    X = load(paths.(extractBefore(lower(atlas),"-")));
    assert(X.atlas==atlas,'%s: the flat-map file holds %s',atlas,X.atlas);

    % Neurotransmitters: the named (exact) categories; the all-cells map apart.
    ntNames = string(X.ctx_neurotransmitter(:));
    named = ntNames~="";
    ntMaps = X.nt_map(:,:,named); ntNames = ntNames(named);
    allCells = X.all_cells;

    % Coverage rule.
    nonzero = @(M) squeeze(sum(M>0,[1 2]));
    keepClass = nonzero(X.class_map) >= minPixels;
    keepSub = nonzero(X.subclass_map) >= minPixels;
    keepNt = nonzero(ntMaps) >= minPixels;

    maps = cat(3,X.class_map(:,:,keepClass),X.subclass_map(:,:,keepSub),ntMaps(:,:,keepNt));
    labels = [string(X.ctx_class(keepClass)); string(X.ctx_subclass(keepSub)); ntNames(keepNt)];
    level = [repmat("class",nnz(keepClass),1); repmat("subclass",nnz(keepSub),1); repmat("neurotransmitter",nnz(keepNt),1)];
    categories = [categories; table(repmat(atlas,numel(labels),1),level,labels,nonzero(maps), ...
        'VariableNames',{'atlas','level','label','nonzero_pixels'})]; %#ok<AGROW>
    fprintf('%s: kept %d classes, %d subclasses, %d neurotransmitters (%s)\n',atlas, ...
        nnz(keepClass),nnz(keepSub),nnz(keepNt),strjoin(ntNames(keepNt)',', '));

    % Oracle 3: consistency of the saved maps.
    covered = allCells>0 & L>0;
    classShare = sum(X.class_map,3)./allCells;
    named = sum(ntMaps,3);
    checks.(key).class_share_median = median(classShare(covered));
    checks.(key).class_share_min = min(classShare(covered));
    checks.(key).nt_min = min(ntMaps,[],'all');
    checks.(key).nt_excess_max = max(named(covered)-allCells(covered));
    checks.(key).allcells_per_voxel_median = median(allCells(covered)./L(covered));
    checks.(key).scale = max(allCells,[],'all');
    fprintf('  checks: class share median %.4f min %.4f | corrected NT min %.3g | named NT - all cells max %.3g | all cells / column median %.4f\n', ...
        checks.(key).class_share_median,checks.(key).class_share_min,checks.(key).nt_min, ...
        checks.(key).nt_excess_max,checks.(key).allcells_per_voxel_median);
    tol = 1e-6*checks.(key).scale;
    assert(checks.(key).class_share_min>=0.99,'%s: classes do not partition the cells',atlas);
    assert(checks.(key).nt_min>=-tol && checks.(key).nt_excess_max<=tol,'%s: corrected neurotransmitter maps are inconsistent',atlas);

    % Vectors on the target pixels.
    meta = struct('cortexMask',X.cortexMask,'ipind',ipind,'columnLength',L,'allCells',allCells);
    hemis = "mirror"; if atlas~="Zhuang-ABAC-all", hemis = ["own","mirror"]; end
    for proj = projections
        for hemi = hemis
            [v,p] = sfc.celltype_extract(maps,meta,'Projection',proj,'Hemisphere',hemi);
            vectors.(key).(proj).(hemi) = v;
            nanCount = [nanCount; table(atlas,proj,hemi,nnz(isnan(v)),nnz(any(isnan(v),1)), ...
                'VariableNames',{'atlas','projection','hemisphere','nan_entries','pixels_with_nan'})]; %#ok<AGROW>
            if proj=="sum" && hemi==primaryHemisphere.(key), processed.(key) = p; end
        end
    end
    % MERFISH: does its own-hemisphere map agree with its mirrored one?
    if atlas~="Zhuang-ABAC-all"
        own = vectors.(key).sum.own; mir = vectors.(key).sum.mirror;
        agree = nan(size(own,1),1);
        for j = 1:size(own,1)
            ok = isfinite(own(j,:)) & isfinite(mir(j,:));
            agree(j) = corr(own(j,ok)',mir(j,ok)','Type','Spearman');
        end
        checks.(key).mirror_agreement = agree;
        fprintf('  mirror agreement (own vs mirrored, Spearman over target pixels): median %.3f, 10th percentile %.3f, min %.3f\n', ...
            median(agree),prctile(agree,10),min(agree));
    end
end
disp(nanCount)

provenance = struct('script','scripts/process/cal_celltype_maps.m', ...
    'script_sha256',hash('scripts/process/cal_celltype_maps.m'),'inputs',hashes, ...
    'min_pixels',minPixels,'smoothing_sigma',1,'matlab',version, ...
    'created',string(datetime('now','TimeZone','Asia/Tokyo')));
save(P.celltype_maps,'categories','vectors','processed','nanCount','checks','provenance');
fprintf('Saved celltype_maps in %.1f min\n',toc(started)/60);
