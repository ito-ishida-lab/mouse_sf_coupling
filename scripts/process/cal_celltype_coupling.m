%% S-F coupling against the cell-type maps (Figure 5d) and the ridge model (5e)
% Pipeline rule celltype_coupling; paths from sfc.paths (configs/paths.json).
% Inputs:
% celltype_maps.mat (cal_celltype_maps.m) and S-F coupling on the 2712 imaged
% target pixels.
%   5d  Pearson r between coupling and each map, as published (Spearman kept
%       for reference). Maps without variation on the target pixels are
%       dropped and listed. Each atlas uses its primary hemisphere (Zhuang
%       mirror, MERFISH own); MERFISH mirror is reported as a sensitivity.
%       Spatial p of the Pearson r (user, 2026-11-08: "Add spatial p values
%       for 5d"; until then no p, user decision 2026-10-19): 20,000 Moran
%       surrogates of coupling on the published ipsilateral basis, seed 1234
%       (the Methods' surrogate S-F coupling maps, 1 - perm_target_dist),
%       p = (1 + #{|null r| >= |r|}) / (1 + 20000), two-sided
%       (sfc.perm_pvalue), over each combination's support. q is
%       Benjamini-Hochberg over the maps of an atlas x projection x
%       hemisphere, capped at 1.
%   5e  Ridge regression of coupling on all maps of an atlas x projection,
%       leave-one-area-out over the 26 imaged areas (sfc.ridge_block_cv),
%       lambda chosen by the published metric. For 'sum', significance comes
%       from 1000 Moran surrogates of coupling (published ipsilateral basis
%       rebuilt by sfc.moran_basis, seed 1234), refitted the same way:
%       p = (1 + #{null >= observed}) / (1 + 1000), for the published metric
%       and for the held-out R2 (surrogate refits run on 12 parallel workers).
%       The held-out predictions and full-data weights are saved for Figure 5e.
% Writes data/final/celltype_coupling.csv, data/final/celltype_ridge.csv and
% data/interim/celltype_coupling.mat.

P = sfc.paths();
started = tic;
hash = @(p) sfc.coupling_validation('hash',p);
seed = 1234; nPermRidge = 1000; nPerm = 20000;
paths = struct('maps',P.celltype_maps,'index',P.cortex_index,'distance',P.sc_fc_dist_rs);
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
for f = string(fieldnames(paths))'
    assert(isfile(paths.(f)),'Missing input %s',paths.(f));
    hashes = [hashes;{string(paths.(f)),string(hash(paths.(f)))}]; %#ok<AGROW>
end
M = load(paths.maps,'categories','vectors');
idx = load(paths.index,'ipind','ipbar','target_mask');
D = load(paths.distance,'target_dist');
nPix = numel(idx.ipind);
td = 1 - double(D.target_dist(1:nPix))';
blocks = double(idx.ipbar(:));

% Surrogates of coupling on the published basis, for the ridge significance.
mem = sfc.moran_basis(sfc.pixel_coords(idx.ipind,size(idx.target_mask.bitmap)));
S = reshape(sfc.moran_randomization(td,mem,nPermRidge,'random_state',seed),nPix,nPermRidge);
% Surrogates of coupling for the spatial p of 5d, on the same basis and seed.
S5d = reshape(sfc.moran_randomization(td,mem,nPerm,'random_state',seed),nPix,nPerm);
fprintf('Surrogates ready (%.1f min)\n',toc(started)/60);

combos = [ ...
    "Zhuang-ABAC-all","sum","mirror"; "Zhuang-ABAC-all","mean","mirror"; "Zhuang-ABAC-all","proportion","mirror"; ...
    "MERFISH-C57BL6J-638850","sum","own"; "MERFISH-C57BL6J-638850","mean","own"; "MERFISH-C57BL6J-638850","proportion","own"; ...
    "MERFISH-C57BL6J-638850","sum","mirror"];
rows = {}; ridgeRows = {}; dropped = table(); ridgeNull = struct(); ridgeFit = struct();
for c = 1:size(combos,1)
    [atlas,proj,hemi] = deal(combos(c,1),combos(c,2),combos(c,3));
    key = matlab.lang.makeValidName(atlas);
    V = M.vectors.(key).(proj).(hemi)';                 % pixels x maps
    cat = M.categories(M.categories.atlas==atlas,:);
    % Support: target pixels valid in every map; maps with variation there.
    support = all(isfinite(V),2);
    % Count distinct values: a constant map's std can come out as 1e-17.
    varies = arrayfun(@(k) numel(unique(V(support,k)))>1,(1:size(V,2))');
    if any(~varies)
        dropped = [dropped; table(repmat(atlas,nnz(~varies),1),repmat(proj,nnz(~varies),1),repmat(hemi,nnz(~varies),1), ...
            cat.level(~varies),cat.label(~varies),'VariableNames',{'atlas','projection','hemisphere','level','label'})]; %#ok<AGROW>
    end
    V = V(:,varies); cat = cat(varies,:);
    x = td(support); Y = V(support,:);
    r = corr(x,Y)';                       % Pearson, as published
    rs = sfc.spearman_stack(x,Y)';        % Spearman, for reference
    assert(all(isfinite(r)) && all(isfinite(rs)),'A correlation is undefined');
    nullR = corr(S5d(support,:),Y);       % nPerm x maps
    pSpatial = arrayfun(@(k) sfc.perm_pvalue(r(k),nullR(:,k)),(1:numel(r))');
    [~,~,~,qSpatial] = sfc.fdr_bh(pSpatial,0.05);
    qSpatial = min(qSpatial(:),1);
    rows{end+1} = table(repmat(atlas,numel(r),1),repmat(proj,numel(r),1),repmat(hemi,numel(r),1), ...
        cat.level,cat.label,repmat(nnz(support),numel(r),1),r,rs,pSpatial,qSpatial, ...
        'VariableNames',{'atlas','projection','hemisphere','level','label','n_pixels','pearson_r','spearman_r','p_spatial','q_spatial'}); %#ok<SAGROW>
    [~,top] = max(abs(r));
    fprintf('%s %s %s: %d maps on %d pixels | |Pearson r| max %.3f (%s) | |Spearman r| max %.3f | spatial p < 0.05: %d, smallest %.4f, q < 0.05: %d\n', ...
        atlas,proj,hemi,numel(r),nnz(support),abs(r(top)),cat.label(top),max(abs(rs)),nnz(pSpatial<0.05),min(pSpatial),nnz(qSpatial<0.05));

    % Ridge model (5e), primary hemisphere only.
    if hemi=="mirror" && atlas~="Zhuang-ABAC-all", continue, end
    b = blocks(support);
    out = sfc.ridge_block_cv(Y,x,b);
    [~,j] = max(out.published);
    [bestHeldout,jh] = max(out.heldout);
    % For Figure 5e: held-out predictions at the chosen lambda, and the weights
    % of the model refitted on all pixels (as make_fig_5, section E).
    B = ridge(zscore(x),Y,out.lambdas(j),0);
    ridgeFit.(key).(proj) = struct('lambda',out.lambdas(j),'support',support, ...
        'prediction',out.prediction(:,j),'prediction_z',out.prediction_z(:,j), ...
        'weights',B(2:end),'intercept',B(1),'label',cat.label,'level',cat.level);
    pPub = NaN; pHeld = NaN;
    if proj=="sum"
        % Refit on each surrogate, in parallel; only the surrogate columns
        % used are sent to the workers.
        if isempty(gcp('nocreate')), parpool('Processes',12); end
        Ssub = S(support,:);
        nullPub = zeros(nPermRidge,1); nullHeld = zeros(nPermRidge,1);
        parfor s = 1:nPermRidge
            o = sfc.ridge_block_cv(Y,Ssub(:,s),b);
            nullPub(s) = max(o.published);
            nullHeld(s) = max(o.heldout);
        end
        fprintf('    ridge surrogates done (%.1f min)\n',toc(started)/60);
        pPub = (1+sum(nullPub>=out.published(j)))/(1+nPermRidge);
        pHeld = (1+sum(nullHeld>=bestHeldout))/(1+nPermRidge);
        ridgeNull.(key) = struct('published',nullPub,'heldout',nullHeld);
    end
    ridgeRows{end+1} = table(atlas,proj,hemi,size(Y,2),nnz(support),out.lambdas(j),out.published(j), ...
        out.spearman(j),out.heldout(j),pPub,out.lambdas(jh),bestHeldout,pHeld, ...
        'VariableNames',{'atlas','projection','hemisphere','n_maps','n_pixels','lambda','published_metric', ...
        'spearman_r','heldout_r2_at_lambda','p_published','lambda_best_heldout','heldout_r2_best','p_heldout'}); %#ok<SAGROW>
    fprintf('  ridge: lambda %.3g, published metric %.3f, Spearman %.3f, held-out R2 %.3f (best %.3f) | p %.4f / %.4f\n', ...
        out.lambdas(j),out.published(j),out.spearman(j),out.heldout(j),bestHeldout,pPub,pHeld);
end
results = vertcat(rows{:});
ridgeResults = vertcat(ridgeRows{:});
if ~isempty(dropped), disp('Maps without variation on the target pixels (dropped):'); disp(dropped), end

provenance = struct('script','scripts/process/cal_celltype_coupling.m', ...
    'script_sha256',hash('scripts/process/cal_celltype_coupling.m'),'inputs',hashes, ...
    'seed',seed,'n_perm_ridge',nPermRidge,'n_perm_spatial',nPerm,'matlab',version, ...
    'created',string(datetime('now','TimeZone','Asia/Tokyo')));
save(P.celltype_coupling,'results','ridgeResults','ridgeNull','ridgeFit','dropped','provenance');
writetable(results,P.celltype_coupling_csv);
writetable(ridgeResults,P.celltype_ridge_csv);
disp(ridgeResults)
fprintf('Saved celltype_coupling in %.1f min\n',toc(started)/60);
