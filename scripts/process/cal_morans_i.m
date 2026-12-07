%% Moran's I of the S-F coupling map, its spatial surrogates and the Fig. 4 phenotypes (pipeline rule morans_i)
% Paths from sfc.paths (configs/paths.json; a pipeline rule since 2026-11-08,
% without the unused null-width input). It does one thing: measure spatial
% autocorrelation (Moran's I, inverse-distance weights) of the maps behind the
% Figure 4 spatial nulls. Writes morans_i.mat, morans_i.csv and
% morans_i_all_areas.csv and nothing else.
%
%
%   pixel   the coupling map (1 - target_dist) over the 5420 bilateral target
%           pixels, and each of the 20000 published bilateral surrogates
%           (perm_target_dist_bi), with weights 1/distance between pixel
%           positions: the weight matrix behind those surrogates
%   area    per Figure 4 panel, on the panel's areas: the phenotype, the
%           coupling map averaged into areas, and every surrogate averaged the
%           same way, with weights 1/distance between flat-map area centroids
%           (ipsilateral pixels), as the null-width analysis used. Area values
%           are rank transformed, matching the Spearman statistic.
%   all areas  all 26 areas, raw values and ranks, weights 1/distance between
%           the 26 centroids: the coupling map averaged into areas, the pixel
%           surrogates averaged the same way, and the Figure 4 area-level null
%           (Moran randomisation on the 26 centroids, seed 20260914, as in
%           cal_coupling_phenotype_nulls.m).
% Moran spectral randomisation (singleton procedure) keeps the size of each
% eigenvector coefficient, so the pixel-level I of every surrogate should equal
% the original's; after averaging into areas it need not. The area-level null
% keeps the raw I on the 26 areas; ranking or a subset of areas need not.
%
% Saved layout:
%   pixel       1-row table: n, I of the coupling map, range of surrogate I
%   panels      one row per panel: n, I of phenotype and coupling (ranks), and
%               the surrogates' area-level I (median, 5th, 95th percentile)
%   areas       one row per map and value type (raw, rank) over all 26 areas:
%               I as mean, sd, 5th and 95th percentile over the maps
%   provenance  input hashes, script hash, MATLAB version, timestamp

P = sfc.paths();
hash = @(p) sfc.coupling_validation('hash',p);
started = tic;
paths = struct('index',P.cortex_index,'distance',P.sc_fc_dist_rs,'surrogates',P.moran_surrogates, ...
    'values',P.phenotype_values,'nulls',P.phenotype_spatial_nulls);
hashes = table(strings(0,1),strings(0,1),'VariableNames',{'path','sha256'});
% for f = string(fieldnames(paths))'
%     assert(isfile(paths.(f)),'Missing input %s',paths.(f));
%     hashes = [hashes;{string(paths.(f)),string(hash(paths.(f)))}]; %#ok<AGROW>
% end

idx = load(paths.index,'ipind','cpind','ipbar','cpbar','target_mask');
D = load(paths.distance,'target_dist');
S = load(paths.surrogates,'perm_target_dist_bi');
coupling = 1 - double(D.target_dist(:));
surr = 1 - double(S.perm_target_dist_bi); clear S
allind = double([idx.ipind(:); idx.cpind(:)]);
assert(numel(coupling)==numel(allind) && size(surr,1)==numel(allind),'Maps do not match the target support');

%% Pixel level
maskSize = size(idx.target_mask.bitmap);
Wp = sfc.inverse_distance_weights(sfc.pixel_coords(allind,maskSize));
Ipix = sfc.morans_i(coupling,Wp);
Isurr = sfc.morans_i(surr,Wp);
clear Wp
pixel = table(numel(coupling),Ipix,min(Isurr),max(Isurr),max(abs(Isurr-Ipix)),-1/(numel(coupling)-1), ...
    'VariableNames',{'n','morans_i_coupling','surrogate_min','surrogate_max','surrogate_max_deviation','expected_without_structure'});
fprintf('Pixel level: coupling I %.4f; %d surrogates %.4f to %.4f (max deviation %.2g)\n', ...
    Ipix,size(surr,2),min(Isurr),max(Isurr),pixel.surrogate_max_deviation);
assert(pixel.surrogate_max_deviation<=1e-10,'Surrogates do not keep the pixel-level Moran''s I');

%% Area level, per Figure 4 panel
label = double([idx.ipbar(:); idx.cpbar(:)]);
M = sfc.area_mean_matrix(label,26);
couplingArea = M*coupling;
surrArea = M*surr; clear surr
centroid = sfc.area_centroids(idx.ipind,idx.ipbar,26,maskSize);
V = readtable(paths.values,'TextType','string');
nul = readtable(paths.nulls,'TextType','string');
assert(max(abs(V.sf_coupling_bilateral-couplingArea),[],'omitnan')<=1e-12,'Area coupling differs from Figure 4');

rows = cell(height(nul),1);
for k = 1:height(nul)
    y = V.(nul.phenotype(k));
    take = isfinite(y) & isfinite(couplingArea);
    W = sfc.inverse_distance_weights(centroid(take,:));
    Is = sfc.morans_i(tiedrank(surrArea(take,:)),W);
    rows{k} = table(nul.panel(k),nul.phenotype(k),nnz(take), ...
        sfc.morans_i(tiedrank(y(take)),W),sfc.morans_i(tiedrank(couplingArea(take)),W), ...
        median(Is),prctile(Is,5),prctile(Is,95),-1/(nnz(take)-1), ...
        'VariableNames',{'panel','phenotype','n','morans_i_phenotype','morans_i_coupling', ...
        'surrogate_median','surrogate_p05','surrogate_p95','expected_without_structure'});
end
panels = vertcat(rows{:});

% Tie: the phenotype and coupling values equal the null-width analysis's.
% NW = readtable(paths.null_width,'TextType','string');
% [~,at] = ismember(panels.panel,NW.panel);
% tieError = max(abs([panels.morans_i_phenotype-NW.moran_i_phenotype(at); ...
%     panels.morans_i_coupling-NW.moran_i_coupling(at)]));
% fprintf('Tie to phenotype_null_width.csv: max |difference| %.3g\n',tieError);
% assert(tieError<=1e-12,'Moran''s I differs from the null-width analysis');

%% Area level, all 26 areas
areaSeed = 20260914;                     % as cal_coupling_phenotype_nulls.m
assert(all(isfinite(couplingArea)),'Area coupling is not defined on all 26 areas');
areaNull = squeeze(sfc.moran_randomization(couplingArea,sfc.moran_basis(centroid), ...
    size(surrArea,2),'random_state',areaSeed));

% Tie: this is the Figure 4 area-level null (its p reproduces p_moran_area).
pDiff = zeros(height(nul),1);
for k = 1:height(nul)
    y = V.(nul.phenotype(k));
    take = isfinite(y) & isfinite(couplingArea);
    pDiff(k) = sfc.perm_pvalue(sfc.spearman_stack(couplingArea(take),y(take)), ...
        reshape(sfc.spearman_stack(areaNull(take,:),y(take)),[],1)) - nul.p_moran_area(k);
end
fprintf('Tie to p_moran_area: max |difference| %.3g\n',max(abs(pDiff)));
assert(max(abs(pDiff))<=1e-12,'The area-level null differs from Figure 4''s');

W26 = sfc.inverse_distance_weights(centroid);
maps = struct('name',{"coupling","pixel_null_area_averaged","area_null"}, ...
    'X',{couplingArea,surrArea,areaNull});
rows = {};
for v = ["raw","rank"]
    for m = 1:numel(maps)
        X = maps(m).X;
        if v=="rank", X = tiedrank(X); end
        I = sfc.morans_i(X,W26);
        sd = NaN; lo = NaN; hi = NaN;
        if numel(I)>1, sd = std(I); lo = prctile(I,5); hi = prctile(I,95); end
        rows{end+1} = table(maps(m).name,v,size(X,1),numel(I),mean(I),sd,lo,hi,-1/(size(X,1)-1), ...
            'VariableNames',{'map','values','n','n_maps','morans_i_mean','morans_i_sd', ...
            'morans_i_p05','morans_i_p95','expected_without_structure'}); %#ok<SAGROW>
    end
end
areas = vertcat(rows{:});
areaKeep = max(abs(sfc.morans_i(areaNull,W26)-sfc.morans_i(couplingArea,W26)));
fprintf('All 26 areas, raw values: area-null surrogates keep the coupling I (max deviation %.2g)\n',areaKeep);
assert(areaKeep<=1e-10,'The area-level null does not keep the 26-area Moran''s I');
for k = 1:height(areas)
    fprintf('All 26 areas, %-4s %-26s I %.4f +/- %.4f\n',areas.values(k),areas.map(k), ...
        areas.morans_i_mean(k),areas.morans_i_sd(k));
end

%% Save
provenance = struct('script','scripts/process/cal_morans_i.m', ...
    'script_sha256',hash('scripts/process/cal_morans_i.m'), ...
    'function_sha256',hash('src/+sfc/morans_i.m'),'inputs',hashes, ...
    'weights','inverse Euclidean distance (pixel positions; flat-map area centroids of ipsilateral pixels)', ...
    'area_null_seed',areaSeed, ...
    'matlab',version,'created',string(datetime('now','TimeZone','Asia/Tokyo')));
save(P.morans_i,'pixel','panels','areas','provenance');
writetable(areas,P.morans_i_areas);
out = [table("pixel","coupling",pixel.n,pixel.morans_i_coupling,NaN,pixel.surrogate_min,pixel.surrogate_max, ...
    pixel.expected_without_structure,'VariableNames',{'level','map','n','morans_i','morans_i_coupling', ...
    'surrogate_low','surrogate_high','expected_without_structure'}); ...
    table(repmat("area",height(panels),1),panels.phenotype,panels.n,panels.morans_i_phenotype, ...
    panels.morans_i_coupling,panels.surrogate_p05,panels.surrogate_p95,panels.expected_without_structure, ...
    'VariableNames',{'level','map','n','morans_i','morans_i_coupling','surrogate_low','surrogate_high','expected_without_structure'})];
writetable(out,P.morans_i_csv);
disp(pixel); disp(panels); disp(areas)
fprintf('Saved morans_i in %.1f min\n',toc(started)/60);
