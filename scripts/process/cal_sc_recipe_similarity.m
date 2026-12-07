%% Similarity of the 26 SC recipes: SC and S-F coupling map (pipeline rule sc_recipe_similarity)
% Paths from sfc.paths (configs/paths.json). Source of Fig. S1d-f (export_sfig_1.m), since 2026-11-25.
%
% Builds the SC (2,712 source x 5,420 target pixels) of every recipe of the screen (cal_sc_stability.m, rule
% sc_recipes; sc_stability.mat gives the 26 recipes in its order, row 1 the recipe used in the paper), the S-F
% distance maps of each SC as calc_sc_fc_distance.m does for the group (profile_distance, copied from
% cal_sc_fc_distance_recipe_check.m), and compares the recipes pair by pair:
%   sc_r    26 x 26 Spearman r of log10 SC over the edges finite in every recipe and in the group FC (all 14.7
%           million in practice)
%   map_r   26 x 26 Pearson r of the target S-F coupling maps (coupling = 1 - distance; 5,420 pixels, pairwise)
% The SCs are kept in memory only (3 GB; nothing large is written). Row 1 is scmat.mat itself once check 1 has shown
% that the route below rebuilds it.
%
% Route of the SC. The screen builds each recipe source by source: injection weights along the source's streamline
% -> Knox model (weights, nodes) -> target volume -> top-view projection (sum or mean along each surface pixel's
% path); about 6 min per recipe. Every step is linear, so the top-view projection is folded into the model once
% (SN = nodes x projection, 7,036 surface pixels x 428 nodes) and each source needs one small product for all 26
% recipes: surface = SN * (X * weights)', X the recipes' injection weights. The same nonnegative terms are summed in
% another order, so the SC differs from the screen's by rounding only. Route and checks were first tried in an
% exploration notebook (2026-11-25), where they passed.
%
% Checks (asserted; the file is not written unless all pass):
%   1. the used recipe built here equals scmat.mat: same NaN pattern, max relative difference <= 1e-10
%   2. 30 random source pixels x 26 recipes equal the screen's own code (the loop body of make_sc_variant in
%      cal_sc_stability.m, copied below as sc_row_screen), relative 1e-10
%   3. every recipe reproduces the screen's three numbers in sc_stability.mat (SC r with the used SC, SC-FC Spearman
%      r, adjusted R2 on its 200,000 edges, seed 20260905) within 1e-9
%   4. the used recipe's source and target distance maps equal sc_fc_dist_rs.mat (the Fig. 3b map), 1e-12
%   5. the target maps of the two recipes of the recipe check (rows 8 and 19) equal
%      sc_fc_distance_recipe_check.mat (built there with the screen's code), 1e-9
%   6. sc_r and map_r are symmetric with a unit diagonal, 1e-12

P = sfc.paths();
t0 = tic;

%% inputs
S = load(P.sc_stability,'stability'); screen = S.stability.result; recipe = S.stability.recipe; nR = height(recipe);
assert(recipe.tp_mode(1)=="sum" && recipe.kernel(1)=="gaussian" && recipe.sigma_px(1)==10 && recipe.center(1)=="midpoint", ...
    'row 1 of the screen is not the recipe used in the paper');
load(P.scmat,'scMat')
load(P.fcmat,'fcMat_df'); fcMat = mean(fcMat_df,3,'omitnan'); clear fcMat_df
load(P.cortex_index,'areaMap','ipind','cpind')
tpd = load(P.topview);
load(P.knox_nodes,'nodes'); load(P.knox_weights,'weights')
smask = load(P.knox_source_mask); tmask = load(P.knox_target_mask);
assert(isequal(size(scMat),size(fcMat)),'SC and group FC differ in size');
assert(all(nodes>=0,'all') && all(weights>=0,'all'),'the Knox model has negative entries');
assert(isequal(tmask.shape(:)',[132 80 114]) && isequal(smask.shape(:)',[132 80 114]) && isequal(tpd.sizes(:)',[114 80 132]), ...
    'volume shapes differ from topview_project.m''s');
[sourceID,targetIndex] = source_target_index(tpd,smask,ipind,cpind);
nS = numel(sourceID); nT = numel(targetIndex);
fprintf('%d recipes, %d sources x %d targets; inputs loaded in %.1f min\n',nR,nS,nT,toc(t0)/60);

%% the top-view projection (topview_project.m) as a matrix on the target voxels, folded into the model
% topview_project permutes the [132 80 114] volume to [114 80 132]; surface pixel p sums (or averages) the volume over
% its path, all path voxels counted (those outside the target mask hold 0)
nSurf = double(tpd.n);
lookupT = zeros(prod(tmask.shape),1); lookupT(tmask.ind) = 1:numel(tmask.ind);
rows = cell(nSurf,1); cols = cell(nSurf,1); nPath = zeros(nSurf,1);
for p = 1:nSurf
    index = double(tpd.paths(:,p))+1; index(index==1) = [];
    nPath(p) = numel(index);
    [a,b,c] = ind2sub(tpd.sizes,index);
    k = lookupT(sub2ind(tmask.shape,c,b,a)); k = k(k>0);
    rows{p} = repmat(p,numel(k),1); cols{p} = k;
end
Proj = sparse(vertcat(rows{:}),vertcat(cols{:}),1,nSurf,numel(tmask.ind));   % repeated voxels add, as sum() does
SN = full(nodes*Proj')';                                                       % 7036 x 428
isMean = recipe.tp_mode=="mean";
clear rows cols Proj lookupT

%% every source, all recipes at once
lookupS = zeros(prod(smask.shape),1); lookupS(smask.ind) = 1:numel(smask.ind);
SC = nan(nS,nT,nR);
mapSize = size(tpd.lookupView);
for i = 1:nS
    path = double(tpd.paths(:,sourceID(i)))+1; path(path==1) = [];
    assert(numel(unique(path))==numel(path),'source %d: repeated voxels on its path',i);
    [a,b,c] = ind2sub(tpd.sizes,path);
    k = lookupS(sub2ind(smask.shape,c,b,a)); keep = k>0;
    X = zeros(nR,nnz(keep));
    for r = 1:nR, w = path_weights(numel(path),recipe(r,:)); X(r,:) = w(keep); end
    surface = SN * (X*weights(k(keep),:))';                                    % 7036 x 26
    surface(:,isMean) = surface(:,isMean) ./ nPath;                            % mean([]) is NaN, as 0/0
    for r = 1:nR
        map = zeros(mapSize); map(tpd.lookupIdx) = surface(:,r); flat = rot90(map,-1);
        flat(52,[45,70]) = flat(53,[45,70]);
        flat(flat==0) = NaN; flat(tpd.edgeMap) = NaN;
        flat = sfc.imRot(flat(4:117,:));
        SC(i,:,r) = flat(targetIndex);
    end
end
fprintf('built all recipes in %.1f min\n',toc(t0)/60);

%% check 1: the used recipe equals scmat.mat
relDiff = @(x,y) max(abs(x(isfinite(y))-y(isfinite(y)))./abs(y(isfinite(y))));
built1 = SC(:,:,1);
d1 = relDiff(built1,scMat); n1 = isequal(isnan(built1),isnan(scMat));
fprintf('check 1, used recipe = scmat.mat over %d edges: %s (same NaN pattern %s, max relative difference %.3g)\n', ...
    numel(scMat),string(n1 && d1<=1e-10),string(n1),d1);
assert(n1 && d1<=1e-10,'check 1 failed')
clear built1
SC(:,:,1) = scMat;   % row 1 is the paper's SC itself from here on, so its map is the Fig. 3b map (check 4)

%% check 2: 30 random sources against the screen's own code
rng(20261125,'twister'); pick = sort(randperm(nS,30));
d2 = 0; n2 = true;
for r = 1:nR
    for i = pick
        row = sc_row_screen(recipe(r,:),tpd,sourceID(i),targetIndex,smask,tmask,weights,nodes);
        mine = SC(i,:,r);
        n2 = n2 && isequal(isnan(row(:)'),isnan(mine));
        d2 = max(d2,relDiff(mine,row(:)'));
    end
end
fprintf('check 2, 30 sources x %d recipes = the screen''s code: %s (same NaN pattern %s, max relative difference %.3g)\n', ...
    nR,string(n2 && d2<=1e-10),string(n2),d2);
assert(n2 && d2<=1e-10,'check 2 failed')
clear nodes weights SN smask tmask

%% check 3: the screen's three numbers
baseLogSC = log10(scMat);
valid = isfinite(baseLogSC) & isfinite(fcMat);
rng(S.stability.metric_sample_seed,'twister')
sample = find(valid);
sample = sample(randperm(numel(sample),min(200000,numel(sample))));
assert(numel(sample)==S.stability.metric_sample_size,'edge sample size differs from the screen');
s3 = nan(nR,3);
for r = 1:nR
    logSC = log10(SC(:,:,r));
    use = sample(isfinite(logSC(sample)) & isfinite(baseLogSC(sample)) & isfinite(fcMat(sample)));
    s3(r,:) = [corr(baseLogSC(use),logSC(use),'Type','Spearman'), corr(logSC(use),fcMat(use),'Type','Spearman'), ...
        adjusted_r2(logSC(use),fcMat(use))];
end
d3 = max(abs(s3 - [screen.sc_baseline_rho screen.sc_fc_rho screen.sc_fc_adjusted_r2]),[],'all');
fprintf('check 3, %d recipes reproduce sc_stability.mat (3 numbers each): %s (max |difference| %.3g)\n',nR,string(d3<=1e-9),d3);
assert(d3<=1e-9,'check 3 failed')
clear baseLogSC logSC valid sample use

%% S-F distance maps of every recipe
targetDist = nan(nT,nR); sourceDist = nan(nS,nR); targetMap = nan([size(areaMap) nR]);
tm = tic;
for r = 1:nR
    m = profile_distance(SC(:,:,r),fcMat,areaMap,ipind,cpind);
    targetDist(:,r) = m.target_dist; sourceDist(:,r) = m.source_dist; targetMap(:,:,r) = m.target_map;
end
fprintf('S-F distance maps of %d recipes in %.1f min\n',nR,toc(tm)/60);

% check 4: the used recipe's maps equal sc_fc_dist_rs.mat
Rs = load(P.sc_fc_dist_rs,'source_dist','target_dist');
d4 = max([abs(targetDist(:,1)-Rs.target_dist(:)); abs(sourceDist(:,1)-Rs.source_dist(:))]);
n4 = isequal(isnan(targetDist(:,1)),isnan(Rs.target_dist(:))) && isequal(isnan(sourceDist(:,1)),isnan(Rs.source_dist(:)));
fprintf('check 4, used recipe''s maps = sc_fc_dist_rs.mat: %s (same NaN pattern %s, max |difference| %.3g)\n', ...
    string(n4 && d4<=1e-12),string(n4),d4);
assert(n4 && d4<=1e-12,'check 4 failed')

% check 5: the recipe check's two recipes
V = load(P.sc_recipe_check,'validation'); V = V.validation;
d5 = 0; rows5 = V.selected_screen_rows;   % [largest adjusted R2, smallest SC-FC Spearman r] = distance(2), distance(3)
for j = 1:2
    sameRecipe = isequaln(V.distance(j+1).recipe,recipe(rows5(j),:));
    assert(sameRecipe,'recipe check entry %d is not screen row %d',j+1,rows5(j));
    d5 = max(d5,max(abs(V.distance(j+1).target_dist(:)-targetDist(:,rows5(j)))));
end
fprintf('check 5, target maps of rows %s = sc_fc_distance_recipe_check.mat: %s (max |difference| %.3g)\n', ...
    mat2str(rows5),string(d5<=1e-9),d5);
assert(d5<=1e-9,'check 5 failed')

%% the two similarity matrices
SC = reshape(SC,nS*nT,nR);
SC = log10(SC);
edges = isfinite(fcMat(:)) & all(isfinite(SC),2);
sameSet = all(isfinite(SC)==isfinite(SC(:,1)),'all');
fprintf('edges finite in every recipe and in the FC: %d of %d (finite edges the same in every recipe: %s)\n', ...
    nnz(edges),nS*nT,string(sameSet));
if all(edges)
    scR = corr(SC,'Type','Spearman');
else
    scR = corr(SC(edges,:),'Type','Spearman');
end
clear SC
mapR = corr(1-targetDist,'Rows','pairwise');
d6 = max([max(abs(scR-scR'),[],'all'), max(abs(mapR-mapR'),[],'all'), max(abs(diag(scR)-1)), max(abs(diag(mapR)-1))]);
fprintf('check 6, both matrices symmetric with a unit diagonal: %s (%.3g)\n',string(d6<=1e-12),d6);
assert(d6<=1e-12,'check 6 failed')
up = triu(true(nR),1);
fprintf('SC, %d pairs: Spearman r %.4f-%.4f (median %.4f); S-F maps: Pearson r %.4f-%.4f (median %.4f)\n', ...
    nnz(up),min(scR(up)),max(scR(up)),median(scR(up)),min(mapR(up)),max(mapR(up)),median(mapR(up)));

%% save
name = recipe.tp_mode + " | " + recipe.kernel + " | sigma " + string(recipe.sigma_px) + " | " + recipe.center;
uni = recipe.kernel=="uniform"; name(uni) = recipe.tp_mode(uni) + " | uniform";   % no sigma or centre
checks = struct('used_vs_scmat_max_rel',d1,'screen_code_30_sources_max_rel',d2,'screen_numbers_max_abs',d3, ...
    'used_maps_vs_sc_fc_dist_rs_max_abs',d4,'recipe_check_maps_max_abs',d5,'symmetry_max_abs',d6, ...
    'screen_code_sources',pick,'screen_code_seed',20261125);
similarity = struct('recipe',recipe,'recipe_name',name,'sc_r',scR,'map_r',mapR, ...
    'sc_r_is',"Spearman r of log10 SC over the edges finite in every recipe and in the group FC", ...
    'map_r_is',"Pearson r of the target S-F coupling maps (1 - target_dist), pixels with a value in both", ...
    'n_edges',nnz(edges),'target_dist',targetDist,'source_dist',sourceDist,'target_map',targetMap, ...
    'checks',checks);
save(P.sc_recipe_similarity,'similarity','-v7.3')
fprintf('wrote %s (%.1f min in all)\n',P.sc_recipe_similarity,toc(t0)/60);

%% local functions: copies of cal_sc_stability.m's (source_target_index, path_weights, adjusted_r2), the loop body of
% its make_sc_variant (sc_row_screen), and profile_distance of cal_sc_fc_distance_recipe_check.m
function [sourceID, targetIndex] = source_target_index(tpd, smask, ipind, cpind)
flat = double(rot90(tpd.lookupView, -1)) + 1;
mask = topview_project(smask.vol_bi, tpd, 'mean') > 0;
flat = mask .* flat;
sourceID = flat(flat ~= 0);
pixelLocation = zeros(numel(sourceID), 1);
for i = 1:numel(sourceID), pixelLocation(i) = find(flat == sourceID(i), 1); end
sourceMap = zeros(132, 114);
sourceMap(pixelLocation) = 1:numel(sourceID);
sourceMap = rot90(sourceMap(4:117, :));
sourceRow = sourceMap(ipind);
sourceRow(819) = sourceRow(818); % legacy correction in make_sc.m
sourceID = sourceID(sourceRow);
targetIndex = [ipind; cpind];
end

function row = sc_row_screen(recipe, tpd, sid, targetIndex, smask, tmask, weights, nodes)
path = tpd.paths(:, sid) + 1; path(path == 1) = [];
injection = zeros(tpd.sizes);
injection(path) = path_weights(numel(path), recipe);
injection = permute(injection, [3, 2, 1]);
targetWeight = injection(smask.ind) * weights * nodes;
volume = zeros(tmask.shape); volume(tmask.ind) = targetWeight;
flat = topview_project(volume, tpd, recipe.tp_mode);
flat(52, [45, 70]) = flat(53, [45, 70]);
flat(flat == 0) = NaN; flat(tpd.edgeMap) = NaN;
flat = sfc.imRot(flat(4:117, :));
row = flat(targetIndex);
end

function weight = path_weights(n, recipe)
if recipe.kernel == "uniform", weight = ones(n, 1) / n; return; end
position = -n:2:n-1;
switch recipe.center
    case 'surface', shift = -n;
    case 'quarter', shift = -n / 2;
    case 'midpoint', shift = 0;
    case 'three_quarter', shift = n / 2;
    otherwise, error('Unknown Gaussian centre: %s', recipe.center)
end
weight = exp(-((position - shift).^2) / (2 * recipe.sigma_px^2));
weight = weight / sum(weight);
end

function r2 = adjusted_r2(x, y)
beta = [ones(numel(x), 1), x] \ y;
residual = y - [ones(numel(x), 1), x] * beta;
r2 = 1 - (sum(residual.^2) / (numel(x) - 2)) / (sum((y - mean(y)).^2) / (numel(x) - 1));
end

function out = profile_distance(sc, fc, areaMap, ipind, cpind)
% Exact group-level source/target profile distance from calc_sc_fc_distance.m.
mdl = fitlm(log10(sc(:)), fc(:));
predicted = reshape(predict(mdl, log10(sc(:))), size(sc));

sourceDist = nan(size(sc, 1), 1);
for j = 1:size(predicted, 1)
    sourceDist(j) = pdist2(predicted(j, :), fc(j, :), 'spearman');
end
targetDist = nan(size(sc, 2), 1);
for j = 1:size(predicted, 2)
    targetDist(j) = pdist2(predicted(:, j)', fc(:, j)', 'spearman');
end

sourceMap = zeros(size(areaMap));
sourceMap(ipind) = sourceDist;
sourceMap = rot90(sourceMap, -1); sourceMap(sourceMap == 0) = NaN;
targetMap = zeros(size(areaMap));
targetMap([ipind; cpind]) = targetDist;
targetMap = rot90(targetMap, -1); targetMap(targetMap == 0) = NaN;

out = struct('source_dist', sourceDist, 'source_map', sourceMap, ...
    'target_dist', targetDist, 'target_map', targetMap);
end
