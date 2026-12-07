# The core analysis

The main claims of the article rest on four results: the structure-function (S-F) coupling
of each cortical pixel (Fig. 3b), and how that coupling relates to seven cortical properties
(Figs. 4a-g), to the functional gradients (Fig. 6c) and to the human S-F R2 (Fig. 6f). This
page shows the lines of the pipeline that compute them, and how to run those steps. The
spatial p values of these associations are not part of it;
[pipeline.md](pipeline.md#spatial-null-models) lists the steps that compute them.

A code block quoted from a script names the script in its first line; `...` marks lines
left out.

## S-F coupling of each pixel (Fig. 3b)

The SC matrix (`scMat`) holds, for each of the 5,420 target pixels of both hemispheres, the
projection density from each of the 2,712 source pixels. The group FC (`fcMat`) is the FC
between the same pixels, averaged over the 28 resting-state sessions. The S-F coupling of a
target pixel is the Spearman correlation between its SC and its FC over the source pixels.

`calc_sc_fc_distance.m` computes it as one minus the Spearman distance between the pixel's
FC and the FC predicted from log10(SC) by one linear fit over all pixel pairs. The fit is
increasing, so the prediction ranks the sources as SC does, and the result is the Spearman
correlation of SC and FC.

```matlab
% scripts/process/calc_sc_fc_distance.m
fcMat = nanmean(fcMat_df,3);
mdl = fitlm(log10(scMat(:)),fcMat(:));
fcMat_pd = predict(mdl,log10(scMat(:)));
fcMat_pd = reshape(fcMat_pd,size(fcMat));
...
for jj = 1:size(fcMat_pd,2)
    s(jj) = pdist2(fcMat_pd(:,jj)',fcMat(:,jj)',"spearman");
end
...
target_dist = s;
...
    x = target_dist([ipbar;cpbar]==jj);
    target_dist_area(jj) = nanmean(x);
```

The coupling is `1 - target_dist`, one value per target pixel; `export_fig_3.m` writes the
map that Fig. 3b draws. `target_dist_area` is the mean over the pixels of each of the 26
areas, both hemispheres.

## Coupling and seven cortical properties (Figs. 4a-g)

The coupling of an area is one minus its mean distance. `export_fig_4.m` correlates it with
each property over the areas that have a value (Spearman), takes the adjusted R2 of a linear
fit (`sfc.rsquared`), and corrects the seven p values for multiple comparisons
(Benjamini-Hochberg). The property values come from published atlases
(`cal_coupling_phenotype_inputs.m`; `data/sources.csv`).

```matlab
% scripts/process/export_fig_4.m
sf_coupling = 1 - double(D.target_dist_area(:));   % as the published make_fig_4.m
...
for k = 1:7
    y = in.panels(k).value(:);
    values.(phenotype(k)) = num17(y);
    ok = isfinite(y);
    n(k) = nnz(ok);
    [r(k),p(k)] = corr(sf_coupling(ok),y(ok),'Type','Spearman');
    r2(k) = sfc.rsquared(sf_coupling(ok),y(ok));
end
[~,~,~,q] = sfc.fdr_bh(p,0.05);
```

## Coupling and the functional gradients (Fig. 6c)

`make_grads.m` takes the principal gradients of the group FC with BrainSpace (normalized
angle kernel, PCA, three components). `export_fig_6.m` correlates Gradients 1 and 2 with the
coupling over the 2,712 imaged pixels (`nIP`).

```matlab
% scripts/process/make_grads.m
gm = GradientMaps('kernel','na','approach','pca','n_components',3);
fcMat = nanmean(fcMat_df,3);
gm_rs = gm.fit(fcMat');
gmaps = gm_rs.gradients{1};
...
gvectfc = gmaps;
```

```matlab
% scripts/process/export_fig_6.m
coupling = 1 - double(D.target_dist(1:nIP))';
g = G.gvectfc(1:nIP,1:2);
...
for k = 1:2
    r(k) = corr(g(:,k),coupling,'Type','Spearman');
    r2(k) = sfc.rsquared(g(:,k),coupling);
end
```

## Mouse and human S-F R2 (Fig. 6f)

The S-F R2 of a target pixel is the adjusted R2 of a linear fit of its FC on log10(SC)
(`cal_sf_r2.m`). `export_fig_6.m` averages it over the pixels of each area, both
hemispheres, and correlates it (Spearman) with the human S-F R2 that TransBrain translated
to the mouse areas, over the 21 areas with a value.

```matlab
% scripts/process/cal_sf_r2.m
fcMat = mean(fcMat_df,3,'omitnan');
...
for jj = 1:size(fcMat,2)
    mdl = fitlm(log10(scMat(:,jj)), fcMat(:,jj));
    r2(jj) = mdl.Rsquared.Adjusted;
end
r2_target = r2;
```

```matlab
% scripts/process/export_fig_6.m
mouse = zeros(26,1);
r2t = double(D.r2_target(:));
for jj = 1:26, mouse(jj) = mean(r2t(area==jj),'omitnan'); end
used = isfinite(human);
[rF,pF] = corr(human(used),mouse(used),'Type','Spearman');
```

## Running the core analysis

The Snakefile rule `core_analysis` asks for the results above and every step they need. It
writes nothing of its own. From the repository folder, with the inputs and BrainSpace in
place ([pipeline.md](pipeline.md)):

```sh
snakemake core_analysis --cores 2 --resources mem_gb=48 --rerun-triggers params input code
```

`export_fig_6.m` writes all of Fig. 6, including the spatial p of Fig. 6c, and it reads the
cross-species checks; so this also runs two steps of the spatial nulls (11 and 12 below).

Without Snakemake, run the steps in this order from the repository folder, each in a MATLAB
of its own, as the Snakefile does:

```sh
matlab -batch "addpath('src'); sfc.run_step('make_cortex_parcellation','configs/paths.json')"
```

| Step | Script in `scripts/process/` | Snakefile rule | What it makes |
| --- | --- | --- | --- |
| 1 | `make_cortex_parcellation.m` | `cortex_index` | the cortical pixels and their areas |
| 2 | `make_projection_density_maps.m` | `scmaps` | the SC map of each source pixel (Knox et al., 2018) |
| 3 | `make_sc.m` | `scmat` | the SC matrix |
| 4 | `make_fc.m` | `fcmat` | the FC of each session (needs the imaging sessions) |
| 5 | `export_connectivity.m` | `shared` | `data/final/shared`: SC, group FC, pixel areas |
| 6 | `cal_sf_r2.m` | `sf_r2` | the S-F R2 of each pixel |
| 7 | `calc_sc_fc_distance.m` | `sc_fc_dist` | the S-F coupling of each pixel and area |
| 8 | `cal_coupling_phenotype_inputs.m` | `phenotype_inputs` | the seven properties of each area |
| 9 | `export_fig_4.m` | `fig4` | `data/final/fig4` |
| 10 | `make_grads.m` | `gradients` | the functional gradients |
| 11 | `cal_moran_permutation.m` | `moran_surrogates` | the Moran surrogates of the coupling map |
| 12 | `cal_cross_species_robustness.m` | `cross_species` | the robustness checks of Fig. 6f |
| 13 | `export_fig_6.m` | `fig6` | `data/final/fig6` |

## Checking the coupling map

With the Zenodo files in place (`fetch_data`), the Fig. 3b map can be computed directly as
the Spearman correlation of SC and FC, without the pipeline (about a minute):

```matlab
S = load('data/final/shared/sc_matrix.mat', 'sc');            % SC, 2,712 sources x 5,420 targets
F = load('data/final/shared/fc_matrix.mat', 'fc_corrected');  % the group FC of the 28 sessions
coupling = nan(size(S.sc, 2), 1);
for j = 1:size(S.sc, 2)
    coupling(j) = corr(S.sc(:, j), F.fc_corrected(:, j), 'Type', 'Spearman', 'Rows', 'complete');
end
G = load('data/final/fig3/fig3b_coupling_map.mat', 'coupling');   % the map Fig. 3b draws
max(abs(coupling - G.coupling(:)))                                 % about 1e-15
```

The values behind the other results are in this repository: `data/final/fig4/fig4ag_values.csv`
(the coupling and the seven properties of each area), `data/final/fig6/fig6c_coupling_gradients.csv`
and `data/final/fig6/fig6f_cross_species.csv`. Their sidecars say what each column holds.
