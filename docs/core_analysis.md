# The core analysis

The main claims of the article rest on four core results:

* the structure-function (S-F) coupling of each cortical pixel (Fig. 3b);
* S-F coupling relates to seven cortical properties (Figs. 4a-g);
* S-F coupling aligns with functional Gradient 2 (Fig. 6c);
* S-F R2 in mice and humans are similar (Fig. 6f).

This page shows how they are computed, and how to run the steps of the pipeline that
compute them.

The code blocks follow the Methods of the article step by step; they are not copied from
the pipeline. Where a pipeline script reaches the same values by another route, often the
form of an earlier version of the analysis, a comment in that script says why the result is
the same. The blocks are MATLAB and use these variables:

| Variable | What it holds | Where it is |
| --- | --- | --- |
| `FCsession` | the FC of each session: zero-lag Pearson r of the dF/F activity between each of the 2,712 source pixels (right hemisphere) and each of the 5,420 target pixels (both hemispheres); 2,712 x 5,420 x 2 sessions x 14 mice | not shared; the imaging sessions are available from the authors on request |
| `SC` | the projection density from each source pixel (rows) to each target pixel (columns), 2,712 x 5,420; the first 2,712 targets are the sources, in the same order | `sc` in `data/final/shared/sc_matrix.mat` (Zenodo) |
| `FC` | the population-averaged FC, 2,712 x 5,420 (the first block below) | `fc_corrected` in `data/final/shared/fc_matrix.mat` (Zenodo) |
| `area` | the area (1-26) of each target pixel | `[ipbar; cpbar]` in `data/final/shared/cortex_areas.mat` |
| `property` | the seven cortical properties of Figs. 4a-g, 26 areas x 7 (NaN: no value) | columns `t1t2` to `gene_pc1` of `data/final/fig4/fig4ag_values.csv` |
| `humanR2` | the human S-F R2 (Collins et al., 2024) translated to the 26 mouse areas with TransBrain (NaN: no value) | `human_sf_r2` in `data/final/fig6/fig6f_cross_species.csv` |

## S-F coupling of each pixel (Fig. 3b)

The population-averaged FC is the mean over the two sessions of each mouse, then over the
14 mice (Methods, Functional Connectivity Construction). Some sessions have no value for
some pixels; those are left out of the means.

```matlab
FC = mean(mean(FCsession, 3, 'omitnan'), 4, 'omitnan');
```

The S-F coupling of a target pixel is the Spearman correlation between its column of SC and
its column of FC (Methods, Evaluation of Local S-F Coupling). It is rank-based, so log10(SC)
gives the same value.

```matlab
coupling = zeros(1, 5420);
for j = 1:5420
    coupling(j) = corr(SC(:, j), FC(:, j), 'Type', 'Spearman');
end
```

In the pipeline, the steps average the 28 sessions at once, which gives the same FC: each
mouse has two sessions, with the same values missing in both. `calc_sc_fc_distance.m` (rule
`sc_fc_dist`) computes the coupling by the route of an earlier version of the analysis, as
the Spearman correlation of FC and the FC predicted from log10(SC) (`1 - target_dist`), and
`export_fig_3.m` writes the map that Fig. 3b draws (`data/final/fig3/fig3b_coupling_map.mat`).

## Coupling and seven cortical properties (Figs. 4a-g)

The regional S-F coupling of an area is the mean coupling of its pixels in both hemispheres
(Methods, Associating S-F Coupling with Intrinsic Cortical Properties). It is correlated
with each property over the areas that have a value (n = 16 to 25): the Spearman r and its
p, the adjusted R2 of the linear fit, and the FDR-q, the p values corrected over the seven
properties (Benjamini-Hochberg; `sfc.fdr_bh` is in `src/+sfc`). The property values come
from published atlases (`data/sources.csv`).

```matlab
regional = zeros(26, 1);
for a = 1:26
    regional(a) = mean(coupling(area == a));
end
r = zeros(7, 1); p = r; R2 = r;
for k = 1:7
    has = ~isnan(property(:, k));
    [r(k), p(k)] = corr(regional(has), property(has, k), 'Type', 'Spearman');
    mdl = fitlm(regional(has), property(has, k));
    R2(k) = mdl.Rsquared.Adjusted;
end
[~, ~, ~, q] = sfc.fdr_bh(p);
```

In the pipeline, `cal_coupling_phenotype_inputs.m` (rule `phenotype_inputs`) gathers the
property values, and `export_fig_4.m` (rule `fig4`) computes the statistics and writes
`data/final/fig4/fig4ag_values.csv`. It takes the regional coupling as one minus the area's
mean S-F distance (`target_dist_area` of `calc_sc_fc_distance.m`), which is the same mean.

## Coupling and the functional gradients (Fig. 6c)

The principal functional gradients are those of the population-averaged FC, from
BrainSpace with the normalized angle kernel and PCA (Methods, Principal Gradient Analysis);
each target pixel is a row of `FC'`. Gradients 1 and 2 are correlated with the coupling over
the 2,712 target pixels of the right hemisphere: the Spearman r and the adjusted R2 of the
linear fit.

```matlab
gm = GradientMaps('kernel', 'na', 'approach', 'pca', 'n_components', 3);
gm = gm.fit(FC');
gradient = gm.gradients{1}(:, 1:2);
right = 1:2712;
rGradient = zeros(2, 1); R2Gradient = rGradient;
for k = 1:2
    rGradient(k) = corr(gradient(right, k), coupling(right)', 'Type', 'Spearman');
    mdl = fitlm(gradient(right, k), coupling(right)');
    R2Gradient(k) = mdl.Rsquared.Adjusted;
end
```

In the pipeline, `make_grads.m` (rule `gradients`) computes the gradients and
`export_fig_6.m` (rule `fig6`) the statistics; `data/final/fig6/fig6c_coupling_gradients.csv`
holds the values drawn.

## Mouse and human S-F R2 (Fig. 6f)

The S-F R2 of a target pixel is the adjusted R2 of the linear regression of the
population-averaged FC on log10(SC); the mouse S-F R2 of an area is its mean over the area's
pixels, both hemispheres (Methods, Human-to-Mouse Brain Translation). It is correlated with
the human S-F R2 over the 21 areas that have a translated value: the Spearman r and its p,
and the adjusted R2 of the linear fit.

```matlab
R2pixel = zeros(1, 5420);
for j = 1:5420
    mdl = fitlm(log10(SC(:, j)), FC(:, j));
    R2pixel(j) = mdl.Rsquared.Adjusted;
end
mouseR2 = zeros(26, 1);
for a = 1:26
    mouseR2(a) = mean(R2pixel(area == a));
end
has = ~isnan(humanR2);
[rHuman, pHuman] = corr(mouseR2(has), humanR2(has), 'Type', 'Spearman');
mdl = fitlm(mouseR2(has), humanR2(has));
R2Human = mdl.Rsquared.Adjusted;
```

In the pipeline, `cal_sf_r2.m` (rule `sf_r2`) computes the S-F R2 of each pixel and
`export_fig_6.m` the rest; `data/final/fig6/fig6f_cross_species.csv` holds the values drawn.

## Running the core analysis with Snakemake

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

| Step | Script in `scripts/process/`      | Snakefile rule     | What it makes                                       |
| ---- | --------------------------------- | ------------------ | --------------------------------------------------- |
| 1    | `make_cortex_parcellation.m`      | `cortex_index`     | the cortical pixels and their areas                 |
| 2    | `make_projection_density_maps.m`  | `scmaps`           | the SC map of each source pixel (Knox et al., 2018) |
| 3    | `make_sc.m`                       | `scmat`            | the SC matrix                                       |
| 4    | `make_fc.m`                       | `fcmat`            | the FC of each session (needs the imaging sessions) |
| 5    | `export_connectivity.m`           | `shared`           | `data/final/shared`: SC, group FC, pixel areas      |
| 6    | `cal_sf_r2.m`                     | `sf_r2`            | the S-F R2 of each pixel                            |
| 7    | `calc_sc_fc_distance.m`           | `sc_fc_dist`       | the S-F coupling of each pixel and area             |
| 8    | `cal_coupling_phenotype_inputs.m` | `phenotype_inputs` | the seven properties of each area                   |
| 9    | `export_fig_4.m`                  | `fig4`             | `data/final/fig4`                                   |
| 10   | `make_grads.m`                    | `gradients`        | the functional gradients                            |
| 11   | `cal_moran_permutation.m`         | `moran_surrogates` | the Moran surrogates of the coupling map            |
| 12   | `cal_cross_species_robustness.m`  | `cross_species`    | the robustness checks of Fig. 6f                    |
| 13   | `export_fig_6.m`                  | `fig6`             | `data/final/fig6`                                   |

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
