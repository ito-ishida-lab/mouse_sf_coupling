# The pipeline

## Rerunning it

The `Snakefile` rebuilds `data/final` from the inputs (55 rules; the MATLAB steps run
headless). It needs, besides the toolboxes of the figures, the Signal Processing and
Parallel Computing Toolboxes, Snakemake, BrainSpace (`external/README.md`), and the inputs
listed in `data/sources.csv`. Get BrainSpace first, then:

```sh
snakemake --cores 2 --resources mem_gb=48 --rerun-triggers params input code
```

`snakemake core_analysis ...` runs only the steps of the [core analysis](core_analysis.md).

The wide-field imaging sessions are available from the authors on request; the other inputs
are public (`data/sources.csv`). To keep inputs elsewhere, copy
`configs/paths_local.example.json` to `configs/paths_local.json`, set its roots, and add
`--config paths=configs/paths_local.json` (Snakemake) or set `SFC_PATHS` (MATLAB). Give the
MATLAB executable with `--config matlab=<path>`.

The pipeline is published as it was run for the article, except that a view of Fig. 6e the
article does not show (the human parcels on an inflated cortical surface) was taken out of
`export_fig_6.m` and `make_fig_6.m`, and that the `Snakefile` gained the rule
`core_analysis` ([core_analysis.md](core_analysis.md)), which runs nothing new. Rerunning
all of it is not guaranteed on other systems.

## Spatial null models

The spatial p values test an association against surrogate maps that keep the spatial
autocorrelation of the coupling map (Moran spectral randomization, `src/+sfc/moran_*.m`;
`sfc.compute_mem` needs BrainSpace). They are separate steps of the Snakefile, outside the
[core analysis](core_analysis.md), and `snakemake` without a target runs them with the rest.

| Snakefile rule | Script | What it gives |
| --- | --- | --- |
| `moran_surrogates` | `cal_moran_permutation.m` | 20,000 Moran surrogates of the coupling map (seed 1234), which `phenotype_nulls`, `morans_i`, `cross_species` and `gradient_splits` read |
| `phenotype_nulls` | `cal_coupling_phenotype_nulls.m` | the spatial p of the Figs. 4a-g associations (Table S3) and of each gene (Table S2) |
| `morans_i` | `cal_morans_i.m` | Moran's I of the coupling map and of each property (Table S3) |
| `cross_species` | `cal_cross_species_robustness.m` | the Fig. 6f association under the spatial null, leaving out one area at a time, and over an area bootstrap |
| `fig6` | `export_fig_6.m` | the spatial p of Fig. 6c, from 20,000 surrogates it draws itself |
| `celltype_coupling` | `cal_celltype_coupling.m` | the spatial nulls of Fig. 5d |
| `sfig3`, `gradient_splits`, `sfig6` | `export_sfig_3.m`, `cal_gradient_coupling_splits.m`, `export_sfig_6.m` | the spatial nulls of Figs. S3 and S6 |

## Reading the code

Start with the figure scripts in `scripts/results/`, where a section comment
(`%% B: ...`) marks each panel, and with [the core analysis](core_analysis.md). The pipeline
scripts in `scripts/process/` also record where each file they write came from: the
`sfc.write_manifest` calls write the sidecar `<file>.json`, and the `provenance` structures
are saved inside the intermediate `.mat` files. This code does not change what is computed,
and you can skip it when reading. It stays because the pipeline is published as it was run,
and a few steps read it back (for example, `export_table_s1.m` checks the hashes of its
inputs).
