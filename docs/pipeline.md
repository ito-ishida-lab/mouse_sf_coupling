# The full pipeline

What the pipeline needs (MATLAB toolboxes, BrainSpace, Snakemake, memory) is listed in
[ENVIRONMENT.md](../ENVIRONMENT.md).

## Prepare the inputs

See [data.md](data.md#additional-data-of-the-full-pipeline).

## Configure the input paths

The wide-field imaging sessions are available from the authors on request; the other inputs
are public (`data/sources.csv`). To keep inputs elsewhere, copy
`configs/paths_local.example.json` to `configs/paths_local.json`, set its roots, and add
`--config paths=configs/paths_local.json` (Snakemake) or set `SFC_PATHS` (MATLAB). Give the
MATLAB executable with `--config matlab=<path>`.

## Rerun with Snakemake

The `Snakefile` rebuilds `data/final` from the inputs (55 rules; the MATLAB steps run headless):

```sh
snakemake --cores 2 --resources mem_gb=48 --rerun-triggers params input code
```

The pipeline is published as it was run for the article, except that a view of Fig. 6e the
article does not show (the human parcels on an inflated cortical surface) was taken out of
`export_fig_6.m` and `make_fig_6.m`, and that the `Snakefile` gained the rule
`core_analysis` ([core_analysis.md](core_analysis.md)), which runs nothing new. Rerunning
all of it is not guaranteed on other systems.
