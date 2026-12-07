# The data

## Source data in this repository

`data/final/<figure>/` holds the source data of every figure panel, and `data/final/` the
tables S1-S4. Each file has a provenance sidecar `<file>.json`: the script that made it and
its SHA-256, its inputs with their SHA-256, and the meaning of each column or variable
(`semantic`). A sidecar says `script_rewritten` when the published copy of its script
differs from the script as run (in comments, and for `export_fig_6.m` in one view of
Fig. 6e that the article does not show).

## The Zenodo record

The larger files are in the Zenodo record (895 MB; DOI in the main README).
`data/zenodo_files.csv` lists them: the name in the record, where it goes in this
repository, which figures use it, its size and SHA-256.

| File | What it holds | Goes to |
| --- | --- | --- |
| `sc_matrix.mat` | the SC matrix, 2,712 source x 5,420 target pixels | `data/final/shared/sc_matrix.mat` |
| `fc_matrix.mat` | the group FC, mean of the 28 resting-state sessions | `data/final/shared/fc_matrix.mat` |
| `cortex_areas.mat` | each pixel's position and Allen area (also in this repository) | `data/final/shared/cortex_areas.mat` |
| `fc_matrix_cux2_rbp4.mat` | the group FC of the Cux2 and Rbp4 lines | `data/final/sfig2/sfig2b_fc_matrices.mat` |
| `fc_matrix_movement_regression.mat` | the group FC with and without the movement regression | `data/final/sfig4/sfig4e_fc.mat` |
| `celltype_maps.mat` | 212 cell-type maps of the Allen Brain Cell Atlas on the same pixels | `data/interim/celltype_maps.mat` |

Two files have another name in this repository than in the record; `fetch_data` renames
them as it moves them into place.

The record's README describes every variable. The cell-type maps are not needed to redraw
the figures (Figs. 5c-e draw from `data/final/fig5`); the pipeline's cell-type steps read them.

## Getting the files

`fetch_data` downloads each file, checks its size and SHA-256 against
`data/zenodo_files.csv`, and moves it into place; a file that fails the check is deleted.
The features drawn in Fig. S7c are not shipped and not computed here: only the pipeline
makes them (`export_sfig_7.m`), and the panel is not redrawn ([figures.md](figures.md)).

To download by hand, put the files in `data/zenodo/` and run `fetch_data`: it checks each
file there and moves it into place, and leaves a file that fails the check where it is
(`data/zenodo/PUT_ZENODO_FILES_HERE.md`). `fetch_data('From', folder)` copies them from
another folder.

## Inputs of the pipeline

`data/sources.csv` lists the inputs that are not in this repository and where they come
from. The wide-field imaging sessions are available from the authors on request.

Some inputs carry names we gave them when we downloaded them, so a file you download may
be named differently from the path in `configs/paths.json`. You need not rename it: in
`configs/paths_local.json` ([pipeline.md](pipeline.md)), give its key the path of your file
under `"files"`; the keys are those of `data/sources.csv`.
