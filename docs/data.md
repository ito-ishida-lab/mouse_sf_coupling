# The data

## Source data in this repository

`data/final/` holds the source data of every figure panel and of Tables S1-S4. Each file has a provenance sidecar `<file>.json`.

## The Zenodo record

The larger files are in the Zenodo record (DOI in the [README](../README.md)).
`data/zenodo_files.csv` lists them.

You can let `fetch_data` download them, or download them by hand and put them in
`data/zenodo/`.

Either way, run `fetch_data`: it checks each file, moves it into place and renames it where
needed.

## Additional data of the full pipeline

* `data/sources.csv` lists the inputs that are not in this repository and where they come from.
* The wide-field imaging sessions (70 sessions, about 174 GB) are available from the authors on
  request.

Some inputs carry names we gave them when we downloaded them, so a file you download may
be named differently from the path in `configs/paths.json`. You need not rename it: in `configs/paths_local.json` ([pipeline.md](pipeline.md)), give its key the path of your file under `"files"`; the keys are those of `data/sources.csv`.
