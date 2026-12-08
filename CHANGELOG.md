# Changelog

Changes to this repository, newest first. The large data files are in the Zenodo record,
which has versions of its own; `data/zenodo_files.csv` lists the files that `fetch_data`
gets.

## 2026-12-08

### Added

- `ENVIRONMENT.md`: what redrawing the figures and rerunning the pipeline need.
- `CHANGELOG.md`.

### Changed

- `docs/core_analysis.md` writes each core result (Figs. 3b, 4a-g, 6c and 6f) as the Methods
  of the article define it, with the variables it uses and the pipeline step that computes
  it, instead of quoting the pipeline's code.
- Comments in six pipeline scripts (`calc_sc_fc_distance.m`, `cal_sf_r2.m`,
  `make_grads.m`, `export_connectivity.m`, `export_fig_4.m`, `export_fig_6.m`) explain why
  their routes give the values the Methods define. No code changed, so the results are as
  before.
- `README.md` and `docs/` reorganized and corrected.

## 2026-12-07

First release: the 13 figure scripts and the published panels they draw (`figures/`), the
source data of every figure panel and of Tables S1-S4 (`data/final/`), the pipeline that
makes them (`Snakefile`, `scripts/process/`, `src/`), and the tools to get the Zenodo files
and check the redrawn figures (`scripts/reproduce/`).
