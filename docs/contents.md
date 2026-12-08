# What is here

| Path                                | Contents                                                                                                                         |
| ----------------------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `figures/`                        | PNG files of the published figure panels, one folder per figure; each folder's `panels.json` gives the panel metadata        |
| `figures/rebuilt/`                | where `run_figures` writes the redrawn panels (empty until then)                                                               |
| `data/final/`                     | the source data of every figure panel and of Tables S1-S4                                                                        |
| `data/zenodo_files.csv`           | the files of the Zenodo record                                                                                                   |
| `data/zenodo/`                    | where to put the Zenodo files if you download them by hand                                                                       |
| `data/sources.csv`                | the inputs of the pipeline that are not in this repository, and where they come from                                             |
| `setup_sfc.m`                     | puts the code on the MATLAB path and makes the repository the working folder                                                     |
| `scripts/results/`                | the 13 figure scripts (Figs. 1-6, S1-S7); they draw only from `data/final`                                                     |
| `scripts/process/`, `Snakefile`   | the pipeline from the inputs to `data/final` ([pipeline.md](pipeline.md))                                                      |
| `scripts/reproduce/`              | `fetch_data.m`, `run_figures.m`, `check_figures.m`: get the Zenodo files, draw the figures, compare them with `figures/` |
| `src/+sfc/`                       | analysis functions                                                                                                               |
| `src/+plt/`                       | plotting functions, copied from ezPlot (`src/+plt/README.md`)                                                                  |
| `configs/`                        | the pipeline's paths (`paths.json`) and the tables it reads                                                                    |
| `external/`                       | bundled libraries, and how to get BrainSpace, which the pipeline needs (`external/README.md`)                                  |
| `docs/`                           | these pages                                                                                                                      |
