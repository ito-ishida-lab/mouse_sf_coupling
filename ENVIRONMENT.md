# Environment

## Redrawing the figures

- MATLAB with the Statistics and Machine Learning Toolbox and the Image Processing Toolbox.
  Tested with MATLAB R2023a (Update 8) on Windows 11.
- Nothing else to install: the libraries the figure scripts use are bundled in `external/`
  and `src/+plt/`, and `setup_sfc` puts them on the path.
- For Figs. 2b, S2b and S4e and for the check of the core analysis: the Zenodo files,
  895 MB. `fetch_data` downloads them (internet access), or they can be downloaded by hand
  ([docs/data.md](docs/data.md)).

Redrawing all figures takes a few minutes.

## Rerunning the pipeline

Besides the above:

- the Signal Processing Toolbox and the Parallel Computing Toolbox of MATLAB;
- BrainSpace, at the commit the analysis used, in `external/BrainSpace`
  ([external/README.md](external/README.md));
- Snakemake (checked with version 9.19.0 on Python 3.11). The Snakefile runs each step in a MATLAB
  of its own (`matlab -batch`); its default is MATLAB R2023a in its standard folder on
  Windows, and `--config matlab=<path>` gives another;
- memory: each step declares what it needs in the Snakefile (`mem_gb`, at most 32 GB); the
  command in [docs/pipeline.md](docs/pipeline.md) lets the steps that run together use
  48 GB;
- the inputs listed in `data/sources.csv`, and the wide-field imaging sessions (70 sessions,
  about 174 GB), which are available from the authors on request.
