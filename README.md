# mouse_sf_coupling

Code and source data for the article

> Ruixiang Li, Mika Takahashi, Mizuki Kurosawa, Teppei Matsui\*, Aya Ito-Ishida\*.
> **Structure-Function Coupling Aligns with Multimodal Gradients in the Mouse Cortex.**
> (journal and DOI to be added on publication)

## Environment

See [ENVIRONMENT.md](ENVIRONMENT.md).

## Quick start

In MATLAB, from the repository folder:

```matlab
setup_sfc      % code on the path; the repository becomes the working folder
fetch_data     % download and check the Zenodo files (895 MB)
run_figures    % every figure; the panels go to figures/rebuilt/<figure>
check_figures  % each redrawn panel against the published one in figures/
```

The Zenodo record (DOI to be added) holds the group-level SC and FC matrices and the
cell-type maps. Without it, `run_figures` draws every panel except Figs. 2b, S2b and S4e;
Fig. S7c is not redrawn ([docs/figures.md](docs/figures.md)).

## Documentation

| Page                                          | What it covers                                                                                                      |
| --------------------------------------------- | ------------------------------------------------------------------------------------------------------------------- |
| [docs/contents.md](docs/contents.md)           | what each folder and file holds                                                                                     |
| [docs/figures.md](docs/figures.md)             | redrawing the figures and checking them against `figures/`                                                        |
| [docs/data.md](docs/data.md)                   | the source data and their sidecars; the Zenodo files and how to get them                                            |
| [docs/core_analysis.md](docs/core_analysis.md) | the code behind the main results (Figs. 3b, 4a-g, 6c and 6f), and the Snakemake rule `core_analysis` that runs it |
| [docs/pipeline.md](docs/pipeline.md)           | rerunning the full pipeline from its inputs                                                                         |
| [external/README.md](external/README.md)       | the bundled libraries, and BrainSpace                                                                               |

## Additional data of the full pipeline

See `data/sources.csv` for the inputs of the pipeline that are not in this repository, and
where to find them.

## Use of AI

The analyses were designed and first implemented by the authors. The code in this
repository was then reorganized with the assistance of Claude Code (Opus 5.5). The authors
directed this work and verified the reorganized code against the original analysis.

## Licence

See `LICENSE` and `LICENSE-data`.

## Authors and contact

Ruixiang Li (1, 2), Mika Takahashi (2), Mizuki Kurosawa (2), Teppei Matsui (1)\*, Aya Ito-Ishida (2)\*

1. Graduate School of Brain Science, Doshisha University, Kyoto 610-0394, Japan
2. Laboratory for Brain Development and Disorders, RIKEN Center for Brain Science, Saitama 351-0198, Japan

\* Corresponding authors.

E-mail: Aya Ito-Ishida\*, <aya.ishida@riken.jp>; Teppei Matsui\*, <tematsui@mail.doshisha.ac.jp>.

Questions about the code: Ruixiang Li, <ruix-li@outlook.com>.
