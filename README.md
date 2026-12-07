# mouse_sf_coupling

Code and source data for the article

> Ruixiang Li, Mika Takahashi, Mizuki Kurosawa, Teppei Matsui\*, Aya Ito-Ishida\*.
> **Structure-Function Coupling Aligns with Multimodal Gradients in the Mouse Cortex.**
> (journal and DOI to be added on publication)

The group-level connectivity matrices (structural and functional connectivity) and the
cell-type maps, 895 MB in all, are in a Zenodo record: (DOI to be added). Everything else
needed to redraw the figures is here.

## Authors and contact

Ruixiang Li (1, 2), Mika Takahashi (2), Mizuki Kurosawa (2), Teppei Matsui (1)\*, Aya Ito-Ishida (2)\*

1. Graduate School of Brain Science, Doshisha University, Kyoto 610-0394, Japan
2. Laboratory for Brain Development and Disorders, RIKEN Center for Brain Science, Saitama 351-0198, Japan

\* Corresponding authors.

E-mail: Aya Ito-Ishida\*, <aya.ishida@riken.jp>; Teppei Matsui\*, <tematsui@mail.doshisha.ac.jp>.

Questions about the code: Ruixiang Li, <ruix-li@outlook.com>.

## Quick start

MATLAB (tested with R2023a) with the Statistics and Machine Learning Toolbox and the Image
Processing Toolbox. In MATLAB, from the repository folder:

```matlab
setup_sfc      % code on the path; the repository becomes the working folder
fetch_data     % the Zenodo files (895 MB, checked)
run_figures    % every figure; the panels go to figures/rebuilt/<figure>
check_figures  % each redrawn panel against the published one in figures/
```

`fetch_data`, `run_figures` and `check_figures` are in `scripts/reproduce/`. Without the
download, `run_figures` draws every panel except Figs. 2b, S2b and S4e, and warns about
those; Fig. S7c is never redrawn, because only the pipeline makes its features
([docs/figures.md](docs/figures.md)).

## Documentation

| Page | What it covers |
| --- | --- |
| [docs/contents.md](docs/contents.md) | what each folder and file holds |
| [docs/figures.md](docs/figures.md) | redrawing the figures and checking them against `figures/` |
| [docs/data.md](docs/data.md) | the source data and their sidecars; the Zenodo files and how to get them |
| [docs/core_analysis.md](docs/core_analysis.md) | the code behind the main results (Figs. 3b, 4a-g, 6c and 6f), and the Snakemake rule `core_analysis` that runs it |
| [docs/pipeline.md](docs/pipeline.md) | rerunning the pipeline from its inputs, the spatial null models, and reading its code |
| [external/README.md](external/README.md) | the bundled libraries, and BrainSpace |

## Use of AI

The analyses were designed and first implemented by the authors. The code in this
repository was then reorganized with Claude Code (Opus 5.5). With
it, the original scripts were restructured into the Snakemake pipeline (`scripts/process/`),
the analysis functions (`src/+sfc/`) and the figure scripts (`scripts/results/`), and most
of the comments, the provenance sidecars and this documentation were written. The authors
directed this work and checked the reorganized code against the original analysis.

## Licence

Code: MIT (`LICENSE`). Data in `data/` and the panels in `figures/`: CC BY 4.0
(`LICENSE-data`), with credit to the third-party sources they derive from: the Allen Mouse
Brain Connectivity Atlas (Oh et al., 2014) through the voxel model of Knox et al. (2018) for
the structural connectivity; the Allen Mouse Brain Common Coordinate Framework v3 (Wang et
al., 2020) for areas and the topview; the T1w/T2w ratio and gene-expression components of
Fulcher et al. (2019), the cell densities of Erö et al. (2018), the synapse densities of Zhu
et al. (2018) and the hierarchy scores of Harris et al. (2019); the Allen Brain Cell Atlas
(Yao et al., 2023); and the human structure-function data of Collins et al. (2024),
translated to the mouse with TransBrain (Huang et al., 2026). Full references and links:
`data/sources.csv`. Bundled libraries: their own licences (`external/README.md`). How to
cite: `CITATION.cff`.
