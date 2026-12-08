# Redrawing the figures

In MATLAB, from the repository folder:

```matlab
setup_sfc
fetch_data      % optional, only for the panels that need the Zenodo files (below)
run_figures     % or run_figures(["fig_3","sfig_6"]) for some figures
check_figures   % or check_figures('Figures', ["fig_3","sfig_6"])
```

Each figure script (`scripts/results/make_fig_1.m` ... `make_sfig_7.m`) draws its panels
from `data/final` into `figures/rebuilt/<figure>/`. `run_figures` (in `scripts/reproduce/`)
runs each in a workspace of its own and returns a table of what was drawn.

## Panels that are not always redrawn

Fig. 2b (the SC and FC matrices), Fig. S2b and Fig. S4e need the Zenodo data.

Fig. S7c needs a rerun of `export_sfig_7.m` of the pipeline ([pipeline.md](pipeline.md)).

Schematic panels and panels reproduced from other work (for example Figs. 1b,
3a and 5a-b) are not drawn by the scripts.

## Checking a redraw

`check_figures` compares each redrawn PNG with the published one in `figures/`. A panel
passes when it is identical, or when it has the same size and differs in at most 0.01% of
its values: MATLAB does not draw thousands of overlapping markers identically every time,
so dense scatter plots differ by up to about 0.003% between two drawings of the same data.
