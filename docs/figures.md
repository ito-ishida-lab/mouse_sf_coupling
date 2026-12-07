# Redrawing the figures

In MATLAB, from the repository folder:

```matlab
setup_sfc
fetch_data      % only for the panels that need the Zenodo files (below)
run_figures     % or run_figures(["fig_3","sfig_6"]) for some figures
check_figures   % or check_figures('Figures', ["fig_3","sfig_6"])
```

Each figure script (`scripts/results/make_fig_1.m` ... `make_sfig_7.m`) draws its panels
from `data/final` into `figures/rebuilt/<figure>/`. `run_figures` (in `scripts/reproduce/`)
runs each in a workspace of its own and returns a table of what was drawn.

## Panels that are not always redrawn

Three panels are drawn from files of the Zenodo record: Fig. 2b (the SC and FC matrices),
Fig. S2b and Fig. S4e. Without those files, `run_figures` still draws all 13 figures: the
script skips each of these panels with a warning that names the missing file, and the table
`run_figures` returns lists them.

Fig. S7c is never redrawn here. It draws three features computed from the SC (Euclidean
distance, path length and communicability), which only the pipeline makes
(`export_sfig_7.m`, 255 MB); they are not shipped. Its published PNGs are in
`figures/sfig7/`.

`check_figures` counts the PNGs of these panels as "input missing" (3 for Fig. S7c, and 5
more without the download) and checks the others.

The figure scripts here differ from the scripts as run for the article in comments, in the
folder they write to, in the lines that skip these panels (`sfc.has_files`; Fig. S7d
now sets a colour-bar option that section C set before it; the scripts as run had all their
inputs), in what they write: here only the PNGs of the published panels, where the
scripts as run also wrote PDF, SVG and `.fig` files, standalone colour bars, versions of
labelled plots without their labels, and other versions of some panels that the article
does not use (the lines that drew these versions are kept, commented out), and in the x and
y axis labels of the plotted panels, which they add (lines with `xlabel` and `ylabel` only).

## Checking a redraw

`check_figures` compares each redrawn PNG with the published one in `figures/`. A panel
passes when it is identical, or when it has the same size and differs in at most 0.01% of
its values: MATLAB does not draw thousands of overlapping markers identically every time,
so dense scatter plots differ by up to about 0.003% between two drawings of the same data.

A drawn PNG without a published one would be counted as "no reference"; the scripts here
draw none. Schematic panels and panels reproduced from other work (for example Figs. 1b,
3a and 5a-b) are not drawn by the scripts.

## Finding a panel

`figures/<figure>/panels.json` lists each PNG of the folder with its panel letter, as in the
section comments of the figure script (`%% B: ...`), and what it shows; `needs` lists the
files a panel is drawn from that this repository does not hold.

The plotted panels carry x and y axis labels, worded as in the article. Legends, panel
titles and the statistics printed above some panels are in the article only; they were
added when the figures were assembled. The PNGs in `figures/` are the panels as these
scripts draw them, labels included, so they are the reference `check_figures` compares
with.
