# Libraries

The libraries below are bundled here. Only the files that the analysis and figure code
reach are included (MATLAB's dependency analysis of the figure scripts and the pipeline).
They are unchanged and stay under each library's own licence. `setup_sfc.m` puts them on
the MATLAB path.

| Folder | Source | Version | Licence | Used for |
| --- | --- | --- | --- | --- |
| `brainReg/` | <https://github.com/RuixLi/brainReg> (an author's library) | commit f4be6f7 | MIT (`brainReg/LICENSE`) | registration of the imaging field of view to the CCFv3 topview |
| `nrrd-matlab/` | <https://github.com/RuixLi/nrrd-matlab> (an author's library) | commit 8f6df0f | MIT (`nrrd-matlab/LICENSE`) | reading NRRD volumes of the Allen Mouse Brain Connectivity Atlas |
| `sciColorMap/` | <https://github.com/RuixLi/sciColorMap> (an author's library) | commit 47957ef | MIT (`sciColorMap/LICENSE`) | colour maps (viridis, magma, plasma, kindlmann and others) |
| `ccf_streamline/` | an author's code | as in this repository | MIT (`ccf_streamline/LICENSE`, the repository's licence) | `topview_project.m` projects CCFv3 volumes onto the dorsal topview; `topview_100.mat` holds the projection at 100 um, derived from the Allen Mouse Brain Common Coordinate Framework v3 (Wang et al., 2020; Allen Institute for Brain Science) |
| `tol_colors/` | `TolCM.mat`: the seven colours of Paul Tol's "vibrant" qualitative scheme (P. Tol, Colour schemes, SRON technical note SRON/EPS/TN/09-002; <https://personal.sron.nl/~pault/>) | - | colour values, credited to their author (`tol_colors/README.md`) | colours of the figures |

## BrainSpace (not included)

The pipeline also uses BrainSpace (Vos de Wael et al., 2020, *Communications Biology* 3,
103; <https://github.com/MICA-MNI/BrainSpace>; BSD 3-Clause licence). It computes the
functional gradients (normalized angle kernel, PCA), and `sfc.compute_mem`, used for the
Moran spatial nulls, needs its surface functions. The figure scripts do not use it, so
redrawing the figures does not need it.

To rerun the pipeline, clone BrainSpace into `external/BrainSpace` at the version the
analysis used:

```sh
git clone https://github.com/MICA-MNI/BrainSpace external/BrainSpace
git -C external/BrainSpace checkout 8730de88ae32c4f88eeaf16ef2a6e53c5c32dc34
```

`setup_sfc.m` adds `external/BrainSpace/matlab` and its subfolders to the path when the
folder is there. Git ignores the folder.
