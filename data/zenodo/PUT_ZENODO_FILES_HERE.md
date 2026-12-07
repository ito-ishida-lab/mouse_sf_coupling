# Put the Zenodo files here

Use this folder if you download the large data files from the Zenodo record yourself, for
example because `fetch_data` cannot reach Zenodo from MATLAB. The main README gives the
record's DOI.

1. Download these files of the record into this folder:
   - `sc_matrix.mat`
   - `fc_matrix.mat`
   - `fc_matrix_cux2_rbp4.mat`
   - `fc_matrix_movement_regression.mat`
   - `celltype_maps.mat` (not needed to redraw the figures; it goes to `data/interim`,
     where the pipeline reads it)

   The record's other files are not needed here. `cortex_areas.mat` is already in the
   repository, and `README.md`, `SHA256SUMS` and the `.json` files describe the record.
2. In MATLAB, from the repository folder, run `setup_sfc` and then `fetch_data`.

`fetch_data` checks each file's size and SHA-256 against `data/zenodo_files.csv`. It then
moves the file to its place, which the column `project_path` of that list gives. A file
that fails the check stays here, and `fetch_data` reports it.

Git ignores everything in this folder except this note.
