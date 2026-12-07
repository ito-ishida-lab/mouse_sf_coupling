# Pipeline from the inputs to data/final, Figures 1-6, Tables S1-S4 and Figs. S1-S7
#
# Run from the project root:
#   snakemake --cores 2 --resources mem_gb=48 --rerun-triggers params input code
# With another set of paths (a file that "extends" configs/paths.json):
#   snakemake ... --config paths=configs/paths_local.json
#
# Every path comes from configs/paths.json (or the file given as paths=), which
# sfc.paths reads the same way. Each MATLAB step runs headless through
# sfc.run_step with only code folders on the MATLAB path. A rule reruns when
# its script changes: the script's SHA-256 is a parameter of the rule.

import csv
import hashlib
import json
import subprocess
from pathlib import Path

PATHS = config.get("paths", "configs/paths.json")
MATLAB = config.get("matlab", r"C:\Program Files\MATLAB\R2023a\bin\matlab.exe")


def read_paths(file):
    with open(file) as fh:
        cfg = json.load(fh)
    if "extends" in cfg:
        base = read_paths(cfg["extends"])
        for part in ("roots", "files"):
            base[part].update(cfg.get(part, {}))
        cfg = base
    return cfg


def resolve(cfg):
    roots = cfg["roots"]

    def one(value):
        if isinstance(value, list):
            return [one(v) for v in value]
        for name, root in roots.items():
            value = value.replace("{" + name + "}", root)
        assert "{" not in value, f"unknown root in {value}"
        return value

    return roots, {key: one(value) for key, value in cfg["files"].items()}


ROOT, F = resolve(read_paths(PATHS))

with open(F["scan_table"], newline="") as fh:
    SESSIONS = [ROOT["sessions"] + "/" + Path(row["source_path"]).name for row in csv.DictReader(fh)]
with open(F["layer_scan_table"], newline="") as fh:
    LAYER_SESSIONS = [ROOT["layer_sessions"] + "/" + Path(row["source_path"]).name for row in csv.DictReader(fh)]
with open(F["movement_scan_table"], newline="") as fh:
    MOVEMENT_SESSIONS = [ROOT["movement_sessions"] + "/" + Path(row["source_path"]).name for row in csv.DictReader(fh)]


def sha256(file):
    return hashlib.sha256(Path(file).read_bytes()).hexdigest()


def script(name):
    return f"scripts/process/{name}.m"


def matlab(name, log):
    """Run scripts/process/<name>.m through sfc.run_step; its output goes to log."""
    command = f"addpath('src'); sfc.run_step('{name}','{PATHS}')"
    with open(log, "w") as fh:
        subprocess.run([MATLAB, "-batch", command], check=True, stdout=fh, stderr=subprocess.STDOUT)


def logfile(rule):
    return ROOT["run"] + f"/snakemake/{rule}.log"

FIG1 = [F[k] for k in ("fig1_model_pd", "fig1_traces", "fig1_roi", "fig1_fc_maps", "fig1_split_half", "fig1_numbers")]
FIG2 = [F[k] for k in ("fig2_example_maps", "fig2_scatter", "fig2_split_half", "fig2_loso", "fig2_profiles", "fig2_points", "fig2_models", "fig2_numbers")]
FIG4 = [F[k] for k in ("fig4_values", "fig4_genes", "fig4_numbers")]
FIG3 = [F[k] for k in ("fig3_coupling_map", "fig3_split_half", "fig3_loso", "fig3_agreement", "fig3_layer_r2", "fig3_layer_maps", "fig3_numbers")]
FIG5 = [F[k] for k in ("fig5_maps", "fig5_coupling", "fig5_ridge", "fig5_numbers")]
FIG6 = [F[k] for k in ("fig6_maps", "fig6_space", "fig6_coupling", "fig6_null", "fig6_individual", "fig6_human", "fig6_cross_species", "fig6_numbers")]
SHARED = [F["shared_sc"], F["shared_fc"], F["shared_areas"]]
TABLES = [F[k] for k in ("table_s1", "table_s2", "table_s3", "table_s4")]
MORAN = sha256("src/+sfc/moran_basis.m") + sha256("src/+sfc/moran_randomization.m")
SFIG1 = [F[k] for k in ("sfig1_recipes", "sfig1_pairs", "sfig1_maps", "sfig1_numbers")]
SFIG2 = [F[k] for k in ("sfig2_example_maps", "sfig2_fc_matrices", "sfig2_scatter", "sfig2_numbers")]
SFIG3 = [F[k] for k in ("sfig3_individual", "sfig3_maps", "sfig3_similarity", "sfig3_null", "sfig3_numbers")]
SFIG4 = [F[k] for k in ("sfig4_movement", "sfig4_traces", "sfig4_cvr2", "sfig4_fc", "sfig4_r2", "sfig4_coupling", "sfig4_maps", "sfig4_numbers")]
SFIG5 = [F[k] for k in ("sfig5_genes", "sfig5_numbers")]
SFIG6 = [F[k] for k in ("sfig6_maps", "sfig6_lambda", "sfig6_coupling", "sfig6_individual", "sfig6_splits", "sfig6_example", "sfig6_null", "sfig6_numbers")]
SFIG7 = [F[k] for k in ("sfig7_maps", "sfig7_scatter", "sfig7_features", "sfig7_global", "sfig7_augmented", "sfig7_numbers")]
KNOX = [F["knox_nodes"], F["knox_weights"], F["knox_source_mask"], F["knox_target_mask"]]


rule all:
    input:
        SHARED, FIG1, FIG2, FIG3, FIG4, FIG5, FIG6, TABLES, SFIG1, SFIG2, SFIG3, SFIG4, SFIG5, SFIG6, SFIG7, F["manifest_index"], F["manifest_index_git"],


# The core analysis (docs/core_analysis.md; added for this repository, not part of the
# pipeline as run): the S-F coupling of each pixel (Fig. 3b), and its association with
# seven cortical properties (Figs. 4a-g), with the functional gradients (Fig. 6c), and
# of the mouse with the human S-F R2 (Fig. 6f). A target only: it writes nothing of its
# own. export_fig_6 writes all of Fig. 6, so this also runs the Moran spatial nulls
# that Fig. 6 needs (moran_surrogates, cross_species).
rule core_analysis:
    input: F["sc_fc_dist_rs"], FIG4, FIG6


rule cortex_index:
    input: F["topview"], F["area_colors"], F["area_modules"]
    output: F["cortex_index"]
    params: script=sha256(script("make_cortex_parcellation"))
    log: logfile("cortex_index")
    run: matlab("make_cortex_parcellation", log[0])


rule scmaps:
    input: KNOX, F["topview"]
    output: F["scmaps"]
    params: script=sha256(script("make_projection_density_maps"))
    resources: mem_gb=12
    log: logfile("scmaps")
    run: matlab("make_projection_density_maps", log[0])


rule scmat:
    input: F["scmaps"], F["cortex_index"], F["topview"], F["knox_source_mask"]
    output: F["scmat"]
    params: script=sha256(script("make_sc"))
    resources: mem_gb=8
    log: logfile("scmat")
    run: matlab("make_sc", log[0])


rule fcmat:
    input: SESSIONS, F["scan_table"], F["ccfd"], F["cortex_index"]
    output: F["fcmat"]
    params: script=sha256(script("make_fc"))
    resources: mem_gb=20
    log: logfile("fcmat")
    run: matlab("make_fc", log[0])


rule fcmaps_rs:
    input: SESSIONS, F["scan_table"], F["ccfd"], F["topview"], F["knox_source_mask"]
    output: F["fcmap_rois"], F["fcmaps_rs"]
    params: script=sha256(script("make_example_fc_maps"))
    resources: mem_gb=8
    log: logfile("fcmaps_rs")
    run: matlab("make_example_fc_maps", log[0])


rule cv_forward:
    input: F["scmat"], F["fcmat"], F["scan_table"], F["split_partitions"]
    output: F["cv_forward"], F["cv_forward_csv"], F["cv_forward_7fold_csv"]
    params: script=sha256(script("cal_sc_fc_cv_forward"))
    resources: mem_gb=12
    log: logfile("cv_forward")
    run: matlab("cal_sc_fc_cv_forward", log[0])


rule eud_hemisphere:
    input: F["scmat"], F["fcmat"], F["cortex_index"]
    output: F["eud_summary"], F["eud_panel_png"], F["eud_panel_pdf"]
    params: script=sha256(script("cal_fc_sc_along_distance"))
    resources: mem_gb=12
    log: logfile("eud_hemisphere")
    run: matlab("cal_fc_sc_along_distance", log[0])


rule shared:
    input: F["scmat"], F["fcmat"], F["cortex_index"]
    output: SHARED
    params: script=sha256(script("export_connectivity"))
    resources: mem_gb=10
    log: logfile("shared")
    run: matlab("export_connectivity", log[0])


rule fig1:
    input: KNOX, F["topview"], F["fig1_ambca"], F["example_session"], F["fcmaps_rs"], F["fcmap_rois"], F["fcmat"], F["scmat"], F["scan_table"]
    output: FIG1
    params: script=sha256(script("export_fig_1"))
    resources: mem_gb=12
    log: logfile("fig1")
    run: matlab("export_fig_1", log[0])


rule fig2:
    input: SHARED, F["scmaps"], F["fcmaps_rs"], F["fcmap_rois"], F["cv_forward"], F["eud_summary"]
    output: FIG2
    params: script=sha256(script("export_fig_2"))
    resources: mem_gb=8
    log: logfile("fig2")
    run: matlab("export_fig_2", log[0])


rule fcmat_layers:
    input: LAYER_SESSIONS, F["layer_scan_table"], F["ccfd"], F["cortex_index"]
    output: F["fcmat_cux"], F["fcmat_rbp"]
    params: script=sha256(script("make_fc_layers"))
    resources: mem_gb=12
    log: logfile("fcmat_layers")
    run: matlab("make_fc_layers", log[0])


rule sf_r2:
    input: F["scmat"], F["fcmat"]
    output: F["sf_r2"]
    params: script=sha256(script("cal_sf_r2"))
    resources: mem_gb=8
    log: logfile("sf_r2")
    run: matlab("cal_sf_r2", log[0])


rule sc_fc_dist:
    input: F["scmat"], F["fcmat"], F["cortex_index"], F["sf_r2"]
    output: F["sc_fc_dist_rs"]
    params: script=sha256(script("calc_sc_fc_distance"))
    resources: mem_gb=16
    log: logfile("sc_fc_dist")
    run: matlab("calc_sc_fc_distance", log[0])


rule sc_fc_dist_layers:
    input: F["scmat"], F["cortex_index"], F["fcmat_cux"], F["fcmat_rbp"]
    output: F["sc_fc_dist_cux"], F["sc_fc_dist_rbp"]
    params: script=sha256(script("calc_sc_fc_distance_layers"))
    resources: mem_gb=10
    log: logfile("sc_fc_dist_layers")
    run: matlab("calc_sc_fc_distance_layers", log[0])


COUPLING_INPUTS = [F["scmat"], F["fcmat"], F["cortex_index"], F["scan_table"]]
# the helpers shared by the three local coupling scripts rerun them when they change
COUPLING_HELPERS = sha256("src/+sfc/coupling_inputs.m") + sha256("src/+sfc/coupling_evaluate.m") + sha256("src/+sfc/coupling_validation.m")


rule local_coupling_baseline:
    input: COUPLING_INPUTS, F["sc_fc_dist_rs"], F["sf_r2"]
    output: F["local_coupling_baseline"]
    params: script=sha256(script("cal_local_coupling_baseline")), helpers=COUPLING_HELPERS
    resources: mem_gb=14
    log: logfile("local_coupling_baseline")
    run: matlab("cal_local_coupling_baseline", log[0])


rule local_coupling_loso:
    input: COUPLING_INPUTS
    output: F["local_coupling_loso"]
    params: script=sha256(script("cal_local_coupling_loso")), helpers=COUPLING_HELPERS
    resources: mem_gb=14
    log: logfile("local_coupling_loso")
    run: matlab("cal_local_coupling_loso", log[0])


rule local_coupling_splits:
    input: COUPLING_INPUTS
    output: F["local_coupling_splits"]
    params: script=sha256(script("cal_local_coupling_splits")), helpers=COUPLING_HELPERS
    resources: mem_gb=14
    log: logfile("local_coupling_splits")
    run: matlab("cal_local_coupling_splits", log[0])


rule fitting_layers:
    input: F["scmat"], F["fcmat"], F["fcmat_cux"], F["fcmat_rbp"]
    output: F["fitting_layers"]
    params: script=sha256(script("cal_sc_fc_fitting_layers"))
    resources: mem_gb=16
    log: logfile("fitting_layers")
    run: matlab("cal_sc_fc_fitting_layers", log[0])


rule fig3:
    input: F["shared_areas"], F["sc_fc_dist_rs"], F["sc_fc_dist_cux"], F["sc_fc_dist_rbp"], F["local_coupling_baseline"], F["local_coupling_loso"], F["local_coupling_splits"], F["fitting_layers"], F["scan_table"], F["layer_scan_table"]
    output: FIG3
    params: script=sha256(script("export_fig_3"))
    resources: mem_gb=4
    log: logfile("fig3")
    run: matlab("export_fig_3", log[0])


PHENOTYPE_RAW = [F[k] for k in ("t1t2_table", "cell_density", "synaptic_density", "hierarchy", "gene_pca")]


rule phenotype_inputs:
    input: F["cortex_index"], F["sc_fc_dist_rs"], PHENOTYPE_RAW
    output: F["phenotype_values"], F["phenotype_coverage"], F["phenotype_reproduction"]
    params: script=sha256(script("cal_coupling_phenotype_inputs")), helpers=sha256("src/+sfc/coupling_phenotype_inputs.m") + sha256("src/+sfc/coupling_phenotype_published.m")
    resources: mem_gb=4
    log: logfile("phenotype_inputs")
    run: matlab("cal_coupling_phenotype_inputs", log[0])


rule fig4:
    input: F["phenotype_reproduction"], F["sc_fc_dist_rs"], F["shared_areas"], F["gene_pca"]
    output: FIG4
    params: script=sha256(script("export_fig_4"))
    resources: mem_gb=4
    log: logfile("fig4")
    run: matlab("export_fig_4", log[0])


# Cell-type flat maps from the ABC atlas cell tables and interpolation weights
# (data/raw/abc_metadata and data/raw/abc_interpolation, from the ABC atlas
# through abc_atlas_access), exact categories; until 2026-11-17 the saved maps
# of data/raw.
rule celltype_flatmaps:
    input: F["abc_wmb10x_cells"], F["abc_zhuang_cells"], F["abc_zhuang_weights"], F["abc_merfish_cells"], F["abc_merfish_weights"], F["topview"]
    output: F["celltype_flat_zhuang"], F["celltype_flat_merfish"]
    params: script=sha256(script("make_celltype_flatmaps")), helpers=sha256("src/+sfc/celltype_flatmaps.m") + sha256("src/+sfc/abc_cell_table.m")
        + sha256("src/+sfc/celltype_categories.m") + sha256("external/ccf_streamline/topview_project.m")
    resources: mem_gb=32
    log: logfile("celltype_flatmaps")
    run: matlab("make_celltype_flatmaps", log[0])


rule celltype_maps:
    input: F["cortex_index"], F["celltype_flat_zhuang"], F["celltype_flat_merfish"], F["topview"]
    output: F["celltype_maps"]
    params: script=sha256(script("cal_celltype_maps")), helpers=sha256("src/+sfc/celltype_extract.m") + sha256("src/+sfc/topview_column_length.m")
    resources: mem_gb=8
    log: logfile("celltype_maps")
    run: matlab("cal_celltype_maps", log[0])


rule celltype_coupling:
    input: F["celltype_maps"], F["cortex_index"], F["sc_fc_dist_rs"]
    output: F["celltype_coupling"], F["celltype_coupling_csv"], F["celltype_ridge_csv"]
    params: script=sha256(script("cal_celltype_coupling")), helpers=sha256("src/+sfc/ridge_block_cv.m") + sha256("src/+sfc/moran_randomization.m") + sha256("src/+sfc/moran_basis.m")
    resources: mem_gb=16
    log: logfile("celltype_coupling")
    run: matlab("cal_celltype_coupling", log[0])


rule fig5:
    input: F["celltype_maps"], F["celltype_coupling"], F["celltype_coupling_csv"], F["celltype_ridge_csv"], F["sc_fc_dist_rs"], F["shared_areas"], F["topview"], F["celltype_flat_zhuang"]
    output: FIG5
    params: script=sha256(script("export_fig_5"))
    resources: mem_gb=4
    log: logfile("fig5")
    run: matlab("export_fig_5", log[0])


rule gradients:
    input: F["scmat"], F["fcmat"], F["cortex_index"], F["gradient_colors"]
    output: F["gradients_rs"], F["gradients_sc"]
    params: script=sha256(script("make_grads"))
    resources: mem_gb=16
    log: logfile("gradients")
    run: matlab("make_grads", log[0])


rule fig6:
    input: F["gradients_rs"], F["sc_fc_dist_rs"], F["cortex_index"], F["shared_areas"], F["scan_table"], F["human_atlas"], F["human_sfc_r2"], F["human2mouse_sfc_r2"], F["cross_species"]
    output: FIG6
    params: script=sha256(script("export_fig_6")), helpers=sha256("src/+sfc/moran_test.m") + sha256("src/+sfc/moran_randomization.m") + sha256("src/+sfc/moran_basis.m")
    resources: mem_gb=8
    log: logfile("fig6")
    run: matlab("export_fig_6", log[0])


rule table_s2:
    input: F["fig4_genes"], F["gene_nulls"]
    output: F["table_s2"]
    params: script=sha256(script("export_table_s2"))
    resources: mem_gb=2
    log: logfile("table_s2")
    run: matlab("export_table_s2", log[0])


rule moran_surrogates:
    input: F["cortex_index"], F["sc_fc_dist_rs"]
    output: F["moran_surrogates"]
    params: script=sha256(script("cal_moran_permutation")), helpers=MORAN + sha256("src/+sfc/pixel_coords.m")
    resources: mem_gb=24
    log: logfile("moran_surrogates")
    run: matlab("cal_moran_permutation", log[0])


rule phenotype_nulls:
    input: F["phenotype_reproduction"], F["cortex_index"], F["sc_fc_dist_rs"], F["moran_surrogates"], F["gene_pca"]
    output: F["phenotype_spatial_nulls"], F["gene_nulls"], F["phenotype_surrogates"]
    params: script=sha256(script("cal_coupling_phenotype_nulls")), helpers=MORAN + sha256("src/+sfc/perm_pvalue.m") + sha256("src/+sfc/spearman_stack.m") + sha256("src/+sfc/area_mean_matrix.m")
    resources: mem_gb=16
    log: logfile("phenotype_nulls")
    run: matlab("cal_coupling_phenotype_nulls", log[0])


rule phenotype_omission:
    input: F["phenotype_reproduction"], F["gene_pca"]
    output: F["phenotype_omission"], F["phenotype_omission_genes"]
    params: script=sha256(script("cal_coupling_phenotype_omission")), helpers=sha256("src/+sfc/loro.m") + sha256("src/+sfc/area_bootstrap.m")
    resources: mem_gb=4
    log: logfile("phenotype_omission")
    run: matlab("cal_coupling_phenotype_omission", log[0])


rule phenotype_covariates:
    input: F["phenotype_reproduction"], F["cortex_index"], F["gradients_rs"]
    output: F["phenotype_covariates_csv"], F["phenotype_covariates"]
    params: script=sha256(script("cal_coupling_phenotype_covariates")), helpers=sha256("src/+sfc/partial_assoc.m") + sha256("src/+sfc/module_dummies.m")
    resources: mem_gb=4
    log: logfile("phenotype_covariates")
    run: matlab("cal_coupling_phenotype_covariates", log[0])


rule morans_i:
    input: F["cortex_index"], F["sc_fc_dist_rs"], F["moran_surrogates"], F["phenotype_values"], F["phenotype_spatial_nulls"]
    output: F["morans_i"], F["morans_i_csv"], F["morans_i_areas"]
    params: script=sha256(script("cal_morans_i")), helpers=MORAN + sha256("src/+sfc/morans_i.m")
    resources: mem_gb=16
    log: logfile("morans_i")
    run: matlab("cal_morans_i", log[0])


rule cross_species:
    input: F["human2mouse_sfc_r2"], F["sc_fc_dist_rs"], F["cortex_index"], F["moran_surrogates"]
    output: F["cross_species"], F["cross_species_mat"]
    params: script=sha256(script("cal_cross_species_robustness")), helpers=MORAN + sha256("src/+sfc/loro.m") + sha256("src/+sfc/area_bootstrap.m")
    resources: mem_gb=16
    log: logfile("cross_species")
    run: matlab("cal_cross_species_robustness", log[0])


rule table_s1:
    input: F["phenotype_values"], F["phenotype_coverage"], F["phenotype_omission"], F["phenotype_reproduction"], F["cross_species"], F["cross_species_mat"], F["human2mouse_sfc_r2"]
    output: F["table_s1"]
    params: script=sha256(script("export_table_s1"))
    resources: mem_gb=2
    log: logfile("table_s1")
    run: matlab("export_table_s1", log[0])


rule table_s3:
    input: F["phenotype_spatial_nulls"], F["phenotype_omission"], F["morans_i_csv"]
    output: F["table_s3"]
    params: script=sha256(script("export_table_s3"))
    resources: mem_gb=2
    log: logfile("table_s3")
    run: matlab("export_table_s3", log[0])


rule table_s4:
    input: F["phenotype_covariates_csv"], F["phenotype_covariates"], F["phenotype_reproduction"]
    output: F["table_s4"]
    params: script=sha256(script("export_table_s4"))
    resources: mem_gb=2
    log: logfile("table_s4")
    run: matlab("export_table_s4", log[0])


rule sc_recipes:
    input: KNOX, F["topview"], F["scmat"], F["fcmat"], F["cortex_index"]
    output: F["sc_stability"]
    params: script=sha256(script("cal_sc_stability"))
    resources: mem_gb=16
    log: logfile("sc_recipes")
    run: matlab("cal_sc_stability", log[0])


rule sc_recipe_check:
    input: KNOX, F["topview"], F["scmat"], F["fcmat"], F["cortex_index"], F["sc_stability"], F["sc_fc_dist_rs"]
    output: F["sc_recipe_check"]
    params: script=sha256(script("cal_sc_fc_distance_recipe_check"))
    resources: mem_gb=16
    log: logfile("sc_recipe_check")
    run: matlab("cal_sc_fc_distance_recipe_check", log[0])


rule sc_recipe_similarity:
    input: KNOX, F["topview"], F["scmat"], F["fcmat"], F["cortex_index"], F["sc_stability"], F["sc_recipe_check"], F["sc_fc_dist_rs"]
    output: F["sc_recipe_similarity"]
    params: script=sha256(script("cal_sc_recipe_similarity"))
    resources: mem_gb=24   # the 26 SCs in memory (3 GB) and their log10 and ranks
    log: logfile("sc_recipe_similarity")
    run: matlab("cal_sc_recipe_similarity", log[0])


rule sfig1:
    input: F["sc_stability"], F["sc_recipe_similarity"], F["cortex_index"]
    output: SFIG1
    params: script=sha256(script("export_sfig_1"))
    resources: mem_gb=2
    log: logfile("sfig1")
    run: matlab("export_sfig_1", log[0])


rule fcmaps_layers:
    input: LAYER_SESSIONS, F["layer_scan_table"], F["ccfd"], F["topview"], F["fcmap_rois"]
    output: F["fcmaps_cux"], F["fcmaps_rbp"]
    params: script=sha256(script("make_example_fc_maps_layers"))
    resources: mem_gb=24   # loads whole sessions; ran out of memory beside other jobs at 8
    log: logfile("fcmaps_layers")
    run: matlab("make_example_fc_maps_layers", log[0])


rule sfig2:
    input: F["fcmaps_cux"], F["fcmaps_rbp"], F["fcmap_rois"], F["fcmat_cux"], F["fcmat_rbp"], F["shared_sc"], F["shared_fc"]
    output: SFIG2
    params: script=sha256(script("export_sfig_2"))
    resources: mem_gb=8
    log: logfile("sfig2")
    run: matlab("export_sfig_2", log[0])


rule sfig3:
    input: F["sc_fc_dist_rs"], F["sc_fc_dist_cux"], F["sc_fc_dist_rbp"], F["gradients_rs"], F["phenotype_reproduction"], F["cortex_index"], F["scan_table"]
    output: SFIG3
    params: script=sha256(script("export_sfig_3")), helpers=sha256("src/+sfc/moran_test.m") + sha256("src/+sfc/moran_randomization.m") + sha256("src/+sfc/moran_basis.m")
    resources: mem_gb=8
    log: logfile("sfig3")
    run: matlab("export_sfig_3", log[0])


rule fcmat_movement:
    input: MOVEMENT_SESSIONS, F["movement_scan_table"], F["cortex_index"]
    output: F["fcmat_spm"]
    params: script=sha256(script("make_fc_movement"))
    resources: mem_gb=16
    log: logfile("fcmat_movement")
    run: matlab("make_fc_movement", log[0])


rule sc_fc_dist_spm:
    input: F["fcmat_spm"], F["scmat"]
    output: F["sc_fc_dist_spm"]
    params: script=sha256(script("cal_sfc_full_vs_res"))
    resources: mem_gb=16
    log: logfile("sc_fc_dist_spm")
    run: matlab("cal_sfc_full_vs_res", log[0])


rule sfig4:
    input: F["movement_example"], F["fcmat_spm"], F["sc_fc_dist_spm"], F["cortex_index"]
    output: SFIG4
    params: script=sha256(script("export_sfig_4"))
    resources: mem_gb=12
    log: logfile("sfig4")
    run: matlab("export_sfig_4", log[0])


rule sfig5:
    input: F["fig4_genes"], F["table_s2"], F["table_s1"], F["phenotype_omission_genes"]
    output: SFIG5
    params: script=sha256(script("export_sfig_5"))
    resources: mem_gb=2
    log: logfile("sfig5")
    run: matlab("export_sfig_5", log[0])


rule gradient_splits:
    input: COUPLING_INPUTS, F["gradients_rs"], F["sc_fc_dist_rs"], F["moran_surrogates"], F["local_coupling_splits"]
    output: F["gradient_splits"]
    params: script=sha256(script("cal_gradient_coupling_splits")), helpers=COUPLING_HELPERS + MORAN + sha256("src/+sfc/moran_test.m")
    resources: mem_gb=16
    log: logfile("gradient_splits")
    run: matlab("cal_gradient_coupling_splits", log[0])


rule sfig6:
    input: F["gradients_rs"], F["gradients_sc"], F["sc_fc_dist_rs"], F["gradient_splits"], F["cortex_index"], F["scan_table"]
    output: SFIG6
    params: script=sha256(script("export_sfig_6")), helpers=MORAN + sha256("src/+sfc/moran_test.m")
    resources: mem_gb=8
    log: logfile("sfig6")
    run: matlab("export_sfig_6", log[0])


rule sfc_augmented:
    input: F["scmat"], F["fcmat"], F["cortex_index"], F["local_coupling_baseline"]
    output: F["sfc_augmented"]
    params: script=sha256(script("cal_sfc_augmented_r2")), helpers=sha256("src/+sfc/run_rect_sfc_cv.m") + sha256("src/+sfc/sc_shortest_paths.m") + sha256("src/+sfc/sc_communicability.m")
    resources: mem_gb=16
    log: logfile("sfc_augmented")
    run: matlab("cal_sfc_augmented_r2", log[0])


rule sfig7:
    input: F["sc_fc_dist_rs"], F["sfc_augmented"], F["scmat"], F["fcmat"], F["cortex_index"]
    output: SFIG7
    params: script=sha256(script("export_sfig_7")), helpers=sha256("src/+sfc/sc_shortest_paths.m") + sha256("src/+sfc/sc_communicability.m")
    resources: mem_gb=16
    log: logfile("sfig7")
    run: matlab("export_sfig_7", log[0])


rule manifest_index:
    input: SHARED, FIG1, FIG2, FIG3, FIG4, FIG5, FIG6, TABLES, SFIG1, SFIG2, SFIG3, SFIG4, SFIG5, SFIG6, SFIG7
    output: F["manifest_index"], F["manifest_index_git"]
    params: script=sha256(script("index_manifests"))
    log: logfile("manifest_index")
    run: matlab("index_manifests", log[0])
