---
name: celladmix-core-cpp
description: The C++ core of cellAdmix-core - the main headers and what each does, the run store layout on disk (manifest and parquet files), the NMF variants with their objectives and feature spaces, how the R and Python bindings call the core, and how to add and run C++ tests. Use when reading or changing code under include/, src/, or tests/.
---

Use this skill when a task touches the C++ implementation: changing an algorithm, adding a core function and exposing it to R or Python, reading or writing run artifacts, or adding a unit test. The code is in `include/celladmix/` and `src/`; the bindings are `r/src/bindings.cpp` (Rcpp) and `python/src/celladmix/_core_bindings.cpp` (pybind11); tests are in `tests/`. Build instructions are in `docs/install.md` and the `celladmix-overview` skill.

## Headers and what they do

Data model and utilities:
- `types.hpp`: `TranscriptTable` (molecule rows with coordinates, genes, cell ids, optional z, qv, cell types, sample and FOV ids, nucleus flags; `finalize()` builds gene and cell dictionaries), `CellTable`, centroid helpers, `kCelladmixVersion` (equal to `CELLADMIX_VERSION`).
- `version.hpp`: `CELLADMIX_VERSION`, the one place the package version is written (CMake, the Python metadata and `kCelladmixVersion` read it; `r/DESCRIPTION` and `vcpkg.json` repeat it and CMake checks that they agree).
- `interface.hpp`: the declared interface for other tools (`CELLADMIX_INTERFACE_VERSION`, `version()`, `interface_version()`, and the input store manifest, file content signature, reader of the source rows a store holds, Xenium feature classification, correction removal readers and removal file writer it re-exports); see `docs/interface.md`. Every other header is internal.
- `matrix.hpp`: `DenseMatrix` (row-major) and `SparseRowMatrix` (CSR) with small linear-algebra helpers.
- `spatial.hpp`: exact molecule k-nearest-neighbor index (nanoflann) used by neighborhood construction and smoothing. `hnsw.hpp`: approximate neighbors for cell and report UMAPs.
- `graph.hpp`: within-cell molecule kNN graph, iterative-conditional-modes label smoothing, `assign_factors_per_cell` (with prebuilt `CellGraphs` for ensemble members).

Loaders and stores:
- `xenium.hpp`: manifest parsing, `load_xenium_bundle`, crop boxes, control-feature classification (`xenium_is_biological_feature`).
- `tabular.hpp`, `tabular_mask.hpp`: `TabularSourceSpec` column mapping, CSV/Parquet loading, TIFF mask reading and cell assignment.
- `input_store.hpp`: `build_xenium_input_store`, `build_tabular_input_store` (a streamed build holds the molecules in block-grown columns in reading order, orders them by cell with a counting sort, derives the cell-gene counts from that order and writes `molecules.parquet` in pieces; positions are 64-bit), manifest and paths, block-wise molecule access (`load_input_store_molecule_range`, `load_input_store_cell_offsets`), counts and cells loaders (`CellCountMatrix` has a 64-bit row pointer; `load_input_store_counts` reads the file by row groups), and `read_input_store_source_rows`, which tells for every row of the source molecule file whether the store holds it (from the store's `source_rows.parquet`, or for a Xenium Parquet store without it by applying the recorded row filters and the gene list to the transcript file and checking that the store's molecules are reproduced). The scan of a Parquet transcript file parses its row groups on `num_threads` threads (strings examined once per dictionary entry of a batch) and gives cells, genes and molecules their indices in file order on the collecting thread, so the store files are byte-identical on any thread count; the Parquet encoding is done by one thread. `InputStoreMoleculeReader` keeps `molecules.parquet` open for reads of row ranges (one per thread; the footer of a whole section describes tens of thousands of row groups and is read once).
- `run_store.hpp`: persisted run layout, `RunManifest`, `write_basic_run`, `write_corrected_run`, `load_run_data`, `collect_run_counts`, ensemble member pool and labels (`write_ensemble_h_parquet`, `ensure_ensemble_labels`, `load_ensemble_member_labels`), position statistics per cell type and factor (`factor_position_stats`), streaming rule correction (`correct_run`), and `read_correction_removal`, which follows the `obs_id` columns from a corrected run (rows of its parent run) through the fit run (rows of the input store) to the store (positions in the input) and returns a kept/removed/outside state per input molecule; `read_correction_source_rows` gives the states per row of the source molecule file (from a corrected run or a removal file) with the size, content signature and row count of that file and the correction's id, and `write_correction_removal_file` writes them as one Parquet file (column `state`, record under the metadata key `celladmix_removal`). `correct_run` (`RunCorrectionOptions::removal_file`, default true) and `write_corrected_run` (trailing `removal_file = true`) end with `write_run_removal_file`, which writes that file into the corrected run as `correction_removal.parquet` when the store holds `source_rows.parquet` (never replaying the source file), never throws, removes a stale file whenever it writes none, and records `removal_file_written` / `removal_file_reason` in run.json; `read_correction_source_rows(<corrected run>)` without `parent_run`, `input_store`, `source_file` answers from that file when its `n_kept` matches the run's molecules.parquet and its `correction_id` matches the chain (when the chain resolves).
- `run_stream.hpp`: passes over a run's `molecules.parquet` by row group, decoded on several threads and reduced in row order (so floating-point sums keep the order of the rows), with 64-bit rows: the per-cell summary of the molecule table (`run_cell_summary`, cached as `scores/cell_molecule_summary.parquet`), molecules per cell and factor (`run_cell_factor_counts`), the largest factor label of a labeling (`run_labeling_max_label`, from which the membrane test on sampled cells takes its number of factors), the molecules of chosen cells (`CellMoleculeSubset`, `make_run_cell_molecule_loader`), ensemble member labels by blocks (`write_ensemble_member_labels`, `label_block_end`), position accumulators for several labelings (`accumulate_factor_positions`; a thread holds the molecule file and one label file at a time, and `factor_position_stats` leaves out a label file of another member that cannot be used), row-group arithmetic (`RowGroupLayout`, `row_groups_for_ranges`) and the size check of tables indexed by int (`require_molecule_table_capacity`, `kMaxTableMolecules`). The whole-table loaders of `run_store.hpp` (`load_run_data`, `load_run_bridge_data`) raise that error above 2^31 - 1 molecules.
- `cell_gene_counts.hpp`: `CellGeneCounts`, the counts of cells by genes held by cell in 8 bytes per nonzero entry (32-bit gene index, 32-bit count, a 64-bit begin and end per cell; the cells' entries lie in the order of the molecule file), collected from a run by row groups without a structure per molecule (`collect_run_cell_gene_counts`; `collect_run_counts` without a filter is built on it) or from an input store (`collect_store_cell_gene_counts`), with the sums the admixture audit takes on several threads: `cell_totals`, `gene_sums_over_cells` (per gene over a set of cells), `gene_set_sums_by_cell` (a gene set in each of some cells). The sums are accumulated as integers, so they do not depend on order or thread count. Both bindings keep a handle to it (Python `_core.CellGeneCounts`, R an external pointer, `r/R/counts.R`) and take the audit's sums there; the audit's statistics stay in each binding's code.
- `run_scoring.hpp`: `score_bridge_run` and `score_membrane_run`, the entry points both bindings call: candidates from the cell summary, molecules of the sampled cells from the loader, the table of all (filtered) molecules only for a crop or region filter and for `molecule_global` bridge candidates. `CELLADMIX_SCORE_WHOLE_TABLE` (environment, tests only) selects the table for every score; `CELLADMIX_LABEL_BLOCK_ROWS` sets the rows per block of member labeling (default 4 x 2^20, fixed because on runs not stored cell by cell the labels depend on where blocks end).

Factorization and labeling:
- `ncv.hpp`: neighborhood composition vectors (`NcvOptions`: `k = 20`, `within_cell`, `include_self`), the KL feature transform (`make_ncv_feature_transform`), projections of rows or gene loadings onto fixed factors.
- `nmf_euclidean.hpp`: weighted least-squares NMF (`weighted_nmf`, `WeightedNmfOptions`), multirun selection, member pool, `weighted_ls_usages_fixed_h`.
- `nmf_kl.hpp`: sparse NMF with KL or Euclidean loss (`sparse_nmf`, `SparseNmfOptions`: `init_mode`, `loss_mode`, `h_l1_penalty`, `h_diversity_penalty`), `order_nmf_factors_by_training_importance`. KL restarts run side by side, each on its share of the threads; one restart adds its sums in the order of one thread (objective terms in entry order, the H numerator column by column in ascending row order), so a fit is the same on any thread count.
- `nmf_stability.hpp`: ownership profiles, Hungarian matching, `match_factor_profiles`, `matched_ownership_stability`, `kStableFactorThreshold = 0.3`.
- `pipeline_common.hpp`: `resolve_auto_ncv_k`, `resolve_molecule_scoring`, `is_weighted_ls_variant`, `align_profiles_to_genes`, conversion of weighted LS results to the common `SparseNmfResult`.
- `pipeline.hpp`: `BasicPipelineOptions` (`ncv_k`, `rank`, `graph_k = 10`, `same_label_ratio = 5`, `nmf_iterations = 150`, `nmf_n_runs`, `nmf_init`, `nmf_variant = "ls_nmf"`, `molecule_scoring = "gene_loadings"`, `nmf_train_max_rows`, `nmf_min_molecules = 10`, `seed`, `training_cell_strata`, `training_scope_cell_types`, `nmf_fixed_h`, `nmf_fixed_h_members`, `annotation_hash`), `run_basic_pipeline` on an in-memory table, `apply_removal_rule`, `build_cell_gene_counts`.
- `pipeline_store.hpp`: `run_basic_pipeline_store` (the production path: processes the input store by cell blocks and writes the run; training rows are sampled and addressed as 64-bit store rows, `sample_store_training_rows`), `training_loss_under_profiles`. The sampled training matrix is built cell by cell from ranges of the store read on the threads (`build_store_training_ncv`, no table of the sampled cells); the molecule blocks are scored and labeled several at a time and written in block order (`RunStorageOptions::molecule_block_rows` sets the block size, which is part of the layout of the run's `molecules.parquet`).
- `parallel.hpp`: `parallelize_on_demand`, a thread loop that hands out tasks in chunks as threads become free; used where tasks differ widely in cost (pair scoring, the placements of the bridge null). `ordered_parallel`, which runs tasks on several threads and passes their results to the calling thread in task order: the pattern for every pass whose output depends on the order of the rows (row groups decoded in parallel, sums, indices and files produced in order).

Scoring, audit model, and auxiliary analyses:
- `bridge.hpp` (`BridgeTestOptions`, `run_bridge_test`), `membrane.hpp` (`Image2D`, `MembraneImageOptions`, `MembraneTestOptions`, `run_membrane_test`, stain window reading), `coherence.hpp` (`CoherenceTestOptions`, `run_coherence_test`). `run_bridge_test` and `run_membrane_test` each have two forms with equal results: on a table of all molecules, and on a per-cell summary (`BridgeCellSummary`, `MembraneCellSummary`) with a `CellMoleculeLoader` that supplies the molecules of the sampled cells (bridge: `cell_center` candidates only; the null first draws every replacement source cell from the cell factor fractions, then loads their molecules). Struct defaults differ from the binding defaults in two places (bridge `candidate_mode = "molecule_global"`, `max_cells_per_type_pair = 200`); the R and Python wrappers pass `"cell_center"` and 400, so change user-facing defaults in the bindings.
- `clustering.hpp`: cell clustering and UMAP for provisional annotations, `cell_neighbor_type_counts`, `cell_nearest_type_distance` (used by the native-factor check and the audit).
- `generative.hpp`: `GenerativeOptions`, `GenerativePairSpec`, `GenerativeResult`, `fit_generative` (the per-target-type Poisson mixture of `docs/generative.md`), `pava_increasing`.
- `domains.hpp` (tissue domains from cell positions and annotations), `simulation.hpp` (`simulate_nsclc_admixture` synthetic data for tests), `report_embedding.hpp` (training-molecule UMAP sidecar), `workflow.hpp` (table subsetting, `summarize_cells`).

Vendored header libraries under `include/`: aarand, irlba, kmeans, knncolle, subpar, umappp, `third_party/hnswlib`, `third_party/nanoflann.hpp` (see `THIRD_PARTY.md`).

## Run store layout

`make_run_paths(root)` defines a run directory:

```
<run>/run.json                 RunManifest (format_version "0.2", package_version, run_type "fit" or
                               corrected, annotation_hash, fixed_profiles, fixed_profile_members,
                               source, paths, pipeline_options, storage_options, genes,
                               nmf_gene_weights, nmf_diagnostics, n_transcripts, n_cells, n_factors,
                               n_training_rows, has_* column flags, parent_run, removal_file_written
                               and removal_file_reason for corrected runs)
<run>/factors.parquet          gene loadings per factor
<run>/cells.parquet            per-cell summary: dominant factor, factor fractions, counts, centroid
<run>/molecules.parquet        molecule rows with zero-based factor label and margin, tiled by tile_size
<run>/training_rows.parquet    ids of the sampled neighborhood training rows
<run>/ensemble_h.parquet       restart member pool (one full-gene-space H per restart)
<run>/ensemble_labels_m<k>.parquet   member k's labels aligned row-for-row with molecules.parquet
<run>/scores/                  score outputs written by the bindings
<run>/corrected/<name>/        corrected child run (same layout, plus correction_summary.parquet,
                               correction_removal.parquet, vote statistics in run.json)
```

The input store (`input_store.hpp`): `store.json`, `genes.parquet`, `cells.parquet`, `cell_gene_counts.parquet`, `molecules.parquet`, `cell_offsets.parquet`, `source_rows.parquet` (one boolean per row of the source molecule file). Parquet is read and written through Arrow; `RunStorageOptions` sets `tile_size` (100) and `parquet_row_group_size` (65536). `RunLoadOptions.ensemble_member >= 0` swaps molecule labels for a member's when loading a run for scoring.

## NMF variants

`nmf_variant` selects both the objective and the feature space of the training rows:

| variant | objective | training features | molecule potentials |
|---|---|---|---|
| `ls_nmf` | weighted least squares (`weighted_nmf`, inverse column-frequency gene weights) | raw neighborhood counts | gene loadings (default `molecule_scoring`) |
| `kl` | generalized KL divergence (`sparse_nmf`, `loss_mode = "kl"`) | raw counts | gene loadings; `ncv_projection` solves fixed-H KL per molecule |
| `sqrt_kl` | KL | square-root transformed counts (`make_ncv_feature_transform`) | as above |
| `invsqrt_kl` | KL | counts scaled per gene by inverse square-root prevalence; weights stored in `nmf_gene_weights`, row sums rescaled to `nmf_transform_target_row_sum` | as above |

`is_weighted_ls_variant()` is true only for `ls_nmf`. Fixed-profile runs (`nmf_fixed_h` non-empty) skip factorization, label against the given profiles in order, and store `nmf_fixed_h_members` as member pool with the fixed profiles as member 0. All multirun results are converted to `SparseNmfResult`, so downstream code sees one shape (`h`, `w`, `candidate_h` pool, stability fields).

## How the bindings call the core

- R: `r/src/bindings.cpp` exports `.Call` entry points named `_cellAdmixCore_celladmix_*` (store building, `celladmix_fit_store_run`, `celladmix_bridge_scores_run`, `celladmix_membrane_scores_run`, `celladmix_coherence_scores_run`, `celladmix_correct_run`, `celladmix_ensemble_prepare`, `celladmix_ensemble_member_fractions`, `celladmix_fit_generative`, `celladmix_match_factors`, `celladmix_training_loss`, collectors for cells, counts, transcripts, and summaries). `r/R/native.R` wraps them; `r/R/api.R` adds defaults and R-side tables; the R6 classes in `r/R/*.R` sit on top. `r/src/Makevars` compiles `../../src/*.cpp` with `-I../../include`, so a core change needs `R CMD INSTALL r`.
- Python: `_core_bindings.cpp` defines the `celladmix._core` module (`build_xenium_store`, `fit_store`, `score_bridge`, `score_membrane`, `correct_run`, `ensemble_prepare`, `ensemble_h`, `ensemble_member_fractions`, `fit_generative`, `match_factors`, `training_loss`, `cluster_store_counts`, `cluster_counts_matrix`, `cluster_run_counts`, `cluster_factors`, `cell_neighbor_type_counts`, `cell_nearest_type_distance`, `collect_counts`, `collect_input_store_counts`, `read_run_manifest`, `read_input_store_manifest`, `read_correction_removal`, `read_correction_source_rows`, `write_correction_removal_file`, `load_run_cells_path`, `training_strata_for_cells`, `core_version`, `interface_version`). Keyword defaults live in the `py::arg(...) = ...` lists. scikit-build-core builds it via the top-level CMake with `CELLADMIX_BUILD_PYTHON=ON` (`python/pyproject.toml`), so a core change needs `pip install -e python --no-build-isolation`.
- Both bindings pass the annotation as parallel `cell_ids`/`labels` vectors at scoring time, so a stored run can be scored against different labels without refitting. Rule-level logic (rule derivation, native-factor check, ensemble member rules, audit statistics) is implemented in R and Python separately; keep the two in step when changing either.

Adding a core function: declare it in the matching header, implement it in `src/`, add it to `add_library(celladmix_core ...)` in `CMakeLists.txt` and to `CORE_SOURCES` in `r/src/Makevars` if it is a new file, export it in both bindings, and document it.

## Tests

`tests/test_framework.hpp` is a minimal registry: `TEST_CASE("name") { ... }` registers a function; assertions are `REQUIRE(cond)`, `REQUIRE_NEAR(a, b, tol)`, `REQUIRE_EQ/GT/GE/LT/LE`. `tests/test_main.cpp` runs every registered case, prints `[PASS]`/`[FAIL]`, and returns nonzero on failure. Test files: `test_association`, `test_bridge`, `test_clustering`, `test_correction` (streaming correction against the in-memory reference, and the correction removal reader), `test_count_removal`, `test_generative`, `test_graph`, `test_membrane`, `test_ncv`, `test_nmf`, `test_nmf_stability`, `test_position_stats`, `test_run_store`, `test_run_stream` (the row-group passes and the scores on sampled cells against tables of all molecules, exact equality; 64-bit row arithmetic), `test_simulation`, `test_source_rows`, `test_tabular`, `test_workflow`, `test_xenium`. Most build a small dataset with `simulate_nsclc_admixture()` and write to a temporary directory.

To add a test, create or extend a `tests/test_<topic>.cpp`, include `"test_framework.hpp"` and the headers under test, and list a new file in `add_executable(celladmix_core_tests ...)` in `CMakeLists.txt`. Build and run:

```bash
cmake --preset tests && cmake --build --preset tests -j8
ctest --preset tests                 # or: build/tests/celladmix_core_tests
```

The binary has no case filter; it runs all registered cases. `ctest` also runs `celladmix_install_consumer`, which installs the core into `build/tests/install_consumer_test/prefix` and builds and runs `tests/install_consumer` against it with `find_package(celladmix CONFIG)` (target `celladmix::core`). CI (`.github/workflows/`) builds the core on Ubuntu, macOS, and Windows, and runs the tests plus R and Python install smoke jobs on Ubuntu.
