// Persisted run layout, manifest metadata, and parquet read/write helpers.

#pragma once

#include <cstdint>
#include <exception>
#include <optional>
#include <string>
#include <vector>

#include "celladmix/clustering.hpp"
#include "celladmix/pipeline.hpp"
#include "celladmix/types.hpp"
#include "celladmix/xenium.hpp"

namespace celladmix {

struct CellGeneCounts;

struct RunSourceFile {
  std::string role;
  std::string path;
  bool exists = false;
};

// Source-level metadata describing the raw input used for a run.
struct RunSourceInfo {
  std::string type;
  std::string path;
  bool used_parquet = false;
  std::vector<RunSourceFile> files;
};

// Canonical file layout for a persisted run directory.
struct RunPaths {
  std::string root_dir;
  std::string run_json;
  std::string factors_parquet;
  std::string cells_parquet;
  std::string molecules_parquet;
  std::string training_rows_parquet;
  std::string scores_dir;
  std::string corrected_dir;
};

// Storage controls for persisted parquet outputs.
struct RunStorageOptions {
  double tile_size = 100.0;
  int parquet_row_group_size = 65536;
  // Rows of the blocks of whole cells in which a store-backed fit scores,
  // labels and writes its molecules. Every block starts a row group of the
  // run's molecules.parquet, so the value is part of the layout of that file.
  std::int64_t molecule_block_rows = 512 * 1024;
};

// Compact NMF restart diagnostics stored with persisted runs. Stability
// values are matched gene-ownership correlations (see nmf_stability.hpp);
// stability_metric records which definition produced them.
struct NmfRunDiagnostics {
  double final_objective = 0.0;
  unsigned int selected_seed = 1;
  int selected_run = 0;
  std::vector<double> candidate_final_objectives;
  std::vector<double> candidate_best_match_correlations;
  std::vector<double> selected_factor_stability;
  double candidate_final_objective_mean = 0.0;
  double candidate_final_objective_sd = 0.0;
  double candidate_best_match_correlation_mean = 0.0;
  std::string stability_metric = "ownership_matched";
  int stability_comparison_runs = 0;
  int stable_factor_count = 0;
  double stability_threshold = 0.0;
};

struct SparseNmfResult;

// Copy multirun diagnostics from a fit result into manifest form.
NmfRunDiagnostics nmf_diagnostics_from_fit(const SparseNmfResult& fit);

// Top-level manifest describing one persisted run.
struct RunManifest {
  std::string format_version = "0.2";
  std::string package_version;
  std::string annotation_hash;
  std::string run_type = "fit";
  // Fixed-profile runs: gene profiles were supplied rather than fitted;
  // fixed_profile_members counts the ensemble members they carry (the fixed
  // profiles plus any supplied member pool; 0 when none).
  bool fixed_profiles = false;
  int fixed_profile_members = 0;
  RunSourceInfo source;
  RunPaths paths;
  BasicPipelineOptions pipeline_options;
  RunStorageOptions storage_options;
  std::optional<std::string> analysis_crop;
  std::optional<std::string> parent_run;
  std::vector<std::string> genes;
  std::vector<double> nmf_gene_weights;
  NmfRunDiagnostics nmf_diagnostics;
  std::vector<std::string> crop_ids;
  double nmf_transform_target_row_sum = 0.0;
  std::size_t n_transcripts = 0;
  std::size_t n_cells = 0;
  std::size_t n_factors = 0;
  std::size_t n_training_rows = 0;
  bool has_z = false;
  bool has_qv = false;
  bool has_transcript_id = false;
  bool has_cell_type = false;
  bool has_sample_id = false;
  bool has_fov_id = false;
  bool has_nucleus_id = false;
  bool has_overlaps_nucleus = false;
  bool has_nucleus_distance = false;
  // Corrected runs: whether the run's removal file
  // (correction_removal.parquet, see write_run_removal_file) was written
  // with it, and otherwise why not. Both are written to run.json only for
  // corrected runs; a manifest without them reads as not written, with an
  // empty reason.
  bool removal_file_written = false;
  std::string removal_file_reason;
  // Corrected runs made by drawing a count-level removal from the molecules
  // (realize_run): the name of the draw (kCountDraw of count_removal.hpp)
  // and its seed, written to run.json as realization_draw and
  // realization_seed. The name identifies the procedure of the draw; it is
  // empty for every run that realize_run did not write, and a manifest
  // without it reads as empty.
  std::string realization_draw;
  std::uint64_t realization_seed = 0;
};

// Filtering options for loading subsets back from persisted run artifacts.
struct RunLoadOptions {
  std::optional<std::string> crop_id;
  std::optional<CropBox> region;
  int sample_n = -1;
  unsigned int seed = 1U;
  // When >= 0, molecule labels are replaced by this ensemble member's
  // labels (see ensure_ensemble_labels), matched per molecule by obs id.
  int ensemble_member = -1;
};

// In-memory representation of a run reloaded from parquet outputs.
struct RunData {
  RunManifest manifest;
  CellTable cells;
  TranscriptTable transcripts;
  std::vector<std::int64_t> obs_ids;
  std::vector<int> labels;
  std::vector<double> factor_margin;
  std::vector<std::string> transcript_crop_ids;
};

// Minimal fitted-run data needed by bridge scoring. This avoids loading gene
// strings, factor margins, and other molecule columns that bridge tests do not
// use.
struct BridgeRunData {
  RunManifest manifest;
  CellTable cells;
  TranscriptTable transcripts;
  std::vector<int> labels;
};

// Minimal run subset needed to rebuild sampled-training NCV report sidecars.
struct TrainingRunData {
  RunManifest manifest;
  CellTable cells;
  TranscriptTable transcripts;
  std::vector<std::int64_t> obs_ids;
  std::vector<int> labels;
  std::vector<double> factor_margin;
  std::vector<int> training_query_indices;
  std::vector<std::int64_t> training_obs_ids;
};

// Derive the standard file layout for a run rooted at one directory.
RunPaths make_run_paths(const std::string& root_dir);

// Return the per-cell correction summary path for a corrected run.
std::string correction_summary_parquet_path(const std::string& run_path_or_dir);

// Persist one basic fit run to disk and return its manifest.
RunManifest write_basic_run(
    const std::string& root_dir,
    const RunSourceInfo& source,
    const TranscriptTable& table,
    const BasicPipelineResult& fit,
    const BasicPipelineOptions& pipeline_options,
    const RunStorageOptions& storage_options = {},
    const std::optional<std::string>& analysis_crop = std::nullopt,
    const std::vector<std::string>* transcript_crop_ids = nullptr,
    const CellTable* source_cells = nullptr);

// Serialize a run manifest to its JSON metadata file.
void write_manifest_json(const RunManifest& manifest);

// Read run metadata from a run directory or its run.json path.
RunManifest read_run_manifest(const std::string& path_or_dir);

// Load the persisted cell summary table for a run.
CellTable load_run_cells(const std::string& path_or_dir);

// Load the persisted list of observation ids used for NMF training rows.
std::vector<std::int64_t> load_run_training_obs_ids(const std::string& path_or_dir);

// Reload persisted transcript, cell, and label data from a run.
RunData load_run_data(
    const std::string& path_or_dir,
    const RunLoadOptions& options = {});

// Aggregate persisted run molecules into sparse cell-by-gene counts. Without
// a crop or region filter the molecules are read by row groups on
// num_threads threads and counted stretch by stretch
// (collect_run_cell_gene_counts); with a filter they are counted in one
// pass with a table per cell.
CellCountMatrix collect_run_counts(
    const std::string& path_or_dir,
    const RunLoadOptions& options = {},
    int num_threads = 1);

// Load only numeric molecule columns required for bridge scoring.
BridgeRunData load_run_bridge_data(
    const std::string& path_or_dir,
    const RunLoadOptions& options = {});

// Load only molecules from cells containing sampled training observations.
TrainingRunData load_run_training_cell_data(const std::string& path_or_dir);

// Persist a corrected child run derived from a parent run and keep mask.
// With removal_file, the run's removal file is written into root_dir after
// the run (write_run_removal_file, on one thread); without it, an existing
// one is removed. The returned manifest records the outcome.
RunManifest write_corrected_run(
    const std::string& root_dir,
    const std::string& parent_run_path_or_dir,
    const RunData& run_data,
    const std::vector<bool>& keep_mask,
    bool removal_file = true);

// Removal rules and options for correcting a persisted run (correct_run).
struct RunCorrectionOptions {
  // One entry per rule: the zero-based factor, the target cell type, and the
  // ensemble member whose labeling the rule uses (-1, or rule_members empty,
  // for the run's own labels). A molecule is removed by a member when its
  // label under that member and its cell's type match one of the member's
  // rules; it is removed from the corrected run when at least min_votes
  // members remove it.
  std::vector<int> factors;
  std::vector<std::string> target_cell_types;
  std::vector<int> rule_members;
  int min_votes = 1;

  // Optional annotation (cell identifier, cell type) replacing the stored
  // cell types; pairs with an empty identifier or label are skipped and the
  // first label of a repeated identifier is used. Cells absent from a
  // non-empty annotation have the empty cell type. When
  // annotation_sets_molecule_types is false, the per-cell rows of
  // correction_summary.parquet whose annotated type is empty take the
  // stored type of the cell instead.
  std::vector<std::string> annotation_cell_ids;
  std::vector<std::string> annotation_labels;
  bool annotation_sets_molecule_types = true;

  // Optional limit per cell and gene (see limit_removal in count_removal.hpp).
  bool limit = false;
  std::vector<std::string> limit_cell_ids;
  std::vector<std::string> limit_genes;
  std::vector<double> limit_amounts;
  double limit_scale = 1.0;
  unsigned int limit_seed = 0U;

  // Optional draw of a count-level removal (realize_run), in place of
  // rules: in every cell and gene the amount, rounded at random, is taken
  // from the cell's molecules of the gene in the order of the molecule file
  // (see count_removal.hpp). draw_counts holds the counts of this run (its
  // cells and genes, in the order of the run's cell table and gene list)
  // and draw_amounts one amount per count entry, cell after cell in the
  // order of the cells. Both must outlive the call.
  const CellGeneCounts* draw_counts = nullptr;
  const std::vector<double>* draw_amounts = nullptr;
  std::uint64_t draw_seed = 0;

  // Molecules held in memory at once (about 80 bytes each) while rows are
  // put into the tile order of molecules.parquet; larger runs are written in
  // several passes, each reading only the parent row groups whose tiles fall
  // in the range being written.
  std::size_t max_buffered_molecules = std::size_t(1) << 24;

  // Threads that read the molecules (for the votes of the members and for
  // the writing). The corrected run does not depend on their number.
  int num_threads = 1;

  // Write the corrected run's removal file into out_dir after the run
  // (write_run_removal_file, on num_threads threads); false removes an
  // existing one.
  bool removal_file = true;
};

struct RunCorrectionResult {
  RunManifest manifest;
  std::int64_t n_molecules = 0;
  std::int64_t n_removed = 0;
  int n_members = 0;
  int min_votes = 1;
  // Molecules removed by exactly k + 1 members, k = 0 .. n_members - 1.
  std::vector<std::int64_t> vote_histogram;
  bool limited = false;
  double limit_amount_molecules = 0.0;
  std::int64_t limit_cap_molecules = 0;
  std::int64_t limit_restored = 0;
  // With a draw: the summed amounts of the entries, and the molecules the
  // rounded amounts ask for (those removed, n_removed).
  bool drawn = false;
  double draw_amount_molecules = 0.0;
};

// Apply removal rules to a persisted run and write the corrected child run
// (same files as write_corrected_run). Molecules are read from the parent's
// molecules.parquet in row groups; per molecule only a keep bit is held,
// plus a bounded buffer of output rows.
RunCorrectionResult correct_run(
    const std::string& run_path_or_dir,
    const std::string& out_dir,
    const RunCorrectionOptions& options);

// A molecule-level correction from the count-level removal of a generative
// model: in every cell and gene the amount of the removal, rounded at
// random, is drawn from the cell's molecules of that gene, and the
// corrected run is written as correct_run writes it. The molecules are read
// by row groups; what is held is the counts of the run (8 bytes per count
// entry: those given when they are the run's own, else collected from the
// run), one amount per entry, a keep bit per molecule and a bounded buffer
// of output rows. model_counts and removal are those of the model (the
// removal aligned with the entries of the counts); cells and genes are
// matched with the run's by identifier and name. The amounts are realized
// on the run whose molecules the model counted: the call stops, before
// anything is written, when a cell and gene holds another number of
// molecules in the run than in the counts of the model. The result does not
// depend on the number of threads; the manifest of the run records the draw.
RunCorrectionResult realize_run(
    const std::string& run_path_or_dir,
    const std::string& out_dir,
    const CellGeneCounts& model_counts,
    const std::vector<double>& amounts,
    std::uint64_t seed,
    bool removal_file = true,
    int num_threads = 1);

// --- Molecules a stored correction removed ---
//
// A corrected run stores the molecules it kept. The obs_id column of its
// molecules.parquet holds, for each kept molecule, the row of the molecule in
// the molecules.parquet of the run it was derived from (its parent run). The
// obs_id column of a fit run written from an input store holds the row of the
// molecule in the store's molecules.parquet, and the obs_id column of the
// store holds the molecule's position in the input: its zero-based rank among
// the rows of the source file that the store kept, in file order. Following
// these columns from a corrected run back to its input store tells, for every
// molecule of the input, whether the correction kept it, removed it, or never
// saw it because the fit did not include it.

struct CorrectionRemovalOptions {
  // Directory of the run the correction was derived from. Empty: the parent
  // recorded in the corrected run's run.json, or, when that directory does
  // not exist (the runs were moved), the directory two levels above the
  // corrected run, where the standard layout <run>/corrected/<name> places
  // it. Corrected runs further up a chain are resolved the same way.
  std::string parent_run;
  // Input store the fit run was built from. Empty: the store recorded among
  // the fit run's source files, or, when that directory does not exist, the
  // input_store directory next to the fit run's runs directory
  // (<output_dir>/runs/<run> and <output_dir>/input_store).
  std::string input_store;
  // Order of the returned states: "input" indexes molecules by their
  // position in the input (the store's obs_id), "store" by row of the
  // store's molecules.parquet (molecules grouped by cell).
  std::string order = "input";
  // Threads that read the row groups of the obs_id columns.
  int num_threads = 1;
};

struct CorrectionRemoval {
  std::string corrected_run;  // absolute directories of the runs and store used
  std::string fit_run;
  std::string input_store;
  std::string order;
  // Runs from the corrected run to the fit run, inclusive; 2 for a
  // correction of a fit run.
  int chain_length = 0;
  // One state per molecule of the input store, in the requested order:
  // 1 kept by the correction, 0 removed by it, -1 not part of the fit run
  // (for example outside the fit's analysis crop).
  std::vector<std::int8_t> state;
  std::int64_t n_kept = 0;
  std::int64_t n_removed = 0;
  std::int64_t n_outside = 0;
};

// Read which molecules of the input a corrected run removed. Only the obs_id
// columns of the runs and the store are read, row group by row group;
// nothing is recomputed. Throws when the run is not a corrected run, a run
// or the store cannot be found, or the obs_id columns are inconsistent
// (repeated or out-of-range rows).
CorrectionRemoval read_correction_removal(
    const std::string& corrected_run_path_or_dir,
    const CorrectionRemovalOptions& options = {});

// --- The states of a correction by row of the source file ---
//
// read_correction_removal gives the states by position in the input. A tool
// that reads the source molecule file itself (the transcript file of a
// Xenium bundle, a tabular molecule file) needs them by row of that file:
// read_correction_source_rows returns one state per row, 1 kept by the
// correction, 0 removed by it, -1 not seen by it (the row is not a molecule
// of the input store, or the molecule was not part of the fit run). The rows
// of the file that the store holds come from the store
// (read_input_store_source_rows in input_store.hpp).
//
// A removal file holds the same result in one Parquet file that can be read
// without the runs and the store: a column `state` (int8) with one row per
// row of the source file, and, under the key "celladmix_removal" of the
// file's key-value metadata, a JSON object with the fields of
// CorrectionSourceRows other than the states (format "celladmix_removal/1").
// read_correction_source_rows accepts the directory of a corrected run or a
// removal file.
//
// Every correction writes the removal file of its corrected run into the
// run's directory as correction_removal.parquet (write_run_removal_file).
// read_correction_source_rows, given the directory of a corrected run and
// none of the options parent_run, input_store and source_file, answers from
// that file when it records as many kept molecules as the run's
// molecules.parquet holds and, when the runs and the store can be found,
// the correction_id of the runs; otherwise it reads the runs. A corrected
// run copied without its fit run and store is thereby read from its file.

struct CorrectionSourceRowsOptions {
  // As in CorrectionRemovalOptions; used when the path is a corrected run.
  std::string parent_run;
  std::string input_store;
  // The source molecule file, for an input store that does not record which
  // rows it holds and whose file is no longer at the recorded path
  // (InputStoreSourceRowsOptions::source_file).
  std::string source_file;
  // false: only describe the correction and the source file; no states are
  // read. The counts are then known only for a removal file, and the number
  // of rows of the source file only when the file or the store records it.
  bool states = true;
  int num_threads = 1;
};

struct CorrectionSourceRows {
  // "runs" when read from a corrected run, "file" when read from a removal
  // file, and the absolute path that was read.
  std::string origin;
  std::string path;

  // The correction. correction_id is a 64-bit FNV-1a hash (16 hexadecimal
  // digits) over the sizes and content signatures of the molecules.parquet
  // of every run from the corrected run to the fit run and of the input
  // store; it does not depend on where the runs are, and a removal file
  // carries the id of the runs it was written from. The directories are
  // those used when the states were derived.
  std::string correction_id;
  std::string correction_name;  // directory name of the corrected run
  std::string corrected_run;
  std::string fit_run;
  std::string input_store;
  int chain_length = 0;
  // How the rows of the source file that the store holds were obtained:
  // "stored" or "replayed" (InputStoreSourceRows::origin); empty when no
  // states were read from runs.
  std::string source_rows_origin;

  // The source molecule file: path (as recorded by the store, or as given),
  // file name, size in bytes, content signature
  // (input_file_content_signature) and number of rows. Size 0, an empty
  // signature and -1 rows stand for values that are not known.
  std::string source_file;
  std::string source_name;
  std::uint64_t source_size = 0;
  std::string source_signature;
  std::int64_t n_source_rows = -1;

  // One state per row of the source file: 1 kept by the correction, 0
  // removed by it, -1 not seen by it; the counts of the three states (-1
  // when not known); and the 64-bit FNV-1a hash (16 hexadecimal digits) of
  // the states as bytes (0x01, 0x00, 0xFF) in row order.
  bool has_states = false;
  std::vector<std::int8_t> state;
  std::int64_t n_kept = -1;
  std::int64_t n_removed = -1;
  std::int64_t n_not_seen = -1;
  std::string state_digest;
};

// Read the states of a correction by row of the source file, from the
// directory of a corrected run or from a removal file. Throws as
// read_correction_removal and read_input_store_source_rows do, and when a
// removal file is not one, or its states do not have the recorded digest.
CorrectionSourceRows read_correction_source_rows(
    const std::string& corrected_run_or_removal_file,
    const CorrectionSourceRowsOptions& options = {});

// Write a removal file (see above). The result must hold a state of 1, 0 or
// -1 for every row of the source file; the counts and the digest written are
// computed from these states. The file is written under a temporary name and
// renamed.
void write_correction_removal_file(const CorrectionSourceRows& rows, const std::string& path);

// The removal file of a corrected run, in the run's directory.
inline constexpr const char* kRunRemovalFileName = "correction_removal.parquet";
std::string run_removal_file_path(const std::string& run_path_or_dir);

struct RunRemovalFileOutcome {
  bool written = false;
  std::string path;    // the file, when written
  std::string reason;  // why no file was written; empty when one was
};

// Write the removal file of a corrected run into the run's directory and
// record the outcome in its run.json (removal_file_written,
// removal_file_reason). The states are read from the runs and the store
// (read_correction_source_rows with the store given). The file is written
// only when the store records the rows of its source file
// (source_rows.parquet); they are not derived from the source file here.
// Nothing throws: when write is false, the fit run or the store cannot be
// found, the store does not record its rows, or a step fails, no file (and
// no temporary file) is left, an existing file of that name included, and
// the reason is returned. When an error stops the making of the file, the
// reason is removal_file_error_reason() of that error and a line starting
// with "[WARNING]" on the standard error repeats it.
RunRemovalFileOutcome write_run_removal_file(
    const std::string& corrected_run_path_or_dir,
    bool write = true,
    int num_threads = 1);

// The reason recorded when an error stopped the making of a removal file:
// kRemovalFileErrorPrefix followed by the error's message; when memory ran
// out (std::bad_alloc, in any of the num_threads threads), a statement that
// names the number of threads.
inline constexpr const char* kRemovalFileErrorPrefix = "error while making the removal file: ";
std::string removal_file_error_reason(const std::exception_ptr& error, int num_threads);

// --- Positions of factor molecules within their cells ---

// One labeling of a run (the run's own labels, or an ensemble member's) and
// the cell types to group by.
struct FactorPositionOptions {
  // -1 for the run's own labels, otherwise the ensemble member whose
  // persisted labels (ensure_ensemble_labels) are used.
  int ensemble_member = -1;
  // Optional annotation (cell identifier, cell type) replacing the stored
  // cell types, as in RunCorrectionOptions; cells absent from a non-empty
  // annotation are left out.
  std::vector<std::string> annotation_cell_ids;
  std::vector<std::string> annotation_labels;
  // Reuse and write the table cached in the run's scores directory.
  bool use_cache = true;
  // Threads that decode the row groups of the molecule file.
  int num_threads = 1;
};

// Per (cell type, factor) statistics of the molecules labeled with the
// factor in cells of the type: their number, the share of them flagged
// overlaps_nucleus, the same share for all molecules of the type, and their
// mean relative distance from the cell centroid (the molecule's distance
// from its cell's centroid in x and y divided by the mean distance of all
// molecules of the same cell; cells whose molecules all sit at the centroid
// are left out of the mean). Rows are sorted by cell type and factor and
// cover the pairs with at least one molecule. Nuclear shares are NaN when
// molecules.parquet has no overlaps_nucleus column.
struct FactorPositionStats {
  bool has_overlaps_nucleus = false;
  bool from_cache = false;
  std::vector<std::string> cell_type;
  std::vector<int> factor;  // zero-based label
  std::vector<std::int64_t> n_molecules;
  std::vector<double> nuclear_fraction;
  std::vector<std::int64_t> type_n_molecules;
  std::vector<double> type_nuclear_fraction;
  std::vector<double> relative_distance;
};

// Compute the statistics by streaming molecules.parquet (and the member's
// label file) in row groups; cell centroids are those of cells.parquet. The
// table is cached per labeling under the run's scores directory with a key
// built from the cell types in use and the molecule, cell and label files.
// With the cache in use, the pass over the molecules also computes and
// caches the tables of the run's other labelings (its own labels and every
// member with persisted labels) that are not cached yet.
FactorPositionStats factor_position_stats(
    const std::string& run_path_or_dir,
    const FactorPositionOptions& options = {});

// Path of the cached statistics of one labeling (-1: the run's own labels).
std::string factor_position_stats_cache_path(
    const std::string& run_path_or_dir,
    int ensemble_member);

// --- Ensemble member pool (per-restart factorizations and labelings) ---

// Path of the persisted restart-H pool inside a run directory.
std::string ensemble_h_parquet_path(const std::string& run_path_or_dir);
// Path of one member's persisted molecule labels.
std::string ensemble_labels_parquet_path(
    const std::string& run_path_or_dir,
    int member);

// Persist the restart member pool as full-gene-space H matrices.
void write_ensemble_h_parquet(
    const std::string& path,
    const std::vector<DenseMatrix>& candidate_h,
    int row_group_size);

// Load the restart member pool; empty when the run has none persisted.
std::vector<DenseMatrix> load_ensemble_h(const std::string& run_path_or_dir);

// Number of members whose molecule labels are already persisted.
int ensemble_member_count(const std::string& run_path_or_dir);

// Compute (or reuse) molecule labels for restarts in the member pool and
// persist them aligned row-for-row with molecules.parquet. The molecules are
// read, projected and smoothed in blocks of about four million rows, the
// pending members of a block side by side on the given threads (at most
// half as many members as threads at a time), and the labels are written as
// they are computed, so memory does not grow with the size of the run (a
// block holds one score matrix of rows x factors doubles per member labeled
// at a time). Members are taken
// in the order the ensemble correction uses them: the selected restart
// first, then the others by index; max_members limits the work to the first
// max_members of that order (0 or less: every member). Returns the size of
// the member pool (0 when the run carries none).
int ensure_ensemble_labels(
    const std::string& run_path_or_dir,
    int num_threads,
    int max_members = 0);

// One member's molecule labels keyed by obs id (ascending, for lookup).
struct EnsembleMemberLabels {
  std::vector<std::int64_t> obs_ids;
  std::vector<int> labels;
  int label_for(std::int64_t obs_id) const;
};
EnsembleMemberLabels load_ensemble_member_labels(
    const std::string& run_path_or_dir,
    int member);

// Cell-by-factor molecule fractions under one member's labeling; rows
// follow cells.parquet order, columns are factors.
DenseMatrix ensemble_member_cell_fractions(
    const std::string& run_path_or_dir,
    int member,
    int num_threads = 1);

}  // namespace celladmix
