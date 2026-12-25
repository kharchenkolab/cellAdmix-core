// Normalized source-store access for clustering and fit entrypoints.

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "celladmix/clustering.hpp"
#include "celladmix/tabular.hpp"
#include "celladmix/types.hpp"
#include "celladmix/xenium.hpp"

namespace celladmix {

struct InputStoreManifest {
  std::string format_version = "0.2";
  std::string root_dir;
  std::string source_type;
  std::string store_mode;
  std::string source_path;
  // Absolute path, size and modification time of each source file.
  std::string source_fingerprint;
  // Name (relative to the bundle directory), size and a content hash of
  // each source file; independent of the location and the file times.
  std::string source_signature;
  std::string filter_signature;
  bool has_molecules = false;
  bool has_molecule_rows = false;
  bool has_cell_gene_counts = false;
  bool has_cell_offsets = false;
  bool has_spatial_tiles = false;
  bool has_labels = false;
  bool has_factor_scores = false;
  std::size_t n_molecules = 0;
  std::size_t n_cells = 0;
  std::size_t n_genes = 0;
  bool has_z = true;
  bool has_qv = false;
  bool has_transcript_id = false;
  bool has_cell_type = false;
  bool has_sample_id = false;
  bool has_fov_id = false;
  bool has_overlaps_nucleus = false;
  bool has_nucleus_distance = false;
  // The file that holds the molecule rows of the source (the transcript file
  // of a Xenium bundle, the molecule table of a tabular source): its path
  // when the store was built, its size in bytes, its content signature
  // (input_file_content_signature) and its number of rows. Empty or zero in
  // a store that does not record them.
  std::string molecule_source_file;
  std::uint64_t molecule_source_size = 0;
  std::string molecule_source_signature;
  std::int64_t n_source_rows = 0;
  // Whether source_rows.parquet is present: for every row of the molecule
  // file, whether the store holds it as a molecule.
  bool has_source_rows = false;
};

struct InputStorePaths {
  std::string root_dir;
  std::string manifest_json;
  std::string genes_parquet;
  std::string cells_parquet;
  std::string counts_parquet;
  std::string molecules_parquet;
  std::string cell_offsets_parquet;
  std::string source_rows_parquet;
};

struct InputStoreBuildOptions {
  std::string store_dir;
  bool materialize_molecules = true;
  bool force = false;
  int num_threads = 1;
  int parquet_row_group_size = 65536;
  // Receives one-line notices about the reuse of an existing store and the
  // reason for each rebuild of one; when unset, the load options' progress
  // callback receives them.
  std::function<void(const std::string&)> notice;
};

struct InputStoreData {
  InputStoreManifest manifest;
  TranscriptTable transcripts;
  CellTable cells;
  std::vector<std::string> transcript_crop_ids;
};

struct InputStoreCellOffset {
  int cell_idx = 0;
  std::int64_t start = -1;
  std::int64_t end = -1;
};

struct InputStoreMoleculeBlock {
  std::vector<std::int64_t> row_index;
  std::vector<std::int64_t> obs_id;
  std::vector<int> cell_idx;
  std::vector<int> gene_idx;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<double> qv;
  std::vector<int> overlaps_nucleus;
  std::vector<double> nucleus_distance;
  std::vector<std::string> crop_id;

  std::size_t size() const { return x.size(); }
};

InputStorePaths make_input_store_paths(const std::string& root_dir);

InputStoreManifest read_input_store_manifest(const std::string& store_dir);

// Content signature of one file, independent of its location and times:
// "full:<hash>" for files under 1 MiB (hash of the whole file),
// "parquet-footer:<hash>" for larger Parquet files (hash of the footer, which
// holds the file metadata with the row-group offsets and column statistics),
// and "head-tail:<hash>" for other large files (hash of the first and last
// 4 MiB). The hash is 64-bit FNV-1a. The file size is recorded separately.
std::string input_file_content_signature(const std::string& path);

// --- Rows of the source file that a store holds ---
//
// The molecules of a store are the rows of the source molecule file that
// passed the store's filters. A molecule's position in the input (the obs_id
// column of the store's molecules.parquet) is its zero-based rank among those
// rows, in file order. A row of the source file is counted from zero: the
// rows of a Parquet file in file order; the records of a delimited text file
// after the header, empty lines not counted.
//
// A store built from a Xenium transcript file or from a tabular molecule
// file that is read as a stream records the rows it kept in
// source_rows.parquet (one boolean column in_store, one row per row of the
// source file). For a store of a Xenium Parquet transcript file without that
// record, the rows are derived by applying the store's recorded row filters
// (crops, minimum quality value, unassigned molecules, cell filter) and its
// gene list (genes.parquet, the recorded result of the feature
// classification and the gene filter) to the transcript file in file order.
// The derived rows are accepted only when they reproduce the store: the same
// number of molecules, and the same gene and cell at every position in the
// input.

struct InputStoreSourceRowsOptions {
  // The molecule file to read when the rows have to be derived and the file
  // is no longer at the path the store recorded. Its size (and content
  // signature, when the store recorded one) must equal the recorded one.
  std::string source_file;
  // Threads that read row groups when the rows are derived.
  int num_threads = 1;
  // false: only describe the molecule file as far as the store records it;
  // no rows are read or derived (in_store stays empty, origin stays empty,
  // and n_source_rows is -1 when the store does not record it).
  bool rows = true;
};

struct InputStoreSourceRows {
  std::string store_dir;
  // The molecule file: the path recorded by the store, or the given file when
  // the rows were derived from it; its file name, size in bytes (0 when the
  // store does not record it) and content signature (empty when the store
  // does not record it).
  std::string source_file;
  std::string source_name;
  std::uint64_t source_size = 0;
  std::string source_signature;
  std::int64_t n_source_rows = 0;
  std::int64_t n_molecules = 0;
  // "stored" when read from source_rows.parquet, "replayed" when derived
  // from the molecule file.
  std::string origin;
  // One entry per row of the molecule file: whether the store holds the row.
  // The molecule at position p of the input is the p-th row marked here.
  std::vector<bool> in_store;
};

// Read which rows of the source molecule file an input store holds. Throws
// when the store records no source rows and they cannot be derived (the
// store was not built from a Xenium Parquet transcript file, the file is
// not found or is not the recorded one, or the derived rows do not
// reproduce the store).
InputStoreSourceRows read_input_store_source_rows(
    const std::string& store_dir,
    const InputStoreSourceRowsOptions& options = {});

InputStoreManifest build_xenium_input_store(
    const std::string& manifest_path_or_dir,
    const XeniumLoadOptions& load_options,
    const InputStoreBuildOptions& store_options);

InputStoreManifest build_tabular_input_store(
    const TabularSourceSpec& source,
    const TabularLoadOptions& load_options,
    const InputStoreBuildOptions& store_options);

// The row groups of the count file are read on num_threads threads; the
// matrix does not depend on their number.
CellCountMatrix load_input_store_counts(const std::string& store_dir, int num_threads = 1);

// Per-cell counts of the control features of a Xenium-layout bundle
// (negative control probes and codewords, unassigned and blank codewords,
// genomic controls), read under the same filters as the genes (crops,
// minimum QV, cell filter) and never part of the gene matrix, with the
// cells' areas from cells.parquet (NaN when the bundle has none), and the
// molecules in cells of each control feature with its class.
struct CellControlCounts {
  std::vector<std::string> cell_ids;
  std::vector<std::string> classes;
  std::vector<std::vector<int>> counts;  // per class, per cell
  std::vector<std::string> features;
  std::vector<std::string> feature_classes;
  std::vector<long long> feature_molecules;
  std::vector<double> cell_area;
  std::vector<double> nucleus_area;
};

CellControlCounts load_xenium_cell_controls(
    const std::string& manifest_path_or_dir,
    const XeniumLoadOptions& load_options);

std::vector<InputStoreCellOffset> load_input_store_cell_offsets(const std::string& store_dir);

InputStoreMoleculeBlock load_input_store_molecule_range(
    const std::string& store_dir,
    std::int64_t start,
    std::int64_t end);

// molecules.parquet of an input store kept open for reading ranges of its
// rows. The file of a whole section holds tens of thousands of row groups,
// and opening it reads the description of every one of them: a step that
// reads many ranges keeps one reader per thread, so that each read costs its
// range only. A reader belongs to one thread at a time.
class InputStoreMoleculeReader {
 public:
  // use_threads: decode the columns of a range on Arrow's thread pool. The
  // readers of several worker threads pass false.
  explicit InputStoreMoleculeReader(const std::string& store_dir, bool use_threads = true);
  // A further reader of the same file, for another thread; it shares the
  // description of the file that `other` has read.
  InputStoreMoleculeReader(const InputStoreMoleculeReader& other, bool use_threads);
  InputStoreMoleculeReader(InputStoreMoleculeReader&&) noexcept;
  ~InputStoreMoleculeReader();

  // Rows of the file.
  std::int64_t n_rows() const;
  // Rows [start, end) with every stored column, as
  // load_input_store_molecule_range gives them.
  InputStoreMoleculeBlock read(std::int64_t start, std::int64_t end);
  // Rows [start, end) with the cell, the gene and the position only; the
  // other columns of the block stay empty.
  InputStoreMoleculeBlock read_positions(std::int64_t start, std::int64_t end);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

// Load molecule coordinates and encoded ids without expanding per-row strings.
InputStoreData load_input_store_numeric_data(const std::string& store_dir);

InputStoreData load_input_store_data(const std::string& store_dir);

// Load only the cell table from a normalized input store.
CellTable load_input_store_cells(const std::string& store_dir);

}  // namespace celladmix
