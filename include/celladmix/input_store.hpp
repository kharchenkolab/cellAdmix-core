// Normalized source-store access for clustering and fit entrypoints.

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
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
};

struct InputStorePaths {
  std::string root_dir;
  std::string manifest_json;
  std::string genes_parquet;
  std::string cells_parquet;
  std::string counts_parquet;
  std::string molecules_parquet;
  std::string cell_offsets_parquet;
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

InputStoreManifest build_xenium_input_store(
    const std::string& manifest_path_or_dir,
    const XeniumLoadOptions& load_options,
    const InputStoreBuildOptions& store_options);

InputStoreManifest build_tabular_input_store(
    const TabularSourceSpec& source,
    const TabularLoadOptions& load_options,
    const InputStoreBuildOptions& store_options);

CellCountMatrix load_input_store_counts(const std::string& store_dir);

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

// Load molecule coordinates and encoded ids without expanding per-row strings.
InputStoreData load_input_store_numeric_data(const std::string& store_dir);

InputStoreData load_input_store_data(const std::string& store_dir);

// Load only the cell table from a normalized input store.
CellTable load_input_store_cells(const std::string& store_dir);

}  // namespace celladmix
