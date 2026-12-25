#include "celladmix/run_store.hpp"

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <arrow/result.h>
#include <arrow/util/compression.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>
#include <parquet/statistics.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "celladmix/count_removal.hpp"
#include "celladmix/input_store.hpp"
#include "celladmix/graph.hpp"
#include "celladmix/ncv.hpp"
#include "celladmix/nmf_kl.hpp"
#include "celladmix/parallel.hpp"
#include "celladmix/pipeline_common.hpp"
#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/run_stream.hpp"
#include "celladmix/version.hpp"
#include "celladmix/workflow.hpp"

namespace celladmix {

NmfRunDiagnostics nmf_diagnostics_from_fit(const SparseNmfResult& fit) {
  NmfRunDiagnostics out;
  out.final_objective = fit.final_objective;
  out.selected_seed = fit.selected_seed;
  out.selected_run = fit.selected_run;
  out.candidate_final_objectives = fit.candidate_final_objectives;
  out.candidate_best_match_correlations = fit.candidate_best_match_correlations;
  out.selected_factor_stability = fit.selected_factor_stability;
  out.candidate_final_objective_mean = fit.candidate_final_objective_mean;
  out.candidate_final_objective_sd = fit.candidate_final_objective_sd;
  out.candidate_best_match_correlation_mean = fit.candidate_best_match_correlation_mean;
  out.stability_comparison_runs = fit.stability_comparison_runs;
  out.stable_factor_count = fit.stable_factor_count;
  out.stability_threshold = fit.stability_threshold;
  return out;
}

// Persisted run I/O for molecules, cells, factors, manifests, and cropped reloads.

namespace {

// Named in the error raised when a loader of all molecules of a run meets
// more molecules than one table holds.
constexpr const char* kWholeTableStep =
    "Loading the molecules of the run into one table (membrane scoring and bridge "
    "scoring with cell_center candidates read only the molecules of the cells they "
    "sample; a crop or region filter, molecule_global bridge candidates, coherence "
    "scoring and molecule-level tables load them all)";

// Unwrap an Arrow result and attach context to any error.
template <class T>
T arrow_unwrap(arrow::Result<T>&& result, const char* context) {
  if (!result.ok()) {
    throw std::runtime_error(std::string(context) + ": " + result.status().ToString());
  }
  return std::move(*result);
}

// Raise a contextual error when an Arrow status is not OK.
void arrow_check(const arrow::Status& status, const char* context) {
  if (!status.ok()) {
    throw std::runtime_error(std::string(context) + ": " + status.ToString());
  }
}

// Accept either a run directory or a run.json path and return the run directory.
std::filesystem::path resolve_run_dir(const std::string& path_or_dir) {
  const auto path = std::filesystem::path(path_or_dir);
  if (std::filesystem::is_directory(path)) {
    return path;
  }
  return path.parent_path();
}

// Resolve a possibly relative manifest path against the run root.
std::filesystem::path resolve_path(const std::filesystem::path& root, const std::string& path) {
  const auto candidate = std::filesystem::path(path);
  if (candidate.is_absolute()) {
    return candidate;
  }
  return root / candidate;
}

// Create an output directory if it does not already exist.
void ensure_directory(const std::filesystem::path& path) {
  std::error_code ec;
  std::filesystem::create_directories(path, ec);
  if (ec) {
    throw std::runtime_error(
        "Could not create directory '" + path.string() + "': " + ec.message());
  }
}

// Materialize a string Arrow array from a standard vector.
std::shared_ptr<arrow::Array> build_string_array(const std::vector<std::string>& values) {
  arrow::StringBuilder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve string builder");
  for (const auto& value : values) {
    arrow_check(builder.Append(value), "Append string");
  }
  return arrow_unwrap(builder.Finish(), "Finish string array");
}

// Materialize a double Arrow array from a standard vector.
std::shared_ptr<arrow::Array> build_double_array(const std::vector<double>& values) {
  arrow::DoubleBuilder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve double builder");
  for (double value : values) {
    arrow_check(builder.Append(value), "Append double");
  }
  return arrow_unwrap(builder.Finish(), "Finish double array");
}

// Materialize an int32 Arrow array from a standard vector.
std::shared_ptr<arrow::Array> build_int32_array(const std::vector<int>& values) {
  arrow::Int32Builder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve int32 builder");
  for (int value : values) {
    arrow_check(builder.Append(value), "Append int32");
  }
  return arrow_unwrap(builder.Finish(), "Finish int32 array");
}

// Materialize an int64 Arrow array from a standard vector.
std::shared_ptr<arrow::Array> build_int64_array(const std::vector<std::int64_t>& values) {
  arrow::Int64Builder builder;
  arrow_check(builder.Reserve(static_cast<int64_t>(values.size())), "Reserve int64 builder");
  for (std::int64_t value : values) {
    arrow_check(builder.Append(value), "Append int64");
  }
  return arrow_unwrap(builder.Finish(), "Finish int64 array");
}

// Write one Arrow table to parquet with the requested row-group size.
void write_parquet_table(
    const std::shared_ptr<arrow::Table>& table,
    const std::filesystem::path& path,
    int row_group_size) {
  auto sink = arrow_unwrap(
      arrow::io::FileOutputStream::Open(path.string()),
      "Open parquet output");
  auto writer = arrow_unwrap(
      parquet::arrow::FileWriter::Open(*table->schema(), arrow::default_memory_pool(), sink),
      "Open parquet writer");
  if (table->schema()->metadata()) {
    arrow_check(writer->AddKeyValueMetadata(table->schema()->metadata()), "Attach parquet metadata");
  }
  arrow_check(
      writer->WriteTable(
          *table,
          std::max<int64_t>(
              1,
              std::min<int64_t>(
                  table->num_rows(),
                  static_cast<int64_t>(std::max(row_group_size, 1))))),
      "Write parquet table");
  arrow_check(writer->Close(), "Close parquet writer");
  arrow_check(sink->Close(), "Close parquet sink");
}

// Compute the top-two factor margin per transcript.
std::vector<double> compute_factor_margin(const DenseMatrix& factor_scores) {
  std::vector<double> out(static_cast<std::size_t>(factor_scores.rows()), 0.0);
  for (int row = 0; row < factor_scores.rows(); ++row) {
    double best = -std::numeric_limits<double>::infinity();
    double second = -std::numeric_limits<double>::infinity();
    for (int col = 0; col < factor_scores.cols(); ++col) {
      const double value = factor_scores(row, col);
      if (value >= best) {
        second = best;
        best = value;
      } else if (value > second) {
        second = value;
      }
    }
    if (!std::isfinite(second)) {
      second = 0.0;
    }
    out[static_cast<std::size_t>(row)] = best - second;
  }
  return out;
}

// Convert one coordinate to the integer tile index used for parquet partition columns.
int tile_index(double value, double tile_size) {
  return static_cast<int>(std::floor(value / tile_size));
}

// Expand per-row crop metadata for molecule parquet output.
std::vector<std::string> crop_names_for_rows(
    std::size_t n_rows,
    const std::optional<std::string>& analysis_crop,
    const std::vector<std::string>* transcript_crop_ids) {
  if (analysis_crop.has_value()) {
    return std::vector<std::string>(n_rows, *analysis_crop);
  }
  if (transcript_crop_ids != nullptr) {
    if (transcript_crop_ids->size() != n_rows) {
      throw std::runtime_error("transcript_crop_ids must match transcript rows");
    }
    return *transcript_crop_ids;
  }
  return std::vector<std::string>(n_rows, "");
}

// Collect unique non-empty strings while preserving first-seen order.
std::vector<std::string> unique_nonempty(const std::vector<std::string>& values) {
  std::vector<std::string> out;
  out.reserve(values.size());
  for (const auto& value : values) {
    if (value.empty()) {
      continue;
    }
    if (std::find(out.begin(), out.end(), value) == out.end()) {
      out.push_back(value);
    }
  }
  return out;
}

struct MoleculeWriteColumns {
  std::vector<std::int64_t> obs_id;
  std::vector<int> crop_idx;
  std::vector<int> tile_x;
  std::vector<int> tile_y;
  std::vector<int> tile_z;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> gene_idx;
  std::vector<int> cell_idx;
  std::vector<int> factor_label;
  std::vector<double> factor_margin;
  std::vector<double> qv;
  std::vector<int> overlaps_nucleus;
  std::vector<double> nucleus_distance;
  std::vector<std::string> transcript_id;
};

// Assemble sorted molecule parquet columns, optionally applying a keep mask.
MoleculeWriteColumns build_molecule_columns(
    const TranscriptTable& table,
    const std::vector<int>& labels,
    const std::vector<double>& factor_margin,
    const std::vector<std::string>& crop_names,
    double tile_size,
    const std::vector<bool>* keep_mask = nullptr) {
  if (labels.size() != table.size()) {
    throw std::runtime_error("labels must match TranscriptTable size");
  }
  if (!factor_margin.empty() && factor_margin.size() != table.size()) {
    throw std::runtime_error("factor_margin must match TranscriptTable size");
  }
  if (crop_names.size() != table.size()) {
    throw std::runtime_error("crop_names must match TranscriptTable size");
  }
  if (tile_size <= 0.0) {
    throw std::runtime_error("tile_size must be positive");
  }

  const auto crop_ids = unique_nonempty(crop_names);
  std::unordered_map<std::string, int> crop_lookup;
  crop_lookup.reserve(crop_ids.size());
  for (std::size_t i = 0; i < crop_ids.size(); ++i) {
    crop_lookup.emplace(crop_ids[i], static_cast<int>(i));
  }

  std::vector<std::size_t> order;
  order.reserve(table.size());
  for (std::size_t i = 0; i < table.size(); ++i) {
    if (keep_mask != nullptr) {
      if (keep_mask->size() != table.size()) {
        throw std::runtime_error("keep_mask must match TranscriptTable size");
      }
      if (!(*keep_mask)[i]) {
        continue;
      }
    }
    order.push_back(i);
  }

  auto crop_idx_for = [&](std::size_t i) {
    const auto it = crop_lookup.find(crop_names[i]);
    return it == crop_lookup.end() ? -1 : it->second;
  };

  std::stable_sort(order.begin(), order.end(), [&](std::size_t lhs, std::size_t rhs) {
    const int crop_l = crop_idx_for(lhs);
    const int crop_r = crop_idx_for(rhs);
    if (crop_l != crop_r) return crop_l < crop_r;
    const int tile_x_l = tile_index(table.x[lhs], tile_size);
    const int tile_x_r = tile_index(table.x[rhs], tile_size);
    if (tile_x_l != tile_x_r) return tile_x_l < tile_x_r;
    const int tile_y_l = tile_index(table.y[lhs], tile_size);
    const int tile_y_r = tile_index(table.y[rhs], tile_size);
    if (tile_y_l != tile_y_r) return tile_y_l < tile_y_r;
    const int tile_z_l = tile_index(table.z[lhs], tile_size);
    const int tile_z_r = tile_index(table.z[rhs], tile_size);
    if (tile_z_l != tile_z_r) return tile_z_l < tile_z_r;
    return lhs < rhs;
  });

  MoleculeWriteColumns out;
  out.obs_id.reserve(order.size());
  out.crop_idx.reserve(order.size());
  out.tile_x.reserve(order.size());
  out.tile_y.reserve(order.size());
  out.tile_z.reserve(order.size());
  out.x.reserve(order.size());
  out.y.reserve(order.size());
  out.z.reserve(order.size());
  out.gene_idx.reserve(order.size());
  out.cell_idx.reserve(order.size());
  out.factor_label.reserve(order.size());
  out.factor_margin.reserve(order.size());
  if (!table.qv.empty()) out.qv.reserve(order.size());
  if (!table.overlaps_nucleus.empty()) out.overlaps_nucleus.reserve(order.size());
  if (!table.nucleus_distance.empty()) out.nucleus_distance.reserve(order.size());
  if (!table.transcript_ids.empty()) out.transcript_id.reserve(order.size());

  for (const std::size_t i : order) {
    out.obs_id.push_back(static_cast<std::int64_t>(i));
    out.crop_idx.push_back(crop_idx_for(i));
    out.tile_x.push_back(tile_index(table.x[i], tile_size));
    out.tile_y.push_back(tile_index(table.y[i], tile_size));
    out.tile_z.push_back(tile_index(table.z[i], tile_size));
    out.x.push_back(table.x[i]);
    out.y.push_back(table.y[i]);
    out.z.push_back(table.z[i]);
    out.gene_idx.push_back(table.gene_index[i]);
    out.cell_idx.push_back(table.cell_index[i]);
    out.factor_label.push_back(labels[i]);
    out.factor_margin.push_back(
        factor_margin.empty() ? 0.0 : factor_margin[i]);
    if (!table.qv.empty()) out.qv.push_back(table.qv[i]);
    if (!table.overlaps_nucleus.empty()) out.overlaps_nucleus.push_back(table.overlaps_nucleus[i]);
    if (!table.nucleus_distance.empty()) out.nucleus_distance.push_back(table.nucleus_distance[i]);
    if (!table.transcript_ids.empty()) out.transcript_id.push_back(table.transcript_ids[i]);
  }
  return out;
}

// Write molecule-level results, coordinates, and factor assignments to parquet.
void write_molecules_parquet(
    const std::filesystem::path& path,
    const TranscriptTable& table,
    const std::vector<int>& labels,
    const std::vector<double>& factor_margin,
    const std::vector<std::string>& crop_names,
    const RunStorageOptions& storage_options,
    const std::vector<bool>* keep_mask = nullptr) {
  const auto columns = build_molecule_columns(
      table,
      labels,
      factor_margin,
      crop_names,
      storage_options.tile_size,
      keep_mask);

  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("obs_id", arrow::int64()),
      arrow::field("crop_idx", arrow::int32()),
      arrow::field("tile_x", arrow::int32()),
      arrow::field("tile_y", arrow::int32()),
      arrow::field("tile_z", arrow::int32()),
      arrow::field("x", arrow::float64()),
      arrow::field("y", arrow::float64()),
      arrow::field("z", arrow::float64()),
      arrow::field("gene_idx", arrow::int32()),
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("factor_label", arrow::int32()),
      arrow::field("factor_margin", arrow::float64()),
  };

  std::vector<std::shared_ptr<arrow::Array>> arrays = {
      build_int64_array(columns.obs_id),
      build_int32_array(columns.crop_idx),
      build_int32_array(columns.tile_x),
      build_int32_array(columns.tile_y),
      build_int32_array(columns.tile_z),
      build_double_array(columns.x),
      build_double_array(columns.y),
      build_double_array(columns.z),
      build_int32_array(columns.gene_idx),
      build_int32_array(columns.cell_idx),
      build_int32_array(columns.factor_label),
      build_double_array(columns.factor_margin),
  };

  if (!table.qv.empty()) {
    fields.push_back(arrow::field("qv", arrow::float64()));
    arrays.push_back(build_double_array(columns.qv));
  }
  if (!table.overlaps_nucleus.empty()) {
    fields.push_back(arrow::field("overlaps_nucleus", arrow::int32()));
    arrays.push_back(build_int32_array(columns.overlaps_nucleus));
  }
  if (!table.nucleus_distance.empty()) {
    fields.push_back(arrow::field("nucleus_distance", arrow::float64()));
    arrays.push_back(build_double_array(columns.nucleus_distance));
  }
  if (!table.transcript_ids.empty()) {
    fields.push_back(arrow::field("transcript_id", arrow::utf8()));
    arrays.push_back(build_string_array(columns.transcript_id));
  }

  const auto table_out = arrow::Table::Make(std::make_shared<arrow::Schema>(fields), arrays);
  write_parquet_table(table_out, path, storage_options.parquet_row_group_size);
}

// Persist the training-row identity map used to trace sampled NCVs back to molecules.
void write_training_rows_parquet(
    const std::filesystem::path& path,
    const std::vector<int>& training_query_indices,
    int row_group_size) {
  std::vector<std::int64_t> obs_id;
  std::vector<int> training_rank;
  obs_id.reserve(training_query_indices.size());
  training_rank.reserve(training_query_indices.size());

  for (std::size_t i = 0; i < training_query_indices.size(); ++i) {
    obs_id.push_back(static_cast<std::int64_t>(training_query_indices[i]));
    training_rank.push_back(static_cast<int>(i));
  }

  const auto table_out = arrow::Table::Make(
      arrow::schema({
          arrow::field("training_rank", arrow::int32()),
          arrow::field("obs_id", arrow::int64()),
      }),
      {
          build_int32_array(training_rank),
          build_int64_array(obs_id),
      });
  write_parquet_table(table_out, path, row_group_size);
}

// Persist per-cell molecule removal counts for a corrected run.
void write_correction_summary_parquet(
    const std::filesystem::path& path,
    const RunData& run_data,
    const std::vector<bool>& keep_mask,
    int row_group_size) {
  std::vector<std::string> cell_id = run_data.cells.cell_ids;
  std::vector<std::string> cell_type = run_data.cells.cell_types;
  if (cell_id.empty()) {
    cell_id = run_data.transcripts.cells;
    cell_type.assign(cell_id.size(), "");
  }
  if (cell_type.size() != cell_id.size()) {
    cell_type.assign(cell_id.size(), "");
  }

  std::unordered_map<std::string, int> cell_lookup;
  cell_lookup.reserve(cell_id.size());
  for (std::size_t i = 0; i < cell_id.size(); ++i) {
    cell_lookup.emplace(cell_id[i], static_cast<int>(i));
  }

  std::vector<int> before(cell_id.size(), 0);
  std::vector<int> after(cell_id.size(), 0);
  std::vector<int> removed(cell_id.size(), 0);
  for (std::size_t i = 0; i < run_data.transcripts.size(); ++i) {
    std::string id = run_data.transcripts.orig_cell_id[i];
    if (!run_data.transcripts.cell_index.empty() &&
        run_data.transcripts.cell_index[i] >= 0 &&
        static_cast<std::size_t>(run_data.transcripts.cell_index[i]) < run_data.transcripts.cells.size()) {
      id = run_data.transcripts.cells[static_cast<std::size_t>(run_data.transcripts.cell_index[i])];
    }
    const auto it = cell_lookup.find(id);
    if (it == cell_lookup.end()) {
      continue;
    }
    const auto idx = static_cast<std::size_t>(it->second);
    before[idx] += 1;
    if (keep_mask[i]) {
      after[idx] += 1;
    } else {
      removed[idx] += 1;
    }
    if (cell_type[idx].empty() && run_data.transcripts.has_cell_types()) {
      cell_type[idx] = run_data.transcripts.cell_types[i];
    }
  }

  std::vector<double> fraction_removed(cell_id.size(), 0.0);
  std::vector<int> modified(cell_id.size(), 0);
  for (std::size_t i = 0; i < cell_id.size(); ++i) {
    if (before[i] > 0) {
      fraction_removed[i] = static_cast<double>(removed[i]) / static_cast<double>(before[i]);
    }
    modified[i] = removed[i] > 0 ? 1 : 0;
  }

  const auto table_out = arrow::Table::Make(
      arrow::schema({
          arrow::field("cell_id", arrow::utf8()),
          arrow::field("cell_type", arrow::utf8()),
          arrow::field("n_molecules_before", arrow::int32()),
          arrow::field("n_molecules_after", arrow::int32()),
          arrow::field("n_removed", arrow::int32()),
          arrow::field("fraction_removed", arrow::float64()),
          arrow::field("modified", arrow::int32()),
      }),
      {
          build_string_array(cell_id),
          build_string_array(cell_type),
          build_int32_array(before),
          build_int32_array(after),
          build_int32_array(removed),
          build_double_array(fraction_removed),
          build_int32_array(modified),
      });
  write_parquet_table(table_out, path, row_group_size);
}

// Persist factor loadings as a long factor-by-gene parquet table.
void write_factors_parquet(
    const std::filesystem::path& path,
    const TranscriptTable& table,
    const BasicPipelineResult& fit,
    int row_group_size) {
  std::vector<int> factor_id;
  std::vector<int> gene_idx;
  std::vector<std::string> gene;
  std::vector<double> loading;
  const std::size_t total =
      static_cast<std::size_t>(fit.nmf.h.rows()) * static_cast<std::size_t>(fit.nmf.h.cols());
  factor_id.reserve(total);
  gene_idx.reserve(total);
  gene.reserve(total);
  loading.reserve(total);

  for (int factor = 0; factor < fit.nmf.h.rows(); ++factor) {
    for (int gene_i = 0; gene_i < fit.nmf.h.cols(); ++gene_i) {
      factor_id.push_back(factor + 1);
      gene_idx.push_back(gene_i);
      gene.push_back(table.genes[static_cast<std::size_t>(gene_i)]);
      loading.push_back(fit.nmf.h(factor, gene_i));
    }
  }

  const auto table_out = arrow::Table::Make(
      arrow::schema({
          arrow::field("factor_id", arrow::int32()),
          arrow::field("gene_idx", arrow::int32()),
          arrow::field("gene", arrow::utf8()),
          arrow::field("loading", arrow::float64()),
      }),
      {
          build_int32_array(factor_id),
          build_int32_array(gene_idx),
          build_string_array(gene),
          build_double_array(loading),
      });
  write_parquet_table(table_out, path, row_group_size);
}

// Build a cell table aligned to the write order expected by cells.parquet.
CellTable build_cells_for_write(
    const TranscriptTable& table,
    const std::vector<int>& labels,
    const CellTable* source_cells,
    bool include_all_source_cells) {
  const auto summaries = summarize_cells(table, &labels);
  std::unordered_map<std::string, CellFactorSummary> summary_by_id;
  summary_by_id.reserve(summaries.size());
  for (const auto& summary : summaries) {
    summary_by_id.emplace(summary.cell_id, summary);
  }

  CellTable out;
  std::vector<std::string> ordered_cell_ids;
  if (source_cells != nullptr && include_all_source_cells) {
    ordered_cell_ids = source_cells->cell_ids;
  } else {
    ordered_cell_ids = table.cells;
  }

  const int n_factors = summaries.empty()
      ? 0
      : static_cast<int>(summaries.front().factor_fractions.size());

  out.cell_ids.reserve(ordered_cell_ids.size());
  out.centroid_x.reserve(ordered_cell_ids.size());
  out.centroid_y.reserve(ordered_cell_ids.size());
  out.centroid_z.reserve(ordered_cell_ids.size());
  if (source_cells != nullptr && !source_cells->cell_types.empty()) {
    out.cell_types.reserve(ordered_cell_ids.size());
  }
  if (source_cells != nullptr && !source_cells->sample_ids.empty()) {
    out.sample_ids.reserve(ordered_cell_ids.size());
  }
  if (source_cells != nullptr && !source_cells->fov_ids.empty()) {
    out.fov_ids.reserve(ordered_cell_ids.size());
  }

  // Store factor fractions in parallel vectors using fov_ids/sample_ids? no.
  (void)n_factors;
  for (const auto& cell_id : ordered_cell_ids) {
    out.cell_ids.push_back(cell_id);
    const auto it = summary_by_id.find(cell_id);
    if (source_cells != nullptr) {
      const auto src_it = std::find(source_cells->cell_ids.begin(), source_cells->cell_ids.end(), cell_id);
      if (src_it != source_cells->cell_ids.end()) {
        const std::size_t idx = static_cast<std::size_t>(std::distance(source_cells->cell_ids.begin(), src_it));
        out.centroid_x.push_back(source_cells->centroid_x[idx]);
        out.centroid_y.push_back(source_cells->centroid_y[idx]);
        out.centroid_z.push_back(source_cells->centroid_z[idx]);
        if (!source_cells->cell_types.empty()) out.cell_types.push_back(source_cells->cell_types[idx]);
        if (!source_cells->sample_ids.empty()) out.sample_ids.push_back(source_cells->sample_ids[idx]);
        if (!source_cells->fov_ids.empty()) out.fov_ids.push_back(source_cells->fov_ids[idx]);
        continue;
      }
    }
    if (it != summary_by_id.end()) {
      out.centroid_x.push_back(it->second.centroid_x);
      out.centroid_y.push_back(it->second.centroid_y);
      out.centroid_z.push_back(it->second.centroid_z);
      if (source_cells != nullptr && !source_cells->cell_types.empty()) {
        out.cell_types.push_back(it->second.cell_type);
      }
      if (source_cells != nullptr && !source_cells->sample_ids.empty()) {
        out.sample_ids.push_back("");
      }
      if (source_cells != nullptr && !source_cells->fov_ids.empty()) {
        out.fov_ids.push_back("");
      }
    } else {
      out.centroid_x.push_back(0.0);
      out.centroid_y.push_back(0.0);
      out.centroid_z.push_back(0.0);
      if (source_cells != nullptr && !source_cells->cell_types.empty()) out.cell_types.push_back("");
      if (source_cells != nullptr && !source_cells->sample_ids.empty()) out.sample_ids.push_back("");
      if (source_cells != nullptr && !source_cells->fov_ids.empty()) out.fov_ids.push_back("");
    }
  }

  return out;
}

// Write per-cell consensus factors and summaries to parquet.
void write_cells_parquet(
    const std::filesystem::path& path,
    const TranscriptTable& table,
    const std::vector<int>& labels,
    const CellTable* source_cells,
    bool include_all_source_cells,
    const std::vector<std::string>* ordered_cell_ids_override,
    int row_group_size) {
  const auto summaries = summarize_cells(table, &labels);
  std::unordered_map<std::string, CellFactorSummary> summary_by_id;
  summary_by_id.reserve(summaries.size());
  int n_factors = 0;
  for (const auto& summary : summaries) {
    summary_by_id.emplace(summary.cell_id, summary);
    n_factors = std::max<int>(n_factors, static_cast<int>(summary.factor_fractions.size()));
  }

  std::vector<std::string> ordered_cell_ids;
  if (ordered_cell_ids_override != nullptr) {
    ordered_cell_ids = *ordered_cell_ids_override;
  } else if (source_cells != nullptr && include_all_source_cells) {
    ordered_cell_ids = source_cells->cell_ids;
  } else {
    ordered_cell_ids = table.cells;
  }

  std::unordered_map<std::string, std::size_t> source_lookup;
  if (source_cells != nullptr) {
    source_lookup.reserve(source_cells->cell_ids.size());
    for (std::size_t i = 0; i < source_cells->cell_ids.size(); ++i) {
      source_lookup.emplace(source_cells->cell_ids[i], i);
    }
  }

  std::vector<int> cell_idx;
  std::vector<std::string> cell_id;
  std::vector<std::string> cell_type;
  std::vector<std::string> sample_id;
  std::vector<std::string> fov_id;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> transcript_count;
  std::vector<int> dominant_factor;
  std::vector<double> dominant_fraction;
  std::vector<std::vector<double>> factor_fractions(static_cast<std::size_t>(n_factors));

  const bool write_cell_type = source_cells != nullptr && !source_cells->cell_types.empty();
  const bool write_sample = source_cells != nullptr && !source_cells->sample_ids.empty();
  const bool write_fov = source_cells != nullptr && !source_cells->fov_ids.empty();

  for (std::size_t i = 0; i < ordered_cell_ids.size(); ++i) {
    const auto& id = ordered_cell_ids[i];
    const auto summary_it = summary_by_id.find(id);
    cell_idx.push_back(static_cast<int>(i));
    cell_id.push_back(id);

    std::size_t source_index = std::numeric_limits<std::size_t>::max();
    const auto src_it = source_lookup.find(id);
    if (src_it != source_lookup.end()) {
      source_index = src_it->second;
    }

    if (source_index != std::numeric_limits<std::size_t>::max()) {
      x.push_back(source_cells->centroid_x[source_index]);
      y.push_back(source_cells->centroid_y[source_index]);
      z.push_back(source_cells->centroid_z[source_index]);
      if (write_cell_type) cell_type.push_back(source_cells->cell_types[source_index]);
      if (write_sample) sample_id.push_back(source_cells->sample_ids[source_index]);
      if (write_fov) fov_id.push_back(source_cells->fov_ids[source_index]);
    } else if (summary_it != summary_by_id.end()) {
      x.push_back(summary_it->second.centroid_x);
      y.push_back(summary_it->second.centroid_y);
      z.push_back(summary_it->second.centroid_z);
      if (write_cell_type) cell_type.push_back(summary_it->second.cell_type);
      if (write_sample) sample_id.push_back("");
      if (write_fov) fov_id.push_back("");
    } else {
      x.push_back(0.0);
      y.push_back(0.0);
      z.push_back(0.0);
      if (write_cell_type) cell_type.push_back("");
      if (write_sample) sample_id.push_back("");
      if (write_fov) fov_id.push_back("");
    }

    if (summary_it != summary_by_id.end()) {
      transcript_count.push_back(summary_it->second.transcript_count);
      dominant_factor.push_back(summary_it->second.dominant_factor + 1);
      dominant_fraction.push_back(summary_it->second.dominant_fraction);
      for (int factor = 0; factor < n_factors; ++factor) {
        factor_fractions[static_cast<std::size_t>(factor)].push_back(
            factor < static_cast<int>(summary_it->second.factor_fractions.size())
            ? summary_it->second.factor_fractions[static_cast<std::size_t>(factor)]
            : 0.0);
      }
    } else {
      transcript_count.push_back(0);
      dominant_factor.push_back(-1);
      dominant_fraction.push_back(0.0);
      for (int factor = 0; factor < n_factors; ++factor) {
        factor_fractions[static_cast<std::size_t>(factor)].push_back(0.0);
      }
    }
  }

  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("cell_id", arrow::utf8()),
      arrow::field("x", arrow::float64()),
      arrow::field("y", arrow::float64()),
      arrow::field("z", arrow::float64()),
      arrow::field("transcript_count", arrow::int32()),
      arrow::field("dominant_factor", arrow::int32()),
      arrow::field("dominant_fraction", arrow::float64()),
  };
  std::vector<std::shared_ptr<arrow::Array>> arrays = {
      build_int32_array(cell_idx),
      build_string_array(cell_id),
      build_double_array(x),
      build_double_array(y),
      build_double_array(z),
      build_int32_array(transcript_count),
      build_int32_array(dominant_factor),
      build_double_array(dominant_fraction),
  };
  if (write_cell_type) {
    fields.push_back(arrow::field("cell_type", arrow::utf8()));
    arrays.push_back(build_string_array(cell_type));
  }
  if (write_sample) {
    fields.push_back(arrow::field("sample_id", arrow::utf8()));
    arrays.push_back(build_string_array(sample_id));
  }
  if (write_fov) {
    fields.push_back(arrow::field("fov_id", arrow::utf8()));
    arrays.push_back(build_string_array(fov_id));
  }
  for (int factor = 0; factor < n_factors; ++factor) {
    fields.push_back(
        arrow::field("factor_" + std::to_string(factor + 1) + "_fraction", arrow::float64()));
    arrays.push_back(build_double_array(factor_fractions[static_cast<std::size_t>(factor)]));
  }

  const auto table_out = arrow::Table::Make(std::make_shared<arrow::Schema>(fields), arrays);
  write_parquet_table(table_out, path, row_group_size);
}

// Serialize the run manifest to JSON.
nlohmann::json manifest_to_json(const RunManifest& manifest) {
  nlohmann::json source_files = nlohmann::json::array();
  for (const auto& file : manifest.source.files) {
    source_files.push_back(
        {
            {"role", file.role},
            {"path", file.path},
            {"exists", file.exists},
        });
  }
  nlohmann::json json{
      {"format_version", manifest.format_version},
      {"package_version", manifest.package_version},
      {"annotation_hash", manifest.annotation_hash},
      {"fixed_profiles", manifest.fixed_profiles},
      {"fixed_profile_members", manifest.fixed_profile_members},
      {"run_type", manifest.run_type},
      {"source",
       {
           {"type", manifest.source.type},
           {"path", manifest.source.path},
           {"used_parquet", manifest.source.used_parquet},
           {"files", source_files},
       }},
      {"paths",
       {
           {"run_json", std::filesystem::path(manifest.paths.run_json).filename().string()},
           {"factors_parquet", std::filesystem::path(manifest.paths.factors_parquet).filename().string()},
           {"cells_parquet", std::filesystem::path(manifest.paths.cells_parquet).filename().string()},
           {"molecules_parquet", std::filesystem::path(manifest.paths.molecules_parquet).filename().string()},
           {"training_rows_parquet", std::filesystem::path(manifest.paths.training_rows_parquet).filename().string()},
           {"scores_dir", std::filesystem::path(manifest.paths.scores_dir).filename().string()},
           {"corrected_dir", std::filesystem::path(manifest.paths.corrected_dir).filename().string()},
       }},
      {"pipeline_options",
       {
           {"ncv_k", manifest.pipeline_options.ncv_k},
           {"rank", manifest.pipeline_options.rank},
           {"graph_k", manifest.pipeline_options.graph_k},
           {"same_label_ratio", manifest.pipeline_options.same_label_ratio},
           {"nmf_iterations", manifest.pipeline_options.nmf_iterations},
           {"nmf_init", manifest.pipeline_options.nmf_init},
           {"nmf_variant", manifest.pipeline_options.nmf_variant},
           {"molecule_scoring", manifest.pipeline_options.molecule_scoring},
           {"nmf_n_runs", manifest.pipeline_options.nmf_n_runs},
           {"nmf_train_max_rows", manifest.pipeline_options.nmf_train_max_rows},
           {"nmf_min_molecules", manifest.pipeline_options.nmf_min_molecules},
           {"num_threads", manifest.pipeline_options.num_threads},
           {"return_ncv", manifest.pipeline_options.return_ncv},
           {"seed", manifest.pipeline_options.seed},
           {"training_scope_cell_types", manifest.pipeline_options.training_scope_cell_types},
       }},
      {"storage_options",
       {
           {"tile_size", manifest.storage_options.tile_size},
           {"parquet_row_group_size", manifest.storage_options.parquet_row_group_size},
       }},
      {"analysis_crop", manifest.analysis_crop.has_value() ? nlohmann::json(*manifest.analysis_crop) : nlohmann::json(nullptr)},
      {"parent_run", manifest.parent_run.has_value() ? nlohmann::json(*manifest.parent_run) : nlohmann::json(nullptr)},
      {"genes", manifest.genes},
      {"nmf_gene_weights", manifest.nmf_gene_weights},
      {"nmf_diagnostics",
       {
           {"final_objective", manifest.nmf_diagnostics.final_objective},
           {"selected_seed", manifest.nmf_diagnostics.selected_seed},
           {"selected_run", manifest.nmf_diagnostics.selected_run},
           {"candidate_final_objectives", manifest.nmf_diagnostics.candidate_final_objectives},
           {"candidate_best_match_correlations", manifest.nmf_diagnostics.candidate_best_match_correlations},
           {"selected_factor_stability", manifest.nmf_diagnostics.selected_factor_stability},
           {"candidate_final_objective_mean", manifest.nmf_diagnostics.candidate_final_objective_mean},
           {"candidate_final_objective_sd", manifest.nmf_diagnostics.candidate_final_objective_sd},
           {"candidate_best_match_correlation_mean", manifest.nmf_diagnostics.candidate_best_match_correlation_mean},
           {"stability_metric", manifest.nmf_diagnostics.stability_metric},
           {"stability_comparison_runs", manifest.nmf_diagnostics.stability_comparison_runs},
           {"stable_factor_count", manifest.nmf_diagnostics.stable_factor_count},
           {"stability_threshold", manifest.nmf_diagnostics.stability_threshold},
       }},
      {"nmf_transform_target_row_sum", manifest.nmf_transform_target_row_sum},
      {"crop_ids", manifest.crop_ids},
      {"n_transcripts", manifest.n_transcripts},
      {"n_cells", manifest.n_cells},
      {"n_factors", manifest.n_factors},
      {"n_training_rows", manifest.n_training_rows},
      {"has_z", manifest.has_z},
      {"has_qv", manifest.has_qv},
      {"has_transcript_id", manifest.has_transcript_id},
      {"has_cell_type", manifest.has_cell_type},
      {"has_sample_id", manifest.has_sample_id},
      {"has_fov_id", manifest.has_fov_id},
      {"has_nucleus_id", manifest.has_nucleus_id},
      {"has_overlaps_nucleus", manifest.has_overlaps_nucleus},
      {"has_nucleus_distance", manifest.has_nucleus_distance},
  };
  if (manifest.run_type == "corrected") {
    json["removal_file_written"] = manifest.removal_file_written;
    json["removal_file_reason"] = manifest.removal_file_reason;
    if (!manifest.realization_draw.empty()) {
      json["realization_draw"] = manifest.realization_draw;
      json["realization_seed"] = manifest.realization_seed;
    }
  }
  return json;
}

// Parse a run manifest JSON file back into strongly typed paths and options.
RunManifest manifest_from_json(const nlohmann::json& json, const std::filesystem::path& root_dir) {
  RunManifest manifest;
  manifest.format_version = json.at("format_version").get<std::string>();
  manifest.package_version = json.value("package_version", std::string{});
  manifest.annotation_hash = json.value("annotation_hash", std::string{});
  manifest.fixed_profiles = json.value("fixed_profiles", false);
  manifest.fixed_profile_members = json.value("fixed_profile_members", 0);
  manifest.run_type = json.at("run_type").get<std::string>();
  const auto& source = json.at("source");
  manifest.source.type = source.at("type").get<std::string>();
  manifest.source.path = source.at("path").get<std::string>();
  manifest.source.used_parquet = source.at("used_parquet").get<bool>();
  if (source.contains("files")) {
    for (const auto& file_json : source.at("files")) {
      RunSourceFile file;
      file.role = file_json.at("role").get<std::string>();
      file.path = file_json.at("path").get<std::string>();
      file.exists = file_json.value("exists", false);
      manifest.source.files.push_back(std::move(file));
    }
  }
  const auto& paths = json.at("paths");
  manifest.paths.root_dir = root_dir.string();
  manifest.paths.run_json = resolve_path(root_dir, paths.at("run_json").get<std::string>()).string();
  manifest.paths.factors_parquet =
      resolve_path(root_dir, paths.at("factors_parquet").get<std::string>()).string();
  manifest.paths.cells_parquet =
      resolve_path(root_dir, paths.at("cells_parquet").get<std::string>()).string();
  manifest.paths.molecules_parquet =
      resolve_path(root_dir, paths.at("molecules_parquet").get<std::string>()).string();
  if (paths.contains("training_rows_parquet")) {
    manifest.paths.training_rows_parquet =
        resolve_path(root_dir, paths.at("training_rows_parquet").get<std::string>()).string();
  }
  manifest.paths.scores_dir =
      resolve_path(root_dir, paths.at("scores_dir").get<std::string>()).string();
  manifest.paths.corrected_dir =
      resolve_path(root_dir, paths.at("corrected_dir").get<std::string>()).string();
  const auto& pipeline_options = json.at("pipeline_options");
  manifest.pipeline_options.ncv_k = pipeline_options.at("ncv_k").get<int>();
  manifest.pipeline_options.rank = pipeline_options.at("rank").get<int>();
  manifest.pipeline_options.graph_k = pipeline_options.at("graph_k").get<int>();
  manifest.pipeline_options.same_label_ratio = pipeline_options.at("same_label_ratio").get<double>();
  manifest.pipeline_options.nmf_iterations = pipeline_options.at("nmf_iterations").get<int>();
  manifest.pipeline_options.nmf_init = pipeline_options.value("nmf_init", std::string("auto"));
  manifest.pipeline_options.nmf_variant = pipeline_options.value("nmf_variant", std::string("kl"));
  manifest.pipeline_options.molecule_scoring =
      pipeline_options.value("molecule_scoring", std::string("auto"));
  manifest.pipeline_options.nmf_n_runs = pipeline_options.value("nmf_n_runs", 1);
  manifest.pipeline_options.nmf_train_max_rows = pipeline_options.at("nmf_train_max_rows").get<int>();
  manifest.pipeline_options.nmf_min_molecules = pipeline_options.value("nmf_min_molecules", 10);
  manifest.pipeline_options.num_threads = pipeline_options.value("num_threads", 1);
  manifest.pipeline_options.return_ncv = pipeline_options.at("return_ncv").get<bool>();
  manifest.pipeline_options.seed = pipeline_options.at("seed").get<unsigned int>();
  manifest.pipeline_options.training_scope_cell_types =
      pipeline_options.value("training_scope_cell_types", std::vector<std::string>{});
  const auto& storage_options = json.at("storage_options");
  manifest.storage_options.tile_size = storage_options.at("tile_size").get<double>();
  manifest.storage_options.parquet_row_group_size =
      storage_options.at("parquet_row_group_size").get<int>();
  if (!json.at("analysis_crop").is_null()) {
    manifest.analysis_crop = json.at("analysis_crop").get<std::string>();
  }
  if (!json.at("parent_run").is_null()) {
    manifest.parent_run = json.at("parent_run").get<std::string>();
  }
  manifest.genes = json.at("genes").get<std::vector<std::string>>();
  manifest.nmf_gene_weights = json.value("nmf_gene_weights", std::vector<double>{});
  if (json.contains("nmf_diagnostics") && json.at("nmf_diagnostics").is_object()) {
    const auto& diag = json.at("nmf_diagnostics");
    manifest.nmf_diagnostics.final_objective = diag.value("final_objective", 0.0);
    manifest.nmf_diagnostics.selected_seed = diag.value("selected_seed", 1U);
    manifest.nmf_diagnostics.selected_run = diag.value("selected_run", 0);
    manifest.nmf_diagnostics.candidate_final_objectives =
        diag.value("candidate_final_objectives", std::vector<double>{});
    manifest.nmf_diagnostics.candidate_best_match_correlations =
        diag.value("candidate_best_match_correlations", std::vector<double>{});
    manifest.nmf_diagnostics.selected_factor_stability =
        diag.value("selected_factor_stability", std::vector<double>{});
    manifest.nmf_diagnostics.candidate_final_objective_mean =
        diag.value("candidate_final_objective_mean", 0.0);
    manifest.nmf_diagnostics.candidate_final_objective_sd =
        diag.value("candidate_final_objective_sd", 0.0);
    manifest.nmf_diagnostics.candidate_best_match_correlation_mean =
        diag.value("candidate_best_match_correlation_mean", 0.0);
    manifest.nmf_diagnostics.stability_metric =
        diag.value("stability_metric", std::string{"best_match_legacy"});
    manifest.nmf_diagnostics.stability_comparison_runs =
        diag.value("stability_comparison_runs", 0);
    manifest.nmf_diagnostics.stable_factor_count =
        diag.value("stable_factor_count", 0);
    manifest.nmf_diagnostics.stability_threshold =
        diag.value("stability_threshold", 0.0);
  }
  manifest.nmf_transform_target_row_sum = json.value("nmf_transform_target_row_sum", 0.0);
  manifest.crop_ids = json.at("crop_ids").get<std::vector<std::string>>();
  manifest.n_transcripts = json.at("n_transcripts").get<std::size_t>();
  manifest.n_cells = json.at("n_cells").get<std::size_t>();
  manifest.n_factors = json.at("n_factors").get<std::size_t>();
  manifest.n_training_rows = json.value("n_training_rows", static_cast<std::size_t>(0));
  manifest.has_z = json.at("has_z").get<bool>();
  manifest.has_qv = json.at("has_qv").get<bool>();
  manifest.has_transcript_id = json.at("has_transcript_id").get<bool>();
  manifest.has_cell_type = json.at("has_cell_type").get<bool>();
  manifest.has_sample_id = json.at("has_sample_id").get<bool>();
  manifest.has_fov_id = json.at("has_fov_id").get<bool>();
  manifest.has_nucleus_id = json.value("has_nucleus_id", false);
  manifest.has_overlaps_nucleus = json.value("has_overlaps_nucleus", false);
  manifest.has_nucleus_distance = json.value("has_nucleus_distance", false);
  manifest.removal_file_written = json.value("removal_file_written", false);
  manifest.removal_file_reason = json.value("removal_file_reason", std::string{});
  manifest.realization_draw = json.value("realization_draw", std::string{});
  manifest.realization_seed = json.value("realization_seed", std::uint64_t{0});
  return manifest;
}

// Persist the manifest JSON into the run directory.
void write_manifest_json_impl(const RunManifest& manifest) {
  std::ofstream out(manifest.paths.run_json);
  if (!out) {
    throw std::runtime_error("Could not open run.json for writing: " + manifest.paths.run_json);
  }
  out << manifest_to_json(manifest).dump(2) << "\n";
}

// Read an arbitrary parquet file into one Arrow table.
std::shared_ptr<arrow::Table> read_parquet_table(const std::string& path) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open parquet file");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open parquet reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet reader");
  std::shared_ptr<arrow::Table> table;
  arrow_check(reader->ReadTable(&table), "Read parquet table");
  return table;
}

// Look up one required column index in an Arrow schema.
int find_column_index(const std::shared_ptr<arrow::Schema>& schema, const std::string& name) {
  const int idx = schema->GetFieldIndex(name);
  if (idx < 0) {
    throw std::runtime_error("Missing required column: " + name);
  }
  return idx;
}

// Check whether an Arrow schema exposes one named column.
bool has_column(const std::shared_ptr<arrow::Schema>& schema, const std::string& name) {
  return schema->GetFieldIndex(name) >= 0;
}

// Extract one UTF-8 column into a standard string vector.
std::vector<std::string> extract_string_column(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& name) {
  const int idx = find_column_index(table->schema(), name);
  const auto chunked = table->column(idx);
  std::vector<std::string> out(static_cast<std::size_t>(chunked->length()));
  int64_t offset = 0;
  for (int c = 0; c < chunked->num_chunks(); ++c) {
    const auto chunk = chunked->chunk(c);
    if (chunk->type_id() == arrow::Type::STRING) {
      const auto arr = std::static_pointer_cast<arrow::StringArray>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = arr->GetString(i);
      }
    } else {
      const auto arr = std::static_pointer_cast<arrow::LargeStringArray>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = arr->GetString(i);
      }
    }
    offset += chunk->length();
  }
  return out;
}

// Extract one numeric column into doubles, accepting float or integer storage.
std::vector<double> extract_double_column(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& name) {
  const int idx = find_column_index(table->schema(), name);
  const auto chunked = table->column(idx);
  std::vector<double> out(static_cast<std::size_t>(chunked->length()));
  int64_t offset = 0;
  for (int c = 0; c < chunked->num_chunks(); ++c) {
    const auto chunk = chunked->chunk(c);
    if (chunk->type_id() == arrow::Type::DOUBLE) {
      const auto arr = std::static_pointer_cast<arrow::DoubleArray>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
      }
    } else {
      const auto arr = std::static_pointer_cast<arrow::FloatArray>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = static_cast<double>(arr->Value(i));
      }
    }
    offset += chunk->length();
  }
  return out;
}

// Extract one integer column into int32 values, accepting int64 storage as well.
std::vector<int> extract_int32_column(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& name) {
  const int idx = find_column_index(table->schema(), name);
  const auto chunked = table->column(idx);
  std::vector<int> out(static_cast<std::size_t>(chunked->length()));
  int64_t offset = 0;
  for (int c = 0; c < chunked->num_chunks(); ++c) {
    const auto chunk = chunked->chunk(c);
    if (chunk->type_id() == arrow::Type::INT32) {
      const auto arr = std::static_pointer_cast<arrow::Int32Array>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
      }
    } else {
      const auto arr = std::static_pointer_cast<arrow::Int64Array>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = static_cast<int>(arr->Value(i));
      }
    }
    offset += chunk->length();
  }
  return out;
}

// Lightweight typed view over one numeric Arrow array chunk.
struct NumericArrayView {
  const arrow::DoubleArray* double_arr = nullptr;
  const arrow::FloatArray* float_arr = nullptr;
  const arrow::Int64Array* int64_arr = nullptr;
  const arrow::Int32Array* int32_arr = nullptr;

  explicit NumericArrayView(const std::shared_ptr<arrow::Array>& array) {
    if (!array) return;
    switch (array->type_id()) {
      case arrow::Type::DOUBLE:
        double_arr = static_cast<const arrow::DoubleArray*>(array.get());
        break;
      case arrow::Type::FLOAT:
        float_arr = static_cast<const arrow::FloatArray*>(array.get());
        break;
      case arrow::Type::INT64:
        int64_arr = static_cast<const arrow::Int64Array*>(array.get());
        break;
      case arrow::Type::INT32:
        int32_arr = static_cast<const arrow::Int32Array*>(array.get());
        break;
      default:
        throw std::runtime_error("Unsupported numeric column type in run store");
    }
  }

  double value(int64_t i) const {
    if (double_arr) return double_arr->Value(i);
    if (float_arr) return static_cast<double>(float_arr->Value(i));
    if (int64_arr) return static_cast<double>(int64_arr->Value(i));
    return static_cast<double>(int32_arr->Value(i));
  }

  int int_value(int64_t i) const {
    if (int64_arr) return static_cast<int>(int64_arr->Value(i));
    if (int32_arr) return int32_arr->Value(i);
    return static_cast<int>(std::llround(value(i)));
  }
};

// Lightweight typed view over one Arrow string array chunk.
struct StringArrayView {
  const arrow::StringArray* string_arr = nullptr;
  const arrow::LargeStringArray* large_string_arr = nullptr;

  explicit StringArrayView(const std::shared_ptr<arrow::Array>& array) {
    if (!array) return;
    if (array->type_id() == arrow::Type::STRING) {
      string_arr = static_cast<const arrow::StringArray*>(array.get());
    } else if (array->type_id() == arrow::Type::LARGE_STRING) {
      large_string_arr = static_cast<const arrow::LargeStringArray*>(array.get());
    } else {
      throw std::runtime_error("Unsupported string column type in run store");
    }
  }

  std::string value(int64_t i) const {
    if (string_arr) return string_arr->GetString(i);
    if (large_string_arr) return large_string_arr->GetString(i);
    return {};
  }
};

// Read row-group min/max statistics for numeric pruning.
std::optional<std::pair<double, double>> parquet_numeric_minmax(
    const parquet::ColumnChunkMetaData& column) {
  const auto stats = column.statistics();
  if (stats == nullptr || !stats->HasMinMax()) {
    return std::nullopt;
  }
  switch (column.type()) {
    case parquet::Type::DOUBLE: {
      const auto typed = std::static_pointer_cast<parquet::DoubleStatistics>(stats);
      return std::make_pair(typed->min(), typed->max());
    }
    case parquet::Type::FLOAT: {
      const auto typed = std::static_pointer_cast<parquet::FloatStatistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    case parquet::Type::INT64: {
      const auto typed = std::static_pointer_cast<parquet::Int64Statistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    case parquet::Type::INT32: {
      const auto typed = std::static_pointer_cast<parquet::Int32Statistics>(stats);
      return std::make_pair(static_cast<double>(typed->min()), static_cast<double>(typed->max()));
    }
    default:
      return std::nullopt;
  }
}

// Test whether one row group overlaps a requested numeric range.
bool row_group_overlaps_numeric(
    const parquet::RowGroupMetaData& row_group,
    int column_idx,
    double min_value,
    double max_value) {
  if (column_idx < 0) {
    return true;
  }
  const auto column = row_group.ColumnChunk(column_idx);
  if (column == nullptr) {
    return true;
  }
  const auto minmax = parquet_numeric_minmax(*column);
  if (!minmax.has_value()) {
    return true;
  }
  return !(minmax->second < min_value || minmax->first > max_value);
}

// Select molecule parquet row groups that overlap the requested crop and region.
std::vector<int> select_molecule_row_groups(
    const RunManifest& manifest,
    const std::optional<int>& crop_idx_filter,
    const std::optional<CropBox>& region) {
  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(manifest.paths.molecules_parquet),
      "Open molecules parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open molecules reader");
  auto reader = arrow_unwrap(builder.Build(), "Build molecules reader");

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");

  const int crop_idx_col = schema->GetFieldIndex("crop_idx");
  const int tile_x_col = schema->GetFieldIndex("tile_x");
  const int tile_y_col = schema->GetFieldIndex("tile_y");
  const int tile_z_col = schema->GetFieldIndex("tile_z");

  const int min_tile_x = region.has_value()
      ? tile_index(region->xmin, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::min();
  const int max_tile_x = region.has_value()
      ? tile_index(region->xmax, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::max();
  const int min_tile_y = region.has_value()
      ? tile_index(region->ymin, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::min();
  const int max_tile_y = region.has_value()
      ? tile_index(region->ymax, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::max();
  const int min_tile_z = region.has_value() && region->has_z
      ? tile_index(region->zmin, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::min();
  const int max_tile_z = region.has_value() && region->has_z
      ? tile_index(region->zmax, manifest.storage_options.tile_size)
      : std::numeric_limits<int>::max();

  auto parquet_reader = parquet::ParquetFileReader::OpenFile(manifest.paths.molecules_parquet, false);
  const auto metadata = parquet_reader->metadata();
  std::vector<int> row_groups;
  row_groups.reserve(static_cast<std::size_t>(metadata->num_row_groups()));
  for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
    const auto row_group = metadata->RowGroup(rg);
    if (crop_idx_filter.has_value() &&
        !row_group_overlaps_numeric(*row_group, crop_idx_col, *crop_idx_filter, *crop_idx_filter)) {
      continue;
    }
    if (region.has_value()) {
      if (!row_group_overlaps_numeric(*row_group, tile_x_col, min_tile_x, max_tile_x)) continue;
      if (!row_group_overlaps_numeric(*row_group, tile_y_col, min_tile_y, max_tile_y)) continue;
      if (region->has_z && !row_group_overlaps_numeric(*row_group, tile_z_col, min_tile_z, max_tile_z)) continue;
    }
    row_groups.push_back(rg);
  }
  return row_groups;
}

// Resolve a crop name into the integer crop index stored in molecules.parquet.
std::optional<int> crop_index_from_name(
    const RunManifest& manifest,
    const std::optional<std::string>& crop_id) {
  if (!crop_id.has_value()) {
    return std::nullopt;
  }
  const auto it = std::find(manifest.crop_ids.begin(), manifest.crop_ids.end(), *crop_id);
  if (it == manifest.crop_ids.end()) {
    return -999999;
  }
  return static_cast<int>(std::distance(manifest.crop_ids.begin(), it));
}

}  // namespace

// Public wrapper that writes the run manifest JSON.
void write_manifest_json(const RunManifest& manifest) {
  write_manifest_json_impl(manifest);
}

// Build the standard set of output paths for one run directory.
RunPaths make_run_paths(const std::string& root_dir) {
  const auto root = std::filesystem::absolute(std::filesystem::path(root_dir));
  return RunPaths{
      root.string(),
      (root / "run.json").string(),
      (root / "factors.parquet").string(),
      (root / "cells.parquet").string(),
      (root / "molecules.parquet").string(),
      (root / "training_rows.parquet").string(),
      (root / "scores").string(),
      (root / "corrected").string(),
  };
}

std::string correction_summary_parquet_path(const std::string& run_path_or_dir) {
  const auto root = resolve_run_dir(run_path_or_dir);
  return (root / "correction_summary.parquet").string();
}

// Persist the core results of one fit into a new run directory.
RunManifest write_basic_run(
    const std::string& root_dir,
    const RunSourceInfo& source,
    const TranscriptTable& table,
    const BasicPipelineResult& fit,
    const BasicPipelineOptions& pipeline_options,
    const RunStorageOptions& storage_options,
    const std::optional<std::string>& analysis_crop,
    const std::vector<std::string>* transcript_crop_ids,
    const CellTable* source_cells) {
  const RunPaths paths = make_run_paths(root_dir);
  ensure_directory(paths.root_dir);
  ensure_directory(paths.scores_dir);
  ensure_directory(paths.corrected_dir);

  const auto crop_names = crop_names_for_rows(table.size(), analysis_crop, transcript_crop_ids);
  const auto factor_margin = compute_factor_margin(fit.factor_scores);

  write_factors_parquet(
      paths.factors_parquet,
      table,
      fit,
      storage_options.parquet_row_group_size);
  if (!fit.nmf.candidate_h.empty()) {
    write_ensemble_h_parquet(
        ensemble_h_parquet_path(paths.root_dir),
        fit.nmf.candidate_h,
        storage_options.parquet_row_group_size);
  }
  write_cells_parquet(
      paths.cells_parquet,
      table,
      fit.labels,
      source_cells,
      /*include_all_source_cells=*/true,
      &table.cells,
      storage_options.parquet_row_group_size);
  write_molecules_parquet(
      paths.molecules_parquet,
      table,
      fit.labels,
      factor_margin,
      crop_names,
      storage_options);
  write_training_rows_parquet(
      paths.training_rows_parquet,
      fit.training_query_indices,
      storage_options.parquet_row_group_size);

  RunManifest manifest;
  manifest.source = source;
  manifest.paths = paths;
  manifest.pipeline_options = pipeline_options;
  manifest.storage_options = storage_options;
  manifest.analysis_crop = analysis_crop;
  manifest.genes = table.genes;
  manifest.nmf_gene_weights = fit.nmf_transform.gene_weights;
  manifest.package_version = kCelladmixVersion;
  manifest.annotation_hash = pipeline_options.annotation_hash;
  manifest.nmf_diagnostics = nmf_diagnostics_from_fit(fit.nmf);
  manifest.nmf_transform_target_row_sum = fit.nmf_transform.target_row_sum;
  manifest.crop_ids = unique_nonempty(crop_names);
  manifest.n_transcripts = table.size();
  manifest.n_cells = source_cells != nullptr ? source_cells->size() : table.num_cells();
  manifest.n_factors = static_cast<std::size_t>(fit.nmf.h.rows());
  manifest.n_training_rows = fit.training_query_indices.size();
  manifest.has_z = true;
  manifest.has_qv = !table.qv.empty();
  manifest.has_transcript_id = !table.transcript_ids.empty();
  manifest.has_cell_type = source_cells != nullptr
      ? !source_cells->cell_types.empty()
      : !table.cell_types.empty();
  manifest.has_sample_id = source_cells != nullptr
      ? !source_cells->sample_ids.empty()
      : !table.sample_ids.empty();
  manifest.has_fov_id = source_cells != nullptr
      ? !source_cells->fov_ids.empty()
      : !table.fov_ids.empty();
  manifest.has_nucleus_id = !table.orig_nucleus_ids.empty();
  manifest.has_overlaps_nucleus = !table.overlaps_nucleus.empty();
  manifest.has_nucleus_distance = !table.nucleus_distance.empty();
  write_manifest_json(manifest);
  return manifest;
}

// Read a run manifest from either run.json or a run directory.
RunManifest read_run_manifest(const std::string& path_or_dir) {
  const auto root = resolve_run_dir(path_or_dir);
  const auto run_json = std::filesystem::is_directory(std::filesystem::path(path_or_dir))
      ? root / "run.json"
      : std::filesystem::path(path_or_dir);
  std::ifstream in(run_json);
  if (!in) {
    throw std::runtime_error("Could not open run manifest: " + run_json.string());
  }
  nlohmann::json json;
  in >> json;
  return manifest_from_json(json, root);
}

// Load only the persisted cell table from a run.
CellTable load_run_cells(const std::string& path_or_dir) {
  const auto manifest = read_run_manifest(path_or_dir);
  const auto table = read_parquet_table(manifest.paths.cells_parquet);
  CellTable cells;
  cells.cell_ids = extract_string_column(table, "cell_id");
  cells.centroid_x = extract_double_column(table, "x");
  cells.centroid_y = extract_double_column(table, "y");
  cells.centroid_z = extract_double_column(table, "z");
  if (has_column(table->schema(), "cell_type")) {
    cells.cell_types = extract_string_column(table, "cell_type");
  }
  if (has_column(table->schema(), "sample_id")) {
    cells.sample_ids = extract_string_column(table, "sample_id");
  }
  if (has_column(table->schema(), "fov_id")) {
    cells.fov_ids = extract_string_column(table, "fov_id");
  }
  return cells;
}

// Load the sampled training molecule ids stored for one run.
std::vector<std::int64_t> load_run_training_obs_ids(const std::string& path_or_dir) {
  const auto manifest = read_run_manifest(path_or_dir);
  if (manifest.paths.training_rows_parquet.empty() ||
      !std::filesystem::exists(manifest.paths.training_rows_parquet)) {
    return {};
  }
  const auto table = read_parquet_table(manifest.paths.training_rows_parquet);
  const int obs_idx = table->schema()->GetFieldIndex("obs_id");
  if (obs_idx < 0) {
    return {};
  }
  const auto chunked = table->column(obs_idx);
  std::vector<std::int64_t> out(static_cast<std::size_t>(chunked->length()));
  int64_t offset = 0;
  for (int c = 0; c < chunked->num_chunks(); ++c) {
    const auto chunk = chunked->chunk(c);
    if (chunk->type_id() == arrow::Type::INT64) {
      const auto arr = std::static_pointer_cast<arrow::Int64Array>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = arr->Value(i);
      }
    } else {
      const auto arr = std::static_pointer_cast<arrow::Int32Array>(chunk);
      for (int64_t i = 0; i < chunk->length(); ++i) {
        out[static_cast<std::size_t>(offset + i)] = static_cast<std::int64_t>(arr->Value(i));
      }
    }
    offset += chunk->length();
  }
  return out;
}

// Load only cells that contain sampled training molecules for report-side NCV UMAP rebuilds.
TrainingRunData load_run_training_cell_data(const std::string& path_or_dir) {
  TrainingRunData out;
  out.manifest = read_run_manifest(path_or_dir);
  const CellTable all_cells = load_run_cells(path_or_dir);
  out.training_obs_ids = load_run_training_obs_ids(path_or_dir);
  if (out.training_obs_ids.empty()) {
    return out;
  }

  std::unordered_map<std::int64_t, int> training_rank_by_obs;
  training_rank_by_obs.reserve(out.training_obs_ids.size());
  for (std::size_t rank = 0; rank < out.training_obs_ids.size(); ++rank) {
    training_rank_by_obs.emplace(out.training_obs_ids[rank], static_cast<int>(rank));
  }

  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(out.manifest.paths.molecules_parquet),
      "Open molecules parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open molecules reader");
  auto reader = arrow_unwrap(builder.Build(), "Build molecules reader");
  reader->set_use_threads(true);
  reader->set_batch_size(65536);

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");
  const int obs_col = find_column_index(schema, "obs_id");
  const int cell_col = find_column_index(schema, "cell_idx");
  const int x_col = find_column_index(schema, "x");
  const int y_col = find_column_index(schema, "y");
  const int z_col = find_column_index(schema, "z");
  const int gene_col = find_column_index(schema, "gene_idx");
  const int label_col = find_column_index(schema, "factor_label");
  const int margin_col = find_column_index(schema, "factor_margin");
  const int qv_col = schema->GetFieldIndex("qv");
  const int tx_col = schema->GetFieldIndex("transcript_id");

  auto parquet_reader = parquet::ParquetFileReader::OpenFile(out.manifest.paths.molecules_parquet, false);
  const auto metadata = parquet_reader->metadata();
  std::vector<int> row_groups(static_cast<std::size_t>(metadata->num_row_groups()));
  std::iota(row_groups.begin(), row_groups.end(), 0);

  std::vector<char> keep_cell_mask(all_cells.cell_ids.size(), 0);
  std::vector<int> training_cell_by_rank(out.training_obs_ids.size(), -1);
  auto first_pass = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, std::vector<int>{obs_col, cell_col}),
      "Create training-cell discovery reader");
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(first_pass->ReadNext(&batch), "Read training-cell discovery batch");
    if (!batch) break;
    NumericArrayView obs_view(batch->column(0));
    NumericArrayView cell_view(batch->column(1));
    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      const auto obs_id = static_cast<std::int64_t>(obs_view.value(row));
      const auto it = training_rank_by_obs.find(obs_id);
      if (it == training_rank_by_obs.end()) {
        continue;
      }
      const int cell = cell_view.int_value(row);
      if (cell < 0 || cell >= static_cast<int>(all_cells.cell_ids.size())) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      keep_cell_mask[static_cast<std::size_t>(cell)] = 1;
      training_cell_by_rank[static_cast<std::size_t>(it->second)] = cell;
    }
  }
  for (std::size_t rank = 0; rank < training_cell_by_rank.size(); ++rank) {
    if (training_cell_by_rank[rank] < 0) {
      throw std::runtime_error("training obs_id was not found in persisted molecule rows");
    }
  }

  std::vector<int> local_cell_by_global(all_cells.cell_ids.size(), -1);
  for (std::size_t cell = 0; cell < all_cells.cell_ids.size(); ++cell) {
    if (!keep_cell_mask[cell]) {
      continue;
    }
    local_cell_by_global[cell] = static_cast<int>(out.cells.cell_ids.size());
    out.cells.cell_ids.push_back(all_cells.cell_ids[cell]);
    out.cells.centroid_x.push_back(all_cells.centroid_x[cell]);
    out.cells.centroid_y.push_back(all_cells.centroid_y[cell]);
    out.cells.centroid_z.push_back(all_cells.centroid_z[cell]);
    if (!all_cells.cell_types.empty()) out.cells.cell_types.push_back(all_cells.cell_types[cell]);
    if (!all_cells.sample_ids.empty()) out.cells.sample_ids.push_back(all_cells.sample_ids[cell]);
    if (!all_cells.fov_ids.empty()) out.cells.fov_ids.push_back(all_cells.fov_ids[cell]);
  }

  std::vector<int> projected = {obs_col, x_col, y_col, z_col, gene_col, cell_col, label_col, margin_col};
  const bool has_qv = qv_col >= 0;
  const bool has_tx_id = tx_col >= 0;
  if (has_qv) projected.push_back(qv_col);
  if (has_tx_id) projected.push_back(tx_col);
  out.training_query_indices.assign(out.training_obs_ids.size(), -1);

  auto second_pass = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, projected),
      "Create training-cell molecule reader");
  while (true) {
    arrow_check(second_pass->ReadNext(&batch), "Read training-cell molecule batch");
    if (!batch) break;
    int col = 0;
    NumericArrayView obs_view(batch->column(col++));
    NumericArrayView x_view(batch->column(col++));
    NumericArrayView y_view(batch->column(col++));
    NumericArrayView z_view(batch->column(col++));
    NumericArrayView gene_view(batch->column(col++));
    NumericArrayView cell_view(batch->column(col++));
    NumericArrayView label_view(batch->column(col++));
    NumericArrayView margin_view(batch->column(col++));
    std::optional<NumericArrayView> qv_view;
    if (has_qv) qv_view.emplace(batch->column(col++));
    std::optional<StringArrayView> tx_view;
    if (has_tx_id) tx_view.emplace(batch->column(col++));

    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      const int global_cell = cell_view.int_value(row);
      if (global_cell < 0 || global_cell >= static_cast<int>(local_cell_by_global.size())) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      const int local_cell = local_cell_by_global[static_cast<std::size_t>(global_cell)];
      if (local_cell < 0) {
        continue;
      }
      const int local_row = static_cast<int>(out.transcripts.x.size());
      const auto obs_id = static_cast<std::int64_t>(obs_view.value(row));
      out.obs_ids.push_back(obs_id);
      out.transcripts.x.push_back(x_view.value(row));
      out.transcripts.y.push_back(y_view.value(row));
      out.transcripts.z.push_back(z_view.value(row));
      out.transcripts.gene_index.push_back(gene_view.int_value(row));
      out.transcripts.cell_index.push_back(local_cell);
      if (qv_view.has_value()) out.transcripts.qv.push_back(qv_view->value(row));
      if (tx_view.has_value()) out.transcripts.transcript_ids.push_back(tx_view->value(row));
      out.labels.push_back(label_view.int_value(row));
      out.factor_margin.push_back(margin_view.value(row));
      const auto rank_it = training_rank_by_obs.find(obs_id);
      if (rank_it != training_rank_by_obs.end()) {
        out.training_query_indices[static_cast<std::size_t>(rank_it->second)] = local_row;
      }
    }
  }

  for (std::size_t rank = 0; rank < out.training_query_indices.size(); ++rank) {
    if (out.training_query_indices[rank] < 0) {
      throw std::runtime_error("training obs_id was not found in loaded training-cell molecules");
    }
  }
  out.transcripts.genes = out.manifest.genes;
  out.transcripts.cells = out.cells.cell_ids;
  return out;
}

// Load a run back into memory with optional crop, region, and subsampling filters.
BridgeRunData load_run_bridge_data(const std::string& path_or_dir, const RunLoadOptions& options) {
  BridgeRunData out;
  out.manifest = read_run_manifest(path_or_dir);
  out.cells = load_run_cells(path_or_dir);

  const auto crop_idx_filter = crop_index_from_name(out.manifest, options.crop_id);
  if (crop_idx_filter.has_value() && *crop_idx_filter < -1) {
    out.transcripts.cells = out.cells.cell_ids;
    return out;
  }

  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(out.manifest.paths.molecules_parquet),
      "Open molecules parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open molecules reader");
  auto reader = arrow_unwrap(builder.Build(), "Build molecules reader");
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");

  const bool member_labels_active = options.ensemble_member >= 0;
  EnsembleMemberLabels member_labels;
  if (member_labels_active) {
    member_labels = load_ensemble_member_labels(path_or_dir, options.ensemble_member);
  }

  std::vector<int> projected = {
      find_column_index(schema, "crop_idx"),
      find_column_index(schema, "x"),
      find_column_index(schema, "y"),
      find_column_index(schema, "z"),
      find_column_index(schema, "cell_idx"),
      find_column_index(schema, "factor_label"),
  };
  if (member_labels_active) {
    projected.push_back(find_column_index(schema, "obs_id"));
  }

  const auto row_groups = select_molecule_row_groups(out.manifest, crop_idx_filter, options.region);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, projected),
      "Get bridge molecule record batch reader");

  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read bridge molecule record batch");
    if (!batch) {
      break;
    }
    int col = 0;
    NumericArrayView crop_view(batch->column(col++));
    NumericArrayView x_view(batch->column(col++));
    NumericArrayView y_view(batch->column(col++));
    NumericArrayView z_view(batch->column(col++));
    NumericArrayView cell_view(batch->column(col++));
    NumericArrayView label_view(batch->column(col++));
    std::shared_ptr<arrow::Array> obs_array;
    if (member_labels_active) {
      obs_array = batch->column(col++);
    }
    NumericArrayView obs_view(obs_array);

    for (int64_t i = 0; i < batch->num_rows(); ++i) {
      const int crop_idx = crop_view.int_value(i);
      if (crop_idx_filter.has_value() && crop_idx != *crop_idx_filter) {
        continue;
      }
      const double x = x_view.value(i);
      const double y = y_view.value(i);
      const double z = z_view.value(i);
      if (options.region.has_value()) {
        if (x < options.region->xmin || x > options.region->xmax ||
            y < options.region->ymin || y > options.region->ymax) {
          continue;
        }
        if (options.region->has_z &&
            (z < options.region->zmin || z > options.region->zmax)) {
          continue;
        }
      }

      const int cell_idx = cell_view.int_value(i);
      if (cell_idx < 0 || cell_idx >= static_cast<int>(out.cells.cell_ids.size())) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      out.transcripts.x.push_back(x);
      out.transcripts.y.push_back(y);
      out.transcripts.z.push_back(z);
      out.transcripts.cell_index.push_back(cell_idx);
      out.labels.push_back(member_labels_active
          ? member_labels.label_for(static_cast<std::int64_t>(obs_view.value(i)))
          : label_view.int_value(i));
    }
    require_molecule_table_capacity(
        static_cast<std::int64_t>(out.transcripts.x.size()), kWholeTableStep);
  }

  out.transcripts.cells = out.cells.cell_ids;
  return out;
}

CellCountMatrix collect_run_counts(const std::string& path_or_dir, const RunLoadOptions& options, int num_threads) {
  const auto manifest = read_run_manifest(path_or_dir);
  CellCountMatrix out;
  out.cells = load_run_cells(path_or_dir);
  out.genes = manifest.genes;
  out.transcript_counts.assign(out.cells.size(), 0);
  out.crop_ids.assign(out.cells.size(), "");

  const auto crop_idx_filter = crop_index_from_name(manifest, options.crop_id);
  if (!crop_idx_filter.has_value() && !options.region.has_value()) {
    // All molecules of the run: counted by row groups, without a table per
    // cell. The entries of a cell are in ascending gene order, as below.
    const CellGeneCounts compact = collect_run_cell_gene_counts(path_or_dir, std::max(1, num_threads));
    fill_count_matrix(compact, out);
    for (std::size_t cell = 0; cell < compact.n_cells(); ++cell) {
      std::int64_t total = 0;
      for (std::int64_t p = compact.begin[cell]; p < compact.end[cell]; ++p) {
        total += static_cast<std::int64_t>(compact.count[static_cast<std::size_t>(p)]);
      }
      out.transcript_counts[cell] = static_cast<int>(total);
    }
    return out;
  }
  out.indptr.reserve(out.cells.size() + 1U);
  out.indptr.push_back(0);
  if (crop_idx_filter.has_value() && *crop_idx_filter < -1) {
    out.indptr.resize(out.cells.size() + 1U, 0);
    return out;
  }

  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(manifest.paths.molecules_parquet),
      "Open molecules parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open molecules reader");
  auto reader = arrow_unwrap(builder.Build(), "Build molecules reader");
  reader->set_use_threads(true);
  reader->set_batch_size(65536);

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");

  std::vector<int> projected;
  auto add_column = [&](const std::string& name) {
    const int pos = static_cast<int>(projected.size());
    projected.push_back(find_column_index(schema, name));
    return pos;
  };
  const int crop_pos = crop_idx_filter.has_value() ? add_column("crop_idx") : -1;
  const int x_pos = options.region.has_value() ? add_column("x") : -1;
  const int y_pos = options.region.has_value() ? add_column("y") : -1;
  const int z_pos = options.region.has_value() ? add_column("z") : -1;
  const int gene_pos = add_column("gene_idx");
  const int cell_pos = add_column("cell_idx");

  const auto row_groups = select_molecule_row_groups(manifest, crop_idx_filter, options.region);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, projected),
      "Get sparse count molecule record batch reader");

  std::vector<std::unordered_map<int, int>> counts_by_cell(out.cells.size());
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read sparse count molecule batch");
    if (!batch) {
      break;
    }

    std::optional<NumericArrayView> crop_view;
    std::optional<NumericArrayView> x_view;
    std::optional<NumericArrayView> y_view;
    std::optional<NumericArrayView> z_view;
    if (crop_pos >= 0) crop_view.emplace(batch->column(crop_pos));
    if (x_pos >= 0) x_view.emplace(batch->column(x_pos));
    if (y_pos >= 0) y_view.emplace(batch->column(y_pos));
    if (z_pos >= 0) z_view.emplace(batch->column(z_pos));
    NumericArrayView gene_view(batch->column(gene_pos));
    NumericArrayView cell_view(batch->column(cell_pos));

    for (int64_t row = 0; row < batch->num_rows(); ++row) {
      if (crop_view.has_value() && crop_view->int_value(row) != *crop_idx_filter) {
        continue;
      }
      if (options.region.has_value()) {
        const double x = x_view->value(row);
        const double y = y_view->value(row);
        const double z = z_view->value(row);
        if (x < options.region->xmin || x > options.region->xmax ||
            y < options.region->ymin || y > options.region->ymax) {
          continue;
        }
        if (options.region->has_z &&
            (z < options.region->zmin || z > options.region->zmax)) {
          continue;
        }
      }

      const int gene = gene_view.int_value(row);
      const int cell = cell_view.int_value(row);
      if (gene < 0 || gene >= static_cast<int>(out.genes.size())) {
        throw std::runtime_error("gene_idx out of range in molecules.parquet");
      }
      if (cell < 0 || cell >= static_cast<int>(out.cells.size())) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      counts_by_cell[static_cast<std::size_t>(cell)][gene] += 1;
      out.transcript_counts[static_cast<std::size_t>(cell)] += 1;
    }
  }

  std::vector<std::pair<int, int>> entries;
  for (std::size_t cell = 0; cell < counts_by_cell.size(); ++cell) {
    entries.clear();
    entries.reserve(counts_by_cell[cell].size());
    for (const auto& entry : counts_by_cell[cell]) {
      entries.emplace_back(entry.first, entry.second);
    }
    std::sort(entries.begin(), entries.end(), [](const auto& left, const auto& right) {
      return left.first < right.first;
    });
    for (const auto& entry : entries) {
      out.indices.push_back(entry.first);
      out.values.push_back(static_cast<double>(entry.second));
    }
    out.indptr.push_back(static_cast<std::int64_t>(out.indices.size()));
  }
  return out;
}

RunData load_run_data(const std::string& path_or_dir, const RunLoadOptions& options) {
  RunData out;
  out.manifest = read_run_manifest(path_or_dir);
  out.cells = load_run_cells(path_or_dir);

  const auto crop_idx_filter = crop_index_from_name(out.manifest, options.crop_id);
  if (crop_idx_filter.has_value() && *crop_idx_filter < -1) {
    return out;
  }

  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(out.manifest.paths.molecules_parquet),
      "Open molecules parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open molecules reader");
  auto reader = arrow_unwrap(builder.Build(), "Build molecules reader");
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");

  std::vector<int> projected = {
      find_column_index(schema, "obs_id"),
      find_column_index(schema, "crop_idx"),
      find_column_index(schema, "x"),
      find_column_index(schema, "y"),
      find_column_index(schema, "z"),
      find_column_index(schema, "gene_idx"),
      find_column_index(schema, "cell_idx"),
      find_column_index(schema, "factor_label"),
      find_column_index(schema, "factor_margin"),
  };
  const bool has_qv = has_column(schema, "qv");
  const bool has_tx_id = has_column(schema, "transcript_id");
  const bool has_overlaps_nucleus = has_column(schema, "overlaps_nucleus");
  const bool has_nucleus_distance = has_column(schema, "nucleus_distance");
  if (has_qv) projected.push_back(find_column_index(schema, "qv"));
  if (has_overlaps_nucleus) projected.push_back(find_column_index(schema, "overlaps_nucleus"));
  if (has_nucleus_distance) projected.push_back(find_column_index(schema, "nucleus_distance"));
  if (has_tx_id) projected.push_back(find_column_index(schema, "transcript_id"));

  const auto row_groups = select_molecule_row_groups(out.manifest, crop_idx_filter, options.region);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, projected),
      "Get molecules record batch reader");

  std::vector<std::string> sample_ids;
  std::vector<std::string> fov_ids;
  std::vector<int> source_cell_indices;
  std::vector<int> source_gene_indices;
  std::vector<std::string> crop_names;
  std::vector<std::int64_t> obs_ids;
  std::shared_ptr<arrow::RecordBatch> batch;

  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read molecules record batch");
    if (!batch) {
      break;
    }
    int col = 0;
    NumericArrayView obs_view(batch->column(col++));
    NumericArrayView crop_view(batch->column(col++));
    NumericArrayView x_view(batch->column(col++));
    NumericArrayView y_view(batch->column(col++));
    NumericArrayView z_view(batch->column(col++));
    NumericArrayView gene_view(batch->column(col++));
    NumericArrayView cell_view(batch->column(col++));
    NumericArrayView label_view(batch->column(col++));
    NumericArrayView margin_view(batch->column(col++));
    std::shared_ptr<arrow::Array> qv_array;
    std::shared_ptr<arrow::Array> overlaps_nucleus_array;
    std::shared_ptr<arrow::Array> nucleus_distance_array;
    std::shared_ptr<arrow::Array> tx_array;
    if (has_qv) qv_array = batch->column(col++);
    if (has_overlaps_nucleus) overlaps_nucleus_array = batch->column(col++);
    if (has_nucleus_distance) nucleus_distance_array = batch->column(col++);
    if (has_tx_id) tx_array = batch->column(col++);
    NumericArrayView qv_view(qv_array);
    NumericArrayView overlaps_nucleus_view(overlaps_nucleus_array);
    NumericArrayView nucleus_distance_view(nucleus_distance_array);
    StringArrayView tx_view(tx_array);

    for (int64_t i = 0; i < batch->num_rows(); ++i) {
      const int crop_idx = crop_view.int_value(i);
      if (crop_idx_filter.has_value() && crop_idx != *crop_idx_filter) {
        continue;
      }
      const double x = x_view.value(i);
      const double y = y_view.value(i);
      const double z = z_view.value(i);
      if (options.region.has_value()) {
        if (x < options.region->xmin || x > options.region->xmax ||
            y < options.region->ymin || y > options.region->ymax) {
          continue;
        }
        if (options.region->has_z &&
            (z < options.region->zmin || z > options.region->zmax)) {
          continue;
        }
      }

      out.transcripts.x.push_back(x);
      out.transcripts.y.push_back(y);
      out.transcripts.z.push_back(z);
      const int gene_idx = gene_view.int_value(i);
      const int cell_idx = cell_view.int_value(i);
      if (gene_idx < 0 || gene_idx >= static_cast<int>(out.manifest.genes.size())) {
        throw std::runtime_error("gene_idx out of range in molecules.parquet");
      }
      if (cell_idx < 0 || cell_idx >= static_cast<int>(out.cells.cell_ids.size())) {
        throw std::runtime_error("cell_idx out of range in molecules.parquet");
      }
      out.transcripts.gene_key.push_back(out.manifest.genes[static_cast<std::size_t>(gene_idx)]);
      out.transcripts.orig_cell_id.push_back(out.cells.cell_ids[static_cast<std::size_t>(cell_idx)]);
      if (!out.cells.cell_types.empty()) {
        out.transcripts.cell_types.push_back(out.cells.cell_types[static_cast<std::size_t>(cell_idx)]);
      }
      if (!out.cells.sample_ids.empty()) {
        out.transcripts.sample_ids.push_back(out.cells.sample_ids[static_cast<std::size_t>(cell_idx)]);
      }
      if (!out.cells.fov_ids.empty()) {
        out.transcripts.fov_ids.push_back(out.cells.fov_ids[static_cast<std::size_t>(cell_idx)]);
      }
      if (has_qv) {
        out.transcripts.qv.push_back(qv_view.value(i));
      }
      if (has_overlaps_nucleus) {
        out.transcripts.overlaps_nucleus.push_back(overlaps_nucleus_view.int_value(i));
      }
      if (has_nucleus_distance) {
        out.transcripts.nucleus_distance.push_back(nucleus_distance_view.value(i));
      }
      if (has_tx_id) {
        out.transcripts.transcript_ids.push_back(tx_view.value(i));
      }
      out.labels.push_back(label_view.int_value(i));
      out.factor_margin.push_back(margin_view.value(i));
      out.transcript_crop_ids.push_back(
          crop_idx >= 0 && crop_idx < static_cast<int>(out.manifest.crop_ids.size())
          ? out.manifest.crop_ids[static_cast<std::size_t>(crop_idx)]
          : "");
      const auto obs_id = static_cast<std::int64_t>(obs_view.value(i));
      obs_ids.push_back(obs_id);
      out.obs_ids.push_back(obs_id);
      source_gene_indices.push_back(gene_idx);
      source_cell_indices.push_back(cell_idx);
    }
    require_molecule_table_capacity(
        static_cast<std::int64_t>(out.transcripts.x.size()), kWholeTableStep);
  }

  if (options.ensemble_member >= 0) {
    const auto member_labels =
        load_ensemble_member_labels(path_or_dir, options.ensemble_member);
    for (std::size_t i = 0; i < out.labels.size(); ++i) {
      out.labels[i] = member_labels.label_for(out.obs_ids[i]);
    }
  }

  if (options.sample_n > 0 && static_cast<std::size_t>(options.sample_n) < out.transcripts.size()) {
    std::vector<std::size_t> order(out.transcripts.size());
    std::iota(order.begin(), order.end(), 0U);
    std::mt19937 rng(options.seed);
    std::shuffle(order.begin(), order.end(), rng);
    order.resize(static_cast<std::size_t>(options.sample_n));
    std::sort(order.begin(), order.end());

    TranscriptTable sampled;
    sampled.genes = out.manifest.genes;
    std::vector<int> sampled_labels;
    std::vector<double> sampled_margin;
    std::vector<int> sampled_source_cells;
    std::vector<int> sampled_source_genes;
    std::vector<std::string> sampled_crop_ids;
    std::vector<std::int64_t> sampled_obs_ids;
    for (const auto idx : order) {
      sampled.x.push_back(out.transcripts.x[idx]);
      sampled.y.push_back(out.transcripts.y[idx]);
      sampled.z.push_back(out.transcripts.z[idx]);
      sampled.gene_key.push_back(out.transcripts.gene_key[idx]);
      sampled.orig_cell_id.push_back(out.transcripts.orig_cell_id[idx]);
      if (!out.transcripts.transcript_ids.empty()) sampled.transcript_ids.push_back(out.transcripts.transcript_ids[idx]);
      if (!out.transcripts.sample_ids.empty()) sampled.sample_ids.push_back(out.transcripts.sample_ids[idx]);
      if (!out.transcripts.fov_ids.empty()) sampled.fov_ids.push_back(out.transcripts.fov_ids[idx]);
      if (!out.transcripts.cell_types.empty()) sampled.cell_types.push_back(out.transcripts.cell_types[idx]);
      if (!out.transcripts.qv.empty()) sampled.qv.push_back(out.transcripts.qv[idx]);
      if (!out.transcripts.overlaps_nucleus.empty()) sampled.overlaps_nucleus.push_back(out.transcripts.overlaps_nucleus[idx]);
      if (!out.transcripts.nucleus_distance.empty()) sampled.nucleus_distance.push_back(out.transcripts.nucleus_distance[idx]);
      sampled_labels.push_back(out.labels[idx]);
      sampled_margin.push_back(out.factor_margin[idx]);
      sampled_source_cells.push_back(source_cell_indices[idx]);
      sampled_source_genes.push_back(source_gene_indices[idx]);
      sampled_crop_ids.push_back(out.transcript_crop_ids[idx]);
      sampled_obs_ids.push_back(out.obs_ids[idx]);
    }
    out.transcripts = std::move(sampled);
    out.obs_ids = std::move(sampled_obs_ids);
    out.labels = std::move(sampled_labels);
    out.factor_margin = std::move(sampled_margin);
    source_cell_indices = std::move(sampled_source_cells);
    source_gene_indices = std::move(sampled_source_genes);
    out.transcript_crop_ids = std::move(sampled_crop_ids);
  }

  out.transcripts.genes = out.manifest.genes;
  out.transcripts.cells = out.cells.cell_ids;
  out.transcripts.gene_index = source_gene_indices;
  out.transcripts.cell_index = source_cell_indices;
  return out;
}

// Write a corrected child run after removing a subset of molecules.
RunManifest write_corrected_run(
    const std::string& root_dir,
    const std::string& parent_run_path_or_dir,
    const RunData& run_data,
    const std::vector<bool>& keep_mask,
    bool removal_file) {
  if (keep_mask.size() != run_data.transcripts.size()) {
    throw std::runtime_error("keep_mask must match run transcript count");
  }

  const RunPaths paths = make_run_paths(root_dir);
  ensure_directory(paths.root_dir);
  ensure_directory(paths.scores_dir);
  ensure_directory(paths.corrected_dir);

  std::vector<int> kept_labels;
  kept_labels.reserve(run_data.transcripts.size());
  std::vector<double> kept_margin;
  kept_margin.reserve(run_data.transcripts.size());
  for (std::size_t i = 0; i < keep_mask.size(); ++i) {
    if (!keep_mask[i]) continue;
    kept_labels.push_back(run_data.labels[i]);
    kept_margin.push_back(run_data.factor_margin[i]);
  }

  const auto corrected_table = subset_transcripts(
      run_data.transcripts,
      std::nullopt,
      nullptr,
      &keep_mask);

  write_cells_parquet(
      paths.cells_parquet,
      corrected_table,
      kept_labels,
      &run_data.cells,
      /*include_all_source_cells=*/true,
      &run_data.transcripts.cells,
      run_data.manifest.storage_options.parquet_row_group_size);
  write_molecules_parquet(
      paths.molecules_parquet,
      run_data.transcripts,
      run_data.labels,
      run_data.factor_margin,
      run_data.transcript_crop_ids,
      run_data.manifest.storage_options,
      &keep_mask);
  write_correction_summary_parquet(
      correction_summary_parquet_path(paths.root_dir),
      run_data,
      keep_mask,
      run_data.manifest.storage_options.parquet_row_group_size);
  std::filesystem::copy_file(
      run_data.manifest.paths.factors_parquet,
      paths.factors_parquet,
      std::filesystem::copy_options::overwrite_existing);
  if (!run_data.manifest.paths.training_rows_parquet.empty() &&
      std::filesystem::exists(run_data.manifest.paths.training_rows_parquet)) {
    std::filesystem::copy_file(
        run_data.manifest.paths.training_rows_parquet,
        paths.training_rows_parquet,
        std::filesystem::copy_options::overwrite_existing);
  }

  RunManifest manifest = run_data.manifest;
  manifest.run_type = "corrected";
  manifest.paths = paths;
  manifest.parent_run = std::filesystem::absolute(resolve_run_dir(parent_run_path_or_dir)).string();
  manifest.n_transcripts = corrected_table.size();
  manifest.n_cells = run_data.cells.size();
  manifest.removal_file_written = false;
  manifest.removal_file_reason.clear();
  write_manifest_json(manifest);

  // The removal file needs the run's manifest on disk; it records its
  // outcome in run.json itself.
  const auto outcome = write_run_removal_file(paths.root_dir, removal_file, 1);
  manifest.removal_file_written = outcome.written;
  manifest.removal_file_reason = outcome.reason;
  return manifest;
}

// --- Rule correction of a persisted run, read in row groups ---

namespace {

// metadata: the file's metadata when it has been read already; the readers
// of several threads then share one copy instead of parsing the footer each.
std::unique_ptr<parquet::arrow::FileReader> open_parquet_file_reader(
    const std::string& path,
    std::shared_ptr<parquet::FileMetaData> metadata = nullptr) {
  auto input = arrow_unwrap(arrow::io::ReadableFile::Open(path), "Open parquet file");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input, parquet::default_reader_properties(), std::move(metadata)), "Open parquet reader");
  return arrow_unwrap(builder.Build(), "Build parquet reader");
}

// Reader of ranges of rows of one integer column, for a thread of its own.
// The row group read last is kept: consecutive ranges often fall into it.
class IntColumnRangeReader {
 public:
  // The description of the file, read once and shared by the readers of the
  // threads.
  struct File {
    std::string path;
    int column = 0;
    std::shared_ptr<parquet::FileMetaData> metadata;
    std::vector<std::int64_t> start;   // first row of each row group, and the number of rows

    File(const std::string& file_path, const std::string& column_name) : path(file_path) {
      auto reader = open_parquet_file_reader(path);
      std::shared_ptr<arrow::Schema> schema;
      arrow_check(reader->GetSchema(&schema), "Get parquet column schema");
      column = find_column_index(schema, column_name);
      metadata = reader->parquet_reader()->metadata();
      std::int64_t offset = 0;
      for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
        start.push_back(offset);
        offset += metadata->RowGroup(rg)->num_rows();
      }
      start.push_back(offset);
    }
    std::int64_t num_rows() const { return start.back(); }
  };

  explicit IntColumnRangeReader(const File& file)
      : file_(&file), reader_(open_parquet_file_reader(file.path, file.metadata)) {
    reader_->set_use_threads(false);
  }

  // Rows [first, first + n) of the column (out is cleared first).
  void read(std::int64_t first, std::int64_t n, std::vector<int>& out) {
    out.clear();
    out.reserve(static_cast<std::size_t>(n));
    if (first < 0 || first + n > file_->num_rows()) {
      throw std::runtime_error("parquet column ended before the molecules");
    }
    const auto& start = file_->start;
    std::int64_t row = first;
    const std::int64_t end = first + n;
    int group = static_cast<int>(std::upper_bound(start.begin(), start.end() - 1, row) - start.begin()) - 1;
    for (; row < end; ++group) {
      const std::int64_t group_start = start[static_cast<std::size_t>(group)];
      const std::int64_t group_end = start[static_cast<std::size_t>(group) + 1];
      if (group_end <= row) continue;
      if (cached_group_ != group) {
        cached_.clear();
        cached_.reserve(static_cast<std::size_t>(group_end - group_start));
        auto batches = arrow_unwrap(
            reader_->GetRecordBatchReader({group}, {file_->column}), "Get parquet column batch reader");
        std::shared_ptr<arrow::RecordBatch> batch;
        while (true) {
          arrow_check(batches->ReadNext(&batch), "Read parquet column batch");
          if (!batch) break;
          NumericArrayView view(batch->column(0));
          for (std::int64_t i = 0; i < batch->num_rows(); ++i) cached_.push_back(view.int_value(i));
        }
        cached_group_ = group;
      }
      const std::int64_t take = std::min(end, group_end) - row;
      const auto from = cached_.begin() + static_cast<std::ptrdiff_t>(row - group_start);
      out.insert(out.end(), from, from + static_cast<std::ptrdiff_t>(take));
      row += take;
    }
  }

 private:
  const File* file_;
  std::unique_ptr<parquet::arrow::FileReader> reader_;
  int cached_group_ = -1;
  std::vector<int> cached_;
};

// The rules of one ensemble member as a lookup by (factor label, cell-type code).
struct MemberRuleTable {
  int member = -1;
  int factor_min = 0;
  int factor_max = -1;
  int n_codes = 0;
  std::vector<std::uint8_t> table;

  bool removes(int label, int code) const {
    if (code < 0 || label < factor_min || label > factor_max) return false;
    return table[static_cast<std::size_t>(label - factor_min) * static_cast<std::size_t>(n_codes) +
                 static_cast<std::size_t>(code)] != 0;
  }
};

// Order key of a molecules.parquet row: crop index, then tile x, y, z.
struct TileKey {
  int crop = 0;
  int tx = 0;
  int ty = 0;
  int tz = 0;
  bool operator<(const TileKey& o) const {
    if (crop != o.crop) return crop < o.crop;
    if (tx != o.tx) return tx < o.tx;
    if (ty != o.ty) return ty < o.ty;
    return tz < o.tz;
  }
  bool operator==(const TileKey& o) const {
    return crop == o.crop && tx == o.tx && ty == o.ty && tz == o.tz;
  }
};

struct TileKeyHash {
  std::size_t operator()(const TileKey& k) const {
    std::uint64_t h = static_cast<std::uint32_t>(k.crop);
    h = h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint32_t>(k.tx);
    h = h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint32_t>(k.ty);
    h = h * 0x9E3779B97F4A7C15ULL + static_cast<std::uint32_t>(k.tz);
    return static_cast<std::size_t>(h ^ (h >> 29));
  }
};

// One bit per molecule.
class BitVector {
 public:
  explicit BitVector(std::uint64_t n = 0) : words_(static_cast<std::size_t>((n + 63) / 64), 0ULL) {}
  void set(std::uint64_t i) { words_[static_cast<std::size_t>(i / 64)] |= 1ULL << (i % 64); }
  void reset(std::uint64_t i) { words_[static_cast<std::size_t>(i / 64)] &= ~(1ULL << (i % 64)); }
  bool test(std::uint64_t i) const {
    return ((words_[static_cast<std::size_t>(i / 64)] >> (i % 64)) & 1ULL) != 0ULL;
  }
  // Set a bit while other threads set bits of the same vector; returns
  // whether the bit was already set.
  bool set_shared(std::uint64_t i) {
    const std::uint64_t mask = 1ULL << (i % 64);
    return (__atomic_fetch_or(&words_[static_cast<std::size_t>(i / 64)], mask, __ATOMIC_RELAXED) & mask) != 0ULL;
  }

 private:
  std::vector<std::uint64_t> words_;
};

// Rows of the corrected molecules.parquet, written in row groups of the
// run's row-group size as they arrive (the layout write_molecules_parquet
// produces when it writes the whole table at once).
class CorrectedMoleculeWriter {
 public:
  CorrectedMoleculeWriter(
      const std::filesystem::path& path,
      bool has_qv,
      bool has_overlaps_nucleus,
      bool has_nucleus_distance,
      bool has_transcript_id,
      int row_group_size)
      : has_qv_(has_qv),
        has_overlaps_nucleus_(has_overlaps_nucleus),
        has_nucleus_distance_(has_nucleus_distance),
        has_transcript_id_(has_transcript_id),
        row_group_size_(std::max(row_group_size, 1)) {
    std::vector<std::shared_ptr<arrow::Field>> fields = {
        arrow::field("obs_id", arrow::int64()),
        arrow::field("crop_idx", arrow::int32()),
        arrow::field("tile_x", arrow::int32()),
        arrow::field("tile_y", arrow::int32()),
        arrow::field("tile_z", arrow::int32()),
        arrow::field("x", arrow::float64()),
        arrow::field("y", arrow::float64()),
        arrow::field("z", arrow::float64()),
        arrow::field("gene_idx", arrow::int32()),
        arrow::field("cell_idx", arrow::int32()),
        arrow::field("factor_label", arrow::int32()),
        arrow::field("factor_margin", arrow::float64()),
    };
    if (has_qv_) fields.push_back(arrow::field("qv", arrow::float64()));
    if (has_overlaps_nucleus_) fields.push_back(arrow::field("overlaps_nucleus", arrow::int32()));
    if (has_nucleus_distance_) fields.push_back(arrow::field("nucleus_distance", arrow::float64()));
    if (has_transcript_id_) fields.push_back(arrow::field("transcript_id", arrow::utf8()));
    schema_ = std::make_shared<arrow::Schema>(fields);
    sink_ = arrow_unwrap(arrow::io::FileOutputStream::Open(path.string()), "Open parquet output");
    writer_ = arrow_unwrap(
        parquet::arrow::FileWriter::Open(*schema_, arrow::default_memory_pool(), sink_),
        "Open parquet writer");
  }

  void append(
      std::int64_t obs_id, int crop_idx, const TileKey& key,
      double x, double y, double z, int gene_idx, int cell_idx, int label, double margin,
      double qv, int overlaps_nucleus, double nucleus_distance, const std::string* transcript_id) {
    obs_id_.push_back(obs_id);
    crop_idx_.push_back(crop_idx);
    tile_x_.push_back(key.tx);
    tile_y_.push_back(key.ty);
    tile_z_.push_back(key.tz);
    x_.push_back(x);
    y_.push_back(y);
    z_.push_back(z);
    gene_idx_.push_back(gene_idx);
    cell_idx_.push_back(cell_idx);
    label_.push_back(label);
    margin_.push_back(margin);
    if (has_qv_) qv_.push_back(qv);
    if (has_overlaps_nucleus_) overlaps_nucleus_.push_back(overlaps_nucleus);
    if (has_nucleus_distance_) nucleus_distance_.push_back(nucleus_distance);
    if (has_transcript_id_) transcript_id_.push_back(*transcript_id);
    if (static_cast<int>(obs_id_.size()) >= row_group_size_) flush();
  }

  void close() {
    if (!obs_id_.empty() || total_ == 0) {
      // An empty run is written as one empty table, as write_parquet_table
      // does; the rows of a run smaller than a row group as one row group.
      const auto table = make_table();
      arrow_check(
          writer_->WriteTable(*table, obs_id_.empty() ? 1 : row_group_size_),
          "Write parquet table");
      clear();
    }
    arrow_check(writer_->Close(), "Close parquet writer");
    arrow_check(sink_->Close(), "Close parquet sink");
  }

 private:
  std::shared_ptr<arrow::Table> make_table() const {
    std::vector<std::shared_ptr<arrow::Array>> arrays = {
        build_int64_array(obs_id_),
        build_int32_array(crop_idx_),
        build_int32_array(tile_x_),
        build_int32_array(tile_y_),
        build_int32_array(tile_z_),
        build_double_array(x_),
        build_double_array(y_),
        build_double_array(z_),
        build_int32_array(gene_idx_),
        build_int32_array(cell_idx_),
        build_int32_array(label_),
        build_double_array(margin_),
    };
    if (has_qv_) arrays.push_back(build_double_array(qv_));
    if (has_overlaps_nucleus_) arrays.push_back(build_int32_array(overlaps_nucleus_));
    if (has_nucleus_distance_) arrays.push_back(build_double_array(nucleus_distance_));
    if (has_transcript_id_) arrays.push_back(build_string_array(transcript_id_));
    return arrow::Table::Make(schema_, arrays);
  }

  void flush() {
    const auto table = make_table();
    arrow_check(writer_->WriteTable(*table, row_group_size_), "Write parquet table");
    total_ += static_cast<std::int64_t>(obs_id_.size());
    clear();
  }

  void clear() {
    obs_id_.clear();
    crop_idx_.clear();
    tile_x_.clear();
    tile_y_.clear();
    tile_z_.clear();
    x_.clear();
    y_.clear();
    z_.clear();
    gene_idx_.clear();
    cell_idx_.clear();
    label_.clear();
    margin_.clear();
    qv_.clear();
    overlaps_nucleus_.clear();
    nucleus_distance_.clear();
    transcript_id_.clear();
  }

  bool has_qv_;
  bool has_overlaps_nucleus_;
  bool has_nucleus_distance_;
  bool has_transcript_id_;
  int row_group_size_;
  std::int64_t total_ = 0;
  std::shared_ptr<arrow::Schema> schema_;
  std::shared_ptr<arrow::io::FileOutputStream> sink_;
  std::unique_ptr<parquet::arrow::FileWriter> writer_;
  std::vector<std::int64_t> obs_id_;
  std::vector<int> crop_idx_, tile_x_, tile_y_, tile_z_;
  std::vector<double> x_, y_, z_;
  std::vector<int> gene_idx_, cell_idx_, label_;
  std::vector<double> margin_, qv_;
  std::vector<int> overlaps_nucleus_;
  std::vector<double> nucleus_distance_;
  std::vector<std::string> transcript_id_;
};

// Per-cell results of a correction, indexed by the first cells.parquet row
// of each cell identifier (repeated identifiers are counted together, as
// the string-keyed lookups of write_corrected_run do).
struct CorrectionCellCounts {
  std::vector<std::size_t> canonical;        // cells.parquet row -> first row with its id
  std::vector<std::int64_t> before;          // molecules of the cell
  std::vector<std::int64_t> kept;            // molecules kept
  std::vector<std::uint32_t> factor_counts;  // kept molecules per (cell, factor label)
  std::size_t width = 0;                     // factor labels per cell in factor_counts
  int max_kept_label = std::numeric_limits<int>::min();
  std::vector<std::string> summary_type;     // correction summary cell type

  void add_factor(std::size_t cell, int label) {
    if (static_cast<std::size_t>(label) >= width) {
      std::size_t new_width = std::max<std::size_t>(width * 2, static_cast<std::size_t>(label) + 1);
      std::vector<std::uint32_t> grown(canonical.size() * new_width, 0U);
      for (std::size_t c = 0; c < canonical.size(); ++c) {
        std::copy(factor_counts.begin() + static_cast<std::ptrdiff_t>(c * width),
                  factor_counts.begin() + static_cast<std::ptrdiff_t>((c + 1) * width),
                  grown.begin() + static_cast<std::ptrdiff_t>(c * new_width));
      }
      factor_counts = std::move(grown);
      width = new_width;
    }
    factor_counts[cell * width + static_cast<std::size_t>(label)] += 1U;
  }
};

// cells.parquet of a corrected run from per-cell kept counts (the values
// write_cells_parquet derives from summarize_cells on the kept molecules).
void write_corrected_cells_parquet(
    const std::filesystem::path& path,
    const CellTable& cells,
    const CorrectionCellCounts& counts,
    int row_group_size) {
  const bool any_kept = counts.max_kept_label != std::numeric_limits<int>::min();
  const int n_factors = any_kept ? std::max(counts.max_kept_label + 1, 0) : 0;
  const std::size_t n = cells.cell_ids.size();
  const bool write_cell_type = !cells.cell_types.empty();
  const bool write_sample = !cells.sample_ids.empty();
  const bool write_fov = !cells.fov_ids.empty();

  std::vector<int> cell_idx;
  std::vector<std::string> cell_type;
  std::vector<std::string> sample_id;
  std::vector<std::string> fov_id;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  std::vector<int> transcript_count;
  std::vector<int> dominant_factor;
  std::vector<double> dominant_fraction;
  std::vector<std::vector<double>> factor_fractions(static_cast<std::size_t>(n_factors));
  std::vector<double> fractions(static_cast<std::size_t>(n_factors), 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t c = counts.canonical[i];
    cell_idx.push_back(static_cast<int>(i));
    x.push_back(cells.centroid_x[c]);
    y.push_back(cells.centroid_y[c]);
    z.push_back(cells.centroid_z[c]);
    if (write_cell_type) cell_type.push_back(cells.cell_types[c]);
    if (write_sample) sample_id.push_back(cells.sample_ids[c]);
    if (write_fov) fov_id.push_back(cells.fov_ids[c]);
    const std::int64_t total = counts.kept[c];
    if (total > 0) {
      const int count = static_cast<int>(total);
      int best_factor = -1;
      double best_count = -1.0;
      for (int f = 0; f < n_factors; ++f) {
        const double raw = static_cast<std::size_t>(f) < counts.width
            ? static_cast<double>(counts.factor_counts[c * counts.width + static_cast<std::size_t>(f)])
            : 0.0;
        if (raw > best_count) {
          best_count = raw;
          best_factor = f;
        }
        fractions[static_cast<std::size_t>(f)] = raw / static_cast<double>(count);
      }
      transcript_count.push_back(count);
      dominant_factor.push_back(best_factor + 1);
      dominant_fraction.push_back(
          best_factor >= 0 ? fractions[static_cast<std::size_t>(best_factor)] : 0.0);
      for (int f = 0; f < n_factors; ++f) {
        factor_fractions[static_cast<std::size_t>(f)].push_back(fractions[static_cast<std::size_t>(f)]);
      }
    } else {
      transcript_count.push_back(0);
      dominant_factor.push_back(-1);
      dominant_fraction.push_back(0.0);
      for (int f = 0; f < n_factors; ++f) {
        factor_fractions[static_cast<std::size_t>(f)].push_back(0.0);
      }
    }
  }

  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("cell_idx", arrow::int32()),
      arrow::field("cell_id", arrow::utf8()),
      arrow::field("x", arrow::float64()),
      arrow::field("y", arrow::float64()),
      arrow::field("z", arrow::float64()),
      arrow::field("transcript_count", arrow::int32()),
      arrow::field("dominant_factor", arrow::int32()),
      arrow::field("dominant_fraction", arrow::float64()),
  };
  std::vector<std::shared_ptr<arrow::Array>> arrays = {
      build_int32_array(cell_idx),
      build_string_array(cells.cell_ids),
      build_double_array(x),
      build_double_array(y),
      build_double_array(z),
      build_int32_array(transcript_count),
      build_int32_array(dominant_factor),
      build_double_array(dominant_fraction),
  };
  if (write_cell_type) {
    fields.push_back(arrow::field("cell_type", arrow::utf8()));
    arrays.push_back(build_string_array(cell_type));
  }
  if (write_sample) {
    fields.push_back(arrow::field("sample_id", arrow::utf8()));
    arrays.push_back(build_string_array(sample_id));
  }
  if (write_fov) {
    fields.push_back(arrow::field("fov_id", arrow::utf8()));
    arrays.push_back(build_string_array(fov_id));
  }
  for (int f = 0; f < n_factors; ++f) {
    fields.push_back(arrow::field("factor_" + std::to_string(f + 1) + "_fraction", arrow::float64()));
    arrays.push_back(build_double_array(factor_fractions[static_cast<std::size_t>(f)]));
  }
  write_parquet_table(
      arrow::Table::Make(std::make_shared<arrow::Schema>(fields), arrays), path, row_group_size);
}

// correction_summary.parquet from per-cell counts (as write_correction_summary_parquet).
void write_corrected_summary_parquet(
    const std::filesystem::path& path,
    const CellTable& cells,
    const CorrectionCellCounts& counts,
    int row_group_size) {
  const std::size_t n = cells.cell_ids.size();
  std::vector<int> before(n, 0);
  std::vector<int> after(n, 0);
  std::vector<int> removed(n, 0);
  std::vector<double> fraction_removed(n, 0.0);
  std::vector<int> modified(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    if (counts.canonical[i] != i) continue;
    before[i] = static_cast<int>(counts.before[i]);
    after[i] = static_cast<int>(counts.kept[i]);
    removed[i] = static_cast<int>(counts.before[i] - counts.kept[i]);
    if (before[i] > 0) {
      fraction_removed[i] = static_cast<double>(removed[i]) / static_cast<double>(before[i]);
    }
    modified[i] = removed[i] > 0 ? 1 : 0;
  }
  const auto table_out = arrow::Table::Make(
      arrow::schema({
          arrow::field("cell_id", arrow::utf8()),
          arrow::field("cell_type", arrow::utf8()),
          arrow::field("n_molecules_before", arrow::int32()),
          arrow::field("n_molecules_after", arrow::int32()),
          arrow::field("n_removed", arrow::int32()),
          arrow::field("fraction_removed", arrow::float64()),
          arrow::field("modified", arrow::int32()),
      }),
      {
          build_string_array(cells.cell_ids),
          build_string_array(counts.summary_type),
          build_int32_array(before),
          build_int32_array(after),
          build_int32_array(removed),
          build_double_array(fraction_removed),
          build_int32_array(modified),
      });
  write_parquet_table(table_out, path, row_group_size);
}

}  // namespace

RunCorrectionResult correct_run(
    const std::string& run_path_or_dir,
    const std::string& out_dir,
    const RunCorrectionOptions& options) {
  if (options.factors.size() != options.target_cell_types.size()) {
    throw std::runtime_error("factors and target_cell_types must have the same length");
  }
  if (!options.rule_members.empty() && options.rule_members.size() != options.factors.size()) {
    throw std::runtime_error("rule_members must match the rule count");
  }
  if (options.annotation_cell_ids.size() != options.annotation_labels.size()) {
    throw std::runtime_error("annotation cell_ids and labels must have the same length");
  }

  RunCorrectionResult result;
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  CellTable cells = load_run_cells(run_path_or_dir);
  const std::size_t n_cells = cells.cell_ids.size();
  const std::size_t n_genes = manifest.genes.size();

  // Cell types: the stored ones, replaced by the annotation when one is given.
  const std::vector<std::string> stored_types = cells.cell_types;
  std::unordered_map<std::string, std::string> annotation;
  annotation.reserve(options.annotation_cell_ids.size());
  for (std::size_t i = 0; i < options.annotation_cell_ids.size(); ++i) {
    if (!options.annotation_cell_ids[i].empty() && !options.annotation_labels[i].empty()) {
      annotation.emplace(options.annotation_cell_ids[i], options.annotation_labels[i]);
    }
  }
  const bool annotated = !annotation.empty();
  if (annotated) {
    cells.cell_types.assign(n_cells, "");
    for (std::size_t i = 0; i < n_cells; ++i) {
      const auto found = annotation.find(cells.cell_ids[i]);
      if (found != annotation.end()) cells.cell_types[i] = found->second;
    }
  }
  // Rules match the cell types in use; the correction summary falls back to
  // the molecule-level types for cells whose type is empty.
  const std::vector<std::string>* rule_types =
      annotated ? &cells.cell_types : (stored_types.empty() ? nullptr : &stored_types);
  const std::vector<std::string>* fallback_types =
      annotated && options.annotation_sets_molecule_types
      ? &cells.cell_types
      : (stored_types.empty() ? nullptr : &stored_types);

  // Each cell's type as an integer code.
  std::unordered_map<std::string, int> type_code;
  std::vector<int> cell_type_code(n_cells, -1);
  if (rule_types != nullptr) {
    for (std::size_t i = 0; i < n_cells; ++i) {
      const auto it = type_code.emplace((*rule_types)[i], static_cast<int>(type_code.size())).first;
      cell_type_code[i] = it->second;
    }
  }

  // Rules as lookups by (member, factor label, cell-type code).
  const int min_votes = std::max(1, options.min_votes);
  std::map<int, std::vector<std::size_t>> rules_by_member;
  for (std::size_t rule = 0; rule < options.factors.size(); ++rule) {
    const int member = options.rule_members.empty() ? -1 : options.rule_members[rule];
    rules_by_member[member].push_back(rule);
  }
  std::vector<MemberRuleTable> members;
  for (const auto& [member, rule_ids] : rules_by_member) {
    MemberRuleTable table;
    table.member = member;
    table.n_codes = static_cast<int>(type_code.size());
    std::vector<std::pair<int, int>> pairs;
    for (const auto rule : rule_ids) {
      const auto code = type_code.find(options.target_cell_types[rule]);
      if (code == type_code.end()) continue;
      pairs.emplace_back(options.factors[rule], code->second);
    }
    if (!pairs.empty()) {
      table.factor_min = pairs.front().first;
      table.factor_max = pairs.front().first;
      for (const auto& [factor, code] : pairs) {
        table.factor_min = std::min(table.factor_min, factor);
        table.factor_max = std::max(table.factor_max, factor);
      }
      const std::size_t span =
          static_cast<std::size_t>(static_cast<std::int64_t>(table.factor_max) - table.factor_min + 1);
      table.table.assign(span * static_cast<std::size_t>(table.n_codes), 0);
      for (const auto& [factor, code] : pairs) {
        table.table[static_cast<std::size_t>(factor - table.factor_min) *
                        static_cast<std::size_t>(table.n_codes) +
                    static_cast<std::size_t>(code)] = 1;
      }
    }
    members.push_back(std::move(table));
  }
  const int n_members = static_cast<int>(members.size());

  auto reader = open_parquet_file_reader(manifest.paths.molecules_parquet);
  reader->set_use_threads(true);
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get molecules schema");
  const auto metadata = reader->parquet_reader()->metadata();
  const int n_row_groups = metadata->num_row_groups();
  std::vector<std::int64_t> row_group_start(static_cast<std::size_t>(n_row_groups) + 1, 0);
  for (int rg = 0; rg < n_row_groups; ++rg) {
    row_group_start[static_cast<std::size_t>(rg) + 1] =
        row_group_start[static_cast<std::size_t>(rg)] + metadata->RowGroup(rg)->num_rows();
  }
  const std::int64_t n_rows = row_group_start.back();
  const auto n_rows_u = static_cast<std::uint64_t>(n_rows);
  result.n_molecules = n_rows;

  if (!options.factors.empty() && rule_types == nullptr && n_rows > 0) {
    throw std::runtime_error("TranscriptTable must contain cell_types for apply_removal_rule");
  }

  // Ensemble member labels are aligned row for row with molecules.parquet;
  // they are matched by obs id, which equals the row match when obs ids are
  // unique (checked below).
  std::vector<std::unique_ptr<IntColumnRangeReader::File>> member_files(members.size());
  bool any_member_labels = false;
  for (std::size_t j = 0; j < members.size(); ++j) {
    if (members[j].member < 0) continue;
    member_files[j] = std::make_unique<IntColumnRangeReader::File>(
        ensemble_labels_parquet_path(run_path_or_dir, members[j].member), "label");
    if (member_files[j]->num_rows() != n_rows) {
      throw std::runtime_error("ensemble member labels do not match molecules.parquet row count");
    }
    any_member_labels = true;
  }
  // The molecules are read row group by row group on the threads, each with
  // readers of its own; what depends on the order of the molecules is done
  // by this thread, which takes the row groups in their order.
  const int threads = std::max(1, std::min(options.num_threads, std::max(n_row_groups, 1)));
  // Each thread of the votes holds molecules.parquet and the label file of
  // every member open, each thread of the writing molecules.parquet; the
  // number of threads is lowered where these would take more than half the
  // files the process may open.
  int n_member_files = 0;
  for (const auto& file : member_files) n_member_files += file ? 1 : 0;
  const int vote_threads = threads_within_open_file_limit(
      threads, 1 + n_member_files,
      "Votes of the correction (molecules.parquet and " + std::to_string(n_member_files) +
          " member label files per thread)");
  const int kept_threads = threads_within_open_file_limit(
      threads, 1, "Writing of the corrected run (molecules.parquet per thread)");
  const auto molecules_metadata = metadata;
  auto open_molecules = [&]() {
    auto own = open_parquet_file_reader(manifest.paths.molecules_parquet, molecules_metadata);
    own->set_use_threads(threads == 1);
    return own;
  };

  // Per-cell accumulators.
  CorrectionCellCounts counts;
  counts.canonical.resize(n_cells);
  {
    std::unordered_map<std::string, std::size_t> first_row;
    first_row.reserve(n_cells);
    for (std::size_t i = 0; i < n_cells; ++i) {
      counts.canonical[i] = first_row.emplace(cells.cell_ids[i], i).first->second;
    }
  }
  counts.before.assign(n_cells, 0);
  counts.kept.assign(n_cells, 0);
  counts.width = std::max<std::size_t>(manifest.n_factors, 1);
  counts.factor_counts.assign(n_cells * counts.width, 0U);
  counts.summary_type = cells.cell_types.size() == n_cells
      ? cells.cell_types
      : std::vector<std::string>(n_cells, "");

  // Crop indices of the corrected run: crop names numbered in order of first
  // appearance among all molecules.
  std::unordered_map<std::string, int> new_crop_of_name;
  std::unordered_map<int, int> new_crop_of_parent;
  int last_parent_crop = 0;
  int last_new_crop = 0;
  bool have_last_crop = false;
  auto new_crop_index = [&](int parent_crop) {
    if (have_last_crop && parent_crop == last_parent_crop) return last_new_crop;
    const auto found = new_crop_of_parent.find(parent_crop);
    if (found != new_crop_of_parent.end()) {
      have_last_crop = true;
      last_parent_crop = parent_crop;
      last_new_crop = found->second;
      return found->second;
    }
    const std::string name =
        parent_crop >= 0 && parent_crop < static_cast<int>(manifest.crop_ids.size())
        ? manifest.crop_ids[static_cast<std::size_t>(parent_crop)]
        : std::string();
    int index = -1;
    if (!name.empty()) {
      index = new_crop_of_name.emplace(name, static_cast<int>(new_crop_of_name.size())).first->second;
    }
    new_crop_of_parent.emplace(parent_crop, index);
    return index;
  };
  const double tile_size = manifest.storage_options.tile_size;
  if (tile_size <= 0.0) {
    throw std::runtime_error("tile_size must be positive");
  }
  auto tile_key = [&](int new_crop, double x, double y, double z) {
    return TileKey{new_crop, tile_index(x, tile_size), tile_index(y, tile_size), tile_index(z, tile_size)};
  };

  // Output order: kept molecules sorted by tile key, ties in row order.
  // Kept rows are counted per key; row groups record the range of their keys.
  std::unordered_map<TileKey, std::int64_t, TileKeyHash> key_count;
  std::vector<TileKey> rg_key_min(static_cast<std::size_t>(n_row_groups));
  std::vector<TileKey> rg_key_max(static_cast<std::size_t>(n_row_groups));
  std::vector<char> rg_has_kept(static_cast<std::size_t>(n_row_groups), 0);
  bool kept_in_order = true;
  bool have_previous_key = false;
  TileKey previous_key;
  std::int64_t n_kept = 0;
  TileKey cached_key;
  std::int64_t* cached_count = nullptr;

  BitVector keep(n_rows_u);
  auto layout_row = [&](int rg, std::uint64_t row, bool kept, int cell, int label,
                        int parent_crop, int tx, int ty, int tz) {
    const std::size_t c = counts.canonical[static_cast<std::size_t>(cell)];
    counts.before[c] += 1;
    if (fallback_types != nullptr && counts.summary_type[c].empty()) {
      counts.summary_type[c] = (*fallback_types)[static_cast<std::size_t>(cell)];
    }
    const int crop = new_crop_index(parent_crop);
    if (!kept) return;
    (void)row;
    counts.kept[c] += 1;
    ++n_kept;
    counts.max_kept_label = std::max(counts.max_kept_label, label);
    if (label >= 0) counts.add_factor(c, label);
    const TileKey key{crop, tx, ty, tz};
    auto& has = rg_has_kept[static_cast<std::size_t>(rg)];
    auto& kmin = rg_key_min[static_cast<std::size_t>(rg)];
    auto& kmax = rg_key_max[static_cast<std::size_t>(rg)];
    if (!has) {
      has = 1;
      kmin = key;
      kmax = key;
    } else {
      if (key < kmin) kmin = key;
      if (kmax < key) kmax = key;
    }
    if (have_previous_key && key < previous_key) kept_in_order = false;
    previous_key = key;
    have_previous_key = true;
    if (cached_count == nullptr || !(cached_key == key)) {
      cached_key = key;
      cached_count = &key_count[key];
    }
    *cached_count += 1;
  };

  // The draw of a count-level removal: the hashes of the cell identifiers
  // and gene names that key it, and each cell's first position among the
  // count entries taken cell after cell.
  const bool drawing = options.draw_counts != nullptr;
  std::vector<std::uint64_t> draw_cell_hash, draw_gene_hash;
  std::vector<std::int64_t> draw_offset;
  SequentialCountDraw sequential_draw;
  // The molecules of the run must number, for every cell and gene, what the
  // counts give: the draw takes k of the n molecules the counts state, and
  // with another number in the run it would take too few or too many.
  std::unique_ptr<CountEntryCheck> draw_check;
  const auto draw_count_mismatch = [&](std::size_t cell, int gene, const std::string& in_run, std::uint32_t counted) {
    return std::runtime_error(
        "the counts given for the draw are not the molecule numbers of the run: cell '" + cells.cell_ids[cell] +
        "' holds " + in_run + " of gene '" + manifest.genes[static_cast<std::size_t>(gene)] + "' in the run and " +
        std::to_string(counted) + " in the counts. The amounts of a model are realized on the run whose " +
        "molecules the model counted");
  };
  if (drawing) {
    if (options.limit || !options.factors.empty()) {
      throw std::runtime_error("a draw of a count-level removal takes no rules and no limit");
    }
    const CellGeneCounts& held = *options.draw_counts;
    if (held.cell_ids != cells.cell_ids || held.genes != manifest.genes || held.begin.size() != n_cells ||
        held.end.size() != n_cells) {
      throw std::runtime_error("the counts given for the draw are not those of the run");
    }
    draw_offset = cell_row_pointer(held);
    if (options.draw_amounts == nullptr ||
        static_cast<std::int64_t>(options.draw_amounts->size()) != draw_offset.back()) {
      throw std::runtime_error("the amounts given for the draw do not match the count entries of the run");
    }
    for (std::size_t c = 0; c < n_cells; ++c) {
      for (std::int64_t p = held.begin[c] + 1; p < held.end[c]; ++p) {
        if (held.gene[static_cast<std::size_t>(p)] <= held.gene[static_cast<std::size_t>(p - 1)]) {
          throw std::runtime_error("the counts given for the draw do not hold each cell's genes in ascending order");
        }
      }
    }
    draw_check = std::make_unique<CountEntryCheck>(draw_offset.back());
    draw_cell_hash.resize(n_cells);
    for (std::size_t c = 0; c < n_cells; ++c) draw_cell_hash[c] = count_draw_name_hash(cells.cell_ids[c]);
    draw_gene_hash.resize(n_genes);
    for (std::size_t g = 0; g < n_genes; ++g) draw_gene_hash[g] = count_draw_name_hash(manifest.genes[g]);
    result.drawn = true;
    for (const double a : *options.draw_amounts) result.draw_amount_molecules += a > 0.0 ? a : 0.0;
  }

  // Pass 1: votes and keep bits, read in row groups.
  const bool limited = options.limit;
  CountRemovalCodes limit_codes;
  RemovedMolecules removed;
  std::vector<int> removed_cell;
  std::vector<int> removed_gene;
  if (limited) {
    if (!(options.limit_scale >= 0.0)) {
      throw std::runtime_error("limit_removal: scale must be non-negative");
    }
    limit_codes = count_removal_codes(
        CountRemoval{options.limit_cell_ids, options.limit_genes, options.limit_amounts});
    removed.n_molecules = n_rows_u;
  }
  result.vote_histogram.assign(static_cast<std::size_t>(n_members), 0);
  std::vector<std::uint64_t> seen_obs;
  {
    // Without a limit the keep bits are final here, so the layout is
    // collected in the same pass.
    std::vector<int> projected = {
        find_column_index(schema, "cell_idx"),
        find_column_index(schema, "gene_idx"),
        find_column_index(schema, "factor_label"),
    };
    if (!limited) {
      projected.push_back(find_column_index(schema, "crop_idx"));
      projected.push_back(find_column_index(schema, "x"));
      projected.push_back(find_column_index(schema, "y"));
      projected.push_back(find_column_index(schema, "z"));
    }
    const int obs_col = static_cast<int>(projected.size());
    if (any_member_labels) projected.push_back(find_column_index(schema, "obs_id"));
    // What a row group gives for each of its rows.
    struct VotedGroup {
      std::vector<int> cell;
      std::vector<int> gene;
      std::vector<int> label;
      std::vector<int> votes;
      // with a draw: per row the count entry of its cell and gene (-1 without an amount), the molecules the
      // entry holds and the number the draw takes of them
      std::vector<std::int64_t> draw_entry;
      std::vector<std::uint32_t> draw_n;
      std::vector<std::uint32_t> draw_k;
      std::vector<int> parent_crop;   // with the tiles, when the layout is collected in this pass
      std::vector<int> tx;
      std::vector<int> ty;
      std::vector<int> tz;
      std::vector<std::int64_t> obs;  // when members are matched
    };
    struct VoteReaders {
      std::unique_ptr<parquet::arrow::FileReader> molecules;
      std::vector<std::unique_ptr<IntColumnRangeReader>> members;
      std::vector<std::vector<int>> member_labels;
    };
    std::vector<VoteReaders> vote_readers(static_cast<std::size_t>(vote_threads));
    ordered_parallel<VotedGroup>(
        n_row_groups, vote_threads,
        [&](int worker, int rg) {
          auto& own = vote_readers[static_cast<std::size_t>(worker)];
          if (!own.molecules) {
            own.molecules = open_molecules();
            own.members.resize(members.size());
            own.member_labels.resize(members.size());
            for (std::size_t j = 0; j < members.size(); ++j) {
              if (member_files[j]) own.members[j] = std::make_unique<IntColumnRangeReader>(*member_files[j]);
            }
          }
          const std::int64_t first_row = row_group_start[static_cast<std::size_t>(rg)];
          const std::int64_t group_rows = row_group_start[static_cast<std::size_t>(rg) + 1] - first_row;
          for (std::size_t j = 0; j < members.size(); ++j) {
            if (own.members[j]) own.members[j]->read(first_row, group_rows, own.member_labels[j]);
          }
          VotedGroup group;
          const auto rows = static_cast<std::size_t>(group_rows);
          group.cell.reserve(rows);
          group.label.reserve(rows);
          group.votes.reserve(rows);
          if (limited) group.gene.reserve(rows);
          if (!limited) {
            group.parent_crop.reserve(rows);
            group.tx.reserve(rows);
            group.ty.reserve(rows);
            group.tz.reserve(rows);
          }
          if (any_member_labels) group.obs.reserve(rows);
          auto batches = arrow_unwrap(
              own.molecules->GetRecordBatchReader({rg}, projected), "Get molecules record batch reader");
          std::shared_ptr<arrow::RecordBatch> batch;
          std::size_t in_group = 0;
          while (true) {
            arrow_check(batches->ReadNext(&batch), "Read molecules record batch");
            if (!batch) break;
            const std::int64_t n = batch->num_rows();
            NumericArrayView cell_view(batch->column(0));
            NumericArrayView gene_view(batch->column(1));
            NumericArrayView label_view(batch->column(2));
            std::shared_ptr<arrow::Array> crop_array, x_array, y_array, z_array, obs_array;
            if (!limited) {
              crop_array = batch->column(3);
              x_array = batch->column(4);
              y_array = batch->column(5);
              z_array = batch->column(6);
            }
            if (any_member_labels) obs_array = batch->column(obs_col);
            NumericArrayView crop_view(crop_array);
            NumericArrayView x_view(x_array);
            NumericArrayView y_view(y_array);
            NumericArrayView z_view(z_array);
            NumericArrayView obs_view(obs_array);
            for (std::int64_t i = 0; i < n; ++i, ++in_group) {
              const int gene = gene_view.int_value(i);
              const int cell = cell_view.int_value(i);
              if (gene < 0 || gene >= static_cast<int>(n_genes)) {
                throw std::runtime_error("gene_idx out of range in molecules.parquet");
              }
              if (cell < 0 || cell >= static_cast<int>(n_cells)) {
                throw std::runtime_error("cell_idx out of range in molecules.parquet");
              }
              if (any_member_labels) {
                const auto obs = static_cast<std::int64_t>(obs_view.value(i));
                if (obs < 0) throw std::runtime_error("negative obs id in molecules.parquet");
                group.obs.push_back(obs);
              }
              const int label = label_view.int_value(i);
              const int code = cell_type_code[static_cast<std::size_t>(cell)];
              int votes = 0;
              for (std::size_t j = 0; j < members.size(); ++j) {
                const int member_label = own.members[j] ? own.member_labels[j][in_group] : label;
                if (members[j].removes(member_label, code)) ++votes;
              }
              group.cell.push_back(cell);
              group.label.push_back(label);
              group.votes.push_back(votes);
              if (limited || drawing) group.gene.push_back(gene);
              if (drawing) {
                // the entry of the cell and gene among the cell's entries (genes ascending), and its draw
                const auto c = static_cast<std::size_t>(cell);
                const std::int32_t* first = options.draw_counts->gene.data() + options.draw_counts->begin[c];
                const std::int32_t* last = options.draw_counts->gene.data() + options.draw_counts->end[c];
                const std::int32_t* at = std::lower_bound(first, last, static_cast<std::int32_t>(gene));
                std::int64_t entry = -1;
                std::uint32_t n_entry = 0, k_entry = 0;
                if (at != last && *at == gene) {
                  entry = draw_offset[c] + (at - first);
                  const double amount = (*options.draw_amounts)[static_cast<std::size_t>(entry)];
                  n_entry = options.draw_counts->count[static_cast<std::size_t>(options.draw_counts->begin[c] + (at - first))];
                  if (amount > 0.0) {
                    k_entry = static_cast<std::uint32_t>(count_draw_number(
                        count_draw_key(options.draw_seed, draw_cell_hash[c], draw_gene_hash[static_cast<std::size_t>(gene)]),
                        amount, n_entry));
                  }
                }
                group.draw_entry.push_back(entry);
                group.draw_n.push_back(n_entry);
                group.draw_k.push_back(k_entry);
              }
              if (!limited) {
                group.parent_crop.push_back(crop_view.int_value(i));
                group.tx.push_back(tile_index(x_view.value(i), tile_size));
                group.ty.push_back(tile_index(y_view.value(i), tile_size));
                group.tz.push_back(tile_index(z_view.value(i), tile_size));
              }
            }
          }
          if (in_group != rows) {
            throw std::runtime_error("a row group of molecules.parquet delivered another number of rows than it holds");
          }
          return group;
        },
        [&](int rg, VotedGroup& group) {
          std::uint64_t row = static_cast<std::uint64_t>(row_group_start[static_cast<std::size_t>(rg)]);
          const std::size_t rows = group.cell.size();
          for (std::size_t i = 0; i < rows; ++i, ++row) {
            if (any_member_labels) {
              const std::int64_t obs = group.obs[i];
              const auto word = static_cast<std::size_t>(obs / 64);
              if (word >= seen_obs.size()) seen_obs.resize(std::max(word + 1, seen_obs.size() * 2), 0ULL);
              const std::uint64_t bit = 1ULL << (obs % 64);
              if (seen_obs[word] & bit) {
                throw std::runtime_error(
                    "obs id repeated in molecules.parquet; ensemble member labels cannot be matched");
              }
              seen_obs[word] |= bit;
            }
            const int votes = group.votes[i];
            if (votes > 0) result.vote_histogram[static_cast<std::size_t>(votes - 1)] += 1;
            bool kept = votes < min_votes;
            if (drawing) {
              const auto c = static_cast<std::size_t>(group.cell[i]);
              if (group.draw_entry[i] < 0) {
                throw draw_count_mismatch(c, group.gene[i], "a molecule", 0);
              }
              if (!draw_check->add(group.draw_entry[i], group.draw_n[i])) {
                throw draw_count_mismatch(c, group.gene[i], "more than " + std::to_string(group.draw_n[i]) +
                                          (group.draw_n[i] == 1 ? " molecule" : " molecules"), group.draw_n[i]);
              }
            }
            if (drawing && group.draw_k[i] > 0) {
              // the molecules of a cell and gene are taken in the order of the file
              const auto c = static_cast<std::size_t>(group.cell[i]);
              const auto g = static_cast<std::size_t>(options.draw_counts->gene[static_cast<std::size_t>(
                  options.draw_counts->begin[c] + (group.draw_entry[i] - draw_offset[c]))]);
              kept = !sequential_draw.take(group.draw_entry[i],
                                           count_draw_key(options.draw_seed, draw_cell_hash[c], draw_gene_hash[g]),
                                           group.draw_n[i], group.draw_k[i]);
            }
            if (kept) {
              keep.set(row);
            } else if (limited) {
              removed.index.push_back(row);
              removed.votes.push_back(votes);
              removed_cell.push_back(group.cell[i]);
              removed_gene.push_back(group.gene[i]);
            }
            if (!limited) {
              layout_row(rg, row, kept, group.cell[i], group.label[i], group.parent_crop[i],
                         group.tx[i], group.ty[i], group.tz[i]);
            }
          }
        });
  }
  seen_obs.clear();
  seen_obs.shrink_to_fit();
  if (drawing) {
    // every count entry with molecules has received them all
    const CellGeneCounts& held = *options.draw_counts;
    std::int64_t with_molecules = 0;
    for (std::size_t c = 0; c < n_cells; ++c) {
      for (std::int64_t p = held.begin[c]; p < held.end[c]; ++p) with_molecules += held.count[static_cast<std::size_t>(p)] > 0 ? 1 : 0;
    }
    if (draw_check->complete() != with_molecules) {
      for (std::size_t c = 0; c < n_cells; ++c) {
        for (std::int64_t p = held.begin[c]; p < held.end[c]; ++p) {
          const std::int64_t entry = draw_offset[c] + (p - held.begin[c]);
          const std::uint32_t counted = held.count[static_cast<std::size_t>(p)];
          if (counted == 0 || draw_check->complete(entry)) continue;
          const std::uint32_t in_run = draw_check->partial(entry);
          throw draw_count_mismatch(c, held.gene[static_cast<std::size_t>(p)],
                                    std::to_string(in_run) + (in_run == 1 ? " molecule" : " molecules"), counted);
        }
      }
    }
    draw_check.reset();
  }

  // The optional limit per cell and gene restores removed molecules.
  if (limited) {
    std::unordered_map<std::string, std::int64_t> extra_key;
    removed.key.reserve(removed.index.size());
    for (std::size_t p = 0; p < removed.index.size(); ++p) {
      const std::string& cell_id = cells.cell_ids[static_cast<std::size_t>(removed_cell[p])];
      const std::string& gene = manifest.genes[static_cast<std::size_t>(removed_gene[p])];
      std::int64_t key = limit_codes.key(cell_id, gene);
      if (key < 0) {
        key = extra_key.emplace(cell_id + '\t' + gene, -2 - static_cast<std::int64_t>(extra_key.size()))
                  .first->second;
      }
      removed.key.push_back(key);
    }
    removed_cell = {};
    removed_gene = {};
    const auto outcome = limit_removed_molecules(
        removed, limit_codes, options.limit_scale, options.limit_seed);
    for (std::size_t p = 0; p < removed.index.size(); ++p) {
      if (outcome.restore[p]) keep.set(removed.index[p]);
    }
    result.limited = true;
    result.limit_amount_molecules = outcome.amount_molecules;
    result.limit_cap_molecules = outcome.limit_molecules;
    result.limit_restored = outcome.restored;
    removed = RemovedMolecules{};

    // Pass 2: per-cell counts and the output layout under the final keep bits.
    const std::vector<int> projected = {
        find_column_index(schema, "cell_idx"),
        find_column_index(schema, "factor_label"),
        find_column_index(schema, "crop_idx"),
        find_column_index(schema, "x"),
        find_column_index(schema, "y"),
        find_column_index(schema, "z"),
    };
    for (int rg = 0; rg < n_row_groups; ++rg) {
      auto batches = arrow_unwrap(
          reader->GetRecordBatchReader({rg}, projected), "Get molecules record batch reader");
      std::uint64_t row = static_cast<std::uint64_t>(row_group_start[static_cast<std::size_t>(rg)]);
      std::shared_ptr<arrow::RecordBatch> batch;
      while (true) {
        arrow_check(batches->ReadNext(&batch), "Read molecules record batch");
        if (!batch) break;
        NumericArrayView cell_view(batch->column(0));
        NumericArrayView label_view(batch->column(1));
        NumericArrayView crop_view(batch->column(2));
        NumericArrayView x_view(batch->column(3));
        NumericArrayView y_view(batch->column(4));
        NumericArrayView z_view(batch->column(5));
        for (std::int64_t i = 0; i < batch->num_rows(); ++i, ++row) {
          layout_row(rg, row, keep.test(row), cell_view.int_value(i), label_view.int_value(i),
                     crop_view.int_value(i), tile_index(x_view.value(i), tile_size),
                     tile_index(y_view.value(i), tile_size), tile_index(z_view.value(i), tile_size));
        }
      }
    }
  }
  result.n_removed = n_rows - n_kept;

  const RunPaths paths = make_run_paths(out_dir);
  ensure_directory(paths.root_dir);
  ensure_directory(paths.scores_dir);
  ensure_directory(paths.corrected_dir);
  const int row_group_size = manifest.storage_options.parquet_row_group_size;

  write_corrected_cells_parquet(paths.cells_parquet, cells, counts, row_group_size);
  write_corrected_summary_parquet(
      correction_summary_parquet_path(paths.root_dir), cells, counts, row_group_size);

  // Molecules: optional columns are written when the parent has them and has
  // molecules.
  const bool has_qv = has_column(schema, "qv") && n_rows > 0;
  const bool has_overlaps_nucleus = has_column(schema, "overlaps_nucleus") && n_rows > 0;
  const bool has_nucleus_distance = has_column(schema, "nucleus_distance") && n_rows > 0;
  const bool has_tx_id = has_column(schema, "transcript_id") && n_rows > 0;
  {
    CorrectedMoleculeWriter writer(
        paths.molecules_parquet, has_qv, has_overlaps_nucleus, has_nucleus_distance, has_tx_id,
        row_group_size);
    std::vector<int> projected = {
        find_column_index(schema, "crop_idx"),
        find_column_index(schema, "x"),
        find_column_index(schema, "y"),
        find_column_index(schema, "z"),
        find_column_index(schema, "gene_idx"),
        find_column_index(schema, "cell_idx"),
        find_column_index(schema, "factor_label"),
        find_column_index(schema, "factor_margin"),
    };
    if (has_qv) projected.push_back(find_column_index(schema, "qv"));
    if (has_overlaps_nucleus) projected.push_back(find_column_index(schema, "overlaps_nucleus"));
    if (has_nucleus_distance) projected.push_back(find_column_index(schema, "nucleus_distance"));
    if (has_tx_id) projected.push_back(find_column_index(schema, "transcript_id"));

    // The kept rows of a row group with their columns, as the row group's
    // thread reads them.
    struct KeptRows {
      std::vector<std::int64_t> row;
      std::vector<TileKey> key;
      std::vector<int> gene, cell, label, overlaps;
      std::vector<double> x, y, z, margin, qv, distance;
      std::vector<std::string> transcript_id;
    };
    std::vector<std::unique_ptr<parquet::arrow::FileReader>> kept_readers(static_cast<std::size_t>(kept_threads));
    // Every crop of the parent was given its index when the rows were laid
    // out, so the threads only look it up.
    const auto crop_of_parent = [&](int parent_crop) { return new_crop_of_parent.at(parent_crop); };

    // Visit the kept rows of the row groups whose key range meets [lo, hi],
    // in the order of the rows. The row groups are read on the threads.
    auto for_each_kept_row = [&](const TileKey* lo, const TileKey* hi, auto&& visit) {
      std::vector<int> wanted;
      for (int rg = 0; rg < n_row_groups; ++rg) {
        if (!rg_has_kept[static_cast<std::size_t>(rg)]) continue;
        if (lo != nullptr && (rg_key_max[static_cast<std::size_t>(rg)] < *lo ||
                              *hi < rg_key_min[static_cast<std::size_t>(rg)])) {
          continue;
        }
        wanted.push_back(rg);
      }
      ordered_parallel<KeptRows>(
          static_cast<int>(wanted.size()), kept_threads,
          [&](int worker, int task) {
            auto& own = kept_readers[static_cast<std::size_t>(worker)];
            if (!own) own = open_molecules();
            const int rg = wanted[static_cast<std::size_t>(task)];
            KeptRows out;
            auto batches = arrow_unwrap(
                own->GetRecordBatchReader({rg}, projected), "Get molecules record batch reader");
            std::uint64_t row = static_cast<std::uint64_t>(row_group_start[static_cast<std::size_t>(rg)]);
            std::shared_ptr<arrow::RecordBatch> batch;
            while (true) {
              arrow_check(batches->ReadNext(&batch), "Read molecules record batch");
              if (!batch) break;
              int col = 0;
              NumericArrayView crop_view(batch->column(col++));
              NumericArrayView x_view(batch->column(col++));
              NumericArrayView y_view(batch->column(col++));
              NumericArrayView z_view(batch->column(col++));
              NumericArrayView gene_view(batch->column(col++));
              NumericArrayView cell_view(batch->column(col++));
              NumericArrayView label_view(batch->column(col++));
              NumericArrayView margin_view(batch->column(col++));
              std::shared_ptr<arrow::Array> qv_array;
              std::shared_ptr<arrow::Array> overlaps_array;
              std::shared_ptr<arrow::Array> distance_array;
              std::shared_ptr<arrow::Array> tx_array;
              if (has_qv) qv_array = batch->column(col++);
              if (has_overlaps_nucleus) overlaps_array = batch->column(col++);
              if (has_nucleus_distance) distance_array = batch->column(col++);
              if (has_tx_id) tx_array = batch->column(col++);
              NumericArrayView qv_view(qv_array);
              NumericArrayView overlaps_view(overlaps_array);
              NumericArrayView distance_view(distance_array);
              std::optional<StringArrayView> tx_view;
              if (has_tx_id) tx_view.emplace(tx_array);
              for (std::int64_t i = 0; i < batch->num_rows(); ++i, ++row) {
                if (!keep.test(row)) continue;
                const double x = x_view.value(i);
                const double y = y_view.value(i);
                const double z = z_view.value(i);
                const TileKey key = tile_key(crop_of_parent(crop_view.int_value(i)), x, y, z);
                if (lo != nullptr && (key < *lo || *hi < key)) continue;
                out.row.push_back(static_cast<std::int64_t>(row));
                out.key.push_back(key);
                out.x.push_back(x);
                out.y.push_back(y);
                out.z.push_back(z);
                out.gene.push_back(gene_view.int_value(i));
                out.cell.push_back(cell_view.int_value(i));
                out.label.push_back(label_view.int_value(i));
                out.margin.push_back(margin_view.value(i));
                if (has_qv) out.qv.push_back(qv_view.value(i));
                if (has_overlaps_nucleus) out.overlaps.push_back(overlaps_view.int_value(i));
                if (has_nucleus_distance) out.distance.push_back(distance_view.value(i));
                if (has_tx_id) out.transcript_id.push_back(tx_view->value(i));
              }
            }
            return out;
          },
          [&](int, KeptRows& rows) {
            for (std::size_t i = 0; i < rows.row.size(); ++i) {
              visit(rows.row[i], rows.key[i].crop, rows.key[i], rows.x[i], rows.y[i], rows.z[i],
                    rows.gene[i], rows.cell[i], rows.label[i], rows.margin[i],
                    has_qv ? rows.qv[i] : 0.0,
                    has_overlaps_nucleus ? rows.overlaps[i] : 0,
                    has_nucleus_distance ? rows.distance[i] : 0.0,
                    has_tx_id ? &rows.transcript_id[i] : nullptr);
            }
          });
    };

    if (kept_in_order) {
      // Kept rows already follow the tile order: copy them as they are read.
      for_each_kept_row(nullptr, nullptr, [&](auto&&... values) { writer.append(values...); });
    } else {
      // Sort by tile key: keys in order, grouped so that each group's rows fit
      // the buffer; each group is gathered in one pass over its row groups.
      std::vector<std::pair<TileKey, std::int64_t>> keys(key_count.begin(), key_count.end());
      key_count.clear();
      std::sort(keys.begin(), keys.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      const auto budget = static_cast<std::int64_t>(std::max<std::size_t>(options.max_buffered_molecules, 1));
      std::size_t first = 0;
      while (first < keys.size()) {
        std::size_t last = first;
        std::int64_t group_rows = keys[first].second;
        while (last + 1 < keys.size() && group_rows + keys[last + 1].second <= budget) {
          ++last;
          group_rows += keys[last].second;
        }
        std::unordered_map<TileKey, std::int64_t, TileKeyHash> cursor;
        cursor.reserve(last - first + 1);
        std::int64_t offset = 0;
        for (std::size_t k = first; k <= last; ++k) {
          cursor.emplace(keys[k].first, offset);
          offset += keys[k].second;
        }
        const auto rows = static_cast<std::size_t>(group_rows);
        std::vector<std::int64_t> g_obs(rows);
        std::vector<int> g_crop(rows), g_gene(rows), g_cell(rows), g_label(rows), g_overlaps;
        std::vector<double> g_x(rows), g_y(rows), g_z(rows), g_margin(rows), g_qv, g_distance;
        std::vector<std::string> g_tx;
        if (has_qv) g_qv.resize(rows);
        if (has_overlaps_nucleus) g_overlaps.resize(rows);
        if (has_nucleus_distance) g_distance.resize(rows);
        if (has_tx_id) g_tx.resize(rows);
        TileKey last_key;
        std::int64_t* last_cursor = nullptr;
        for_each_kept_row(
            &keys[first].first, &keys[last].first,
            [&](std::int64_t obs, int crop, const TileKey& key, double x, double y, double z,
                int gene, int cell, int label, double margin, double qv, int overlaps,
                double distance, const std::string* tx) {
              if (last_cursor == nullptr || !(last_key == key)) {
                last_key = key;
                last_cursor = &cursor.at(key);
              }
              const auto pos = static_cast<std::size_t>((*last_cursor)++);
              g_obs[pos] = obs;
              g_crop[pos] = crop;
              g_x[pos] = x;
              g_y[pos] = y;
              g_z[pos] = z;
              g_gene[pos] = gene;
              g_cell[pos] = cell;
              g_label[pos] = label;
              g_margin[pos] = margin;
              if (has_qv) g_qv[pos] = qv;
              if (has_overlaps_nucleus) g_overlaps[pos] = overlaps;
              if (has_nucleus_distance) g_distance[pos] = distance;
              if (has_tx_id) g_tx[pos] = *tx;
            });
        for (std::size_t pos = 0; pos < rows; ++pos) {
          writer.append(g_obs[pos], g_crop[pos], tile_key(g_crop[pos], g_x[pos], g_y[pos], g_z[pos]),
                        g_x[pos], g_y[pos], g_z[pos],
                        g_gene[pos], g_cell[pos], g_label[pos], g_margin[pos],
                        has_qv ? g_qv[pos] : 0.0,
                        has_overlaps_nucleus ? g_overlaps[pos] : 0,
                        has_nucleus_distance ? g_distance[pos] : 0.0,
                        has_tx_id ? &g_tx[pos] : nullptr);
        }
        first = last + 1;
      }
    }
    writer.close();
  }

  std::filesystem::copy_file(
      manifest.paths.factors_parquet,
      paths.factors_parquet,
      std::filesystem::copy_options::overwrite_existing);
  if (!manifest.paths.training_rows_parquet.empty() &&
      std::filesystem::exists(manifest.paths.training_rows_parquet)) {
    std::filesystem::copy_file(
        manifest.paths.training_rows_parquet,
        paths.training_rows_parquet,
        std::filesystem::copy_options::overwrite_existing);
  }

  RunManifest out_manifest = manifest;
  out_manifest.run_type = "corrected";
  out_manifest.paths = paths;
  out_manifest.parent_run = std::filesystem::absolute(resolve_run_dir(run_path_or_dir)).string();
  out_manifest.n_transcripts = static_cast<std::size_t>(n_kept);
  out_manifest.n_cells = cells.size();
  out_manifest.removal_file_written = false;
  out_manifest.removal_file_reason.clear();
  out_manifest.realization_draw = drawing ? std::string(kCountDraw) : std::string();
  out_manifest.realization_seed = drawing ? options.draw_seed : 0;
  write_manifest_json(out_manifest);

  // The removal file needs the run's manifest on disk; it records its
  // outcome in run.json itself.
  const auto outcome = write_run_removal_file(paths.root_dir, options.removal_file, std::max(options.num_threads, 1));
  out_manifest.removal_file_written = outcome.written;
  out_manifest.removal_file_reason = outcome.reason;

  result.manifest = out_manifest;
  result.n_members = n_members;
  result.min_votes = min_votes;
  return result;
}

RunCorrectionResult realize_run(
    const std::string& run_path_or_dir,
    const std::string& out_dir,
    const CellGeneCounts& model_counts,
    const std::vector<double>& amounts,
    std::uint64_t seed,
    bool removal_file,
    int num_threads) {
  const std::vector<std::int64_t> model_pointer = cell_row_pointer(model_counts);
  if (static_cast<std::int64_t>(amounts.size()) != model_pointer.back()) {
    throw std::runtime_error("realize: the amounts do not match the count entries of the model");
  }
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  const CellTable cells = load_run_cells(run_path_or_dir);
  const auto ascending = [](const CellGeneCounts& counts) {
    for (std::size_t c = 0; c < counts.n_cells(); ++c) {
      for (std::int64_t p = counts.begin[c] + 1; p < counts.end[c]; ++p) {
        if (counts.gene[static_cast<std::size_t>(p)] <= counts.gene[static_cast<std::size_t>(p - 1)]) return false;
      }
    }
    return true;
  };
  RunCorrectionOptions options;
  options.draw_seed = seed;
  options.removal_file = removal_file;
  options.num_threads = std::max(1, num_threads);
  // The counts of the model serve as those of the run when they name the
  // same cells and genes in the same order with each cell's genes ascending
  // (the draw then checks, molecule by molecule, that the run holds the
  // number each count states, and stops when it does not). Otherwise the
  // run is counted, each of its entries takes the amount of the model's
  // entry of the same cell and gene, and the two counts are compared here.
  if (model_counts.cell_ids == cells.cell_ids && model_counts.genes == manifest.genes && ascending(model_counts)) {
    options.draw_counts = &model_counts;
    options.draw_amounts = &amounts;
    return correct_run(run_path_or_dir, out_dir, options);
  }
  const CellGeneCounts run_counts = collect_run_cell_gene_counts(run_path_or_dir, options.num_threads);
  std::unordered_map<std::string, std::size_t> model_cell;
  model_cell.reserve(model_counts.n_cells());
  for (std::size_t c = 0; c < model_counts.n_cells(); ++c) model_cell.emplace(model_counts.cell_ids[c], c);
  std::unordered_map<std::string, int> model_gene;
  for (std::size_t g = 0; g < model_counts.n_genes(); ++g) model_gene.emplace(model_counts.genes[g], static_cast<int>(g));
  std::vector<int> gene_of_run(run_counts.n_genes(), -1);
  for (std::size_t g = 0; g < run_counts.n_genes(); ++g) {
    const auto found = model_gene.find(run_counts.genes[g]);
    if (found != model_gene.end()) gene_of_run[g] = found->second;
  }
  const std::vector<std::int64_t> run_pointer = cell_row_pointer(run_counts);
  std::vector<double> run_amounts(static_cast<std::size_t>(run_pointer.back()), 0.0);
  std::vector<double> amount_of_gene(model_counts.n_genes(), 0.0);
  // the model's count of this cell by gene, and what the run holds of it
  std::vector<std::uint64_t> count_of_gene(model_counts.n_genes(), 0);
  std::vector<std::uint64_t> run_of_gene(model_counts.n_genes(), 0);
  const auto mismatch = [&](std::size_t c, int g, std::uint64_t in_run, std::uint64_t counted) {
    return std::runtime_error(
        "realize: the counts of the model are not the molecule numbers of the run: cell '" + run_counts.cell_ids[c] +
        "' holds " + std::to_string(in_run) + (in_run == 1 ? " molecule" : " molecules") + " of gene '" +
        model_counts.genes[static_cast<std::size_t>(g)] + "' in the run and " + std::to_string(counted) +
        " in the counts. The amounts of a model are realized on the run whose molecules the model counted");
  };
  for (std::size_t c = 0; c < run_counts.n_cells(); ++c) {
    const auto found = model_cell.find(run_counts.cell_ids[c]);
    if (found == model_cell.end()) continue;
    const std::size_t m = found->second;
    // the model's amounts and counts of this cell by gene, read for the run's entries, then cleared
    for (std::int64_t p = model_counts.begin[m], at = model_pointer[m]; p < model_counts.end[m]; ++p, ++at) {
      const auto g = static_cast<std::size_t>(model_counts.gene[static_cast<std::size_t>(p)]);
      amount_of_gene[g] += std::max(amounts[static_cast<std::size_t>(at)], 0.0);
      count_of_gene[g] += model_counts.count[static_cast<std::size_t>(p)];
    }
    for (std::int64_t p = run_counts.begin[c], at = run_pointer[c]; p < run_counts.end[c]; ++p, ++at) {
      const int g = gene_of_run[static_cast<std::size_t>(run_counts.gene[static_cast<std::size_t>(p)])];
      if (g < 0) continue;
      run_amounts[static_cast<std::size_t>(at)] = amount_of_gene[static_cast<std::size_t>(g)];
      run_of_gene[static_cast<std::size_t>(g)] += run_counts.count[static_cast<std::size_t>(p)];
      if (run_of_gene[static_cast<std::size_t>(g)] > count_of_gene[static_cast<std::size_t>(g)]) {
        throw mismatch(c, g, run_of_gene[static_cast<std::size_t>(g)], count_of_gene[static_cast<std::size_t>(g)]);
      }
    }
    for (std::int64_t p = model_counts.begin[m]; p < model_counts.end[m]; ++p) {
      const auto g = static_cast<std::size_t>(model_counts.gene[static_cast<std::size_t>(p)]);
      if (run_of_gene[g] != count_of_gene[g]) {
        throw mismatch(c, static_cast<int>(g), run_of_gene[g], count_of_gene[g]);
      }
    }
    for (std::int64_t p = model_counts.begin[m]; p < model_counts.end[m]; ++p) {
      const auto g = static_cast<std::size_t>(model_counts.gene[static_cast<std::size_t>(p)]);
      amount_of_gene[g] = 0.0;
      count_of_gene[g] = 0;
      run_of_gene[g] = 0;
    }
  }
  options.draw_counts = &run_counts;
  options.draw_amounts = &run_amounts;
  return correct_run(run_path_or_dir, out_dir, options);
}

// --- Molecules a stored correction removed ---

namespace {

// Call visit(row, value) for every row of one integer column, read one row
// group at a time.
// The row groups are read on up to num_threads threads, each with a reader
// of its own, so visit is called from several threads at once and in no
// fixed order of rows; an exception stops the reading, and the error of the
// first failing row group is thrown again here.
template <class Visit>
void for_each_int64_value(const std::string& path, const std::string& column, int num_threads, Visit&& visit) {
  int col = 0;
  std::vector<std::int64_t> starts;
  std::shared_ptr<parquet::FileMetaData> metadata;
  {
    auto reader = open_parquet_file_reader(path);
    std::shared_ptr<arrow::Schema> schema;
    arrow_check(reader->GetSchema(&schema), "Get parquet column schema");
    col = find_column_index(schema, column);
    metadata = reader->parquet_reader()->metadata();
    std::int64_t offset = 0;
    for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
      starts.push_back(offset);
      offset += metadata->RowGroup(rg)->num_rows();
    }
  }
  const int n_groups = static_cast<int>(starts.size());
  const int threads = threads_within_open_file_limit(
      std::max(1, std::min(num_threads, n_groups)), 1, "Reading column " + column + " of " + path);
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  parallelize_on_demand(threads, n_groups, 1, [&](int worker, int first, int length) {
    auto& reader = readers[static_cast<std::size_t>(worker)];
    if (!reader) reader = open_parquet_file_reader(path, metadata);
    for (int rg = first; rg < first + length; ++rg) {
      auto batches = arrow_unwrap(
          reader->GetRecordBatchReader({rg}, {col}), "Get parquet column batch reader");
      std::shared_ptr<arrow::RecordBatch> batch;
      std::int64_t row = starts[static_cast<std::size_t>(rg)];
      while (true) {
        arrow_check(batches->ReadNext(&batch), "Read parquet column batch");
        if (!batch) break;
        NumericArrayView view(batch->column(0));
        for (std::int64_t i = 0; i < batch->num_rows(); ++i, ++row) {
          visit(row, static_cast<std::int64_t>(view.value(i)));
        }
      }
    }
  });
}

std::int64_t parquet_row_count(const std::string& path) {
  auto reader = open_parquet_file_reader(path);
  return reader->parquet_reader()->metadata()->num_rows();
}

bool is_run_dir(const std::filesystem::path& dir) {
  return !dir.empty() && std::filesystem::exists(dir / "run.json");
}

// The run a corrected run was derived from: the given directory, else the
// recorded parent, else the directory two levels up (<run>/corrected/<name>).
std::filesystem::path resolve_parent_run(
    const std::filesystem::path& corrected_dir,
    const RunManifest& manifest,
    const std::string& given) {
  if (!given.empty()) {
    const auto dir = resolve_run_dir(given);
    if (!is_run_dir(dir)) {
      throw std::runtime_error("parent run has no run.json: " + dir.string());
    }
    return dir;
  }
  if (manifest.parent_run.has_value() && is_run_dir(std::filesystem::path(*manifest.parent_run))) {
    return std::filesystem::path(*manifest.parent_run);
  }
  const auto layout_parent = std::filesystem::absolute(corrected_dir).parent_path().parent_path();
  if (std::filesystem::absolute(corrected_dir).parent_path().filename() == "corrected" &&
      is_run_dir(layout_parent)) {
    return layout_parent;
  }
  throw std::runtime_error(
      "the run that " + corrected_dir.string() + " was derived from was not found (recorded: " +
      manifest.parent_run.value_or("none") + "); pass parent_run");
}

// The input store of a fit run: the given directory, else the recorded
// store, else <output_dir>/input_store for a run in <output_dir>/runs/<run>.
std::filesystem::path resolve_fit_input_store(
    const std::filesystem::path& fit_dir,
    const RunManifest& manifest,
    const std::string& given) {
  auto is_store = [](const std::filesystem::path& dir) {
    return !dir.empty() && std::filesystem::exists(make_input_store_paths(dir.string()).manifest_json);
  };
  if (!given.empty()) {
    if (!is_store(given)) {
      throw std::runtime_error("input store has no manifest: " + given);
    }
    return std::filesystem::path(given);
  }
  std::string recorded;
  for (const auto& file : manifest.source.files) {
    if (file.role == "input_store_manifest" && !file.path.empty()) {
      recorded = std::filesystem::path(file.path).parent_path().string();
      if (is_store(recorded)) return std::filesystem::path(recorded);
    }
  }
  const auto layout_store = std::filesystem::absolute(fit_dir).parent_path().parent_path() / "input_store";
  if (std::filesystem::absolute(fit_dir).parent_path().filename() == "runs" && is_store(layout_store)) {
    return layout_store;
  }
  throw std::runtime_error(
      "the input store of fit run " + fit_dir.string() + " was not found (recorded: " +
      (recorded.empty() ? std::string("none") : recorded) + "); pass input_store");
}

// Mark, in a bit vector over the parent's rows, the rows a run's obs_id
// column refers to; when selected is given, only for the run's own rows that
// it marks.
BitVector mark_parent_rows(
    const std::string& molecules_parquet,
    const BitVector* selected,
    std::int64_t n_parent_rows,
    const std::string& what,
    int num_threads) {
  BitVector marked(static_cast<std::uint64_t>(std::max<std::int64_t>(n_parent_rows, 0)));
  for_each_int64_value(molecules_parquet, "obs_id", num_threads, [&](std::int64_t row, std::int64_t obs) {
    if (selected != nullptr && !selected->test(static_cast<std::uint64_t>(row))) return;
    if (obs < 0 || obs >= n_parent_rows) {
      throw std::runtime_error(
          "obs_id " + std::to_string(obs) + " of " + molecules_parquet + " is outside the " +
          std::to_string(n_parent_rows) + " rows of " + what);
    }
    if (marked.set_shared(static_cast<std::uint64_t>(obs))) {
      throw std::runtime_error("obs_id " + std::to_string(obs) + " is repeated in " + molecules_parquet);
    }
  });
  return marked;
}

// The runs from a corrected run to its fit run, and the fit run's input
// store, found from the manifests alone.
struct CorrectionChain {
  std::vector<std::filesystem::path> run_dirs;  // corrected run first, fit run last
  std::vector<RunManifest> manifests;
  std::filesystem::path store_dir;
};

CorrectionChain resolve_correction_chain(
    const std::string& corrected_run_path_or_dir,
    const std::string& given_parent_run,
    const std::string& given_input_store) {
  CorrectionChain chain;
  auto run_dir = std::filesystem::absolute(resolve_run_dir(corrected_run_path_or_dir));
  auto manifest = read_run_manifest(run_dir.string());
  if (manifest.run_type != "corrected") {
    throw std::runtime_error(
        run_dir.string() + " is not a corrected run (run_type \"" + manifest.run_type + "\")");
  }
  std::string given_parent = given_parent_run;
  while (true) {
    chain.run_dirs.push_back(run_dir);
    chain.manifests.push_back(manifest);
    if (manifest.run_type != "corrected") break;
    if (chain.run_dirs.size() >= 64) {
      throw std::runtime_error("the chain of corrected runs is longer than 64 runs");
    }
    const auto parent_dir = std::filesystem::absolute(resolve_parent_run(run_dir, manifest, given_parent));
    given_parent.clear();
    manifest = read_run_manifest(parent_dir.string());
    run_dir = parent_dir;
  }
  chain.store_dir = std::filesystem::absolute(
      resolve_fit_input_store(chain.run_dirs.back(), chain.manifests.back(), given_input_store));
  return chain;
}

// 64-bit FNV-1a hash, as 16 hexadecimal digits.
class Fnv1a64Hex {
 public:
  void update(const void* data, std::size_t n) {
    const auto* bytes = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < n; ++i) {
      state_ ^= bytes[i];
      state_ *= 1099511628211ULL;
    }
  }
  void update(const std::string& text) { update(text.data(), text.size()); }
  std::string hex() const {
    static const char* digits = "0123456789abcdef";
    std::string out(16, '0');
    for (int i = 0; i < 16; ++i) out[static_cast<std::size_t>(15 - i)] = digits[(state_ >> (4 * i)) & 0xFULL];
    return out;
  }

 private:
  std::uint64_t state_ = 1469598103934665603ULL;
};

// "<size>|<content signature>" of a file.
std::string size_and_signature(const std::string& path) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(path, ec);
  if (ec) throw std::runtime_error("Could not read the size of " + path);
  return std::to_string(size) + "|" + input_file_content_signature(path);
}

// The id of a correction: a hash over the molecule tables of its runs and
// of its input store, independent of their location.
std::string correction_id_of(const CorrectionChain& chain) {
  Fnv1a64Hex hash;
  for (const auto& manifest : chain.manifests) {
    hash.update(size_and_signature(manifest.paths.molecules_parquet) + "\n");
  }
  hash.update(size_and_signature(make_input_store_paths(chain.store_dir.string()).molecules_parquet) + "\n");
  return hash.hex();
}

constexpr const char* kRemovalFileFormat = "celladmix_removal/1";
constexpr const char* kRemovalFileKey = "celladmix_removal";
constexpr std::int64_t kRemovalRowGroupRows = std::int64_t{1} << 24;

// Counts of the three states and their digest; throws on any other value.
void summarize_states(const std::vector<std::int8_t>& states, CorrectionSourceRows& rows) {
  std::int64_t counts[3] = {0, 0, 0};
  for (const auto state : states) {
    if (state < -1 || state > 1) {
      throw std::runtime_error("a correction state is " + std::to_string(static_cast<int>(state)) +
                               "; the states are 1, 0 and -1");
    }
    ++counts[state + 1];
  }
  rows.n_not_seen = counts[0];
  rows.n_removed = counts[1];
  rows.n_kept = counts[2];
  Fnv1a64Hex hash;
  hash.update(states.data(), states.size());
  rows.state_digest = hash.hex();
  rows.has_states = true;
}

nlohmann::json removal_record(const CorrectionSourceRows& rows) {
  return nlohmann::json{
      {"format", kRemovalFileFormat},
      {"celladmix_version", kCelladmixVersion},
      {"correction_id", rows.correction_id},
      {"correction_name", rows.correction_name},
      {"corrected_run", rows.corrected_run},
      {"fit_run", rows.fit_run},
      {"input_store", rows.input_store},
      {"chain_length", rows.chain_length},
      {"source_rows_origin", rows.source_rows_origin},
      {"source_file", rows.source_file},
      {"source_name", rows.source_name},
      {"source_size", rows.source_size},
      {"source_signature", rows.source_signature},
      {"n_source_rows", rows.n_source_rows},
      {"n_kept", rows.n_kept},
      {"n_removed", rows.n_removed},
      {"n_not_seen", rows.n_not_seen},
      {"state_digest", rows.state_digest}};
}

CorrectionSourceRows read_removal_file(const std::string& path, bool states, int num_threads) {
  CorrectionSourceRows out;
  out.origin = "file";
  out.path = std::filesystem::absolute(std::filesystem::path(path)).string();
  std::unique_ptr<parquet::arrow::FileReader> reader;
  try {
    reader = open_parquet_file_reader(path);
  } catch (const std::exception&) {
    throw std::runtime_error(path + " is neither a corrected run directory nor a removal file");
  }
  const auto metadata = reader->parquet_reader()->metadata();
  const auto key_values = metadata->key_value_metadata();
  if (!key_values || !key_values->Contains(kRemovalFileKey)) {
    throw std::runtime_error(path + " is not a removal file (it has no \"" + std::string(kRemovalFileKey) +
                             "\" entry in its metadata)");
  }
  nlohmann::json record;
  try {
    record = nlohmann::json::parse(arrow_unwrap(key_values->Get(kRemovalFileKey), "Read removal record"));
  } catch (const std::exception&) {
    throw std::runtime_error("the removal record of " + path + " is not readable");
  }
  if (record.value("format", "") != kRemovalFileFormat) {
    throw std::runtime_error(path + " has removal format \"" + record.value("format", "") +
                             "\"; this version reads \"" + kRemovalFileFormat + "\"");
  }
  out.correction_id = record.value("correction_id", "");
  out.correction_name = record.value("correction_name", "");
  out.corrected_run = record.value("corrected_run", "");
  out.fit_run = record.value("fit_run", "");
  out.input_store = record.value("input_store", "");
  out.chain_length = record.value("chain_length", 0);
  out.source_rows_origin = record.value("source_rows_origin", "");
  out.source_file = record.value("source_file", "");
  out.source_name = record.value("source_name", "");
  out.source_size = record.value("source_size", static_cast<std::uint64_t>(0));
  out.source_signature = record.value("source_signature", "");
  out.n_source_rows = record.value("n_source_rows", static_cast<std::int64_t>(-1));
  out.n_kept = record.value("n_kept", static_cast<std::int64_t>(-1));
  out.n_removed = record.value("n_removed", static_cast<std::int64_t>(-1));
  out.n_not_seen = record.value("n_not_seen", static_cast<std::int64_t>(-1));
  out.state_digest = record.value("state_digest", "");
  if (metadata->num_rows() != out.n_source_rows) {
    throw std::runtime_error(path + " holds " + std::to_string(metadata->num_rows()) +
                             " states, its record gives " + std::to_string(out.n_source_rows) +
                             " rows of the source file");
  }
  if (!states) return out;

  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get removal file schema");
  const int column = find_column_index(schema, "state");
  std::vector<std::int64_t> starts;
  std::int64_t offset = 0;
  for (int rg = 0; rg < metadata->num_row_groups(); ++rg) {
    starts.push_back(offset);
    offset += metadata->RowGroup(rg)->num_rows();
  }
  const int n_groups = metadata->num_row_groups();
  reader.reset();
  out.state.assign(static_cast<std::size_t>(out.n_source_rows), std::int8_t(-1));
  const std::shared_ptr<parquet::FileMetaData> shared_metadata = metadata;
  // Row groups are read side by side into their own ranges of the states.
  const int threads = threads_within_open_file_limit(
      std::max(1, std::min(num_threads, n_groups)), 1, "Reading removal file " + path);
  std::vector<std::unique_ptr<parquet::arrow::FileReader>> readers(static_cast<std::size_t>(threads));
  parallelize_on_demand(threads, n_groups, 1, [&](int worker, int first_group, int length) {
    auto& own = readers[static_cast<std::size_t>(worker)];
    if (!own) own = open_parquet_file_reader(path, shared_metadata);
    for (int rg = first_group; rg < first_group + length; ++rg) {
      auto batches = arrow_unwrap(own->GetRecordBatchReader({rg}, {column}), "Read removal states");
      std::shared_ptr<arrow::RecordBatch> batch;
      std::size_t row = static_cast<std::size_t>(starts[static_cast<std::size_t>(rg)]);
      while (true) {
        arrow_check(batches->ReadNext(&batch), "Read removal state batch");
        if (!batch) break;
        const auto column_array = batch->column(0);
        if (column_array->null_count() > 0) {
          throw std::runtime_error("removal file " + path + " has missing states");
        }
        if (column_array->type_id() == arrow::Type::INT8) {
          const auto values = std::static_pointer_cast<arrow::Int8Array>(column_array);
          std::copy(values->raw_values(), values->raw_values() + values->length(), out.state.begin() + row);
          row += static_cast<std::size_t>(values->length());
        } else {
          // A file rewritten by another tool may hold a wider integer type.
          NumericArrayView view(column_array);
          for (std::int64_t i = 0; i < batch->num_rows(); ++i, ++row) {
            out.state[row] = static_cast<std::int8_t>(view.value(i));
          }
        }
      }
    }
  });

  const std::string recorded_digest = out.state_digest;
  const std::int64_t recorded[3] = {out.n_kept, out.n_removed, out.n_not_seen};
  summarize_states(out.state, out);
  if (out.state_digest != recorded_digest || out.n_kept != recorded[0] || out.n_removed != recorded[1] ||
      out.n_not_seen != recorded[2]) {
    throw std::runtime_error("the states of removal file " + path +
                             " do not have the digest and counts its record gives; the file is damaged");
  }
  return out;
}

}  // namespace

CorrectionRemoval read_correction_removal(
    const std::string& corrected_run_path_or_dir,
    const CorrectionRemovalOptions& options) {
  if (options.order != "input" && options.order != "store") {
    throw std::runtime_error("order must be \"input\" or \"store\"");
  }
  CorrectionRemoval out;
  out.order = options.order;
  const int threads = std::max(options.num_threads, 1);
  const auto chain = resolve_correction_chain(corrected_run_path_or_dir, options.parent_run, options.input_store);
  out.corrected_run = chain.run_dirs.front().string();
  out.fit_run = chain.run_dirs.back().string();
  out.chain_length = static_cast<int>(chain.run_dirs.size());

  // Walk from the corrected run to the fit run; `kept` marks the rows of the
  // current run's molecules.parquet that the corrected run still holds.
  std::int64_t n_rows = parquet_row_count(chain.manifests.front().paths.molecules_parquet);
  if (n_rows != static_cast<std::int64_t>(chain.manifests.front().n_transcripts)) {
    throw std::runtime_error("molecules.parquet of " + out.corrected_run +
                             " does not hold the run's recorded molecule count");
  }
  BitVector kept(static_cast<std::uint64_t>(n_rows));
  for (std::int64_t r = 0; r < n_rows; ++r) kept.set(static_cast<std::uint64_t>(r));
  for (std::size_t i = 0; i + 1 < chain.run_dirs.size(); ++i) {
    const std::int64_t n_parent_rows = parquet_row_count(chain.manifests[i + 1].paths.molecules_parquet);
    kept = mark_parent_rows(chain.manifests[i].paths.molecules_parquet, &kept, n_parent_rows,
                            "parent run " + chain.run_dirs[i + 1].string(), threads);
    n_rows = n_parent_rows;
  }
  const auto& manifest = chain.manifests.back();

  // The fit run's obs_id column: rows of the input store's molecules.parquet.
  const auto& store_dir = chain.store_dir;
  out.input_store = store_dir.string();
  const auto store_manifest = read_input_store_manifest(store_dir.string());
  const auto store_paths = make_input_store_paths(store_dir.string());
  if (!store_manifest.has_molecule_rows || !std::filesystem::exists(store_paths.molecules_parquet)) {
    throw std::runtime_error("input store " + store_dir.string() + " holds no molecule rows");
  }
  const std::int64_t n_store = parquet_row_count(store_paths.molecules_parquet);
  if (n_store != static_cast<std::int64_t>(store_manifest.n_molecules)) {
    throw std::runtime_error("molecules.parquet of input store " + store_dir.string() +
                             " does not hold the store's recorded molecule count");
  }
  // Every row of a column is written by one thread; a row met twice is
  // found by the exchange, which returns what the slot held.
  std::vector<std::int8_t> by_store_row(static_cast<std::size_t>(n_store), std::int8_t(-1));
  for_each_int64_value(
      manifest.paths.molecules_parquet, "obs_id", threads, [&](std::int64_t row, std::int64_t store_row) {
        if (store_row < 0 || store_row >= n_store) {
          throw std::runtime_error(
              "obs_id " + std::to_string(store_row) + " of fit run " + out.fit_run +
              " is outside the " + std::to_string(n_store) + " molecules of input store " +
              out.input_store + "; was the run fitted on this store?");
        }
        const std::int8_t state = kept.test(static_cast<std::uint64_t>(row)) ? std::int8_t(1) : std::int8_t(0);
        if (__atomic_exchange_n(&by_store_row[static_cast<std::size_t>(store_row)], state, __ATOMIC_RELAXED) >= 0) {
          throw std::runtime_error("obs_id " + std::to_string(store_row) + " is repeated in fit run " +
                                   out.fit_run);
        }
      });

  if (options.order == "store") {
    out.state = std::move(by_store_row);
  } else {
    // The store's obs_id column gives each row's position in the input.
    out.state.assign(static_cast<std::size_t>(n_store), std::int8_t(-1));
    BitVector placed(static_cast<std::uint64_t>(n_store));
    for_each_int64_value(
        store_paths.molecules_parquet, "obs_id", threads, [&](std::int64_t row, std::int64_t input) {
          if (input < 0 || input >= n_store || placed.set_shared(static_cast<std::uint64_t>(input))) {
            throw std::runtime_error("obs_id column of input store " + out.input_store +
                                     " is not a permutation of its molecules");
          }
          out.state[static_cast<std::size_t>(input)] = by_store_row[static_cast<std::size_t>(row)];
        });
  }
  for (const auto s : out.state) {
    if (s > 0) {
      ++out.n_kept;
    } else if (s == 0) {
      ++out.n_removed;
    } else {
      ++out.n_outside;
    }
  }
  return out;
}

CorrectionSourceRows read_correction_source_rows(
    const std::string& corrected_run_or_removal_file,
    const CorrectionSourceRowsOptions& options) {
  const std::filesystem::path given(corrected_run_or_removal_file);
  if (!std::filesystem::exists(given)) {
    throw std::runtime_error("correction " + corrected_run_or_removal_file + " does not exist");
  }
  if (std::filesystem::is_regular_file(given) && given.filename() != "run.json") {
    return read_removal_file(corrected_run_or_removal_file, options.states, std::max(options.num_threads, 1));
  }

  // The run's own removal file answers when no option points elsewhere, it
  // records as many kept molecules as the run holds, and its correction_id
  // is that of the runs and the store when these can be found.
  const auto own_file = std::filesystem::path(run_removal_file_path(corrected_run_or_removal_file));
  if (options.parent_run.empty() && options.input_store.empty() && options.source_file.empty() &&
      std::filesystem::is_regular_file(own_file)) {
    std::optional<CorrectionSourceRows> described;
    std::int64_t n_run_rows = -1;
    try {
      described = read_removal_file(own_file.string(), false, 1);
      n_run_rows = parquet_row_count(read_run_manifest(corrected_run_or_removal_file).paths.molecules_parquet);
    } catch (const std::exception&) {
      described.reset();
    }
    if (described && described->n_kept == n_run_rows) {
      std::string runs_id;
      try {
        runs_id = correction_id_of(resolve_correction_chain(corrected_run_or_removal_file, "", ""));
      } catch (const std::exception&) {
        runs_id.clear();  // the runs or the store are not at hand: the file alone answers
      }
      if (runs_id.empty() || runs_id == described->correction_id) {
        if (!options.states) return *described;
        try {
          return read_removal_file(own_file.string(), true, std::max(options.num_threads, 1));
        } catch (const std::exception&) {
          // A damaged file: the runs answer when they can be found.
          if (runs_id.empty()) throw;
        }
      }
    }
  }

  const auto chain = resolve_correction_chain(corrected_run_or_removal_file, options.parent_run, options.input_store);
  CorrectionSourceRows out;
  out.origin = "runs";
  out.path = chain.run_dirs.front().string();
  out.correction_id = correction_id_of(chain);
  out.correction_name = chain.run_dirs.front().filename().string();
  out.corrected_run = chain.run_dirs.front().string();
  out.fit_run = chain.run_dirs.back().string();
  out.input_store = chain.store_dir.string();
  out.chain_length = static_cast<int>(chain.run_dirs.size());

  InputStoreSourceRowsOptions store_options;
  store_options.source_file = options.source_file;
  store_options.num_threads = options.num_threads;
  store_options.rows = options.states;
  auto source = read_input_store_source_rows(chain.store_dir.string(), store_options);
  out.source_file = source.source_file;
  out.source_name = source.source_name;
  out.source_size = source.source_size;
  out.source_signature = source.source_signature;
  out.n_source_rows = source.n_source_rows;
  if (!options.states) return out;
  out.source_rows_origin = source.origin;

  CorrectionRemovalOptions removal_options;
  removal_options.parent_run = options.parent_run;
  removal_options.input_store = chain.store_dir.string();
  removal_options.order = "input";
  removal_options.num_threads = options.num_threads;
  auto removal = read_correction_removal(chain.run_dirs.front().string(), removal_options);
  if (static_cast<std::int64_t>(removal.state.size()) != source.n_molecules) {
    throw std::runtime_error("input store " + out.input_store + " changed while its correction was read");
  }
  // The molecule at position p of the input is the p-th row the store holds.
  out.state.assign(source.in_store.size(), std::int8_t(-1));
  std::size_t position = 0;
  for (std::size_t row = 0; row < source.in_store.size(); ++row) {
    if (source.in_store[row]) out.state[row] = removal.state[position++];
  }
  summarize_states(out.state, out);
  return out;
}

void write_correction_removal_file(const CorrectionSourceRows& given, const std::string& path) {
  if (!given.has_states || static_cast<std::int64_t>(given.state.size()) != given.n_source_rows) {
    throw std::runtime_error("a removal file needs the states of every row of the source file");
  }
  // The counts and the digest written are those of the states written.
  CorrectionSourceRows record;
  record.correction_id = given.correction_id;
  record.correction_name = given.correction_name;
  record.corrected_run = given.corrected_run;
  record.fit_run = given.fit_run;
  record.input_store = given.input_store;
  record.chain_length = given.chain_length;
  record.source_rows_origin = given.source_rows_origin;
  record.source_file = given.source_file;
  record.source_name = given.source_name;
  record.source_size = given.source_size;
  record.source_signature = given.source_signature;
  record.n_source_rows = given.n_source_rows;
  summarize_states(given.state, record);
  const CorrectionSourceRows& rows = given;
  const std::filesystem::path target(path);
  if (target.has_parent_path()) std::filesystem::create_directories(target.parent_path());
  const std::string temporary = path + ".tmp";
  const auto schema = arrow::schema(
      {arrow::field("state", arrow::int8(), /*nullable=*/false)},
      arrow::key_value_metadata({kRemovalFileKey}, {removal_record(record).dump()}));
  auto sink = arrow_unwrap(arrow::io::FileOutputStream::Open(temporary), "Open removal file");
  const auto compression = arrow::util::Codec::IsAvailable(arrow::Compression::ZSTD)
      ? arrow::Compression::ZSTD
      : arrow::Compression::UNCOMPRESSED;
  const auto properties = parquet::WriterProperties::Builder()
      .compression(compression)
      ->max_row_group_length(kRemovalRowGroupRows)
      ->build();
  // The schema is stored with the file, and its metadata (the removal
  // record) with it as key-value metadata of the file.
  const auto arrow_properties = parquet::ArrowWriterProperties::Builder().store_schema()->build();
  auto writer = arrow_unwrap(
      parquet::arrow::FileWriter::Open(
          *schema, arrow::default_memory_pool(), sink, properties, arrow_properties),
      "Open removal file writer");
  // The states are written from the vector's own memory, a row group at a time.
  const auto n = static_cast<std::int64_t>(rows.state.size());
  const auto buffer = arrow::Buffer::Wrap(rows.state.data(), rows.state.size());
  const auto all = std::make_shared<arrow::Int8Array>(n, buffer);
  for (std::int64_t start = 0; start < n || start == 0; start += kRemovalRowGroupRows) {
    const std::int64_t length = std::min(kRemovalRowGroupRows, n - start);
    arrow_check(
        writer->WriteTable(*arrow::Table::Make(schema, {all->Slice(start, length)}),
                           std::max<std::int64_t>(length, 1)),
        "Write removal states");
    if (n == 0) break;
  }
  arrow_check(writer->Close(), "Close removal file writer");
  arrow_check(sink->Close(), "Close removal file");
  std::error_code ec;
  std::filesystem::rename(temporary, target, ec);
  if (ec) {
    std::filesystem::remove(temporary, ec);
    throw std::runtime_error("Could not write removal file " + path);
  }
}

std::string run_removal_file_path(const std::string& run_path_or_dir) {
  return (resolve_run_dir(run_path_or_dir) / kRunRemovalFileName).string();
}

std::string removal_file_error_reason(const std::exception_ptr& error, int num_threads) {
  std::string what = "unknown error";
  try {
    if (error) std::rethrow_exception(error);
  } catch (const std::bad_alloc&) {
    return std::string(kRemovalFileErrorPrefix) + "memory ran out (std::bad_alloc) while the states were read on " +
           std::to_string(std::max(num_threads, 1)) +
           " threads; the file can be written later with write_correction_removal_file, on fewer threads or "
           "with more memory";
  } catch (const std::exception& e) {
    what = e.what();
  } catch (...) {
  }
  return std::string(kRemovalFileErrorPrefix) + what;
}

RunRemovalFileOutcome write_run_removal_file(
    const std::string& corrected_run_path_or_dir,
    bool write,
    int num_threads) {
  RunRemovalFileOutcome outcome;
  std::string file;
  // Remove the file and its temporary copy, never throwing.
  auto remove_file = [&file]() {
    if (file.empty()) return;
    std::error_code ec;
    std::filesystem::remove(file, ec);
    std::filesystem::remove(file + ".tmp", ec);
  };
  try {
    file = run_removal_file_path(corrected_run_path_or_dir);
    // A file of an earlier correction written to the same directory never
    // describes this one.
    remove_file();
    if (!write) {
      outcome.reason = "not requested";
    } else {
      const auto chain = resolve_correction_chain(corrected_run_path_or_dir, "", "");
      const auto store = read_input_store_manifest(chain.store_dir.string());
      if (!store.has_source_rows ||
          !std::filesystem::exists(make_input_store_paths(chain.store_dir.string()).source_rows_parquet)) {
        outcome.reason = "the input store " + chain.store_dir.string() +
                         " does not record the rows of its source file";
      } else {
        // The store given explicitly: the states are read from the runs.
        CorrectionSourceRowsOptions options;
        options.input_store = chain.store_dir.string();
        options.num_threads = std::max(num_threads, 1);
        const auto rows = read_correction_source_rows(corrected_run_path_or_dir, options);
        write_correction_removal_file(rows, file);
        outcome.written = true;
        outcome.path = file;
      }
    }
  } catch (...) {
    remove_file();
    outcome = RunRemovalFileOutcome{};
    outcome.reason = removal_file_error_reason(std::current_exception(), std::max(num_threads, 1));
    std::cerr << "[WARNING] No removal file was written for corrected run " << corrected_run_path_or_dir
              << " (the corrected run itself is complete): " << outcome.reason << std::endl;
  }
  if (outcome.reason.empty() && !outcome.written) outcome.reason = std::string(kRemovalFileErrorPrefix) + "unknown error";

  // The outcome in run.json; a file the manifest cannot record is removed.
  try {
    auto manifest = read_run_manifest(resolve_run_dir(corrected_run_path_or_dir).string());
    manifest.removal_file_written = outcome.written;
    manifest.removal_file_reason = outcome.reason;
    write_manifest_json(manifest);
  } catch (const std::exception& error) {
    if (outcome.written) remove_file();
    outcome.written = false;
    outcome.path.clear();
    outcome.reason = std::string("run.json could not record the removal file: ") + error.what();
  } catch (...) {
    if (outcome.written) remove_file();
    outcome.written = false;
    outcome.path.clear();
    outcome.reason = "run.json could not record the removal file";
  }
  return outcome;
}

// --- Positions of factor molecules within their cells ---

namespace {

constexpr const char* kPositionStatsFormat = "factor_position_stats/1";

// FNV-1a over a sequence of strings, each terminated by a zero byte.
std::uint64_t fnv1a_strings(const std::vector<std::string>& values) {
  std::uint64_t h = 1469598103934665603ULL;
  for (const auto& value : values) {
    for (const unsigned char c : value) {
      h ^= c;
      h *= 1099511628211ULL;
    }
    h ^= 0U;
    h *= 1099511628211ULL;
  }
  return h;
}

// Size and modification time of a file, as text, for cache keys.
std::string file_identity(const std::string& path) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(path, ec);
  if (ec) return "missing";
  const auto time = std::filesystem::last_write_time(path, ec);
  if (ec) return std::to_string(size);
  return std::to_string(size) + ":" +
      std::to_string(static_cast<long long>(time.time_since_epoch().count()));
}

std::optional<FactorPositionStats> read_position_stats_cache(
    const std::string& path,
    const std::string& key) {
  if (!std::filesystem::exists(path)) return std::nullopt;
  try {
    auto reader = open_parquet_file_reader(path);
    const auto metadata = reader->parquet_reader()->metadata()->key_value_metadata();
    if (!metadata) return std::nullopt;
    const auto stored_key = metadata->Get("celladmix_cache_key");
    if (!stored_key.ok() || *stored_key != key) return std::nullopt;
    const auto has_nucleus = metadata->Get("has_overlaps_nucleus");
    std::shared_ptr<arrow::Table> table;
    arrow_check(reader->ReadTable(&table), "Read position statistics");
    FactorPositionStats out;
    out.has_overlaps_nucleus = has_nucleus.ok() && *has_nucleus == "1";
    out.cell_type = extract_string_column(table, "cell_type");
    out.factor = extract_int32_column(table, "factor");
    const auto n = extract_double_column(table, "n_molecules");
    const auto type_n = extract_double_column(table, "type_n_molecules");
    out.nuclear_fraction = extract_double_column(table, "nuclear_fraction");
    out.type_nuclear_fraction = extract_double_column(table, "type_nuclear_fraction");
    out.relative_distance = extract_double_column(table, "relative_distance");
    for (const double v : n) out.n_molecules.push_back(static_cast<std::int64_t>(v));
    for (const double v : type_n) out.type_n_molecules.push_back(static_cast<std::int64_t>(v));
    out.from_cache = true;
    return out;
  } catch (const std::exception&) {
    return std::nullopt;
  }
}

void write_position_stats_cache(
    const std::string& path,
    const std::string& key,
    const FactorPositionStats& stats,
    int row_group_size) {
  std::vector<double> n(stats.n_molecules.begin(), stats.n_molecules.end());
  std::vector<double> type_n(stats.type_n_molecules.begin(), stats.type_n_molecules.end());
  auto metadata = std::make_shared<arrow::KeyValueMetadata>();
  metadata->Append("celladmix_cache_key", key);
  metadata->Append("has_overlaps_nucleus", stats.has_overlaps_nucleus ? "1" : "0");
  const auto schema = arrow::schema(
      {
          arrow::field("cell_type", arrow::utf8()),
          arrow::field("factor", arrow::int32()),
          arrow::field("n_molecules", arrow::float64()),
          arrow::field("nuclear_fraction", arrow::float64()),
          arrow::field("type_n_molecules", arrow::float64()),
          arrow::field("type_nuclear_fraction", arrow::float64()),
          arrow::field("relative_distance", arrow::float64()),
      },
      metadata);
  const auto table = arrow::Table::Make(
      schema,
      {
          build_string_array(stats.cell_type),
          build_int32_array(stats.factor),
          build_double_array(n),
          build_double_array(stats.nuclear_fraction),
          build_double_array(type_n),
          build_double_array(stats.type_nuclear_fraction),
          build_double_array(stats.relative_distance),
      });
  // Written under a temporary name and renamed, so that a concurrent reader
  // never sees a partial file; a run directory that cannot be written to
  // only loses the cache.
  try {
    const std::string tmp = path + ".tmp" + std::to_string(std::random_device{}());
    write_parquet_table(table, tmp, row_group_size);
    std::filesystem::rename(tmp, path);
  } catch (const std::exception&) {
  }
}

}  // namespace

std::string factor_position_stats_cache_path(
    const std::string& run_path_or_dir,
    int ensemble_member) {
  const std::string stem = ensemble_member < 0
      ? std::string("own")
      : "m" + std::to_string(ensemble_member);
  return (std::filesystem::path(make_run_paths(resolve_run_dir(run_path_or_dir).string()).scores_dir) /
          ("position_stats_" + stem + ".parquet")).string();
}

FactorPositionStats factor_position_stats(
    const std::string& run_path_or_dir,
    const FactorPositionOptions& options) {
  if (options.annotation_cell_ids.size() != options.annotation_labels.size()) {
    throw std::runtime_error("annotation cell_ids and labels must have the same length");
  }
  const RunManifest manifest = read_run_manifest(run_path_or_dir);
  CellTable cells = load_run_cells(run_path_or_dir);
  const std::size_t n_cells = cells.cell_ids.size();

  // Cell types as in correct_run: the stored ones, replaced by the
  // annotation when one is given (cells absent from it have no type).
  std::unordered_map<std::string, std::string> annotation;
  annotation.reserve(options.annotation_cell_ids.size());
  for (std::size_t i = 0; i < options.annotation_cell_ids.size(); ++i) {
    if (!options.annotation_cell_ids[i].empty() && !options.annotation_labels[i].empty()) {
      annotation.emplace(options.annotation_cell_ids[i], options.annotation_labels[i]);
    }
  }
  std::vector<std::string> types = cells.cell_types;
  if (!annotation.empty()) {
    types.assign(n_cells, "");
    for (std::size_t i = 0; i < n_cells; ++i) {
      const auto found = annotation.find(cells.cell_ids[i]);
      if (found != annotation.end()) types[i] = found->second;
    }
  }
  if (types.size() != n_cells) {
    throw std::runtime_error("factor_position_stats needs cell types: the run has none and no annotation was given");
  }
  std::map<std::string, int> type_code_of;
  for (const auto& type : types) {
    if (!type.empty()) type_code_of.emplace(type, 0);
  }
  std::vector<std::string> type_names;
  for (auto& [name, code] : type_code_of) {
    code = static_cast<int>(type_names.size());
    type_names.push_back(name);
  }
  std::vector<int> cell_code(n_cells, -1);
  for (std::size_t i = 0; i < n_cells; ++i) {
    if (!types[i].empty()) cell_code[i] = type_code_of.at(types[i]);
  }

  // Cache: one file per labeling, valid for the same cell types and the same
  // molecule and label files.
  const bool member = options.ensemble_member >= 0;
  if (member && !std::filesystem::exists(
          ensemble_labels_parquet_path(run_path_or_dir, options.ensemble_member))) {
    throw std::runtime_error(
        "ensemble member " + std::to_string(options.ensemble_member) +
        " has no persisted labels; run ensure_ensemble_labels first");
  }
  std::vector<std::string> key_parts = cells.cell_ids;
  key_parts.insert(key_parts.end(), types.begin(), types.end());
  const std::string types_key = std::to_string(fnv1a_strings(key_parts));
  auto key_of = [&](int labeling) {
    const std::string label_path = labeling >= 0
        ? ensemble_labels_parquet_path(run_path_or_dir, labeling)
        : manifest.paths.molecules_parquet;
    return std::string(kPositionStatsFormat) + "|member=" +
        std::to_string(labeling) + "|types=" + types_key + "|molecules=" +
        file_identity(manifest.paths.molecules_parquet) + "|cells=" +
        file_identity(manifest.paths.cells_parquet) + "|labels=" + file_identity(label_path);
  };
  if (options.use_cache) {
    if (auto cached = read_position_stats_cache(
            factor_position_stats_cache_path(run_path_or_dir, options.ensemble_member),
            key_of(options.ensemble_member))) {
      return *cached;
    }
  }

  // The pass over the molecules costs mostly the reading of their
  // coordinates, so with the cache in use it also covers every other
  // labeling of the run (its own labels and each member with labels on disk)
  // whose cached table is missing or out of date: checking the rules of all
  // ensemble members then takes one pass instead of one per member.
  std::vector<int> labelings = {options.ensemble_member};
  if (options.use_cache) {
    std::vector<int> others;
    if (member) others.push_back(-1);
    std::error_code ec;
    for (const auto& entry : std::filesystem::directory_iterator(resolve_run_dir(run_path_or_dir), ec)) {
      const std::string name = entry.path().filename().string();
      const std::string prefix = "ensemble_labels_m";
      const std::string suffix = ".parquet";
      if (name.size() <= prefix.size() + suffix.size() ||
          name.compare(0, prefix.size(), prefix) != 0 ||
          name.compare(name.size() - suffix.size(), suffix.size(), suffix) != 0) {
        continue;
      }
      const std::string digits = name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
      if (digits.empty() || digits.size() > 9 ||
          !std::all_of(digits.begin(), digits.end(), [](unsigned char c) { return std::isdigit(c) != 0; })) {
        continue;
      }
      const int other = std::stoi(digits);
      if (other != options.ensemble_member) others.push_back(other);
    }
    std::sort(others.begin(), others.end());
    // A label file of another member that does not open or does not hold
    // one label per molecule (a file left by a fit of other cells in the
    // same folder, or one cut short) is left out: it must not make the
    // requested labeling fail. A request for that member itself reports it.
    std::int64_t n_molecule_rows = -1;
    try {
      n_molecule_rows = parquet_row_count(manifest.paths.molecules_parquet);
    } catch (const std::exception&) {
      n_molecule_rows = -1;  // the pass for the requested labeling reports it
    }
    for (const int other : others) {
      if (read_position_stats_cache(
              factor_position_stats_cache_path(run_path_or_dir, other), key_of(other))) {
        continue;
      }
      if (other >= 0) {
        bool usable = false;
        try {
          usable = n_molecule_rows >= 0 &&
              parquet_row_count(ensemble_labels_parquet_path(run_path_or_dir, other)) == n_molecule_rows;
        } catch (const std::exception&) {
          usable = false;
        }
        if (!usable) continue;
      }
      labelings.push_back(other);
    }
  }

  // Per cell: its molecules, those over the nucleus, and the mean distance
  // of its molecules from its centroid (the cell summary of the molecule
  // table); per type the sums of the first two.
  RunCellSummaryOptions summary_options;
  summary_options.num_threads = std::max(1, options.num_threads);
  summary_options.use_cache = options.use_cache;
  const RunCellSummary summary = run_cell_summary(run_path_or_dir, summary_options);
  const bool has_nucleus = summary.has_overlaps_nucleus;
  const std::size_t n_types = type_names.size();
  std::vector<std::int64_t> type_n(n_types, 0);
  std::vector<std::int64_t> type_nuclear(n_types, 0);
  for (std::size_t c = 0; c < n_cells; ++c) {
    const int code = cell_code[c];
    if (code < 0) continue;
    type_n[static_cast<std::size_t>(code)] += summary.cell_molecules[c];
    type_nuclear[static_cast<std::size_t>(code)] += summary.cell_nuclear[c];
  }

  // Per (type, factor label) the molecule count, the count over the nucleus,
  // and the sum of distances relative to the cell's mean distance, for all
  // labelings in one pass over the molecules.
  // If the pass with the other labelings fails (a label file that passes
  // the check above and cannot be read through), it is made again for the
  // requested labeling alone, whose own failure is the one reported.
  std::vector<std::vector<std::vector<PositionAccumulator>>> accumulated;
  try {
    accumulated = accumulate_factor_positions(
        run_path_or_dir, summary, cell_code, static_cast<int>(n_types), labelings,
        std::max(1, options.num_threads));
  } catch (const std::exception&) {
    if (labelings.size() <= 1) throw;
    labelings.resize(1);
    accumulated = accumulate_factor_positions(
        run_path_or_dir, summary, cell_code, static_cast<int>(n_types), labelings,
        std::max(1, options.num_threads));
  }

  const double nan = std::numeric_limits<double>::quiet_NaN();
  FactorPositionStats requested;
  for (std::size_t l = 0; l < labelings.size(); ++l) {
    const auto& acc = accumulated[l];
    FactorPositionStats out;
    out.has_overlaps_nucleus = has_nucleus;
    for (std::size_t t = 0; t < n_types; ++t) {
      for (std::size_t f = 0; f < acc[t].size(); ++f) {
        const auto& a = acc[t][f];
        if (a.n == 0) continue;
        out.cell_type.push_back(type_names[t]);
        out.factor.push_back(static_cast<int>(f));
        out.n_molecules.push_back(a.n);
        out.nuclear_fraction.push_back(
            has_nucleus ? static_cast<double>(a.nuclear) / static_cast<double>(a.n) : nan);
        out.type_n_molecules.push_back(type_n[t]);
        out.type_nuclear_fraction.push_back(
            has_nucleus && type_n[t] > 0
                ? static_cast<double>(type_nuclear[t]) / static_cast<double>(type_n[t])
                : nan);
        out.relative_distance.push_back(
            a.n_relative > 0 ? a.relative_sum / static_cast<double>(a.n_relative) : nan);
      }
    }
    if (options.use_cache) {
      const std::string cache_path = factor_position_stats_cache_path(run_path_or_dir, labelings[l]);
      std::error_code ec;
      std::filesystem::create_directories(std::filesystem::path(cache_path).parent_path(), ec);
      write_position_stats_cache(
          cache_path, key_of(labelings[l]), out, manifest.storage_options.parquet_row_group_size);
    }
    if (l == 0) requested = std::move(out);
  }
  return requested;
}

// --- Ensemble member pool (per-restart factorizations and labelings) ---

namespace {

std::vector<int> read_int32_parquet_column(
    const std::string& path,
    const std::string& name) {
  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(path),
      "Open parquet column source");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open parquet column reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet column reader");
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get parquet column schema");
  std::vector<int> row_groups(static_cast<std::size_t>(reader->num_row_groups()));
  std::iota(row_groups.begin(), row_groups.end(), 0);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, {find_column_index(schema, name)}),
      "Get parquet column batch reader");
  std::vector<int> out;
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read parquet column batch");
    if (!batch) break;
    NumericArrayView view(batch->column(0));
    for (int64_t i = 0; i < batch->num_rows(); ++i) {
      out.push_back(view.int_value(i));
    }
  }
  return out;
}

std::vector<std::int64_t> read_int64_parquet_column(
    const std::string& path,
    const std::string& name) {
  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(path),
      "Open parquet column source");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open parquet column reader");
  auto reader = arrow_unwrap(builder.Build(), "Build parquet column reader");
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get parquet column schema");
  std::vector<int> row_groups(static_cast<std::size_t>(reader->num_row_groups()));
  std::iota(row_groups.begin(), row_groups.end(), 0);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, {find_column_index(schema, name)}),
      "Get parquet column batch reader");
  std::vector<std::int64_t> out;
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read parquet column batch");
    if (!batch) break;
    NumericArrayView view(batch->column(0));
    for (int64_t i = 0; i < batch->num_rows(); ++i) {
      out.push_back(static_cast<std::int64_t>(view.value(i)));
    }
  }
  return out;
}

}  // namespace

std::string ensemble_h_parquet_path(const std::string& run_path_or_dir) {
  return (resolve_run_dir(run_path_or_dir) / "ensemble_h.parquet").string();
}

std::string ensemble_labels_parquet_path(
    const std::string& run_path_or_dir,
    int member) {
  return (resolve_run_dir(run_path_or_dir) /
      ("ensemble_labels_m" + std::to_string(member) + ".parquet")).string();
}

void write_ensemble_h_parquet(
    const std::string& path,
    const std::vector<DenseMatrix>& candidate_h,
    int row_group_size) {
  std::vector<int> member;
  std::vector<int> factor_id;
  std::vector<int> gene_idx;
  std::vector<double> loading;
  std::size_t total = 0;
  for (const auto& h : candidate_h) {
    total += static_cast<std::size_t>(h.rows()) * static_cast<std::size_t>(h.cols());
  }
  member.reserve(total);
  factor_id.reserve(total);
  gene_idx.reserve(total);
  loading.reserve(total);
  for (std::size_t m = 0; m < candidate_h.size(); ++m) {
    const auto& h = candidate_h[m];
    for (int factor = 0; factor < h.rows(); ++factor) {
      for (int gene_i = 0; gene_i < h.cols(); ++gene_i) {
        member.push_back(static_cast<int>(m));
        factor_id.push_back(factor + 1);
        gene_idx.push_back(gene_i);
        loading.push_back(h(factor, gene_i));
      }
    }
  }
  const auto table_out = arrow::Table::Make(
      arrow::schema({
          arrow::field("member", arrow::int32()),
          arrow::field("factor_id", arrow::int32()),
          arrow::field("gene_idx", arrow::int32()),
          arrow::field("loading", arrow::float64()),
      }),
      {
          build_int32_array(member),
          build_int32_array(factor_id),
          build_int32_array(gene_idx),
          build_double_array(loading),
      });
  write_parquet_table(table_out, std::filesystem::path(path), row_group_size);
}

std::vector<DenseMatrix> load_ensemble_h(const std::string& run_path_or_dir) {
  const auto path = ensemble_h_parquet_path(run_path_or_dir);
  if (!std::filesystem::exists(path)) {
    return {};
  }
  const auto member = read_int32_parquet_column(path, "member");
  const auto factor_id = read_int32_parquet_column(path, "factor_id");
  const auto gene_idx = read_int32_parquet_column(path, "gene_idx");

  auto input = arrow_unwrap(
      arrow::io::ReadableFile::Open(path),
      "Open ensemble H parquet");
  parquet::arrow::FileReaderBuilder builder;
  arrow_check(builder.Open(input), "Open ensemble H reader");
  auto reader = arrow_unwrap(builder.Build(), "Build ensemble H reader");
  std::shared_ptr<arrow::Schema> schema;
  arrow_check(reader->GetSchema(&schema), "Get ensemble H schema");
  std::vector<int> row_groups(static_cast<std::size_t>(reader->num_row_groups()));
  std::iota(row_groups.begin(), row_groups.end(), 0);
  auto batch_reader = arrow_unwrap(
      reader->GetRecordBatchReader(row_groups, {find_column_index(schema, "loading")}),
      "Get ensemble H batch reader");
  std::vector<double> loading;
  loading.reserve(member.size());
  std::shared_ptr<arrow::RecordBatch> batch;
  while (true) {
    arrow_check(batch_reader->ReadNext(&batch), "Read ensemble H batch");
    if (!batch) break;
    NumericArrayView view(batch->column(0));
    for (int64_t i = 0; i < batch->num_rows(); ++i) {
      loading.push_back(view.value(i));
    }
  }

  int n_members = 0;
  int rank = 0;
  int n_genes = 0;
  for (std::size_t i = 0; i < member.size(); ++i) {
    n_members = std::max(n_members, member[i] + 1);
    rank = std::max(rank, factor_id[i]);
    n_genes = std::max(n_genes, gene_idx[i] + 1);
  }
  std::vector<DenseMatrix> out(
      static_cast<std::size_t>(n_members),
      DenseMatrix(rank, n_genes, 0.0));
  for (std::size_t i = 0; i < member.size(); ++i) {
    out[static_cast<std::size_t>(member[i])](factor_id[i] - 1, gene_idx[i]) =
        loading[i];
  }
  return out;
}

int ensemble_member_count(const std::string& run_path_or_dir) {
  int count = 0;
  while (std::filesystem::exists(
      ensemble_labels_parquet_path(run_path_or_dir, count))) {
    ++count;
  }
  return count;
}

int ensure_ensemble_labels(
    const std::string& run_path_or_dir,
    int num_threads,
    int max_members) {
  const auto pool = load_ensemble_h(run_path_or_dir);
  if (pool.empty()) {
    return 0;
  }
  const int n_members = static_cast<int>(pool.size());
  // The members to label, in the order the ensemble correction uses them:
  // the selected restart first, then the others by index.
  std::vector<int> wanted;
  {
    const int selected_run = read_run_manifest(run_path_or_dir).nmf_diagnostics.selected_run;
    const int limit = max_members <= 0 ? n_members : std::min(max_members, n_members);
    if (selected_run >= 0 && selected_run < n_members) {
      wanted.push_back(selected_run);
    }
    for (int m = 0; m < n_members && static_cast<int>(wanted.size()) < limit; ++m) {
      if (m != selected_run) {
        wanted.push_back(m);
      }
    }
  }
  bool all_exist = true;
  for (const int m : wanted) {
    if (!std::filesystem::exists(ensemble_labels_parquet_path(run_path_or_dir, m))) {
      all_exist = false;
      break;
    }
  }
  if (all_exist) {
    return n_members;
  }

  // The run's own labels are those of the selected restart; the other
  // members are projected and smoothed. Molecules are read and labeled block
  // by block (run_stream.cpp), all pending members in one pass.
  const int selected = read_run_manifest(run_path_or_dir).nmf_diagnostics.selected_run;
  std::vector<int> pending;
  for (const int m : wanted) {
    if (m != selected &&
        !std::filesystem::exists(ensemble_labels_parquet_path(run_path_or_dir, m))) {
      pending.push_back(m);
    }
  }
  const bool write_selected =
      !std::filesystem::exists(ensemble_labels_parquet_path(run_path_or_dir, selected));
  write_ensemble_member_labels(
      run_path_or_dir, pool, pending, selected, write_selected, std::max(1, num_threads));
  return n_members;
}

int EnsembleMemberLabels::label_for(std::int64_t obs_id) const {
  const auto it = std::lower_bound(obs_ids.begin(), obs_ids.end(), obs_id);
  if (it == obs_ids.end() || *it != obs_id) {
    throw std::runtime_error("obs id missing from ensemble member labels");
  }
  return labels[static_cast<std::size_t>(it - obs_ids.begin())];
}

EnsembleMemberLabels load_ensemble_member_labels(
    const std::string& run_path_or_dir,
    int member) {
  const auto manifest = read_run_manifest(run_path_or_dir);
  const auto raw_labels = read_int32_parquet_column(
      ensemble_labels_parquet_path(run_path_or_dir, member), "label");
  const auto raw_obs = read_int64_parquet_column(
      manifest.paths.molecules_parquet, "obs_id");
  if (raw_labels.size() != raw_obs.size()) {
    throw std::runtime_error(
        "ensemble member labels do not match molecules.parquet row count");
  }
  std::vector<std::size_t> order(raw_obs.size());
  std::iota(order.begin(), order.end(), 0U);
  std::sort(order.begin(), order.end(), [&](std::size_t left, std::size_t right) {
    return raw_obs[left] < raw_obs[right];
  });
  EnsembleMemberLabels out;
  out.obs_ids.reserve(raw_obs.size());
  out.labels.reserve(raw_obs.size());
  for (const auto idx : order) {
    out.obs_ids.push_back(raw_obs[idx]);
    out.labels.push_back(raw_labels[idx]);
  }
  return out;
}

DenseMatrix ensemble_member_cell_fractions(
    const std::string& run_path_or_dir,
    int member,
    int num_threads) {
  const auto manifest = read_run_manifest(run_path_or_dir);
  if (!std::filesystem::exists(ensemble_labels_parquet_path(run_path_or_dir, member))) {
    throw std::runtime_error(
        "ensemble member " + std::to_string(member) +
        " has no persisted labels; run ensure_ensemble_labels first");
  }
  const int rank = static_cast<int>(manifest.n_factors);
  // Molecules per cell and label, counted row group by row group; labels
  // outside the run's factors count toward the cell's total only.
  const auto counted = run_cell_factor_counts(run_path_or_dir, member, num_threads, rank);
  const int n_cells = counted.n_cells;
  DenseMatrix out(n_cells, rank, 0.0);
  for (int cell = 0; cell < n_cells; ++cell) {
    const double total = static_cast<double>(counted.cell_molecules[static_cast<std::size_t>(cell)]);
    if (total <= 0.0) continue;
    for (int factor = 0; factor < rank; ++factor) {
      out(cell, factor) = static_cast<double>(
          counted.counts[static_cast<std::size_t>(cell) * static_cast<std::size_t>(counted.n_factors) +
                         static_cast<std::size_t>(factor)]) / total;
    }
  }
  return out;
}

}  // namespace celladmix
