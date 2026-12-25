#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "celladmix/association.hpp"
#include "celladmix/bridge.hpp"
#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/clustering.hpp"
#include "celladmix/count_removal.hpp"
#include "celladmix/generative.hpp"
#include "celladmix/input_store.hpp"
#include "celladmix/interface.hpp"
#include "celladmix/membrane.hpp"
#include "celladmix/nmf_stability.hpp"
#include "celladmix/pipeline_common.hpp"
#include "celladmix/pipeline_store.hpp"
#include "celladmix/run_scoring.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/workflow.hpp"
#include "celladmix/xenium.hpp"

namespace py = pybind11;

namespace {

template <class T>
std::vector<T> array_to_vector(const py::array_t<T, py::array::c_style | py::array::forcecast>& a) {
  return std::vector<T>(a.data(), a.data() + a.size());
}

// Positions of cells or genes among the n of counts held in the core, given
// from Python as an array of integers of any width. A boolean mask is not
// taken (it would be read as the positions 0 and 1), nor an array of
// another kind unless it is empty; each position is checked against n
// before it is narrowed to int.
std::vector<int> positions_from_array(const py::array& given, std::size_t n, const char* what) {
  if (given.size() == 0) return {};
  const char kind = given.dtype().kind();
  if (kind == 'b') {
    throw std::runtime_error(
        std::string(what) + " are given as positions; a boolean mask is not taken (use numpy.flatnonzero)");
  }
  if (kind != 'i' && kind != 'u') {
    throw std::runtime_error(std::string(what) + " are given as an array of whole-number positions");
  }
  const auto wide = py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(given);
  if (!wide) throw std::runtime_error(std::string(what) + " could not be read as 64-bit positions");
  std::vector<int> out(static_cast<std::size_t>(wide.size()));
  const std::int64_t* values = wide.data();
  for (std::size_t i = 0; i < out.size(); ++i) {
    if (values[i] < 0 || static_cast<std::uint64_t>(values[i]) >= n) {
      throw std::runtime_error(
          std::string(what) + ": position " + std::to_string(values[i]) + " is outside the " + std::to_string(n) +
          " the counts hold");
    }
    out[i] = static_cast<int>(values[i]);
  }
  return out;
}

// The row (or column) pointer of a sparse matrix handed in from Python.
// The steps that take such a matrix index its entries with int. The pointer
// is received in 64 bits (scipy uses 64-bit positions for a matrix of more
// than 2^31 - 1 entries) and a matrix beyond that size is refused; received
// as 32-bit integers its positions would wrap without notice.
//   indptr: the pointer array, one position per row (or column) and the total.
//   what: the name of the binding function, for the message.
using SparsePointerArray = py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>;
std::vector<int> sparse_pointer_to_int(const SparsePointerArray& indptr, const char* what) {
  const std::int64_t* p = indptr.data();
  std::vector<int> out(static_cast<std::size_t>(indptr.size()));
  for (std::size_t i = 0; i < out.size(); ++i) {
    if (p[i] < 0 || p[i] > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
      throw std::runtime_error(
          std::string(what) + ": the sparse matrix has a row pointer of " + std::to_string(p[i]) +
          "; this step indexes the nonzero entries of a matrix with 32-bit integers and holds at most "
          "2147483647 (2^31 - 1) of them");
    }
    out[i] = static_cast<int>(p[i]);
  }
  return out;
}

template <class T>
py::array_t<T> vector_to_array(const std::vector<T>& v) {
  py::array_t<T> out(static_cast<py::ssize_t>(v.size()));
  std::copy(v.begin(), v.end(), out.mutable_data());
  return out;
}

celladmix::LowRankTerm low_rank_term(const py::tuple& t) {
  celladmix::LowRankTerm out;
  out.rank = t[0].cast<int>();
  out.cell_factors = array_to_vector<double>(t[1].cast<py::array_t<double, py::array::c_style | py::array::forcecast>>());
  out.gene_loadings = array_to_vector<double>(t[2].cast<py::array_t<double, py::array::c_style | py::array::forcecast>>());
  return out;
}


// The Python API receives plain dict/list objects rather than exposing C++
// structs. These helpers keep serialization rules centralized and stable.
py::dict paths_to_dict(const celladmix::RunPaths& paths) {
  py::dict out;
  out["root_dir"] = paths.root_dir;
  out["run_json"] = paths.run_json;
  out["factors_parquet"] = paths.factors_parquet;
  out["cells_parquet"] = paths.cells_parquet;
  out["molecules_parquet"] = paths.molecules_parquet;
  out["training_rows_parquet"] = paths.training_rows_parquet;
  out["scores_dir"] = paths.scores_dir;
  out["corrected_dir"] = paths.corrected_dir;
  return out;
}

py::dict source_to_dict(const celladmix::RunSourceInfo& source) {
  py::dict out;
  out["type"] = source.type;
  out["path"] = source.path;
  out["used_parquet"] = source.used_parquet;
  py::list files;
  for (const auto& file : source.files) {
    py::dict f;
    f["role"] = file.role;
    f["path"] = file.path;
    f["exists"] = file.exists;
    files.append(f);
  }
  out["files"] = files;
  return out;
}

py::dict pipeline_options_to_dict(const celladmix::BasicPipelineOptions& options) {
  py::dict out;
  out["ncv_k"] = options.ncv_k;
  out["rank"] = options.rank;
  out["graph_k"] = options.graph_k;
  out["same_label_ratio"] = options.same_label_ratio;
  out["nmf_iterations"] = options.nmf_iterations;
  out["nmf_n_runs"] = options.nmf_n_runs;
  out["nmf_init"] = options.nmf_init;
  out["nmf_variant"] = options.nmf_variant;
  out["molecule_scoring"] = options.molecule_scoring;
  out["nmf_train_max_rows"] = options.nmf_train_max_rows;
  out["nmf_min_molecules"] = options.nmf_min_molecules;
  out["num_threads"] = options.num_threads;
  out["seed"] = options.seed;
  out["training_scope_cell_types"] = options.training_scope_cell_types;
  return out;
}

py::dict nmf_diagnostics_to_dict(const celladmix::NmfRunDiagnostics& diagnostics) {
  py::dict out;
  out["final_objective"] = diagnostics.final_objective;
  out["selected_seed"] = diagnostics.selected_seed;
  out["selected_run"] = diagnostics.selected_run + 1;
  out["candidate_final_objectives"] = diagnostics.candidate_final_objectives;
  out["candidate_best_match_correlations"] = diagnostics.candidate_best_match_correlations;
  out["selected_factor_stability"] = diagnostics.selected_factor_stability;
  out["candidate_final_objective_mean"] = diagnostics.candidate_final_objective_mean;
  out["candidate_final_objective_sd"] = diagnostics.candidate_final_objective_sd;
  out["candidate_best_match_correlation_mean"] =
      diagnostics.candidate_best_match_correlation_mean;
  out["stability_metric"] = diagnostics.stability_metric;
  out["stability_comparison_runs"] = diagnostics.stability_comparison_runs;
  out["stable_factor_count"] = diagnostics.stable_factor_count;
  out["stability_threshold"] = diagnostics.stability_threshold;
  return out;
}

py::dict manifest_to_dict(const celladmix::RunManifest& manifest) {
  py::dict out;
  out["format_version"] = manifest.format_version;
  out["package_version"] = manifest.package_version;
  out["annotation_hash"] = manifest.annotation_hash;
  out["run_type"] = manifest.run_type;
  out["fixed_profiles"] = manifest.fixed_profiles;
  out["fixed_profile_members"] = manifest.fixed_profile_members;
  out["source"] = source_to_dict(manifest.source);
  out["paths"] = paths_to_dict(manifest.paths);
  out["pipeline_options"] = pipeline_options_to_dict(manifest.pipeline_options);
  out["genes"] = manifest.genes;
  out["nmf_gene_weights"] = manifest.nmf_gene_weights;
  out["nmf_diagnostics"] = nmf_diagnostics_to_dict(manifest.nmf_diagnostics);
  out["crop_ids"] = manifest.crop_ids;
  out["n_transcripts"] = manifest.n_transcripts;
  out["n_cells"] = manifest.n_cells;
  out["n_factors"] = manifest.n_factors;
  out["n_training_rows"] = manifest.n_training_rows;
  out["has_z"] = manifest.has_z;
  out["has_qv"] = manifest.has_qv;
  out["has_transcript_id"] = manifest.has_transcript_id;
  out["has_cell_type"] = manifest.has_cell_type;
  out["has_sample_id"] = manifest.has_sample_id;
  out["has_fov_id"] = manifest.has_fov_id;
  out["has_nucleus_id"] = manifest.has_nucleus_id;
  out["has_overlaps_nucleus"] = manifest.has_overlaps_nucleus;
  out["has_nucleus_distance"] = manifest.has_nucleus_distance;
  if (manifest.analysis_crop.has_value()) {
    out["analysis_crop"] = *manifest.analysis_crop;
  } else {
    out["analysis_crop"] = py::none();
  }
  if (manifest.parent_run.has_value()) {
    out["parent_run"] = *manifest.parent_run;
  } else {
    out["parent_run"] = py::none();
  }
  if (manifest.run_type == "corrected") {
    // Whether the run's removal file (correction_removal.parquet) was
    // written with it, and otherwise why not.
    out["removal_file_written"] = manifest.removal_file_written;
    out["removal_file_reason"] = manifest.removal_file_reason;
    // A run drawn from a count-level removal names its draw and seed.
    if (!manifest.realization_draw.empty()) {
      out["realization_draw"] = manifest.realization_draw;
      out["realization_seed"] = manifest.realization_seed;
    }
  }
  return out;
}

py::dict input_manifest_to_dict(const celladmix::InputStoreManifest& manifest) {
  py::dict out;
  out["format_version"] = manifest.format_version;
  out["root_dir"] = manifest.root_dir;
  out["source_type"] = manifest.source_type;
  out["store_mode"] = manifest.store_mode;
  out["source_path"] = manifest.source_path;
  out["source_fingerprint"] = manifest.source_fingerprint;
  out["source_signature"] = manifest.source_signature;
  out["filter_signature"] = manifest.filter_signature;
  out["has_molecules"] = manifest.has_molecules;
  out["has_molecule_rows"] = manifest.has_molecule_rows;
  out["has_cell_gene_counts"] = manifest.has_cell_gene_counts;
  out["has_cell_offsets"] = manifest.has_cell_offsets;
  out["n_molecules"] = manifest.n_molecules;
  out["n_cells"] = manifest.n_cells;
  out["n_genes"] = manifest.n_genes;
  out["has_qv"] = manifest.has_qv;
  out["has_transcript_id"] = manifest.has_transcript_id;
  out["has_cell_type"] = manifest.has_cell_type;
  out["has_sample_id"] = manifest.has_sample_id;
  out["has_fov_id"] = manifest.has_fov_id;
  out["has_overlaps_nucleus"] = manifest.has_overlaps_nucleus;
  out["has_nucleus_distance"] = manifest.has_nucleus_distance;
  // The file that holds the molecule rows of the source, and whether the
  // store records which of its rows it holds (source_rows.parquet).
  out["molecule_source_file"] = manifest.molecule_source_file;
  out["molecule_source_size"] = manifest.molecule_source_size;
  out["molecule_source_signature"] = manifest.molecule_source_signature;
  out["n_source_rows"] = manifest.n_source_rows;
  out["has_source_rows"] = manifest.has_source_rows;
  return out;
}

py::dict dense_matrix_to_dict(const celladmix::DenseMatrix& matrix) {
  py::dict out;
  out["rows"] = matrix.rows();
  out["cols"] = matrix.cols();
  out["data"] = matrix.data();
  return out;
}

celladmix::RunSourceInfo source_from_store_manifest(
    const std::string& store_dir,
    const celladmix::InputStoreManifest& manifest) {
  celladmix::RunSourceInfo source;
  source.type = manifest.source_type.empty() ? "input_store" : manifest.source_type;
  source.path = manifest.source_path.empty() ? store_dir : manifest.source_path;
  source.used_parquet = true;

  const auto paths = celladmix::make_input_store_paths(store_dir);
  auto add_file = [&](const std::string& role, const std::string& path) {
    celladmix::RunSourceFile file;
    file.role = role;
    file.path = path;
    file.exists = std::filesystem::exists(path);
    source.files.push_back(file);
  };
  add_file("input_store_manifest", paths.manifest_json);
  add_file("input_store_genes", paths.genes_parquet);
  add_file("input_store_cells", paths.cells_parquet);
  add_file("input_store_counts", paths.counts_parquet);
  add_file("input_store_molecules", paths.molecules_parquet);
  add_file("input_store_cell_offsets", paths.cell_offsets_parquet);
  return source;
}

std::function<void(const std::string&, double)> make_progress_logger(bool verbose) {
  const auto start = std::make_shared<std::chrono::steady_clock::time_point>(
      std::chrono::steady_clock::now());
  return [verbose, start](const std::string& message, double stage_sec) {
    if (!verbose) return;
    const auto now = std::chrono::system_clock::now();
    const auto tt = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &tt);
#else
    localtime_r(&tt, &tm);
#endif
    std::ostringstream line;
    line << "[INFO " << std::put_time(&tm, "%H:%M:%S") << " +"
         << std::fixed << std::setprecision(3)
         << std::chrono::duration<double>(std::chrono::steady_clock::now() - *start).count()
         << "s] " << message;
    if (stage_sec >= 0.0) {
      line << " (" << std::fixed << std::setprecision(3) << stage_sec << "s)";
    }
    std::cout << line.str() << std::endl;
  };
}

std::unordered_map<std::string, std::string> make_annotation_map(
    const std::vector<std::string>& cell_ids,
    const std::vector<std::string>& labels) {
  if (cell_ids.size() != labels.size()) {
    throw std::runtime_error("annotation cell_ids and labels must have the same length");
  }
  std::unordered_map<std::string, std::string> out;
  out.reserve(cell_ids.size());
  for (std::size_t i = 0; i < cell_ids.size(); ++i) {
    if (!cell_ids[i].empty() && !labels[i].empty()) {
      out.emplace(cell_ids[i], labels[i]);
    }
  }
  return out;
}

// The cell table of a run with the caller's annotation as cell types: the
// scores read the molecules of the cells they sample from the run itself and
// need the types per cell only. Without an annotation the stored types stay.
celladmix::CellTable run_cells_with_annotation(
    const std::string& run_path,
    const std::vector<std::string>& cell_ids,
    const std::vector<std::string>& labels) {
  auto cells = celladmix::load_run_cells(run_path);
  const auto mapping = make_annotation_map(cell_ids, labels);
  if (mapping.empty()) return cells;
  cells.cell_types.assign(cells.cell_ids.size(), "");
  for (std::size_t i = 0; i < cells.cell_ids.size(); ++i) {
    const auto found = mapping.find(cells.cell_ids[i]);
    if (found != mapping.end()) {
      cells.cell_types[i] = found->second;
    }
  }
  return cells;
}

std::vector<std::string> labels_for_cells(
    const celladmix::CellTable& cells,
    const std::vector<std::string>& cell_ids,
    const std::vector<std::string>& labels) {
  const auto mapping = make_annotation_map(cell_ids, labels);
  std::vector<std::string> out;
  out.reserve(cells.cell_ids.size());
  for (const auto& cell_id : cells.cell_ids) {
    const auto found = mapping.find(cell_id);
    out.push_back(found == mapping.end() ? "" : found->second);
  }
  return out;
}

py::list membrane_pair_scores_to_list(
    const celladmix::TranscriptTable& table,
    const celladmix::MembraneTestResult& result) {
  py::list out;
  for (const auto& row : result.pair_scores) {
    py::dict d;
    d["target_cell"] = row.target_cell >= 0 &&
            static_cast<std::size_t>(row.target_cell) < table.cells.size()
        ? table.cells[static_cast<std::size_t>(row.target_cell)]
        : "";
    d["source_cell"] = row.source_cell >= 0 &&
            static_cast<std::size_t>(row.source_cell) < table.cells.size()
        ? table.cells[static_cast<std::size_t>(row.source_cell)]
        : "";
    d["target_cell_type"] = row.target_type >= 0 &&
            static_cast<std::size_t>(row.target_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.target_type)]
        : "";
    d["source_cell_type"] = row.source_type >= 0 &&
            static_cast<std::size_t>(row.source_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.source_type)]
        : "";
    d["factor"] = row.factor + 1;
    d["factor_count"] = row.factor_count;
    d["scored_molecules"] = row.scored_molecules;
    d["mean_score"] = row.mean_score;
    d["fraction_positive"] = row.fraction_positive;
    d["mean_directional_weight"] = row.mean_directional_weight;
    d["used_in_summary"] = row.used_in_summary;
    out.append(d);
  }
  return out;
}

py::list membrane_summary_to_list(const celladmix::MembraneTestResult& result) {
  py::list out;
  for (const auto& row : result.summaries) {
    py::dict d;
    d["target_cell_type"] = row.target_type >= 0 &&
            static_cast<std::size_t>(row.target_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.target_type)]
        : "";
    d["source_cell_type"] = row.source_type >= 0 &&
            static_cast<std::size_t>(row.source_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.source_type)]
        : "";
    d["factor"] = row.factor + 1;
    d["n_pairs"] = row.n_pairs;
    d["mean_score"] = row.mean_score;
    d["q75_score"] = row.q75_score;
    d["fraction_positive_pairs"] = row.fraction_positive_pairs;
    d["p_value"] = row.p_value;
    d["neg_log10_p"] = row.neg_log10_p;
    out.append(d);
  }
  return out;
}

py::list bridge_pair_scores_to_list(
    const celladmix::TranscriptTable& table,
    const celladmix::BridgeTestResult& result) {
  py::list out;
  for (const auto& row : result.pair_scores) {
    py::dict d;
    d["target_cell"] = row.target_cell >= 0 &&
            static_cast<std::size_t>(row.target_cell) < table.cells.size()
        ? table.cells[static_cast<std::size_t>(row.target_cell)]
        : "";
    d["source_cell"] = row.source_cell >= 0 &&
            static_cast<std::size_t>(row.source_cell) < table.cells.size()
        ? table.cells[static_cast<std::size_t>(row.source_cell)]
        : "";
    d["target_cell_type"] = row.target_type >= 0 &&
            static_cast<std::size_t>(row.target_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.target_type)]
        : "";
    d["source_cell_type"] = row.source_type >= 0 &&
            static_cast<std::size_t>(row.source_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.source_type)]
        : "";
    d["factor"] = row.factor + 1;
    d["factor_count"] = row.factor_count;
    d["total_crossing_count"] = row.total_crossing_count;
    d["target_fraction"] = row.target_fraction;
    d["source_fraction"] = row.source_fraction;
    d["crossing_fraction"] = row.crossing_fraction;
    d["score"] = row.score;
    d["used_in_summary"] = row.used_in_summary;
    out.append(d);
  }
  return out;
}

py::list bridge_summary_to_list(const celladmix::BridgeTestResult& result) {
  py::list out;
  for (const auto& row : result.summaries) {
    py::dict d;
    d["target_cell_type"] = row.target_type >= 0 &&
            static_cast<std::size_t>(row.target_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.target_type)]
        : "";
    d["source_cell_type"] = row.source_type >= 0 &&
            static_cast<std::size_t>(row.source_type) < result.cell_types.size()
        ? result.cell_types[static_cast<std::size_t>(row.source_type)]
        : "";
    d["factor"] = row.factor + 1;
    d["n_pairs"] = row.n_pairs;
    d["mean_score"] = row.mean_score;
    d["mean_null_score"] = row.mean_null_score;
    d["q75_score"] = row.q75_score;
    d["p_value"] = row.p_value;
    d["neg_log10_p"] = row.neg_log10_p;
    out.append(d);
  }
  return out;
}

// The row pointer, gene indices and values of a count matrix go to Python
// as numpy arrays (one copy); as lists they would take a Python object per
// entry, several times the memory of the matrix.
py::dict counts_to_dict(const celladmix::CellCountMatrix& counts) {
  py::dict out;
  out["indptr"] = vector_to_array(counts.indptr);
  out["indices"] = vector_to_array(counts.indices);
  out["data"] = vector_to_array(counts.values);
  out["genes"] = counts.genes;
  out["cells"] = counts.cells.cell_ids;
  out["cell_type"] = counts.cells.cell_types;
  out["transcript_counts"] = counts.transcript_counts;
  out["detected_genes"] = counts.detected_genes;
  return out;
}

py::dict clustering_to_dict(const celladmix::CellClusteringResult& result) {
  py::dict out;
  out["cell_id"] = result.cells.cell_ids;
  out["cell_type"] = result.cells.cell_types.empty()
      ? std::vector<std::string>(result.cells.size(), "")
      : result.cells.cell_types;
  out["cluster"] = result.clusters;
  out["transcript_count"] = result.transcript_counts;
  out["detected_genes"] = result.detected_genes;
  out["x"] = result.cells.centroid_x;
  out["y"] = result.cells.centroid_y;
  out["z"] = result.cells.centroid_z;
  out["analysis_crop"] = result.crop_ids;
  out["variable_genes"] = result.variable_genes;
  out["pca_variance_explained"] = result.pca_variance_explained;
  out["has_umap"] = result.has_umap;

  py::list pcs;
  for (int row = 0; row < result.pcs.rows(); ++row) {
    py::list values;
    for (int col = 0; col < result.pcs.cols(); ++col) {
      values.append(result.pcs(row, col));
    }
    pcs.append(values);
  }
  out["pcs"] = pcs;

  std::vector<double> umap_1(result.cells.size(), std::numeric_limits<double>::quiet_NaN());
  std::vector<double> umap_2(result.cells.size(), std::numeric_limits<double>::quiet_NaN());
  if (result.has_umap) {
    for (std::size_t i = 0; i < result.cells.size(); ++i) {
      if (result.umap.cols() > 0) {
        umap_1[i] = result.umap(static_cast<int>(i), 0);
      }
      if (result.umap.cols() > 1) {
        umap_2[i] = result.umap(static_cast<int>(i), 1);
      }
    }
  }
  out["umap_1"] = umap_1;
  out["umap_2"] = umap_2;
  return out;
}

celladmix::CellClusteringOptions make_clustering_options(
    int min_molecules,
    int min_genes,
    int cells_max,
    int n_variable_genes,
    int pca_dims,
    int graph_k,
    double cluster_resolution,
    bool compute_umap,
    int umap_neighbors,
    int umap_epochs,
    int num_threads,
    bool umap_parallel_optimization,
    double normalization_scale,
    unsigned int seed) {
  celladmix::CellClusteringOptions options;
  options.min_molecules = min_molecules;
  options.min_genes = min_genes;
  options.cells_max = cells_max;
  options.n_variable_genes = n_variable_genes;
  options.pca_dims = pca_dims;
  options.graph_k = graph_k;
  options.cluster_resolution = cluster_resolution;
  options.compute_umap = compute_umap;
  options.umap_neighbors = umap_neighbors;
  options.umap_epochs = umap_epochs;
  options.num_threads = num_threads;
  options.umap_parallel_optimization = umap_parallel_optimization;
  options.normalization_scale = normalization_scale;
  options.seed = seed;
  return options;
}

}  // namespace

PYBIND11_MODULE(_core, m) {
  m.doc() = "Python bindings for the C++ cellAdmix core";

  // Long-running C++ kernels release the GIL so progress logging and other
  // Python threads are not blocked while native work is running.
  m.def(
      "build_xenium_store",
      [](const std::string& bundle_dir,
         const std::string& store_dir,
         const std::vector<std::string>& cell_filter,
         const std::vector<std::string>& gene_filter,
         double min_qv,
         bool keep_unassigned,
         bool keep_non_gene,
         const std::map<std::string, std::string>& feature_classes,
         bool read_cells,
         bool prefer_parquet,
         bool materialize_molecules,
         bool force,
         int num_threads,
         int parquet_row_group_size) {
        celladmix::XeniumLoadOptions load_options;
        load_options.cell_filter = cell_filter;
        load_options.gene_filter = gene_filter;
        load_options.min_qv = min_qv;
        load_options.keep_unassigned = keep_unassigned;
        load_options.keep_non_gene = keep_non_gene;
        load_options.feature_classes = feature_classes;
        load_options.read_cells = read_cells;
        load_options.prefer_parquet = prefer_parquet;

        celladmix::InputStoreBuildOptions store_options;
        store_options.store_dir = store_dir;
        store_options.materialize_molecules = materialize_molecules;
        store_options.force = force;
        store_options.num_threads = num_threads;
        store_options.parquet_row_group_size = parquet_row_group_size;
        // Notices on the reuse or rebuild of an existing store are returned
        // with the manifest; the Python layer prints them.
        std::vector<std::string> notices;
        store_options.notice = [&notices](const std::string& line) { notices.push_back(line); };

        celladmix::InputStoreManifest manifest;
        {
          py::gil_scoped_release release;
          manifest =
              celladmix::build_xenium_input_store(bundle_dir, load_options, store_options);
        }
        auto out = input_manifest_to_dict(manifest);
        out["store_notices"] = notices;
        return out;
      },
      py::arg("bundle_dir"),
      py::arg("store_dir"),
      py::arg("cell_filter") = std::vector<std::string>{},
      py::arg("gene_filter") = std::vector<std::string>{},
      py::arg("min_qv") = -1.0,
      py::arg("keep_unassigned") = false,
      py::arg("keep_non_gene") = false,
      py::arg("feature_classes") = std::map<std::string, std::string>{},
      py::arg("read_cells") = true,
      py::arg("prefer_parquet") = true,
      py::arg("materialize_molecules") = true,
      py::arg("force") = false,
      py::arg("num_threads") = 1,
      py::arg("parquet_row_group_size") = 65536);

  m.def(
      "load_xenium_cell_controls",
      [](const std::string& bundle_dir,
         const std::vector<std::string>& cell_filter,
         double min_qv,
         const std::map<std::string, std::string>& feature_classes) {
        celladmix::XeniumLoadOptions load_options;
        load_options.cell_filter = cell_filter;
        load_options.min_qv = min_qv;
        load_options.feature_classes = feature_classes;
        celladmix::CellControlCounts controls;
        {
          py::gil_scoped_release release;
          controls = celladmix::load_xenium_cell_controls(bundle_dir, load_options);
        }
        py::dict counts;
        for (std::size_t k = 0; k < controls.classes.size(); ++k) {
          counts[py::str(controls.classes[k])] = py::array_t<int>(
              static_cast<py::ssize_t>(controls.counts[k].size()), controls.counts[k].data());
        }
        py::dict out;
        out["cell_id"] = controls.cell_ids;
        out["counts"] = counts;
        out["cell_area"] = py::array_t<double>(
            static_cast<py::ssize_t>(controls.cell_area.size()), controls.cell_area.data());
        out["nucleus_area"] = py::array_t<double>(
            static_cast<py::ssize_t>(controls.nucleus_area.size()), controls.nucleus_area.data());
        out["feature"] = controls.features;
        out["feature_class"] = controls.feature_classes;
        out["feature_molecules"] = controls.feature_molecules;
        return out;
      },
      py::arg("bundle_dir"),
      py::arg("cell_filter") = std::vector<std::string>{},
      py::arg("min_qv") = -1.0,
      py::arg("feature_classes") = std::map<std::string, std::string>{});

  m.def(
      "xenium_panel_controls",
      [](const std::string& bundle_dir) { return celladmix::read_xenium_panel_controls(bundle_dir); },
      py::arg("bundle_dir"));

  m.def(
      "read_input_store_manifest",
      [](const std::string& store_dir) {
        return input_manifest_to_dict(celladmix::read_input_store_manifest(store_dir));
      },
      py::arg("store_dir"));

  m.def(
      "fit_store",
      [](const std::string& store_dir,
         const std::string& out_dir,
         int rank,
         int ncv_k,
         int graph_k,
         double same_label_ratio,
         int nmf_iterations,
         const std::string& nmf_init,
         const std::string& nmf_variant,
         const std::string& molecule_scoring,
         int nmf_n_runs,
         int nmf_train_max_rows,
         int nmf_min_molecules,
         int num_threads,
         unsigned int seed,
         const std::vector<std::string>& training_cell_strata,
         const std::vector<std::string>& training_scope_cell_types,
         const std::string& annotation_hash,
         bool report_ncv_umap,
         bool verbose,
         const std::vector<double>& nmf_fixed_h,
         const std::vector<std::string>& nmf_fixed_h_genes,
         const std::vector<double>& nmf_fixed_h_members,
         int parquet_row_group_size,
         std::int64_t molecule_block_rows) {
        celladmix::BasicPipelineOptions pipeline_options;
        pipeline_options.ncv_k = ncv_k;
        pipeline_options.rank = rank;
        pipeline_options.graph_k = graph_k;
        pipeline_options.same_label_ratio = same_label_ratio;
        pipeline_options.nmf_iterations = nmf_iterations;
        pipeline_options.nmf_init = nmf_init;
        pipeline_options.nmf_variant = nmf_variant;
        pipeline_options.molecule_scoring = molecule_scoring;
        pipeline_options.nmf_n_runs = nmf_n_runs;
        pipeline_options.nmf_train_max_rows = nmf_train_max_rows;
        pipeline_options.nmf_min_molecules = nmf_min_molecules;
        pipeline_options.num_threads = num_threads;
        pipeline_options.seed = seed;
        pipeline_options.return_ncv = false;
        pipeline_options.training_cell_strata = training_cell_strata;
        pipeline_options.training_scope_cell_types = training_scope_cell_types;
        pipeline_options.annotation_hash = annotation_hash;

        celladmix::RunStorageOptions storage_options;
        storage_options.parquet_row_group_size = parquet_row_group_size;
        // Molecules per block of the molecule pass (0: the default); a row
        // group of molecules.parquet ends with each block, and the values of
        // the run do not depend on it. Tests use small blocks to have several.
        if (molecule_block_rows > 0) storage_options.molecule_block_rows = molecule_block_rows;
        const auto store_manifest = celladmix::read_input_store_manifest(store_dir);
        const auto source = source_from_store_manifest(store_dir, store_manifest);
        const auto counts = celladmix::load_input_store_counts(store_dir, std::max(1, num_threads));
        if (!nmf_fixed_h.empty()) {
          // Supplied profiles (row-major over nmf_fixed_h_genes) are placed
          // onto the store's gene order; an optional member pool of the
          // same shape follows them into the run's ensemble pool.
          if (nmf_fixed_h_genes.empty() || nmf_fixed_h.size() % nmf_fixed_h_genes.size() != 0) {
            throw std::runtime_error("nmf_fixed_h must be rank x len(nmf_fixed_h_genes), row-major");
          }
          const int fixed_rank = static_cast<int>(nmf_fixed_h.size() / nmf_fixed_h_genes.size());
          int matched = 0;
          pipeline_options.nmf_fixed_h = celladmix::align_profiles_to_genes(
              nmf_fixed_h, fixed_rank, nmf_fixed_h_genes, counts.genes, &matched);
          if (matched < 2) {
            throw std::runtime_error("nmf_fixed_h genes do not match the input store gene vocabulary");
          }
          if (!nmf_fixed_h_members.empty()) {
            const std::size_t member_size = nmf_fixed_h.size();
            if (nmf_fixed_h_members.size() % member_size != 0) {
              throw std::runtime_error("nmf_fixed_h_members must hold matrices shaped like nmf_fixed_h");
            }
            const std::size_t n_members = nmf_fixed_h_members.size() / member_size;
            for (std::size_t m = 0; m < n_members; ++m) {
              const std::vector<double> member(
                  nmf_fixed_h_members.begin() + static_cast<std::ptrdiff_t>(m * member_size),
                  nmf_fixed_h_members.begin() + static_cast<std::ptrdiff_t>((m + 1) * member_size));
              const auto aligned = celladmix::align_profiles_to_genes(
                  member, fixed_rank, nmf_fixed_h_genes, counts.genes);
              pipeline_options.nmf_fixed_h_members.insert(
                  pipeline_options.nmf_fixed_h_members.end(), aligned.begin(), aligned.end());
            }
          }
        }

        celladmix::StorePipelineResult fit;
        {
          // NMF fitting can run for seconds to minutes; keep Python responsive.
          py::gil_scoped_release release;
          fit = celladmix::run_basic_pipeline_store(
              store_dir,
              source,
              pipeline_options,
              storage_options,
              out_dir,
              std::nullopt,
              report_ncv_umap,
              &counts,
              verbose);
        }
        auto out = manifest_to_dict(fit.manifest);
        out["h"] = dense_matrix_to_dict(fit.nmf.h);
        out["nmf_final_objective"] = fit.nmf.final_objective;
        return out;
      },
      py::arg("store_dir"),
      py::arg("out_dir"),
      py::arg("rank"),
      py::arg("ncv_k") = 0,
      py::arg("graph_k") = 10,
      py::arg("same_label_ratio") = 5.0,
      py::arg("nmf_iterations") = 150,
      py::arg("nmf_init") = "auto",
      py::arg("nmf_variant") = "ls_nmf",
      py::arg("molecule_scoring") = "gene_loadings",
      py::arg("nmf_n_runs") = 1,
      py::arg("nmf_train_max_rows") = 10000,
      py::arg("nmf_min_molecules") = 10,
      py::arg("num_threads") = 1,
      py::arg("seed") = 1U,
      py::arg("training_cell_strata") = std::vector<std::string>{},
      py::arg("training_scope_cell_types") = std::vector<std::string>{},
      py::arg("annotation_hash") = "",
      py::arg("report_ncv_umap") = false,
      py::arg("verbose") = false,
      py::arg("nmf_fixed_h") = std::vector<double>{},
      py::arg("nmf_fixed_h_genes") = std::vector<std::string>{},
      py::arg("nmf_fixed_h_members") = std::vector<double>{},
      py::arg("parquet_row_group_size") = 65536,
      py::arg("molecule_block_rows") = 0);

  m.def(
      "ensemble_h",
      [](const std::string& run_path) {
        const auto pool = celladmix::load_ensemble_h(run_path);
        const auto manifest = celladmix::read_run_manifest(run_path);
        py::list out;
        for (const auto& h : pool) {
          out.append(dense_matrix_to_dict(h));
        }
        py::dict result;
        result["members"] = out;
        result["genes"] = manifest.genes;
        return result;
      },
      py::arg("run_path"));

  m.def(
      "profile_correlation",
      [](const std::vector<double>& profiles,
         int profile_rows,
         const std::vector<double>& reference,
         int reference_rows) {
        if (profile_rows <= 0 || reference_rows <= 0 ||
            profiles.size() % static_cast<std::size_t>(profile_rows) != 0 ||
            reference.size() % static_cast<std::size_t>(reference_rows) != 0) {
          throw std::invalid_argument("profiles must be row-major matrices with the given row counts");
        }
        const int cols = static_cast<int>(profiles.size() / static_cast<std::size_t>(profile_rows));
        celladmix::DenseMatrix a(profile_rows, cols, 0.0);
        std::copy(profiles.begin(), profiles.end(), a.data().begin());
        celladmix::DenseMatrix b(reference_rows, static_cast<int>(reference.size() / static_cast<std::size_t>(reference_rows)), 0.0);
        std::copy(reference.begin(), reference.end(), b.data().begin());
        return dense_matrix_to_dict(celladmix::row_correlation_matrix(
            celladmix::ownership_profiles(a), celladmix::ownership_profiles(b)));
      },
      py::arg("profiles"),
      py::arg("profile_rows"),
      py::arg("reference"),
      py::arg("reference_rows"));

  m.def(
      "cluster_factors",
      [](const std::vector<double>& profiles,
         int rows,
         const std::vector<int>& group,
         double min_correlation) {
        if (rows <= 0 || profiles.size() % static_cast<std::size_t>(rows) != 0) {
          throw std::invalid_argument("profiles must be a row-major matrix with the given row count");
        }
        const int cols = static_cast<int>(profiles.size() / static_cast<std::size_t>(rows));
        celladmix::DenseMatrix h(rows, cols, 0.0);
        std::copy(profiles.begin(), profiles.end(), h.data().begin());
        const auto result = celladmix::cluster_factor_profiles(h, group, min_correlation);
        py::dict out;
        out["cluster"] = result.cluster;
        out["within_correlation"] = result.within_correlation;
        out["n_clusters"] = result.n_clusters;
        return out;
      },
      py::arg("profiles"),
      py::arg("rows"),
      py::arg("group"),
      py::arg("min_correlation"));

  m.def(
      "match_factors",
      [](const std::vector<double>& profiles,
         int profile_rows,
         const std::vector<double>& reference,
         int reference_rows) {
        if (profile_rows <= 0 || reference_rows <= 0 ||
            profiles.size() % static_cast<std::size_t>(profile_rows) != 0 ||
            reference.size() % static_cast<std::size_t>(reference_rows) != 0) {
          throw std::runtime_error("match_factors: matrices must be row-major with the given row counts");
        }
        const int cols = static_cast<int>(profiles.size() / static_cast<std::size_t>(profile_rows));
        const int ref_cols = static_cast<int>(reference.size() / static_cast<std::size_t>(reference_rows));
        celladmix::DenseMatrix lhs(profile_rows, cols, 0.0);
        celladmix::DenseMatrix rhs(reference_rows, ref_cols, 0.0);
        lhs.data() = profiles;
        rhs.data() = reference;
        const auto match = celladmix::match_factor_profiles(lhs, rhs);
        py::dict out;
        out["match"] = match.match;
        out["correlation"] = match.correlation;
        return out;
      },
      py::arg("profiles"),
      py::arg("profile_rows"),
      py::arg("reference"),
      py::arg("reference_rows"));

  m.def(
      "training_loss",
      [](const std::string& run_path,
         const std::vector<double>& profiles,
         int rank,
         const std::vector<std::string>& genes,
         int num_threads) {
        const auto manifest = celladmix::read_run_manifest(run_path);
        if (rank <= 0 || genes.empty() || profiles.size() != static_cast<std::size_t>(rank) * genes.size()) {
          throw std::runtime_error("training_loss: profiles must be rank x len(genes), row-major");
        }
        const auto aligned = celladmix::align_profiles_to_genes(profiles, rank, genes, manifest.genes);
        double loss = 0.0;
        {
          py::gil_scoped_release release;
          loss = celladmix::training_loss_under_profiles(run_path, aligned, rank, num_threads);
        }
        return loss;
      },
      py::arg("run_path"),
      py::arg("profiles"),
      py::arg("rank"),
      py::arg("genes"),
      py::arg("num_threads") = 1);

  m.def(
      "read_run_manifest",
      [](const std::string& path) {
        return manifest_to_dict(celladmix::read_run_manifest(path));
      },
      py::arg("path"));

  m.def("core_version", [] { return std::string(celladmix::kCelladmixVersion); });
  m.def("interface_version", [] { return celladmix::interface_version(); });

  m.def(
      "read_correction_removal",
      [](const std::string& run_path,
         const std::string& parent_run,
         const std::string& input_store,
         const std::string& order) {
        celladmix::CorrectionRemovalOptions options;
        options.parent_run = parent_run;
        options.input_store = input_store;
        options.order = order;
        celladmix::CorrectionRemoval removal;
        {
          py::gil_scoped_release release;
          removal = celladmix::read_correction_removal(run_path, options);
        }
        py::array_t<std::int8_t> state(static_cast<py::ssize_t>(removal.state.size()));
        if (!removal.state.empty()) {
          std::copy(removal.state.begin(), removal.state.end(), state.mutable_data());
        }
        py::dict out;
        out["state"] = state;
        out["corrected_run"] = removal.corrected_run;
        out["fit_run"] = removal.fit_run;
        out["input_store"] = removal.input_store;
        out["order"] = removal.order;
        out["chain_length"] = removal.chain_length;
        out["n_kept"] = removal.n_kept;
        out["n_removed"] = removal.n_removed;
        out["n_outside"] = removal.n_outside;
        return out;
      },
      py::arg("run_path"),
      py::arg("parent_run") = std::string(),
      py::arg("input_store") = std::string(),
      py::arg("order") = std::string("input"));

  // The fields of a CorrectionSourceRows other than the states.
  const auto source_rows_record = [](const celladmix::CorrectionSourceRows& rows) {
    const auto count = [](std::int64_t value) -> py::object {
      if (value < 0) return py::none();
      return py::int_(value);
    };
    py::dict out;
    out["origin"] = rows.origin;
    out["path"] = rows.path;
    out["correction_id"] = rows.correction_id;
    out["correction_name"] = rows.correction_name;
    out["corrected_run"] = rows.corrected_run;
    out["fit_run"] = rows.fit_run;
    out["input_store"] = rows.input_store;
    out["chain_length"] = rows.chain_length;
    out["source_rows_origin"] = rows.source_rows_origin;
    out["source_file"] = rows.source_file;
    out["source_name"] = rows.source_name;
    out["source_size"] = rows.source_size;
    out["source_signature"] = rows.source_signature;
    out["n_source_rows"] = count(rows.n_source_rows);
    out["n_kept"] = count(rows.n_kept);
    out["n_removed"] = count(rows.n_removed);
    out["n_not_seen"] = count(rows.n_not_seen);
    out["state_digest"] = rows.state_digest;
    return out;
  };

  m.def(
      "read_input_store_source_rows",
      [](const std::string& store_dir, const std::string& source_file, bool rows, int num_threads) {
        celladmix::InputStoreSourceRowsOptions options;
        options.source_file = source_file;
        options.rows = rows;
        options.num_threads = num_threads;
        celladmix::InputStoreSourceRows result;
        {
          py::gil_scoped_release release;
          result = celladmix::read_input_store_source_rows(store_dir, options);
        }
        py::dict out;
        out["store_dir"] = result.store_dir;
        out["source_file"] = result.source_file;
        out["source_name"] = result.source_name;
        out["source_size"] = result.source_size;
        out["source_signature"] = result.source_signature;
        out["n_source_rows"] = result.n_source_rows < 0 ? py::object(py::none()) : py::int_(result.n_source_rows);
        out["n_molecules"] = result.n_molecules;
        out["origin"] = result.origin;
        if (rows) {
          py::array_t<bool> flags(static_cast<py::ssize_t>(result.in_store.size()));
          auto view = flags.mutable_unchecked<1>();
          for (std::size_t i = 0; i < result.in_store.size(); ++i) view(static_cast<py::ssize_t>(i)) = result.in_store[i];
          out["in_store"] = flags;
        } else {
          out["in_store"] = py::none();
        }
        return out;
      },
      py::arg("store_dir"),
      py::arg("source_file") = std::string(),
      py::arg("rows") = true,
      py::arg("num_threads") = 1);

  m.def(
      "read_correction_source_rows",
      [source_rows_record](const std::string& path,
         const std::string& parent_run,
         const std::string& input_store,
         const std::string& source_file,
         bool states,
         int num_threads) {
        celladmix::CorrectionSourceRowsOptions options;
        options.parent_run = parent_run;
        options.input_store = input_store;
        options.source_file = source_file;
        options.states = states;
        options.num_threads = num_threads;
        celladmix::CorrectionSourceRows rows;
        {
          py::gil_scoped_release release;
          rows = celladmix::read_correction_source_rows(path, options);
        }
        py::dict out = source_rows_record(rows);
        if (rows.has_states) {
          // The array takes over the vector's memory.
          auto* held = new std::vector<std::int8_t>(std::move(rows.state));
          py::capsule owner(held, [](void* p) { delete static_cast<std::vector<std::int8_t>*>(p); });
          out["state"] = py::array_t<std::int8_t>(static_cast<py::ssize_t>(held->size()), held->data(), owner);
        } else {
          out["state"] = py::none();
        }
        return out;
      },
      py::arg("path"),
      py::arg("parent_run") = std::string(),
      py::arg("input_store") = std::string(),
      py::arg("source_file") = std::string(),
      py::arg("states") = true,
      py::arg("num_threads") = 1);

  m.def(
      "write_correction_removal_file",
      [source_rows_record](const std::string& path,
         const std::string& out_path,
         const std::string& parent_run,
         const std::string& input_store,
         const std::string& source_file,
         int num_threads) {
        celladmix::CorrectionSourceRowsOptions options;
        options.parent_run = parent_run;
        options.input_store = input_store;
        options.source_file = source_file;
        options.num_threads = num_threads;
        celladmix::CorrectionSourceRows rows;
        {
          py::gil_scoped_release release;
          rows = celladmix::read_correction_source_rows(path, options);
          celladmix::write_correction_removal_file(rows, out_path);
        }
        py::dict out = source_rows_record(rows);
        out["removal_file"] = out_path;
        return out;
      },
      py::arg("path"),
      py::arg("out_path"),
      py::arg("parent_run") = std::string(),
      py::arg("input_store") = std::string(),
      py::arg("source_file") = std::string(),
      py::arg("num_threads") = 1);

  m.def(
      "load_run_cells_path",
      [](const std::string& path) {
        return celladmix::read_run_manifest(path).paths.cells_parquet;
      },
      py::arg("path"));


  m.def(
      "fit_association_terms",
      [](const SparsePointerArray& counts_indptr,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& counts_indices,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& counts_values,
         int n_genes,
         const py::list& terms,
         const py::tuple& fixed,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& covariates,
         int n_covariates,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& covariate_group,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& gene_group,
         int n_iter,
         double tol,
         int num_threads) {
        std::vector<celladmix::LowRankTerm> term_list;
        for (const auto& t : terms) term_list.push_back(low_rank_term(t.cast<py::tuple>()));
        const auto fixed_term = low_rank_term(fixed);
        const auto indptr = sparse_pointer_to_int(counts_indptr, "fit_association_terms");
        const auto indices = array_to_vector<int>(counts_indices);
        const auto values = array_to_vector<double>(counts_values);
        const auto cov = array_to_vector<double>(covariates);
        const auto cgroup = array_to_vector<int>(covariate_group);
        const auto ggroup = array_to_vector<int>(gene_group);
        celladmix::AssociationFit fit;
        {
          py::gil_scoped_release release;
          fit = celladmix::fit_association_terms(indptr, indices, values, n_genes, term_list, fixed_term, cov,
                                                 n_covariates, cgroup, ggroup, n_iter, tol, num_threads);
        }
        py::dict out;
        out["n_terms"] = fit.n_terms;
        out["n_covariates"] = fit.n_covariates;
        out["n_genes"] = fit.n_genes;
        out["coef"] = vector_to_array(fit.coef);
        out["se"] = vector_to_array(fit.se);
        out["term_totals"] = vector_to_array(fit.term_totals);
        out["covariate_totals"] = vector_to_array(fit.covariate_totals);
        out["observed"] = vector_to_array(fit.observed);
        out["joint_stat"] = vector_to_array(fit.joint_stat);
        out["joint_df"] = vector_to_array(fit.joint_df);
        out["joint_response"] = vector_to_array(fit.joint_response);
        out["iterations"] = fit.iterations;
        out["final_change"] = fit.final_change;
        return out;
      },
      py::arg("counts_indptr"),
      py::arg("counts_indices"),
      py::arg("counts_values"),
      py::arg("n_genes"),
      py::arg("terms"),
      py::arg("fixed"),
      py::arg("covariates"),
      py::arg("n_covariates"),
      py::arg("covariate_group"),
      py::arg("gene_group"),
      py::arg("n_iter") = 200,
      py::arg("tol") = 1e-6,
      py::arg("num_threads") = 1);

  m.def(
      "cell_neighbor_type_counts",
      [](const std::vector<double>& x,
         const std::vector<double>& y,
         const std::vector<int>& type_codes,
         int n_types,
         int k,
         int num_threads) {
        celladmix::DenseMatrix counts;
        {
          py::gil_scoped_release release;
          counts = celladmix::cell_neighbor_type_counts(x, y, type_codes, n_types, k, num_threads);
        }
        return dense_matrix_to_dict(counts);
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("type_codes"),
      py::arg("n_types"),
      py::arg("k") = 15,
      py::arg("num_threads") = 1);

  m.def(
      "cell_type_counts_within",
      [](const std::vector<double>& x,
         const std::vector<double>& y,
         const std::vector<int>& type_codes,
         int n_types,
         double r_in,
         double r_out) {
        return dense_matrix_to_dict(
            celladmix::cell_type_counts_within(x, y, type_codes, n_types, r_in, r_out));
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("type_codes"),
      py::arg("n_types"),
      py::arg("r_in"),
      py::arg("r_out"));

  m.def(
      "cell_nearest_type_distance",
      [](const std::vector<double>& x,
         const std::vector<double>& y,
         const std::vector<int>& type_codes,
         int n_types,
         int num_threads) {
        celladmix::DenseMatrix dist;
        {
          py::gil_scoped_release release;
          dist = celladmix::cell_nearest_type_distance(x, y, type_codes, n_types, num_threads);
        }
        return dense_matrix_to_dict(dist);
      },
      py::arg("x"),
      py::arg("y"),
      py::arg("type_codes"),
      py::arg("n_types"),
      py::arg("num_threads") = 1);

  m.def(
      "collect_input_store_counts",
      [](const std::string& store_dir) {
        celladmix::CellCountMatrix counts;
        {
          py::gil_scoped_release release;
          counts = celladmix::load_input_store_counts(store_dir);
        }
        py::dict out;
        out["indptr"] = vector_to_array(counts.indptr);
        out["indices"] = vector_to_array(counts.indices);
        out["values"] = vector_to_array(counts.values);
        out["genes"] = counts.genes;
        out["cells"] = counts.cells.cell_ids;
        out["cell_x"] = counts.cells.centroid_x;
        out["cell_y"] = counts.cells.centroid_y;
        out["cell_type"] = counts.cells.cell_types;
        return out;
      },
      py::arg("store_dir"));

  m.def(
      "fit_generative",
      [](const SparsePointerArray& counts_indptr_in,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& counts_indices_in,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& counts_values_in,
         int n_genes,
         const std::vector<std::string>& cell_ids,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& x_in,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& y_in,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& type_codes_in,
         int n_types,
         const std::string& molecules_parquet,
         const std::string& cells_parquet,
         const py::list& pair_specs,
         const std::vector<int>& factor_to_type,
         const std::vector<double>& programs_flat,
         const std::vector<int>& program_type,
         const py::dict& options,
         const py::object& counts_held) {
        std::vector<celladmix::GenerativePairSpec> pairs;
        for (const auto& item : pair_specs) {
          const py::dict d = item.cast<py::dict>();
          celladmix::GenerativePairSpec ps;
          ps.source_type = d["source_type"].cast<int>();
          ps.target_type = d["target_type"].cast<int>();
          ps.pool = d["pool"].cast<std::vector<int>>();
          ps.strict = d["strict"].cast<std::vector<int>>();
          if (d.contains("guide")) ps.guide = d["guide"].cast<std::vector<int>>();
          if (d.contains("exposure")) {
            ps.exposure = d["exposure"].cast<std::vector<double>>();
          }
          if (d.contains("induced_grant")) {
            ps.induced_grant = d["induced_grant"].cast<std::vector<int>>();
          }
          if (d.contains("profile")) {
            ps.profile = d["profile"].cast<std::vector<double>>();
          }
          pairs.push_back(std::move(ps));
        }
        celladmix::GenerativeOptions opt;
        const auto set_double = [&](const char* key, double& field) {
          if (options.contains(key)) field = options[key].cast<double>();
        };
        const auto set_int = [&](const char* key, int& field) {
          if (options.contains(key)) field = options[key].cast<int>();
        };
        const auto set_bool = [&](const char* key, bool& field) {
          if (options.contains(key)) field = options[key].cast<bool>();
        };
        if (options.contains("init_mode")) {
          opt.init_mode = options["init_mode"].cast<std::string>();
        }
        if (options.contains("seed")) {
          opt.seed = options["seed"].cast<unsigned int>();
        }
        set_int("n_programs", opt.n_programs);
        if (options.contains("dose_mode")) {
          opt.dose_mode = options["dose_mode"].cast<std::string>();
        }
        if (options.contains("profile_compartment")) {
          opt.profile_compartment = options["profile_compartment"].cast<std::string>();
        }
        if (options.contains("owned_gene_profile")) {
          opt.owned_gene_profile = options["owned_gene_profile"].cast<std::string>();
        }
        if (options.contains("induced_share")) {
          opt.induced_share = options["induced_share"].cast<std::string>();
        }
        if (options.contains("profile_update")) {
          opt.profile_update = options["profile_update"].cast<std::string>();
        }
        if (options.contains("dose_ladder")) {
          opt.dose_ladder = options["dose_ladder"].cast<std::vector<int>>();
        }
        set_double("dose_reference_min_molecules", opt.dose_reference_min_molecules);
        set_double("dose_min_z", opt.dose_min_z);
        if (options.contains("permute_covariates_seed")) {
          opt.permute_covariates_seed = options["permute_covariates_seed"].cast<unsigned int>();
        }
        set_double("alpha_prior_strength", opt.alpha_prior_strength);
        set_double("alpha_cap", opt.alpha_cap);
        set_double("alpha_strength_start", opt.alpha_strength_start);
        set_double("alpha_strength_min", opt.alpha_strength_min);
        set_double("alpha_strength_max", opt.alpha_strength_max);
        set_double("lambda_max", opt.lambda_max);
        set_double("ambient_prior_strength", opt.ambient_prior_strength);
        set_double("ambient_cap", opt.ambient_cap);
        set_double("floor_total", opt.floor_total);
        set_double("induced_z", opt.induced_z);
        set_double("induced_min_excess", opt.induced_min_excess);
        set_double("profile_cv", opt.profile_cv);
        set_double("close_types_tv", opt.close_types_tv);
        set_double("rho_shape", opt.rho_shape);
        set_double("rho_cap", opt.rho_cap);
        set_double("near_um", opt.near_um);
        set_double("near_min_molecules", opt.near_min_molecules);
        set_double("dose_weight", opt.dose_weight);
        set_double("far_um", opt.far_um);
        set_double("far_min_molecules", opt.far_min_molecules);
        set_int("em_iterations", opt.em_iterations);
        set_int("outer_rounds", opt.outer_rounds);
        set_int("neighbor_k", opt.neighbor_k);
        set_bool("use_ambient", opt.use_ambient);
        set_bool("use_induced", opt.use_induced);
        set_bool("update_programs", opt.update_programs);
        set_int("num_threads", opt.num_threads);
        if (options.contains("type_names")) {
          opt.type_names = options["type_names"].cast<std::vector<std::string>>();
        }
        if (options.contains("source_codes")) {
          opt.source_codes = options["source_codes"].cast<std::vector<int>>();
          opt.n_source_types = options["n_source_types"].cast<int>();
          if (options.contains("source_names")) {
            opt.source_names = options["source_names"].cast<std::vector<std::string>>();
          }
        }
        if (options.contains("owner_codes")) {
          opt.owner_codes = options["owner_codes"].cast<std::vector<int>>();
          opt.n_owner_types = options["n_owner_types"].cast<int>();
        }
        if (options.contains("gene_owner")) {
          opt.gene_owner = options["gene_owner"].cast<std::vector<int>>();
        }
        if (options.contains("gene_owner2")) {
          opt.gene_owner2 = options["gene_owner2"].cast<std::vector<int>>();
        }
        set_double("owner_margin", opt.owner_margin);
        set_double("progress_interval_sec", opt.progress_interval_sec);
        bool verbose = false;
        set_bool("verbose", verbose);
        // Progress lines go to stdout and are flushed one by one, so a
        // redirected log shows them while the fit runs.
        if (verbose) opt.progress = make_progress_logger(true);
        // The counts are read where they are held: the counts in the core
        // (counts, a CellGeneCounts), or else the three arrays of a sparse
        // matrix, in place when the row pointer is 64-bit, the gene indices
        // 32-bit and the values doubles (other types are converted once).
        // The coordinates and labels are copied, one value per cell.
        std::shared_ptr<celladmix::CellGeneCounts> held;
        if (!counts_held.is_none()) held = counts_held.cast<std::shared_ptr<celladmix::CellGeneCounts>>();
        if (!held && (counts_indptr_in.size() != static_cast<py::ssize_t>(cell_ids.size()) + 1 ||
                      counts_indices_in.size() != counts_values_in.size() ||
                      counts_indptr_in.data()[counts_indptr_in.size() - 1] != static_cast<std::int64_t>(counts_values_in.size()))) {
          throw std::runtime_error("fit_generative: the arrays of the count matrix do not match its cells");
        }
        const auto x = array_to_vector<double>(x_in);
        const auto y = array_to_vector<double>(y_in);
        const auto type_codes = array_to_vector<int>(type_codes_in);
        celladmix::GenerativeResult res;
        std::vector<std::int64_t> row_pointer;
        {
          py::gil_scoped_release release;
          if (held) {
            res = celladmix::fit_generative(
                *held, x, y, type_codes, n_types, molecules_parquet, cells_parquet,
                pairs, factor_to_type, programs_flat, program_type, opt);
            row_pointer = celladmix::cell_row_pointer(*held);
          } else {
            const celladmix::GenerativeCountArrays arrays{
                static_cast<std::int64_t>(cell_ids.size()), counts_indptr_in.data(), counts_indices_in.data(),
                counts_values_in.data()};
            res = celladmix::fit_generative(
                arrays, n_genes, cell_ids,
                x, y, type_codes, n_types, molecules_parquet, cells_parquet,
                pairs, factor_to_type, programs_flat, program_type, opt);
            row_pointer.assign(counts_indptr_in.data(), counts_indptr_in.data() + counts_indptr_in.size());
          }
        }
        py::dict out;
        const auto arrays = [](const auto& rows) {
          py::list out_rows;
          for (const auto& r : rows) out_rows.append(vector_to_array(r));
          return out_rows;
        };
        // The two removals stay in the core: the result carries a handle to
        // them, and Python receives sums and, when it asks, the vectors.
        out["removal"] = std::make_shared<celladmix::GenerativeRemoval>(
            celladmix::take_removal(res, std::move(row_pointer)));
        out["n_programs_used"] = res.n_programs_used;
        out["pair_cells"] = arrays(res.pair_cells);
        out["pair_dose"] = arrays(res.pair_dose);
        out["pair_alpha"] = arrays(res.pair_alpha);
        out["pair_rho"] = arrays(res.pair_rho);
        out["pair_induced"] = arrays(res.pair_induced);
        out["ambient_scale"] = vector_to_array(res.ambient_scale);
        out["type_programs"] = arrays(res.type_programs);
        // The program weights of the cells of each type as one array, cells
        // (in their order among the cells) by programs; None for a type
        // without fitted programs.
        {
          std::vector<std::vector<int>> cells_of_type(static_cast<std::size_t>(std::max(n_types, 0)));
          for (std::size_t c = 0; c < type_codes.size(); ++c) {
            if (type_codes[c] >= 0 && type_codes[c] < n_types) cells_of_type[static_cast<std::size_t>(type_codes[c])].push_back(static_cast<int>(c));
          }
          py::list type_weights;
          for (int t = 0; t < n_types; ++t) {
            const auto& cells = cells_of_type[static_cast<std::size_t>(t)];
            if (res.type_programs[static_cast<std::size_t>(t)].empty() || cells.empty()) {
              type_weights.append(py::none());
              continue;
            }
            const std::size_t k = res.cell_weights[static_cast<std::size_t>(cells.front())].size();
            py::array_t<double> w({static_cast<py::ssize_t>(cells.size()), static_cast<py::ssize_t>(k)});
            double* data = w.mutable_data();
            for (std::size_t i = 0; i < cells.size(); ++i) {
              const auto& row = res.cell_weights[static_cast<std::size_t>(cells[i])];
              if (row.size() != k) throw std::runtime_error("fit_generative: the cells of a type differ in their number of programs");
              std::copy(row.begin(), row.end(), data + i * k);
            }
            type_weights.append(w);
          }
          out["type_weights"] = type_weights;
        }
        out["pair_profile"] = arrays(res.pair_profile);
        out["pair_induced_profile"] = arrays(res.pair_induced_profile);
        out["type_ambient_profile"] = arrays(res.type_ambient_profile);
        out["factor_alignment"] = res.factor_alignment;
        out["whole_cell_profiles"] = res.whole_cell_profiles;
        py::list induced;
        for (const auto& row : res.induced) {
          py::dict r;
          r["pair"] = row.pair;
          r["gene"] = row.gene;
          r["excess"] = row.excess;
          r["expected"] = row.expected;
          r["z"] = row.z;
          induced.append(r);
        }
        out["induced"] = induced;
        py::list summaries;
        for (const auto& row : res.pairs) {
          py::dict r;
          r["pair"] = row.pair;
          r["prior_molecules"] = row.prior_molecules;
          r["posterior_molecules"] = row.posterior_molecules;
          r["induced_molecules"] = row.induced_molecules;
          r["mean_dose_exposed"] = row.mean_dose_exposed;
          r["prior_unexposed_molecules"] = row.prior_unexposed_molecules;
          r["cross_attributed_molecules"] = row.cross_attributed_molecules;
          r["prior_strength"] = row.prior_strength;
          r["nuclear_share"] = row.nuclear_share;
          summaries.append(r);
        }
        out["pairs"] = summaries;
        py::list close;
        for (const auto& ct : res.close_types) {
          py::dict r;
          r["type_a"] = ct.type_a;
          r["type_b"] = ct.type_b;
          r["tv_distance"] = ct.tv_distance;
          close.append(r);
        }
        out["close_types"] = close;
        out["gene_owner"] = res.gene_owner;
        out["gene_owner2"] = res.gene_owner2;
        return out;
      },
      py::arg("counts_indptr"),
      py::arg("counts_indices"),
      py::arg("counts_values"),
      py::arg("n_genes"),
      py::arg("cell_ids"),
      py::arg("x"),
      py::arg("y"),
      py::arg("type_codes"),
      py::arg("n_types"),
      py::arg("molecules_parquet"),
      py::arg("cells_parquet"),
      py::arg("pair_specs"),
      py::arg("factor_to_type"),
      py::arg("programs_flat"),
      py::arg("program_type"),
      py::arg("options"),
      py::arg("counts") = py::none());

  py::class_<celladmix::GenerativeRemoval, std::shared_ptr<celladmix::GenerativeRemoval>>(
      m, "GenerativeRemoval",
      "The two removals of a generative fit held in the core (8 bytes per count entry each), aligned with the "
      "entries of the counts taken cell after cell.")
      .def_property_readonly("n_entries", [](const celladmix::GenerativeRemoval& r) { return r.n_entries(); })
      .def_property_readonly("n_cells", [](const celladmix::GenerativeRemoval& r) { return r.n_cells(); })
      .def(
          "values",
          [](const std::shared_ptr<celladmix::GenerativeRemoval>& r, bool retain_induced, bool writable) {
            // the vector itself, not a copy; the array keeps the handle alive
            const std::vector<double>& v = r->values(retain_induced);
            py::array_t<double> out({static_cast<py::ssize_t>(v.size())}, {static_cast<py::ssize_t>(sizeof(double))},
                                    v.data(), py::cast(r));
            if (!writable) py::detail::array_proxy(out.ptr())->flags &= ~py::detail::npy_api::NPY_ARRAY_WRITEABLE_;
            return out;
          },
          py::arg("retain_induced") = true, py::arg("writable") = false,
          "The removal of every count entry as an array that reads the core's memory (no copy).")
      .def(
          "cell_sums",
          [](const celladmix::GenerativeRemoval& r, bool retain_induced, bool extended_precision, int num_threads) {
            std::vector<double> sums;
            {
              py::gil_scoped_release release;
              sums = celladmix::removal_cell_sums(r, retain_induced, extended_precision, num_threads);
            }
            return vector_to_array(sums);
          },
          py::arg("retain_induced") = true, py::arg("extended_precision") = false, py::arg("num_threads") = 1,
          "Per cell, the sum of the removal over the cell's entries, added in the order of the entries.")
      .def_static(
          "from_arrays",
          [](const py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>& row_pointer,
             const py::array_t<double, py::array::c_style | py::array::forcecast>& removed,
             const py::array_t<double, py::array::c_style | py::array::forcecast>& removed_without_retention) {
            auto out = std::make_shared<celladmix::GenerativeRemoval>();
            out->row_pointer = array_to_vector<std::int64_t>(row_pointer);
            out->removed = std::make_shared<std::vector<double>>(array_to_vector<double>(removed));
            out->removed_without_retention =
                std::make_shared<std::vector<double>>(array_to_vector<double>(removed_without_retention));
            if (out->row_pointer.empty() || out->row_pointer.front() != 0 ||
                static_cast<std::int64_t>(out->removed->size()) != out->n_entries() ||
                static_cast<std::int64_t>(out->removed_without_retention->size()) != out->n_entries()) {
              throw std::runtime_error("GenerativeRemoval: the removals do not match the row pointer of the counts");
            }
            return out;
          },
          py::arg("row_pointer"), py::arg("removed"), py::arg("removed_without_retention"),
          "A removal held in the core from its row pointer and its two vectors (a model read back from a file).")
      .def("row_pointer", [](const celladmix::GenerativeRemoval& r) { return vector_to_array(r.row_pointer); },
           "Each cell's first position among the entries, and the number of entries.")
      .def(
          "copy",
          [](const celladmix::GenerativeRemoval& r) {
            // a removal of its own for the retained side (to be changed in place); the other vector is shared
            auto out = std::make_shared<celladmix::GenerativeRemoval>(r);
            out->removed = std::make_shared<std::vector<double>>(*r.removed);
            return out;
          },
          "A handle whose removal with retention is a copy that can be changed; the removal without retention is shared.");

  m.def(
      "write_corrected_counts",
      [](const std::shared_ptr<celladmix::GenerativeRemoval>& removal,
         bool retain_induced,
         const std::string& path,
         std::int64_t rows_per_group,
         const py::object& counts_held,
         const SparsePointerArray& counts_indptr_in,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& counts_indices_in,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& counts_values_in,
         const std::vector<std::string>& genes,
         const std::vector<std::string>& cell_ids) {
        std::shared_ptr<celladmix::CellGeneCounts> held;
        if (!counts_held.is_none()) held = counts_held.cast<std::shared_ptr<celladmix::CellGeneCounts>>();
        if (!held && (counts_indptr_in.size() != static_cast<py::ssize_t>(cell_ids.size()) + 1 ||
                      counts_indices_in.size() != counts_values_in.size())) {
          throw std::runtime_error("write_corrected_counts: the arrays of the count matrix do not match its cells");
        }
        std::int64_t written = 0;
        {
          py::gil_scoped_release release;
          if (held) {
            written = celladmix::write_corrected_counts(*held, *removal, retain_induced, path, rows_per_group);
          } else {
            const celladmix::GenerativeCountArrays arrays{
                static_cast<std::int64_t>(cell_ids.size()), counts_indptr_in.data(), counts_indices_in.data(),
                counts_values_in.data()};
            written = celladmix::write_corrected_counts(arrays, genes, cell_ids, *removal, retain_induced, path, rows_per_group);
          }
        }
        return written;
      },
      py::arg("removal"),
      py::arg("retain_induced"),
      py::arg("path"),
      py::arg("rows_per_group") = std::int64_t(1) << 20,
      py::arg("counts") = py::none(),
      py::arg("counts_indptr") = py::array_t<std::int64_t>(0),
      py::arg("counts_indices") = py::array_t<int>(0),
      py::arg("counts_values") = py::array_t<double>(0),
      py::arg("genes") = std::vector<std::string>(),
      py::arg("cell_ids") = std::vector<std::string>(),
      "Write the corrected counts (count less removal, never below zero) to a Parquet file by row groups, from the "
      "counts held in the core or from the arrays of a sparse matrix; returns the number of rows.");

  m.def(
      "read_corrected_counts",
      [](const std::string& path) {
        celladmix::CorrectedCounts file;
        {
          py::gil_scoped_release release;
          file = celladmix::read_corrected_counts(path);
        }
        py::dict out;
        out["genes"] = file.genes;
        out["cells"] = file.cell_ids;
        out["indptr"] = vector_to_array(file.indptr);
        out["indices"] = vector_to_array(file.indices);
        out["corrected"] = vector_to_array(file.corrected);
        out["counts"] = vector_to_array(file.counts);
        return out;
      },
      py::arg("path"),
      "Read a file written by write_corrected_counts: genes, cells and the arrays of the matrix by cell.");

  m.def(
      "score_membrane",
      [](const std::string& run_path,
         const std::string& image_path,
         double pixel_size,
         double x_offset,
         double y_offset,
         double epsilon,
         int cell_candidate_k,
         int candidate_pairs_per_type_pair,
         double cell_candidate_halo,
         int min_factor_molecules,
         int min_pairs,
         int max_cells_per_type_pair,
         double control_distance_fraction,
         int line_samples,
         int num_threads,
         unsigned int seed,
         const std::vector<std::string>& annotation_cell_ids,
         const std::vector<std::string>& annotation_labels,
         bool verbose,
         int ensemble_member) {
        celladmix::MembraneImageOptions image_options;
        image_options.image_path = image_path;
        image_options.pixel_size = pixel_size;
        image_options.x_offset = x_offset;
        image_options.y_offset = y_offset;
        image_options.epsilon = epsilon;

        celladmix::MembraneTestOptions options;
        options.cell_candidate_k = cell_candidate_k;
        options.candidate_pairs_per_type_pair = candidate_pairs_per_type_pair;
        options.cell_candidate_halo = cell_candidate_halo;
        options.min_factor_molecules = min_factor_molecules;
        options.min_pairs = min_pairs;
        options.max_cells_per_type_pair = max_cells_per_type_pair;
        options.control_distance_fraction = control_distance_fraction;
        options.line_samples = line_samples;
        options.num_threads = num_threads;
        options.seed = seed;
        options.progress = make_progress_logger(verbose);

        celladmix::RunLoadOptions load_options;
        load_options.ensemble_member = ensemble_member;
        const auto cells = run_cells_with_annotation(run_path, annotation_cell_ids, annotation_labels);
        celladmix::TranscriptTable cell_names;
        cell_names.cells = cells.cell_ids;

        celladmix::MembraneTestResult result;
        {
          // Scoring reads the molecules of the sampled cells and image
          // tiles, and loops over many candidate pairs.
          py::gil_scoped_release release;
          result = celladmix::score_membrane_run(
              run_path, cells, load_options, image_options, options);
        }
        py::dict out;
        out["cell_types"] = result.cell_types;
        out["scores"] = membrane_pair_scores_to_list(cell_names, result);
        out["summary"] = membrane_summary_to_list(result);
        out["image_path"] = image_path;
        out["pixel_size"] = pixel_size;
        return out;
      },
      py::arg("run_path"),
      py::arg("image_path"),
      py::arg("pixel_size"),
      py::arg("x_offset") = 0.0,
      py::arg("y_offset") = 0.0,
      py::arg("epsilon") = 1.0,
      py::arg("cell_candidate_k") = 50,
      py::arg("candidate_pairs_per_type_pair") = 400,
      py::arg("cell_candidate_halo") = -1.0,
      py::arg("min_factor_molecules") = 5,
      py::arg("min_pairs") = 5,
      py::arg("max_cells_per_type_pair") = 400,
      py::arg("control_distance_fraction") = 0.025,
      py::arg("line_samples") = 16,
      py::arg("num_threads") = 1,
      py::arg("seed") = 1U,
      py::arg("annotation_cell_ids") = std::vector<std::string>{},
      py::arg("annotation_labels") = std::vector<std::string>{},
      py::arg("verbose") = false,
      py::arg("ensemble_member") = -1);

  m.def(
      "score_bridge",
      [](const std::string& run_path,
         const std::string& candidate_mode,
         int candidate_k,
         int cell_candidate_k,
         int candidate_pairs_per_type_pair,
         int crossing_k,
         int min_type_pair_contacts,
         int min_factor_molecules,
         int min_pairs,
         int max_cells_per_type_pair,
         int null_iterations,
         int null_max_iterations,
         double cell_candidate_halo,
         double null_step,
         double null_pool_fraction,
         int num_threads,
         unsigned int seed,
         bool compute_null,
         bool fast_null_crossing,
         const std::vector<std::string>& annotation_cell_ids,
         const std::vector<std::string>& annotation_labels,
         bool verbose,
         int ensemble_member) {
        celladmix::BridgeTestOptions options;
        options.candidate_mode = candidate_mode;
        options.candidate_k = candidate_k;
        options.cell_candidate_k = cell_candidate_k;
        options.candidate_pairs_per_type_pair = candidate_pairs_per_type_pair;
        options.crossing_k = crossing_k;
        options.min_type_pair_contacts = min_type_pair_contacts;
        options.min_factor_molecules = min_factor_molecules;
        options.min_pairs = min_pairs;
        options.max_cells_per_type_pair = max_cells_per_type_pair;
        options.null_iterations = null_iterations;
        options.null_max_iterations = null_max_iterations;
        options.cell_candidate_halo = cell_candidate_halo;
        options.null_step = null_step;
        options.null_pool_fraction = null_pool_fraction;
        options.num_threads = num_threads;
        options.seed = seed;
        options.compute_null = compute_null;
        options.fast_null_crossing = fast_null_crossing;
        options.progress = make_progress_logger(verbose);

        celladmix::RunLoadOptions load_options;
        load_options.ensemble_member = ensemble_member;
        const auto cells = run_cells_with_annotation(run_path, annotation_cell_ids, annotation_labels);
        celladmix::TranscriptTable cell_names;
        cell_names.cells = cells.cell_ids;

        celladmix::BridgeTestResult result;
        {
          // Bridge scoring is CPU-heavy and does not need Python objects.
          py::gil_scoped_release release;
          result = celladmix::score_bridge_run(run_path, cells, load_options, options);
        }
        py::dict out;
        out["cell_types"] = result.cell_types;
        out["scores"] = bridge_pair_scores_to_list(cell_names, result);
        out["summary"] = bridge_summary_to_list(result);
        return out;
      },
      py::arg("run_path"),
      py::arg("candidate_mode") = "cell_center",
      py::arg("candidate_k") = 10,
      py::arg("cell_candidate_k") = 50,
      py::arg("candidate_pairs_per_type_pair") = 1000,
      py::arg("crossing_k") = 20,
      py::arg("min_type_pair_contacts") = 5,
      py::arg("min_factor_molecules") = 5,
      py::arg("min_pairs") = 5,
      py::arg("max_cells_per_type_pair") = 400,
      py::arg("null_iterations") = 3,
      py::arg("null_max_iterations") = 50,
      py::arg("cell_candidate_halo") = -1.0,
      py::arg("null_step") = 0.02,
      py::arg("null_pool_fraction") = 0.1,
      py::arg("num_threads") = 1,
      py::arg("seed") = 1U,
      py::arg("compute_null") = true,
      py::arg("fast_null_crossing") = true,
      py::arg("annotation_cell_ids") = std::vector<std::string>{},
      py::arg("annotation_labels") = std::vector<std::string>{},
      py::arg("verbose") = false,
      py::arg("ensemble_member") = -1);

  // The start of removal_file_reason when an error stopped the making of a
  // corrected run's removal file.
  m.attr("removal_file_error_prefix") = std::string(celladmix::kRemovalFileErrorPrefix);

  m.def(
      "correct_run",
      [](const std::string& run_path,
         const std::string& out_dir,
         const std::vector<int>& factors,
         const std::vector<std::string>& target_cell_types,
         const std::vector<std::string>& annotation_cell_ids,
         const std::vector<std::string>& annotation_labels,
         const std::vector<int>& rule_members,
         int min_votes,
         const std::vector<std::string>& limit_cell_ids,
         const std::vector<std::string>& limit_genes,
         const std::vector<double>& limit_amounts,
         double limit_scale,
         unsigned int limit_seed,
         bool removal_file,
         int num_threads) {
        // Ensemble voting: each rule belongs to one member labeling (-1 =
        // the run's own labels); a molecule is removed when at least
        // min_votes member labelings remove it. Correction rules are
        // Python-facing one-based factors; the core uses zero-based labels.
        celladmix::RunCorrectionOptions options;
        options.factors.reserve(factors.size());
        for (const int factor : factors) options.factors.push_back(factor - 1);
        options.target_cell_types = target_cell_types;
        options.rule_members = rule_members;
        options.min_votes = min_votes;
        options.annotation_cell_ids = annotation_cell_ids;
        options.annotation_labels = annotation_labels;
        options.annotation_sets_molecule_types = true;
        // Optional limit per cell and gene (a count-level removal amount):
        // molecules removed beyond it are restored, fewest votes first.
        options.limit = !limit_amounts.empty();
        options.limit_cell_ids = limit_cell_ids;
        options.limit_genes = limit_genes;
        options.limit_amounts = limit_amounts;
        options.limit_scale = limit_scale;
        options.limit_seed = limit_seed;
        // The removal file of the corrected run, written into out_dir.
        options.removal_file = removal_file;
        // Threads that read the molecules; the corrected run is the same on
        // any number of them.
        options.num_threads = std::max(1, num_threads);

        celladmix::RunCorrectionResult result;
        {
          // Reading the parent molecules and writing the corrected run can
          // be slow on large runs.
          py::gil_scoped_release release;
          result = celladmix::correct_run(run_path, out_dir, options);
        }
        auto out = manifest_to_dict(result.manifest);
        out["n_removed"] = result.n_removed;
        out["n_members"] = result.n_members;
        out["min_votes"] = result.min_votes;
        out["vote_histogram"] = result.vote_histogram;
        out["correction_summary_parquet"] =
            celladmix::correction_summary_parquet_path(result.manifest.paths.root_dir);
        if (result.limited) {
          py::dict limit_info;
          limit_info["amount_molecules"] = result.limit_amount_molecules;
          limit_info["cap_molecules"] = result.limit_cap_molecules;
          limit_info["restored"] = result.limit_restored;
          limit_info["seed"] = limit_seed;
          limit_info["scale"] = limit_scale;
          out["cap"] = limit_info;
        }
        return out;
      },
      py::arg("run_path"),
      py::arg("out_dir"),
      py::arg("factors"),
      py::arg("target_cell_types"),
      py::arg("annotation_cell_ids") = std::vector<std::string>{},
      py::arg("annotation_labels") = std::vector<std::string>{},
      py::arg("rule_members") = std::vector<int>{},
      py::arg("min_votes") = 1,
      py::arg("limit_cell_ids") = std::vector<std::string>{},
      py::arg("limit_genes") = std::vector<std::string>{},
      py::arg("limit_amounts") = std::vector<double>{},
      py::arg("limit_scale") = 1.0,
      py::arg("limit_seed") = 0u,
      py::arg("removal_file") = true,
      py::arg("num_threads") = 1);

  m.def(
      "realize_run",
      [](const std::string& run_path,
         const std::string& out_dir,
         const std::shared_ptr<celladmix::CellGeneCounts>& counts,
         const std::shared_ptr<celladmix::GenerativeRemoval>& removal,
         bool retain_induced,
         std::uint64_t seed,
         bool removal_file,
         int num_threads) {
        // The removal of a model, held in the core with the model's counts,
        // drawn from the molecules of the run by row groups.
        celladmix::RunCorrectionResult result;
        {
          py::gil_scoped_release release;
          result = celladmix::realize_run(
              run_path, out_dir, *counts, removal->values(retain_induced), seed, removal_file, num_threads);
        }
        auto out = manifest_to_dict(result.manifest);
        out["n_removed"] = result.n_removed;
        py::dict info;
        info["amount_molecules"] = result.draw_amount_molecules;
        info["removed"] = result.n_removed;
        info["seed"] = seed;
        info["draw"] = result.manifest.realization_draw;
        out["realization"] = info;
        out["correction_summary_parquet"] =
            celladmix::correction_summary_parquet_path(result.manifest.paths.root_dir);
        return out;
      },
      py::arg("run_path"),
      py::arg("out_dir"),
      py::arg("counts"),
      py::arg("removal"),
      py::arg("retain_induced") = true,
      py::arg("seed") = std::uint64_t(0),
      py::arg("removal_file") = true,
      py::arg("num_threads") = 1);

  m.def(
      "ensemble_prepare",
      [](const std::string& run_path, int num_threads, int max_members) {
        int count = 0;
        {
          // Member label assignment projects and smooths every molecule.
          py::gil_scoped_release release;
          count = celladmix::ensure_ensemble_labels(run_path, num_threads, max_members);
        }
        return count;
      },
      py::arg("run_path"),
      py::arg("num_threads") = 1,
      py::arg("max_members") = 0);

  m.def(
      "ensemble_member_fractions",
      [](const std::string& run_path, int member, int num_threads) {
        celladmix::DenseMatrix fractions;
        {
          py::gil_scoped_release release;
          fractions = celladmix::ensemble_member_cell_fractions(run_path, member, num_threads);
        }
        const auto cells = celladmix::load_run_cells(run_path);
        py::dict out;
        out["fractions"] = dense_matrix_to_dict(fractions);
        out["cell_id"] = cells.cell_ids;
        return out;
      },
      py::arg("run_path"),
      py::arg("member"),
      py::arg("num_threads") = 1);

  m.def(
      "factor_position_stats",
      [](const std::string& run_path,
         int ensemble_member,
         const std::vector<std::string>& annotation_cell_ids,
         const std::vector<std::string>& annotation_labels,
         bool use_cache,
         int num_threads) {
        // Positions of factor molecules per (cell type, factor) under one
        // labeling; factors are reported one-based, as in the rule tables.
        celladmix::FactorPositionOptions options;
        options.ensemble_member = ensemble_member;
        options.annotation_cell_ids = annotation_cell_ids;
        options.annotation_labels = annotation_labels;
        options.use_cache = use_cache;
        options.num_threads = num_threads;
        celladmix::FactorPositionStats stats;
        {
          py::gil_scoped_release release;
          stats = celladmix::factor_position_stats(run_path, options);
        }
        std::vector<int> factor;
        factor.reserve(stats.factor.size());
        for (const int f : stats.factor) factor.push_back(f + 1);
        py::dict out;
        out["cell_type"] = stats.cell_type;
        out["factor"] = factor;
        out["n_molecules"] = stats.n_molecules;
        out["nuclear_fraction"] = stats.nuclear_fraction;
        out["type_n_molecules"] = stats.type_n_molecules;
        out["type_nuclear_fraction"] = stats.type_nuclear_fraction;
        out["relative_distance"] = stats.relative_distance;
        out["has_overlaps_nucleus"] = stats.has_overlaps_nucleus;
        out["from_cache"] = stats.from_cache;
        return out;
      },
      py::arg("run_path"),
      py::arg("ensemble_member") = -1,
      py::arg("annotation_cell_ids") = std::vector<std::string>{},
      py::arg("annotation_labels") = std::vector<std::string>{},
      py::arg("use_cache") = true,
      py::arg("num_threads") = 1);

  m.def(
      "collect_counts",
      [](const std::string& run_path, int num_threads) {
        celladmix::CellCountMatrix counts;
        {
          // Count collection can scan corrected run output.
          py::gil_scoped_release release;
          counts = celladmix::collect_run_counts(run_path, {}, num_threads);
        }
        return counts_to_dict(counts);
      },
      py::arg("run_path"),
      py::arg("num_threads") = 1);

  // The cell-by-gene counts of a run or an input store held in the core
  // (8 bytes per nonzero entry), for the sums the audit takes: per cell
  // over a set of genes, per gene over a set of cells. Indices are
  // zero-based positions among the cells and genes of the object.
  py::class_<celladmix::CellGeneCounts, std::shared_ptr<celladmix::CellGeneCounts>>(m, "CellGeneCounts")
      .def_property_readonly("n_cells", [](const celladmix::CellGeneCounts& c) { return c.n_cells(); })
      .def_property_readonly("n_genes", [](const celladmix::CellGeneCounts& c) { return c.n_genes(); })
      .def_property_readonly("n_entries", [](const celladmix::CellGeneCounts& c) { return c.n_entries(); })
      .def("genes", [](const celladmix::CellGeneCounts& c) { return c.genes; })
      .def("cells", [](const celladmix::CellGeneCounts& c) { return c.cell_ids; })
      .def("cell_x", [](const celladmix::CellGeneCounts& c) { return vector_to_array(c.cell_x); })
      .def("cell_y", [](const celladmix::CellGeneCounts& c) { return vector_to_array(c.cell_y); })
      .def(
          "totals",
          [](const celladmix::CellGeneCounts& c, int num_threads) {
            std::vector<double> out;
            {
              py::gil_scoped_release release;
              out = celladmix::cell_totals(c, num_threads);
            }
            return vector_to_array(out);
          },
          py::arg("num_threads") = 1)
      .def(
          "gene_sums",
          [](const celladmix::CellGeneCounts& c, const py::array& cells, int num_threads) {
            const auto cell_list = positions_from_array(cells, c.n_cells(), "cells");
            std::vector<double> out;
            {
              py::gil_scoped_release release;
              out = celladmix::gene_sums_over_cells(c, cell_list, num_threads);
            }
            return vector_to_array(out);
          },
          py::arg("cells"),
          py::arg("num_threads") = 1)
      .def(
          "set_sums",
          [](const celladmix::CellGeneCounts& c, const py::array& genes, const py::array& cells, int num_threads) {
            const auto gene_list = positions_from_array(genes, c.n_genes(), "genes");
            const auto cell_list = positions_from_array(cells, c.n_cells(), "cells");
            std::vector<double> out;
            {
              py::gil_scoped_release release;
              out = celladmix::gene_set_sums_by_cell(c, gene_list, cell_list, num_threads);
            }
            return vector_to_array(out);
          },
          py::arg("genes"),
          py::arg("cells"),
          py::arg("num_threads") = 1)
      .def(
          "entry_positions",
          [](const celladmix::CellGeneCounts& c, const py::array& genes, const py::array& cells, int num_threads) {
            const auto gene_idx = positions_from_array(genes, c.n_genes(), "genes");
            const auto cell_idx = positions_from_array(cells, c.n_cells(), "cells");
            std::vector<std::int64_t> positions;
            {
              py::gil_scoped_release release;
              positions = celladmix::gene_entry_positions(c, gene_idx, cell_idx, num_threads);
            }
            py::array_t<std::int64_t> out({static_cast<py::ssize_t>(gene_idx.size()), static_cast<py::ssize_t>(cell_idx.size())});
            std::copy(positions.begin(), positions.end(), out.mutable_data());
            return out;
          },
          py::arg("genes"), py::arg("cells"), py::arg("num_threads") = 1,
          "For each listed gene (rows) and cell (columns), the position of the cell's entry of that gene among the "
          "entries taken cell after cell (the position of its value in the matrix by cell), or -1.")
      .def(
          "to_arrays",
          [](const celladmix::CellGeneCounts& c, bool values) {
            // The matrix by cell as numpy arrays, written in place: values as
            // double (left out with values=False), gene indices as 32-bit and
            // the row pointer as 64-bit integers; cells in the order of the
            // cell table.
            const std::vector<std::int64_t> pointer = celladmix::cell_row_pointer(c);
            const py::ssize_t n = static_cast<py::ssize_t>(pointer.back());
            py::array_t<std::int32_t> gene(n);
            py::array_t<double> value(values ? n : 0);
            std::int32_t* g = gene.mutable_data();
            double* v = value.mutable_data();
            for (std::size_t cell = 0; cell < c.n_cells(); ++cell) {
              std::int64_t at = pointer[cell];
              for (std::int64_t p = c.begin[cell]; p < c.end[cell]; ++p, ++at) {
                g[at] = c.gene[static_cast<std::size_t>(p)];
                if (values) v[at] = static_cast<double>(c.count[static_cast<std::size_t>(p)]);
              }
            }
            py::dict out;
            if (values) out["data"] = value;
            out["indices"] = gene;
            out["indptr"] = vector_to_array(pointer);
            return out;
          },
          py::arg("values") = true);

  m.def(
      "run_cell_gene_counts",
      [](const std::string& run_path, int num_threads) {
        std::shared_ptr<celladmix::CellGeneCounts> out;
        {
          py::gil_scoped_release release;
          out = std::make_shared<celladmix::CellGeneCounts>(
              celladmix::collect_run_cell_gene_counts(run_path, num_threads));
        }
        return out;
      },
      py::arg("run_path"),
      py::arg("num_threads") = 1);

  m.def(
      "store_cell_gene_counts",
      [](const std::string& store_dir) {
        std::shared_ptr<celladmix::CellGeneCounts> out;
        {
          py::gil_scoped_release release;
          out = std::make_shared<celladmix::CellGeneCounts>(celladmix::collect_store_cell_gene_counts(store_dir));
        }
        return out;
      },
      py::arg("store_dir"));

  m.def(
      "matrix_cell_gene_counts",
      [](const SparsePointerArray& indptr,
         const py::array_t<int, py::array::c_style | py::array::forcecast>& indices,
         const py::array_t<double, py::array::c_style | py::array::forcecast>& values,
         const std::vector<std::string>& genes,
         const std::vector<std::string>& cells) {
        // Counts held in the core made from a sparse matrix of genes by
        // cells compressed by cell (column pointer, gene indices, values)
        // of whole counts.
        celladmix::CellCountMatrix matrix;
        matrix.genes = genes;
        matrix.cells.cell_ids = cells;
        matrix.cells.centroid_x.assign(cells.size(), 0.0);
        matrix.cells.centroid_y.assign(cells.size(), 0.0);
        matrix.indptr = array_to_vector<std::int64_t>(indptr);
        matrix.indices = array_to_vector<int>(indices);
        matrix.values = array_to_vector<double>(values);
        if (matrix.indptr.size() != cells.size() + 1 || matrix.indices.size() != matrix.values.size() ||
            matrix.indptr.front() != 0 || matrix.indptr.back() != static_cast<std::int64_t>(matrix.values.size()) ||
            !std::is_sorted(matrix.indptr.begin(), matrix.indptr.end())) {
          throw std::runtime_error("the sparse matrix of counts is not consistent with its cells");
        }
        return std::make_shared<celladmix::CellGeneCounts>(celladmix::to_cell_gene_counts(matrix));
      },
      py::arg("indptr"),
      py::arg("indices"),
      py::arg("values"),
      py::arg("genes"),
      py::arg("cells"));

  m.def(
      "cluster_store_counts",
      [](const std::string& store_dir,
         int min_molecules,
         int min_genes,
         int cells_max,
         int n_variable_genes,
         int pca_dims,
         int graph_k,
         double cluster_resolution,
         bool compute_umap,
         int umap_neighbors,
         int umap_epochs,
         int num_threads,
         bool umap_parallel_optimization,
         double normalization_scale,
         unsigned int seed) {
        auto options = make_clustering_options(
            min_molecules,
            min_genes,
            cells_max,
            n_variable_genes,
            pca_dims,
            graph_k,
            cluster_resolution,
            compute_umap,
            umap_neighbors,
            umap_epochs,
            num_threads,
            umap_parallel_optimization,
            normalization_scale,
            seed);
        celladmix::CellClusteringResult result;
        {
          // Load counts while the GIL is released; conversion back to dict
          // happens after the native result is complete.
          py::gil_scoped_release release;
          const auto counts = celladmix::load_input_store_counts(store_dir);
          result = celladmix::cluster_cell_counts(counts, options);
        }
        return clustering_to_dict(result);
      },
      py::arg("store_dir"),
      py::arg("min_molecules") = 10,
      py::arg("min_genes") = 5,
      py::arg("cells_max") = -1,
      py::arg("n_variable_genes") = 1000,
      py::arg("pca_dims") = 30,
      py::arg("graph_k") = 15,
      py::arg("cluster_resolution") = 1.0,
      py::arg("compute_umap") = true,
      py::arg("umap_neighbors") = 15,
      py::arg("umap_epochs") = 200,
      py::arg("num_threads") = 1,
      py::arg("umap_parallel_optimization") = true,
      py::arg("normalization_scale") = 5000.0,
      py::arg("seed") = 1U);

  m.def(
      "cluster_run_counts",
      [](const std::string& run_path,
         int min_molecules,
         int min_genes,
         int cells_max,
         int n_variable_genes,
         int pca_dims,
         int graph_k,
         double cluster_resolution,
         bool compute_umap,
         int umap_neighbors,
         int umap_epochs,
         int num_threads,
         bool umap_parallel_optimization,
         double normalization_scale,
         unsigned int seed) {
        auto options = make_clustering_options(
            min_molecules,
            min_genes,
            cells_max,
            n_variable_genes,
            pca_dims,
            graph_k,
            cluster_resolution,
            compute_umap,
            umap_neighbors,
            umap_epochs,
            num_threads,
            umap_parallel_optimization,
            normalization_scale,
            seed);
        celladmix::CellClusteringResult result;
        {
          // The native clustering path owns all temporary numeric buffers.
          py::gil_scoped_release release;
          const auto counts = celladmix::collect_run_counts(run_path);
          result = celladmix::cluster_cell_counts(counts, options);
        }
        return clustering_to_dict(result);
      },
      py::arg("run_path"),
      py::arg("min_molecules") = 10,
      py::arg("min_genes") = 5,
      py::arg("cells_max") = -1,
      py::arg("n_variable_genes") = 1000,
      py::arg("pca_dims") = 30,
      py::arg("graph_k") = 15,
      py::arg("cluster_resolution") = 1.0,
      py::arg("compute_umap") = true,
      py::arg("umap_neighbors") = 15,
      py::arg("umap_epochs") = 200,
      py::arg("num_threads") = 1,
      py::arg("umap_parallel_optimization") = true,
      py::arg("normalization_scale") = 5000.0,
      py::arg("seed") = 1U);

  m.def(
      "cluster_counts_matrix",
      [](const std::vector<int>& indptr,
         const std::vector<int>& indices,
         const std::vector<double>& values,
         const std::vector<std::string>& genes,
         const std::vector<std::string>& cells,
         int min_molecules,
         int min_genes,
         int cells_max,
         int n_variable_genes,
         int pca_dims,
         int graph_k,
         double cluster_resolution,
         bool compute_umap,
         int umap_neighbors,
         int umap_epochs,
         int num_threads,
         bool umap_parallel_optimization,
         double normalization_scale,
         unsigned int seed) {
        auto options = make_clustering_options(
            min_molecules,
            min_genes,
            cells_max,
            n_variable_genes,
            pca_dims,
            graph_k,
            cluster_resolution,
            compute_umap,
            umap_neighbors,
            umap_epochs,
            num_threads,
            umap_parallel_optimization,
            normalization_scale,
            seed);
        celladmix::CellClusteringResult result;
        {
          py::gil_scoped_release release;
          celladmix::CellCountMatrix counts;
          counts.indptr.assign(indptr.begin(), indptr.end());
          counts.indices = indices;
          counts.values = values;
          counts.genes = genes;
          counts.cells.cell_ids = cells;
          counts.transcript_counts.resize(cells.size(), 0);
          counts.detected_genes.resize(cells.size(), 0);
          for (std::size_t c = 0; c + 1 < counts.indptr.size(); ++c) {
            double total = 0.0;
            for (std::int64_t p = counts.indptr[c]; p < counts.indptr[c + 1]; ++p) {
              total += counts.values[static_cast<std::size_t>(p)];
            }
            counts.transcript_counts[c] = static_cast<int>(total);
            counts.detected_genes[c] = static_cast<int>(counts.indptr[c + 1] - counts.indptr[c]);
          }
          counts.crop_ids.assign(cells.size(), "");
          counts.cells.centroid_x.assign(cells.size(), 0.0);
          counts.cells.centroid_y.assign(cells.size(), 0.0);
          counts.cells.centroid_z.assign(cells.size(), 0.0);
          result = celladmix::cluster_cell_counts(counts, options);
        }
        return clustering_to_dict(result);
      },
      py::arg("indptr"),
      py::arg("indices"),
      py::arg("values"),
      py::arg("genes"),
      py::arg("cells"),
      py::arg("min_molecules") = 10,
      py::arg("min_genes") = 5,
      py::arg("cells_max") = -1,
      py::arg("n_variable_genes") = 1000,
      py::arg("pca_dims") = 30,
      py::arg("graph_k") = 15,
      py::arg("cluster_resolution") = 1.0,
      py::arg("compute_umap") = true,
      py::arg("umap_neighbors") = 15,
      py::arg("umap_epochs") = 200,
      py::arg("num_threads") = 1,
      py::arg("umap_parallel_optimization") = true,
      py::arg("normalization_scale") = 5000.0,
      py::arg("seed") = 1U);

  m.def(
      "training_strata_for_cells",
      [](const std::string& store_dir,
         const std::vector<std::string>& annotation_cell_ids,
         const std::vector<std::string>& annotation_labels) {
        // (the cell table alone: the labels need no counts)
        return labels_for_cells(celladmix::load_input_store_cells(store_dir), annotation_cell_ids, annotation_labels);
      },
      py::arg("store_dir"),
      py::arg("annotation_cell_ids"),
      py::arg("annotation_labels"));
}
