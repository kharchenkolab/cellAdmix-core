// Bridge and membrane scoring of a persisted run (see run_scoring.hpp).

#include "celladmix/run_scoring.hpp"

#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "celladmix/run_stream.hpp"

namespace celladmix {

namespace {

void require_run_cells(const CellTable& cells, const RunCellSummary& summary) {
  if (cells.cell_ids.size() != summary.cell_molecules.size()) {
    throw std::runtime_error("the cell table passed to a score must be the cell table of the run");
  }
}

}  // namespace

bool run_score_reads_sampled_cells(const RunLoadOptions& load) {
  if (load.crop_id.has_value() || load.region.has_value() || load.sample_n > 0) return false;
  // Tests of the bindings compare the two paths: with this variable set
  // (to anything but 0) every score loads the table of all molecules.
  const char* whole = std::getenv("CELLADMIX_SCORE_WHOLE_TABLE");
  return whole == nullptr || *whole == '\0' || std::string(whole) == "0";
}

BridgeTestResult score_bridge_run(
    const std::string& run_path_or_dir,
    const CellTable& cells,
    const RunLoadOptions& load,
    const BridgeTestOptions& options) {
  if (!run_score_reads_sampled_cells(load) || options.candidate_mode != "cell_center") {
    // Molecule-level candidates and filtered scores need the table itself.
    const auto run_data = load_run_bridge_data(run_path_or_dir, load);
    return run_bridge_test(run_data.transcripts, cells, run_data.labels, options);
  }
  const int threads = std::max(1, options.num_threads);
  RunCellSummaryOptions summary_options;
  summary_options.num_threads = threads;
  summary_options.mean_radius = true;
  const RunCellSummary cell_summary = run_cell_summary(run_path_or_dir, summary_options);
  require_run_cells(cells, cell_summary);
  auto counted = run_cell_factor_counts(run_path_or_dir, load.ensemble_member, threads);

  BridgeCellSummary summary;
  summary.cell_molecules = cell_summary.cell_molecules;
  summary.centroid_x = cell_summary.mean_x;
  summary.centroid_y = cell_summary.mean_y;
  summary.centroid_z = cell_summary.mean_z;
  summary.radius = cell_summary.mean_radius;
  summary.n_factors = counted.n_factors;
  summary.factor_counts = std::move(counted.counts);
  const auto loader = make_run_cell_molecule_loader(
      run_path_or_dir, cell_summary, load.ensemble_member, threads);
  return run_bridge_test(cells, summary, loader, options);
}

MembraneTestResult score_membrane_run(
    const std::string& run_path_or_dir,
    const CellTable& cells,
    const RunLoadOptions& load,
    const MembraneImageOptions& image_options,
    const MembraneTestOptions& options) {
  if (!run_score_reads_sampled_cells(load)) {
    const auto run_data = load_run_bridge_data(run_path_or_dir, load);
    return run_membrane_test(run_data.transcripts, cells, run_data.labels, image_options, options);
  }
  const int threads = std::max(1, options.num_threads);
  RunCellSummaryOptions summary_options;
  summary_options.num_threads = threads;
  const RunCellSummary cell_summary = run_cell_summary(run_path_or_dir, summary_options);
  require_run_cells(cells, cell_summary);

  // The test takes the centroids of the cell table when it has one per
  // cell, and the mean molecule positions otherwise.
  const std::size_t n_cells = cells.cell_ids.size();
  const bool stored = cells.centroid_x.size() == n_cells && cells.centroid_y.size() == n_cells;
  MembraneCellSummary summary;
  summary.cell_molecules = cell_summary.cell_molecules;
  if (stored) {
    summary.centroid_x = cells.centroid_x;
    summary.centroid_y = cells.centroid_y;
    summary.centroid_z = cells.centroid_z.size() == n_cells
        ? cells.centroid_z
        : std::vector<double>(n_cells, 0.0);
    summary.radius = cell_summary.stored_radius;
  } else {
    summary_options.mean_radius = true;
    const RunCellSummary with_radius = run_cell_summary(run_path_or_dir, summary_options);
    summary.centroid_x = with_radius.mean_x;
    summary.centroid_y = with_radius.mean_y;
    summary.centroid_z = with_radius.mean_z;
    summary.radius = with_radius.mean_radius;
  }
  // The number of factors is the largest label of the labeling plus one, as
  // on a table of all molecules; a labeling with labels below zero only
  // gives none, which the test refuses there and here.
  summary.n_factors = run_labeling_max_label(run_path_or_dir, load.ensemble_member, threads) + 1;
  const auto loader = make_run_cell_molecule_loader(
      run_path_or_dir, cell_summary, load.ensemble_member, threads);
  return run_membrane_test(cells, summary, loader, image_options, options);
}

}  // namespace celladmix
