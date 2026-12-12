// factor_position_stats against a direct computation from the loaded run.

#include "celladmix/pipeline.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/simulation.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

using namespace celladmix;

namespace {

std::filesystem::path position_dir(const std::string& stem) {
  const auto dir = std::filesystem::temp_directory_path() /
      (stem + "_" + std::to_string(std::random_device{}()));
  std::filesystem::remove_all(dir);
  std::filesystem::create_directories(dir);
  return dir;
}

struct DirectStats {
  std::int64_t n = 0;
  std::int64_t nuclear = 0;
  std::int64_t type_n = 0;
  std::int64_t type_nuclear = 0;
  double relative_sum = 0.0;
  std::int64_t relative_n = 0;
};

// The statistics computed from the whole run in memory: types from the
// annotation (or the stored types), centroids from cells.parquet.
std::map<std::pair<std::string, int>, DirectStats> direct_stats(
    const std::string& run, int member,
    const std::unordered_map<std::string, std::string>* annotation) {
  RunLoadOptions load;
  load.ensemble_member = member;
  const auto data = load_run_data(run, load);
  const auto cells = load_run_cells(run);
  std::unordered_map<std::string, std::size_t> cell_row;
  for (std::size_t i = 0; i < cells.cell_ids.size(); ++i) cell_row.emplace(cells.cell_ids[i], i);
  const auto& t = data.transcripts;
  const std::size_t n = t.size();
  std::vector<std::size_t> row_of(n);
  std::vector<double> dist(n);
  std::unordered_map<std::size_t, std::pair<double, std::int64_t>> cell_sum;
  for (std::size_t i = 0; i < n; ++i) {
    const auto& id = t.cells[static_cast<std::size_t>(t.cell_index[i])];
    row_of[i] = cell_row.at(id);
    const double dx = t.x[i] - cells.centroid_x[row_of[i]];
    const double dy = t.y[i] - cells.centroid_y[row_of[i]];
    dist[i] = std::sqrt(dx * dx + dy * dy);
    auto& s = cell_sum[row_of[i]];
    s.first += dist[i];
    s.second += 1;
  }
  auto type_of = [&](std::size_t row) -> std::string {
    if (annotation == nullptr) return cells.cell_types[row];
    const auto found = annotation->find(cells.cell_ids[row]);
    return found == annotation->end() ? std::string() : found->second;
  };
  std::map<std::string, std::pair<std::int64_t, std::int64_t>> type_totals;
  std::map<std::pair<std::string, int>, DirectStats> out;
  for (std::size_t i = 0; i < n; ++i) {
    const std::string type = type_of(row_of[i]);
    if (type.empty()) continue;
    const bool nuclear = !t.overlaps_nucleus.empty() && t.overlaps_nucleus[i] > 0;
    type_totals[type].first += 1;
    type_totals[type].second += nuclear ? 1 : 0;
    const int label = data.labels[i];
    if (label < 0) continue;
    auto& s = out[{type, label}];
    s.n += 1;
    s.nuclear += nuclear ? 1 : 0;
    const auto& cs = cell_sum.at(row_of[i]);
    const double mean = cs.first / static_cast<double>(cs.second);
    if (mean > 0.0) {
      s.relative_sum += dist[i] / mean;
      s.relative_n += 1;
    }
  }
  for (auto& [key, s] : out) {
    s.type_n = type_totals[key.first].first;
    s.type_nuclear = type_totals[key.first].second;
  }
  return out;
}

bool same_stats(const FactorPositionStats& got,
                const std::map<std::pair<std::string, int>, DirectStats>& want,
                bool has_nucleus) {
  if (got.cell_type.size() != want.size()) return false;
  if (got.has_overlaps_nucleus != has_nucleus) return false;
  for (std::size_t r = 0; r < got.cell_type.size(); ++r) {
    const auto found = want.find({got.cell_type[r], got.factor[r]});
    if (found == want.end()) return false;
    const auto& s = found->second;
    if (got.n_molecules[r] != s.n || got.type_n_molecules[r] != s.type_n) return false;
    if (has_nucleus) {
      if (std::abs(got.nuclear_fraction[r] - static_cast<double>(s.nuclear) / s.n) > 1e-12) return false;
      if (std::abs(got.type_nuclear_fraction[r] - static_cast<double>(s.type_nuclear) / s.type_n) > 1e-12) {
        return false;
      }
    } else if (!std::isnan(got.nuclear_fraction[r]) || !std::isnan(got.type_nuclear_fraction[r])) {
      return false;
    }
    if (std::abs(got.relative_distance[r] - s.relative_sum / s.relative_n) > 1e-9) return false;
  }
  return true;
}

// An in-memory fit with three restarts written as a run; molecules within a
// third of the cell's radius of its centroid are flagged over the nucleus.
std::filesystem::path position_fixture(bool with_nucleus) {
  SimulationParams params;
  params.transcripts_per_cell = 40;
  params.admixture_per_target_cell = 8;
  params.seed = 9U;
  auto sim = simulate_nsclc_admixture(params);
  if (with_nucleus) {
    std::unordered_map<std::string, std::size_t> cell_row;
    for (std::size_t i = 0; i < sim.cells.cell_ids.size(); ++i) cell_row.emplace(sim.cells.cell_ids[i], i);
    auto& t = sim.transcripts;
    t.overlaps_nucleus.assign(t.size(), 0);
    for (std::size_t i = 0; i < t.size(); ++i) {
      const auto row = cell_row.at(t.cells[static_cast<std::size_t>(t.cell_index[i])]);
      const double dx = t.x[i] - sim.cells.centroid_x[row];
      const double dy = t.y[i] - sim.cells.centroid_y[row];
      t.overlaps_nucleus[i] = std::sqrt(dx * dx + dy * dy) < 5.0 ? 1 : 0;
    }
  }
  BasicPipelineOptions options;
  options.ncv_k = 6;
  options.rank = 3;
  options.graph_k = 4;
  options.nmf_iterations = 40;
  options.nmf_n_runs = 3;
  options.nmf_train_max_rows = 120;
  options.return_ncv = false;
  options.seed = 9U;
  const auto fit = run_basic_pipeline(sim.transcripts, options);
  const auto dir = position_dir(with_nucleus ? "celladmix_position_nucleus" : "celladmix_position_plain");
  RunSourceInfo source;
  source.type = "synthetic";
  RunStorageOptions storage;
  storage.tile_size = 5.0;
  storage.parquet_row_group_size = 37;
  write_basic_run(dir.string(), source, sim.transcripts, fit, fit.resolved_options, storage,
                  std::nullopt, nullptr, &sim.cells);
  ensure_ensemble_labels(dir.string(), 1);
  return dir;
}

}  // namespace

TEST_CASE("Factor position statistics match a direct computation for own and member labels") {
  const auto dir = position_fixture(true);
  const std::string run = dir.string();
  REQUIRE_GE(ensemble_member_count(run), 3);

  FactorPositionOptions own;
  const auto got_own = factor_position_stats(run, own);
  REQUIRE(!got_own.from_cache);
  REQUIRE(!got_own.cell_type.empty());
  REQUIRE(same_stats(got_own, direct_stats(run, -1, nullptr), true));
  // The fixture has molecules on both sides of the nucleus boundary.
  const double nuclear_max =
      *std::max_element(got_own.type_nuclear_fraction.begin(), got_own.type_nuclear_fraction.end());
  const double nuclear_min =
      *std::min_element(got_own.type_nuclear_fraction.begin(), got_own.type_nuclear_fraction.end());
  REQUIRE_GT(nuclear_max, 0.0);
  REQUIRE_LT(nuclear_min, 1.0);

  FactorPositionOptions member;
  member.ensemble_member = 2;
  const auto got_member = factor_position_stats(run, member);
  REQUIRE(same_stats(got_member, direct_stats(run, 2, nullptr), true));

  // A repeated call reads the cache; the values are the same.
  const auto again = factor_position_stats(run, member);
  REQUIRE(again.from_cache);
  REQUIRE(same_stats(again, direct_stats(run, 2, nullptr), true));
  REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, 2)));
  REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, -1)));

  // An annotation override: one type renamed, some cells left out. The
  // cache is recomputed for the new cell types.
  const auto cells = load_run_cells(run);
  std::unordered_map<std::string, std::string> annotation;
  FactorPositionOptions annotated;
  annotated.ensemble_member = 2;
  for (std::size_t i = 0; i < cells.cell_ids.size(); ++i) {
    if (i % 6 == 1) continue;
    const std::string type = i % 4 == 0 ? std::string("renamed") : cells.cell_types[i];
    annotation.emplace(cells.cell_ids[i], type);
    annotated.annotation_cell_ids.push_back(cells.cell_ids[i]);
    annotated.annotation_labels.push_back(type);
  }
  const auto got_annotated = factor_position_stats(run, annotated);
  REQUIRE(!got_annotated.from_cache);
  REQUIRE(same_stats(got_annotated, direct_stats(run, 2, &annotation), true));
  REQUIRE(factor_position_stats(run, annotated).from_cache);
  // The stored types again: the cache follows.
  REQUIRE(!factor_position_stats(run, member).from_cache);

  std::filesystem::remove_all(dir);
}

TEST_CASE("Factor position statistics of a run without nucleus flags carry distances only") {
  const auto dir = position_fixture(false);
  const std::string run = dir.string();
  FactorPositionOptions options;
  options.use_cache = false;
  const auto got = factor_position_stats(run, options);
  REQUIRE(!got.has_overlaps_nucleus);
  REQUIRE(same_stats(got, direct_stats(run, -1, nullptr), false));
  REQUIRE(!std::filesystem::exists(factor_position_stats_cache_path(run, -1)));
  std::filesystem::remove_all(dir);
}
