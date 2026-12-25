// The streaming passes over a run against the same quantities computed from
// one table of all its molecules: ensemble member labels by blocks, the
// per-cell summary, cell factor counts and fractions, position statistics,
// and bridge and membrane scores on the molecules of the sampled cells.
// Every comparison is for exact equality.

#include "celladmix/bridge.hpp"
#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/clustering.hpp"
#include "celladmix/graph.hpp"
#include "celladmix/input_store.hpp"
#include "celladmix/membrane.hpp"
#include "celladmix/ncv.hpp"
#include "celladmix/pipeline.hpp"
#include "celladmix/pipeline_common.hpp"
#include "celladmix/pipeline_store.hpp"
#include "celladmix/run_scoring.hpp"
#include "celladmix/run_store.hpp"
#include "celladmix/run_stream.hpp"
#include "celladmix/simulation.hpp"
#include "celladmix/tabular.hpp"
#include "test_framework.hpp"

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <tiffio.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <type_traits>
#include <unordered_map>

#if defined(__linux__)
#include <sys/resource.h>
#endif

using namespace celladmix;

namespace {

std::filesystem::path stream_dir(const std::string& stem) {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = std::filesystem::temp_directory_path() /
      (stem + "_" + std::to_string(tag) + "_" + std::to_string(counter++));
  std::filesystem::remove_all(path);
  std::filesystem::create_directories(path);
  return path;
}

std::string file_bytes(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

std::shared_ptr<arrow::Table> read_parquet(const std::string& path) {
  auto input = arrow::io::ReadableFile::Open(path).ValueOrDie();
  parquet::arrow::FileReaderBuilder builder;
  if (!builder.Open(input).ok()) throw std::runtime_error("open " + path);
  auto reader = builder.Build().ValueOrDie();
  std::shared_ptr<arrow::Table> table;
  if (!reader->ReadTable(&table).ok()) throw std::runtime_error("read " + path);
  return table->CombineChunks().ValueOrDie();
}

std::vector<int> read_labels(const std::string& path) {
  const auto table = read_parquet(path);
  const auto column = std::static_pointer_cast<arrow::Int32Array>(table->GetColumnByName("label")->chunk(0));
  std::vector<int> out(static_cast<std::size_t>(column->length()));
  for (std::int64_t i = 0; i < column->length(); ++i) out[static_cast<std::size_t>(i)] = column->Value(i);
  return out;
}

// A fitted run written from an input store, so that its molecules are stored
// cell by cell: a 14 x 10 grid of touching cells of three types, molecules
// of each type's genes plus some of the neighbors', four NMF restarts.
struct StreamFixture {
  std::filesystem::path root;
  std::filesystem::path run;
  std::filesystem::path image;
  double pixel_size = 0.5;
};

void write_stain_tiff(const std::filesystem::path& path, std::uint32_t width, std::uint32_t height,
                      const std::vector<std::uint16_t>& values) {
  TIFF* tif = TIFFOpen(path.string().c_str(), "w");
  if (tif == nullptr) throw std::runtime_error("failed to open TIFF for writing");
  TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, width);
  TIFFSetField(tif, TIFFTAG_IMAGELENGTH, height);
  TIFFSetField(tif, TIFFTAG_SAMPLESPERPIXEL, 1);
  TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 16);
  TIFFSetField(tif, TIFFTAG_ORIENTATION, ORIENTATION_TOPLEFT);
  TIFFSetField(tif, TIFFTAG_PLANARCONFIG, PLANARCONFIG_CONTIG);
  TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
  TIFFSetField(tif, TIFFTAG_ROWSPERSTRIP, height);
  for (std::uint32_t row = 0; row < height; ++row) {
    const auto* scanline = reinterpret_cast<const void*>(
        values.data() + static_cast<std::size_t>(row) * static_cast<std::size_t>(width));
    if (TIFFWriteScanline(tif, const_cast<void*>(scanline), row, 0) < 0) {
      TIFFClose(tif);
      throw std::runtime_error("failed to write TIFF scanline");
    }
  }
  TIFFClose(tif);
}

const StreamFixture& stream_fixture() {
  static StreamFixture fixture = [] {
    StreamFixture f;
    f.root = stream_dir("celladmix_stream_store");
    const char* types[] = {"A", "B", "C"};
    std::mt19937 rng(23U);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::vector<std::string> genes;
    for (int g = 0; g < 15; ++g) genes.push_back("G" + std::to_string(g));
    std::vector<std::string> lines;
    int idx = 0;
    for (int gx = 0; gx < 14; ++gx) {
      for (int gy = 0; gy < 10; ++gy, ++idx) {
        const int t = (gx + 2 * gy) % 3;
        const std::string cell = "cell" + std::to_string((idx * 37) % 140);
        const int n_own = 30 + static_cast<int>(unit(rng) * 30);
        const int n_admix = 4 + static_cast<int>(unit(rng) * 10);
        for (int m = 0; m < n_own + n_admix; ++m) {
          const int type_of_gene = m < n_own ? t : (t + 1 + static_cast<int>(unit(rng) * 2)) % 3;
          const int gene = type_of_gene * 5 + static_cast<int>(unit(rng) * 5);
          std::ostringstream line;
          line.precision(17);
          line << gx * 12.5 + unit(rng) * 13.5 << "," << gy * 12.5 + unit(rng) * 13.5 << ","
               << unit(rng) * 0.4 << "," << genes[static_cast<std::size_t>(gene)] << "," << cell << ","
               << types[t];
          lines.push_back(line.str());
        }
      }
    }
    std::shuffle(lines.begin(), lines.end(), rng);
    {
      std::ofstream out(f.root / "molecules.csv");
      out << "x,y,z,gene,cell,cell_type\n";
      for (const auto& line : lines) out << line << "\n";
    }
    TabularSourceSpec source;
    source.molecules_path = (f.root / "molecules.csv").string();
    source.x_col = "x";
    source.y_col = "y";
    source.z_col = "z";
    source.gene_col = "gene";
    source.cell_id_col = "cell";
    source.cell_type_col = "cell_type";
    TabularLoadOptions load_options;
    InputStoreBuildOptions store_options;
    store_options.store_dir = (f.root / "input_store").string();
    store_options.parquet_row_group_size = 512;
    build_tabular_input_store(source, load_options, store_options);

    BasicPipelineOptions options;
    options.ncv_k = 6;
    options.rank = 4;
    options.graph_k = 4;
    options.nmf_iterations = 40;
    options.nmf_n_runs = 4;
    options.nmf_train_max_rows = 400;
    options.seed = 5U;
    RunStorageOptions storage;
    storage.tile_size = 20.0;
    storage.parquet_row_group_size = 211;
    RunSourceInfo info;
    info.type = "tabular";
    info.path = source.molecules_path;
    f.run = f.root / "run";
    run_basic_pipeline_store(store_options.store_dir, info, options, storage, f.run.string());

    // A stain with bright lines along the cell grid and a deterministic
    // texture, so that line maxima differ between molecules.
    const std::uint32_t width = 400;
    const std::uint32_t height = 300;
    std::vector<std::uint16_t> values(static_cast<std::size_t>(width) * height);
    for (std::uint32_t py = 0; py < height; ++py) {
      for (std::uint32_t px = 0; px < width; ++px) {
        const double x = px * f.pixel_size;
        const double y = py * f.pixel_size;
        const double to_line = std::min(std::fmod(x, 12.5), std::fmod(y, 12.5));
        const double texture = static_cast<double>((px * 7919U + py * 104729U) % 97U);
        values[static_cast<std::size_t>(py) * width + px] =
            static_cast<std::uint16_t>((to_line < 1.0 ? 900.0 : 100.0) + texture);
      }
    }
    f.image = f.root / "stain.tif";
    write_stain_tiff(f.image, width, height, values);
    return f;
  }();
  return fixture;
}

// A copy of the fixture run without member label files or score caches.
std::filesystem::path fresh_run_copy(const std::string& stem) {
  const auto dir = stream_dir(stem);
  std::filesystem::remove_all(dir);
  std::filesystem::copy(stream_fixture().run, dir, std::filesystem::copy_options::recursive);
  for (int m = 0; m < 16; ++m) {
    std::filesystem::remove(ensemble_labels_parquet_path(dir.string(), m));
  }
  std::filesystem::remove_all(dir / "scores");
  return dir;
}

// Member labels as the whole-table implementation computed them: every
// molecule of the run in one table, one set of smoothing graphs, each member
// projected and smoothed over the table. (That implementation cut the table
// into chunks of 4 x 2^20 rows at changes of the cell index; the fixture is
// smaller than one chunk.)
std::vector<int> whole_table_member_labels(const std::string& run, int member, int threads) {
  const auto data = load_run_data(run);
  const auto pool = load_ensemble_h(run);
  const auto& opts = data.manifest.pipeline_options;
  NcvOptions ncv_options;
  ncv_options.k = opts.ncv_k + 1;
  ncv_options.include_self = true;
  ncv_options.within_cell = true;
  NcvFeatureTransform transform;
  transform.mode = opts.nmf_variant;
  transform.gene_weights = data.manifest.nmf_gene_weights;
  transform.target_row_sum = data.manifest.nmf_transform_target_row_sum;
  TranscriptTable local;
  local.genes = data.manifest.genes;
  local.cells = data.cells.cell_ids;
  local.x = data.transcripts.x;
  local.y = data.transcripts.y;
  local.z = data.transcripts.z;
  local.gene_index = data.transcripts.gene_index;
  local.cell_index = data.transcripts.cell_index;
  const CellGraphs cell_graphs = build_cell_graphs(local, opts.graph_k, threads);
  const auto& member_h = pool[static_cast<std::size_t>(member)];
  const std::string molecule_scoring = resolve_molecule_scoring(opts);
  const DenseMatrix scores = molecule_scoring == "gene_loadings"
      ? project_gene_loadings_to_factors(local, member_h, ncv_options, threads)
      : is_weighted_ls_variant(opts.nmf_variant)
          ? project_ncv_to_factors(local, member_h, ncv_options, threads)
          : project_ncv_to_factors_kl(local, member_h, ncv_options, threads, 10, 1e-4, 1e-10, transform);
  return assign_factors_per_cell(local, scores, cell_graphs, opts.same_label_ratio, 20, threads);
}

bool same_double(double a, double b) {
  return a == b || (std::isnan(a) && std::isnan(b));
}

bool same_bridge(const BridgeTestResult& a, const BridgeTestResult& b) {
  if (a.cell_types != b.cell_types) return false;
  if (a.candidates.size() != b.candidates.size() || a.pair_scores.size() != b.pair_scores.size() ||
      a.summaries.size() != b.summaries.size()) {
    return false;
  }
  for (std::size_t i = 0; i < a.candidates.size(); ++i) {
    const auto& x = a.candidates[i];
    const auto& y = b.candidates[i];
    if (x.target_cell != y.target_cell || x.source_cell != y.source_cell || x.target_type != y.target_type ||
        x.source_type != y.source_type || x.contact_count != y.contact_count) {
      return false;
    }
  }
  for (std::size_t i = 0; i < a.pair_scores.size(); ++i) {
    const auto& x = a.pair_scores[i];
    const auto& y = b.pair_scores[i];
    if (x.target_cell != y.target_cell || x.source_cell != y.source_cell || x.target_type != y.target_type ||
        x.source_type != y.source_type || x.factor != y.factor || x.factor_count != y.factor_count ||
        x.total_crossing_count != y.total_crossing_count || x.target_fraction != y.target_fraction ||
        x.source_fraction != y.source_fraction || x.crossing_fraction != y.crossing_fraction ||
        x.score != y.score || x.used_in_summary != y.used_in_summary) {
      return false;
    }
  }
  for (std::size_t i = 0; i < a.summaries.size(); ++i) {
    const auto& x = a.summaries[i];
    const auto& y = b.summaries[i];
    if (x.target_type != y.target_type || x.source_type != y.source_type || x.factor != y.factor ||
        x.n_pairs != y.n_pairs || x.mean_score != y.mean_score || x.mean_null_score != y.mean_null_score ||
        !same_double(x.q75_score, y.q75_score) || !same_double(x.p_value, y.p_value) ||
        !same_double(x.neg_log10_p, y.neg_log10_p)) {
      return false;
    }
  }
  return true;
}

bool same_membrane(const MembraneTestResult& a, const MembraneTestResult& b) {
  if (a.cell_types != b.cell_types) return false;
  if (a.pair_scores.size() != b.pair_scores.size() || a.summaries.size() != b.summaries.size()) return false;
  for (std::size_t i = 0; i < a.pair_scores.size(); ++i) {
    const auto& x = a.pair_scores[i];
    const auto& y = b.pair_scores[i];
    if (x.target_cell != y.target_cell || x.source_cell != y.source_cell || x.target_type != y.target_type ||
        x.source_type != y.source_type || x.factor != y.factor || x.factor_count != y.factor_count ||
        x.scored_molecules != y.scored_molecules || x.mean_score != y.mean_score ||
        x.fraction_positive != y.fraction_positive ||
        x.mean_directional_weight != y.mean_directional_weight || x.used_in_summary != y.used_in_summary) {
      return false;
    }
  }
  for (std::size_t i = 0; i < a.summaries.size(); ++i) {
    const auto& x = a.summaries[i];
    const auto& y = b.summaries[i];
    if (x.target_type != y.target_type || x.source_type != y.source_type || x.factor != y.factor ||
        x.n_pairs != y.n_pairs || x.mean_score != y.mean_score || !same_double(x.q75_score, y.q75_score) ||
        x.fraction_positive_pairs != y.fraction_positive_pairs || x.p_value != y.p_value ||
        x.neg_log10_p != y.neg_log10_p) {
      return false;
    }
  }
  return true;
}

// The scores on one table of all molecules, as the bindings computed them.
BridgeTestResult whole_table_bridge(const std::string& run, const CellTable& cells, int member,
                                    const BridgeTestOptions& options) {
  RunLoadOptions load;
  load.ensemble_member = member;
  const auto data = load_run_bridge_data(run, load);
  return run_bridge_test(data.transcripts, cells, data.labels, options);
}

MembraneTestResult whole_table_membrane(const std::string& run, const CellTable& cells, int member,
                                        const MembraneImageOptions& image, const MembraneTestOptions& options) {
  RunLoadOptions load;
  load.ensemble_member = member;
  const auto data = load_run_bridge_data(run, load);
  return run_membrane_test(data.transcripts, cells, data.labels, image, options);
}

// Rewrite a run's molecules.parquet with its rows in a random order. With
// cell_blocks the rows of each cell are then brought together, the cells in
// an order other than that of the cell table (as a run written tile by tile
// holds them).
void shuffle_run_molecules(const std::filesystem::path& run_dir, unsigned int seed, int row_group_size,
                           bool cell_blocks = false, int split_parts = 1) {
  const auto path = (run_dir / "molecules.parquet").string();
  const auto table = read_parquet(path);
  std::vector<std::int64_t> order(static_cast<std::size_t>(table->num_rows()));
  std::iota(order.begin(), order.end(), 0);
  std::mt19937 rng(seed);
  std::shuffle(order.begin(), order.end(), rng);
  if (cell_blocks) {
    const auto cells = std::static_pointer_cast<arrow::Int32Array>(table->GetColumnByName("cell_idx")->chunk(0));
    // With split_parts above 1 every tenth cell has its rows (by row
    // number) in that many blocks: the first in its place, each further one
    // after all blocks before it.
    auto block_of = [&](std::int64_t row) {
      const std::int64_t cell = cells->Value(row);
      const std::int64_t key = (cell * 7919) % 104729;
      return split_parts > 1 && cell % 10 == 3 ? key + 200000 * (row % split_parts) : key;
    };
    std::stable_sort(order.begin(), order.end(), [&](std::int64_t a, std::int64_t b) {
      return block_of(a) < block_of(b);
    });
  }
  std::vector<std::shared_ptr<arrow::Array>> arrays;
  for (int c = 0; c < table->num_columns(); ++c) {
    const auto column = table->column(c)->chunk(0);
    std::shared_ptr<arrow::Array> out;
    switch (column->type_id()) {
      case arrow::Type::INT64: {
        const auto& in = static_cast<const arrow::Int64Array&>(*column);
        arrow::Int64Builder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      case arrow::Type::INT32: {
        const auto& in = static_cast<const arrow::Int32Array&>(*column);
        arrow::Int32Builder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      case arrow::Type::DOUBLE: {
        const auto& in = static_cast<const arrow::DoubleArray&>(*column);
        arrow::DoubleBuilder b;
        for (const auto i : order) (void)b.Append(in.Value(i));
        out = b.Finish().ValueOrDie();
        break;
      }
      default:
        throw std::runtime_error("unexpected column type in molecules.parquet");
    }
    arrays.push_back(out);
  }
  const auto shuffled = arrow::Table::Make(table->schema(), arrays);
  auto sink = arrow::io::FileOutputStream::Open(path).ValueOrDie();
  if (!parquet::arrow::WriteTable(*shuffled, arrow::default_memory_pool(), sink, row_group_size).ok()) {
    throw std::runtime_error("write shuffled molecules");
  }
  (void)sink->Close();
}

}  // namespace

TEST_CASE("Rows and molecule counts beyond 2^31 are handled in 64 bits or refused") {
  // The counts and offsets of the streaming passes are 64-bit.
  static_assert(std::is_same_v<decltype(RunCellSummary::n_molecules), std::int64_t>);
  static_assert(std::is_same_v<decltype(RunCellSummary::cell_molecules)::value_type, std::int64_t>);
  static_assert(std::is_same_v<decltype(RunCellSummary::first_row)::value_type, std::int64_t>);
  static_assert(std::is_same_v<decltype(RowGroupLayout::start)::value_type, std::int64_t>);
  static_assert(std::is_same_v<decltype(CellMoleculeSubset::source_row)::value_type, std::int64_t>);
  static_assert(std::is_same_v<decltype(PositionAccumulator::n), std::int64_t>);
  static_assert(std::is_same_v<decltype(RunCellFactorCounts::cell_molecules)::value_type, std::int64_t>);

  // A molecule file of 3.5 billion rows in row groups of 65,536 (and a
  // shorter last one): 2^31 is passed inside row group 32,768.
  const std::int64_t group_rows = 65536;
  const std::int64_t n_rows = 3500000000LL;
  std::vector<std::int64_t> rows(static_cast<std::size_t>(n_rows / group_rows), group_rows);
  rows.push_back(n_rows % group_rows);
  const auto layout = make_row_group_layout(rows);
  REQUIRE(layout.n_rows == n_rows);
  REQUIRE(layout.num_groups() == 53406);
  const std::int64_t two31 = std::int64_t(1) << 31;
  REQUIRE(layout.start[32768] == two31);
  REQUIRE(layout.start[53405] == 53405LL * group_rows);
  REQUIRE(layout.group_of(two31 - 1) == 32767);
  REQUIRE(layout.group_of(two31) == 32768);
  REQUIRE(layout.group_of(n_rows - 1) == 53405);
  REQUIRE(layout.rows_in(53405) == n_rows % group_rows);
  bool threw = false;
  try {
    layout.group_of(n_rows);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);

  // Cells whose rows lie above 2^31 select the row groups that hold them.
  const std::vector<std::pair<std::int64_t, std::int64_t>> ranges = {
      {3000000000LL, 3000000100LL},          // inside one row group
      {two31 - 10, two31 + 10},              // across the 2^31 boundary
      {-1, -1},                              // a cell without molecules
      {3499999990LL, 3499999999LL},          // the last rows
      {two31 + 5, two31 + 6}};               // overlapping an earlier range
  const auto groups = row_groups_for_ranges(layout, ranges);
  const std::vector<int> expected = {32767, 32768, 45776, 53405};
  REQUIRE(groups == expected);
  REQUIRE(layout.start[45776] <= 3000000000LL);
  REQUIRE(layout.start[45777] > 3000000100LL);

  // A table indexed by int holds 2^31 - 1 molecules and no more.
  require_molecule_table_capacity(kMaxTableMolecules, "test");
  for (const std::int64_t n : {two31, n_rows}) {
    std::string message;
    try {
      require_molecule_table_capacity(n, "Scoring step");
    } catch (const std::runtime_error& e) {
      message = e.what();
    }
    REQUIRE(message.find("Scoring step") != std::string::npos);
    REQUIRE(message.find(std::to_string(n)) != std::string::npos);
    REQUIRE(message.find("2147483647") != std::string::npos);
  }
}

TEST_CASE("Training rows are sampled alike from a store whose rows lie above 2^31") {
  static_assert(std::is_same_v<decltype(TrainingRowSample::rows)::value_type, std::int64_t>);
  static_assert(std::is_same_v<decltype(CellCountMatrix::indptr)::value_type, std::int64_t>);

  // 600 cells of three types with 20 to 420 molecules, some below the
  // training minimum, one without molecules.
  std::mt19937 rng(41U);
  std::vector<InputStoreCellOffset> offsets;
  std::vector<std::string> strata;
  std::int64_t row = 0;
  for (int cell = 0; cell < 600; ++cell) {
    const std::int64_t size = cell == 17 ? 0 : (cell % 9 == 0 ? 3 : 20 + static_cast<std::int64_t>(rng() % 400U));
    offsets.push_back(InputStoreCellOffset{cell, size > 0 ? row : -1, size > 0 ? row + size : -1});
    strata.push_back(cell % 5 == 0 ? "A" : (cell % 5 < 3 ? "B" : "C"));
    row += size;
  }
  const std::int64_t total = row;
  // The same cells with every row moved beyond 2^31: the same molecules of
  // the same cells are drawn. The three cases take all rows, one row from
  // some of the cells, and rows by cell type.
  const std::int64_t shift = (std::int64_t(1) << 31) + 987654321LL;
  auto moved = offsets;
  for (auto& offset : moved) {
    if (offset.start >= 0) {
      offset.start += shift;
      offset.end += shift;
    }
  }
  for (const int max_rows : {0, 200, 5000}) {
    for (const unsigned int seed : {1U, 7U}) {
      const auto low = sample_store_training_rows(offsets, strata, max_rows, seed, 10);
      const auto high = sample_store_training_rows(moved, strata, max_rows, seed, 10);
      REQUIRE(!low.rows.empty());
      REQUIRE(low.rows.size() == high.rows.size());
      REQUIRE(low.cells == high.cells);
      if (max_rows > 0) REQUIRE(static_cast<int>(low.rows.size()) == max_rows);
      for (std::size_t i = 0; i < low.rows.size(); ++i) {
        REQUIRE(high.rows[i] == low.rows[i] + shift);
        REQUIRE(low.rows[i] >= 0 && low.rows[i] < total);
        const auto& offset = offsets[static_cast<std::size_t>(low.cells[i])];
        REQUIRE(low.rows[i] >= offset.start && low.rows[i] < offset.end);
        if (i > 0) REQUIRE(low.rows[i] > low.rows[i - 1]);
      }
    }
  }

  // A store of 3.4 billion molecules in two million cells, 50,000 training
  // rows: one molecule from each of 50,000 cells, as an independent 64-bit
  // computation of the same draws gives them.
  std::vector<InputStoreCellOffset> large;
  large.reserve(2000000);
  row = 0;
  for (int cell = 0; cell < 2000000; ++cell) {
    const std::int64_t size = 1200 + static_cast<std::int64_t>(rng() % 1000U);
    large.push_back(InputStoreCellOffset{cell, row, row + size});
    row += size;
  }
  REQUIRE(row > (std::int64_t(3) << 30));
  const std::vector<std::string> one_type(large.size(), "all");
  const int max_rows = 50000;
  const auto sample = sample_store_training_rows(large, one_type, max_rows, 3U, 10);
  REQUIRE(static_cast<int>(sample.rows.size()) == max_rows);
  std::vector<std::pair<std::int64_t, int>> expected;
  {
    std::mt19937 draw(3U);
    std::vector<int> cells(large.size());
    std::iota(cells.begin(), cells.end(), 0);
    std::shuffle(cells.begin(), cells.end(), draw);
    cells.resize(static_cast<std::size_t>(max_rows));
    std::vector<char> chosen(large.size(), 0);
    for (const int cell : cells) chosen[static_cast<std::size_t>(cell)] = 1;
    for (std::size_t cell = 0; cell < large.size(); ++cell) {
      if (!chosen[cell]) continue;
      std::vector<std::int64_t> members;
      for (std::int64_t r = large[cell].start; r < large[cell].end; ++r) members.push_back(r);
      std::shuffle(members.begin(), members.end(), draw);
      expected.emplace_back(members.front(), static_cast<int>(cell));
    }
    std::sort(expected.begin(), expected.end());
  }
  std::int64_t above = 0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    REQUIRE(sample.rows[i] == expected[i].first);
    REQUIRE(sample.cells[i] == expected[i].second);
    above += sample.rows[i] > (std::int64_t(1) << 31) ? 1 : 0;
  }
  REQUIRE(above > 10000);
}

TEST_CASE("Label blocks end where the cell index changes") {
  // Five rows of cell 0, three of cell 1, four of cell 2.
  const std::vector<int> cells = {0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2};
  REQUIRE(label_block_end(cells, 5, false) == 5);    // the target is a boundary
  REQUIRE(label_block_end(cells, 3, false) == 5);    // extended to the end of cell 0
  REQUIRE(label_block_end(cells, 6, false) == 8);
  REQUIRE(label_block_end(cells, 9, false) == -1);   // cell 2 may continue in rows to come
  REQUIRE(label_block_end(cells, 9, true) == 12);
  REQUIRE(label_block_end(cells, 12, false) == -1);  // the next row is not known yet
  REQUIRE(label_block_end(cells, 12, true) == 12);
  REQUIRE(label_block_end(cells, 40, false) == -1);
  REQUIRE(label_block_end(cells, 40, true) == 12);
  // A cell that returns later does not hold a block open: only the row
  // before the end is compared.
  const std::vector<int> split = {0, 0, 1, 0, 0, 2};
  REQUIRE(label_block_end(split, 1, false) == 2);
  REQUIRE(label_block_end(split, 3, false) == 3);
  REQUIRE(label_block_end(split, 4, false) == 5);
}

// The three ways a fit scores molecules (the gene's loadings, the weighted
// least-squares projection of the neighborhood composition, its KL
// projection) each on the fixture's store: the labels of every member,
// written by blocks with the members of a block side by side, are those of
// one table of all molecules labeled with the same number of threads.
TEST_CASE("Member labels by blocks equal whole-table labels for every molecule scoring and thread count") {
  const auto& f = stream_fixture();
  struct Variant {
    const char* nmf_variant;
    const char* molecule_scoring;
  };
  for (const Variant v : {Variant{"invsqrt_kl", "ncv_projection"}, Variant{"ls_nmf", "ncv_projection"},
                          Variant{"invsqrt_kl", "gene_loadings"}}) {
    BasicPipelineOptions options;
    options.ncv_k = 6;
    options.rank = 4;
    options.graph_k = 4;
    options.nmf_iterations = 40;
    options.nmf_n_runs = 4;
    options.nmf_train_max_rows = 400;
    options.seed = 5U;
    options.nmf_variant = v.nmf_variant;
    options.molecule_scoring = v.molecule_scoring;
    RunStorageOptions storage;
    storage.tile_size = 20.0;
    storage.parquet_row_group_size = 211;
    RunSourceInfo info;
    info.type = "tabular";
    info.path = (f.root / "molecules.csv").string();
    const auto run = stream_dir(std::string("celladmix_stream_scoring_") + v.nmf_variant + "_" + v.molecule_scoring);
    run_basic_pipeline_store((f.root / "input_store").string(), info, options, storage, run.string());
    const auto manifest = read_run_manifest(run.string());
    REQUIRE(manifest.pipeline_options.nmf_variant == v.nmf_variant);
    REQUIRE(resolve_molecule_scoring(manifest.pipeline_options) == v.molecule_scoring);
    const int selected = manifest.nmf_diagnostics.selected_run;
    const int pool = static_cast<int>(load_ensemble_h(run.string()).size());
    REQUIRE(pool == 4);
    const auto own = load_run_data(run.string()).labels;
    // One thread; two (one member at a time on both); three; six (the three
    // pending members side by side with two threads each); seven (a member
    // with three threads next to two with two).
    for (const int threads : {1, 2, 3, 6, 7}) {
      for (int m = 0; m < pool; ++m) std::filesystem::remove(ensemble_labels_parquet_path(run.string(), m));
      set_label_block_rows(257);
      REQUIRE(ensure_ensemble_labels(run.string(), threads) == pool);
      set_label_block_rows(0);
      for (int m = 0; m < pool; ++m) {
        const auto expected = m == selected ? own : whole_table_member_labels(run.string(), m, threads);
        REQUIRE(read_labels(ensemble_labels_parquet_path(run.string(), m)) == expected);
      }
    }
    std::filesystem::remove_all(run);
  }
}

TEST_CASE("Member labels written block by block equal the labels of one table of all molecules") {
  const auto& f = stream_fixture();
  const auto manifest = read_run_manifest(f.run.string());
  const int selected = manifest.nmf_diagnostics.selected_run;
  const int pool = static_cast<int>(load_ensemble_h(f.run.string()).size());
  REQUIRE(pool == 4);
  const auto own = load_run_data(f.run.string());
  const std::size_t n = own.labels.size();
  REQUIRE(n > 5000);
  // The fixture's molecules are stored cell by cell.
  {
    std::vector<char> seen(own.cells.cell_ids.size(), 0);
    bool contiguous = true;
    for (std::size_t i = 0; i < n; ++i) {
      const int cell = own.transcripts.cell_index[i];
      if (i > 0 && cell != own.transcripts.cell_index[i - 1] && seen[static_cast<std::size_t>(cell)]) {
        contiguous = false;
      }
      seen[static_cast<std::size_t>(cell)] = 1;
    }
    REQUIRE(contiguous);
  }

  std::vector<std::vector<int>> reference(static_cast<std::size_t>(pool));
  for (int m = 0; m < pool; ++m) {
    reference[static_cast<std::size_t>(m)] =
        m == selected ? own.labels : whole_table_member_labels(f.run.string(), m, 1);
  }
  bool differs_from_selected = false;
  for (int m = 0; m < pool; ++m) {
    if (m != selected && reference[static_cast<std::size_t>(m)] != own.labels) differs_from_selected = true;
  }
  REQUIRE(differs_from_selected);

  // Blocks of 5 rows (every cell its own block), of 257 rows, and the
  // default (one block), on one and on three threads.
  std::map<int, std::string> default_bytes;
  struct Case {
    std::int64_t block_rows;
    int threads;
  };
  for (const Case c : {Case{0, 1}, Case{5, 1}, Case{257, 3}, Case{1000, 2}, Case{0, 3}}) {
    const auto dir = fresh_run_copy("celladmix_stream_labels");
    set_label_block_rows(c.block_rows);
    const int returned = ensure_ensemble_labels(dir.string(), c.threads);
    set_label_block_rows(0);
    REQUIRE(returned == pool);
    for (int m = 0; m < pool; ++m) {
      const auto path = ensemble_labels_parquet_path(dir.string(), m);
      REQUIRE(std::filesystem::exists(path));
      REQUIRE(read_labels(path) == reference[static_cast<std::size_t>(m)]);
      // The files are the same bytes whatever the block size.
      const auto bytes = file_bytes(path);
      if (default_bytes.count(m) == 0) {
        default_bytes[m] = bytes;
      } else {
        REQUIRE(bytes == default_bytes[m]);
      }
    }
    // No temporary files stay behind.
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
      REQUIRE(entry.path().filename().string().find(".tmp") == std::string::npos);
    }
    std::filesystem::remove_all(dir);
  }

  // Row groups of the label files hold the run's row-group size.
  {
    const auto dir = fresh_run_copy("celladmix_stream_label_groups");
    set_label_block_rows(40);
    ensure_ensemble_labels(dir.string(), 2);
    set_label_block_rows(0);
    auto input = arrow::io::ReadableFile::Open(ensemble_labels_parquet_path(dir.string(), 0)).ValueOrDie();
    parquet::arrow::FileReaderBuilder builder;
    REQUIRE(builder.Open(input).ok());
    const auto reader = builder.Build().ValueOrDie();
    const auto metadata = reader->parquet_reader()->metadata();
    const std::int64_t group = manifest.storage_options.parquet_row_group_size;
    REQUIRE(metadata->num_rows() == static_cast<std::int64_t>(n));
    REQUIRE(metadata->num_row_groups() == static_cast<int>((static_cast<std::int64_t>(n) + group - 1) / group));
    for (int rg = 0; rg + 1 < metadata->num_row_groups(); ++rg) {
      REQUIRE(metadata->RowGroup(rg)->num_rows() == group);
    }
    std::filesystem::remove_all(dir);
  }
}

TEST_CASE("The cell summary and the cell factor counts equal those of one table of all molecules") {
  const auto dir = fresh_run_copy("celladmix_stream_summary");
  const std::string run = dir.string();
  ensure_ensemble_labels(run, 1);
  const auto data = load_run_data(run);
  const auto& t = data.transcripts;
  const std::size_t n_cells = data.cells.cell_ids.size();
  const auto by_cell = t.transcripts_by_cell();
  const auto mean_x = infer_cell_centroids_x(t);
  const auto mean_y = infer_cell_centroids_y(t);
  const auto mean_z = infer_cell_centroids_z(t);

  for (const int threads : {1, 4}) {
    RunCellSummaryOptions options;
    options.num_threads = threads;
    options.mean_radius = true;
    options.use_cache = false;
    const auto s = run_cell_summary(run, options);
    REQUIRE(!s.from_cache);
    REQUIRE(s.n_molecules == static_cast<std::int64_t>(t.size()));
    REQUIRE(s.cell_molecules.size() == n_cells);
    REQUIRE(s.mean_x == mean_x);
    REQUIRE(s.mean_y == mean_y);
    REQUIRE(s.mean_z == mean_z);
    for (std::size_t c = 0; c < n_cells; ++c) {
      const auto& members = by_cell[c];
      REQUIRE(s.cell_molecules[c] == static_cast<std::int64_t>(members.size()));
      REQUIRE(s.first_row[c] == (members.empty() ? -1 : members.front()));
      REQUIRE(s.last_row[c] == (members.empty() ? -1 : members.back()));
      double stored_radius = 0.0;
      double stored_sum = 0.0;
      double mean_radius = 0.0;
      for (const int row : members) {
        const double dx = t.x[static_cast<std::size_t>(row)] - data.cells.centroid_x[c];
        const double dy = t.y[static_cast<std::size_t>(row)] - data.cells.centroid_y[c];
        const double d = std::sqrt(dx * dx + dy * dy);
        stored_radius = std::max(stored_radius, d);
        stored_sum += d;
        const double mx = t.x[static_cast<std::size_t>(row)] - mean_x[c];
        const double my = t.y[static_cast<std::size_t>(row)] - mean_y[c];
        mean_radius = std::max(mean_radius, std::sqrt(mx * mx + my * my));
      }
      REQUIRE(s.stored_radius[c] == stored_radius);
      REQUIRE(s.stored_distance_sum[c] == stored_sum);
      REQUIRE(s.mean_radius[c] == mean_radius);
    }
  }
  REQUIRE(!std::filesystem::exists(run_cell_summary_cache_path(run)));

  // The cache: written without the mean radius, completed when it is asked
  // for, reused afterwards, and dropped when the molecule file changes.
  RunCellSummaryOptions cached;
  cached.num_threads = 2;
  const auto first = run_cell_summary(run, cached);
  REQUIRE(!first.from_cache && first.mean_radius.empty());
  REQUIRE(std::filesystem::exists(run_cell_summary_cache_path(run)));
  REQUIRE(run_cell_summary(run, cached).from_cache);
  cached.mean_radius = true;
  const auto second = run_cell_summary(run, cached);
  REQUIRE(!second.from_cache && second.mean_radius.size() == n_cells);
  const auto third = run_cell_summary(run, cached);
  REQUIRE(third.from_cache);
  REQUIRE(third.mean_radius == second.mean_radius && third.stored_distance_sum == first.stored_distance_sum);
  REQUIRE(third.mean_x == mean_x && third.first_row == first.first_row);

  // Factor counts under the run's own labels and under each member's.
  const auto manifest = read_run_manifest(run);
  const int rank = static_cast<int>(manifest.n_factors);
  for (int member = -1; member < 4; ++member) {
    const std::vector<int> labels =
        member < 0 ? data.labels : read_labels(ensemble_labels_parquet_path(run, member));
    const int max_label = *std::max_element(labels.begin(), labels.end());
    for (const int threads : {1, 3}) {
      const auto counted = run_cell_factor_counts(run, member, threads);
      REQUIRE(counted.max_label == max_label);
      REQUIRE(counted.n_factors == max_label + 1);
      REQUIRE(counted.n_cells == static_cast<int>(n_cells));
      std::vector<int> expected(n_cells * static_cast<std::size_t>(counted.n_factors), 0);
      for (std::size_t i = 0; i < labels.size(); ++i) {
        expected[static_cast<std::size_t>(t.cell_index[i]) * static_cast<std::size_t>(counted.n_factors) +
                 static_cast<std::size_t>(labels[i])] += 1;
      }
      REQUIRE(counted.counts == expected);
      for (std::size_t c = 0; c < n_cells; ++c) {
        REQUIRE(counted.cell_molecules[c] == static_cast<std::int64_t>(by_cell[c].size()));
      }
    }
    if (member < 0) continue;
    // Fractions as the earlier implementation accumulated them: one per
    // molecule added to a double, divided by the cell's total.
    DenseMatrix expected(static_cast<int>(n_cells), rank, 0.0);
    std::vector<double> totals(n_cells, 0.0);
    for (std::size_t i = 0; i < labels.size(); ++i) {
      totals[static_cast<std::size_t>(t.cell_index[i])] += 1.0;
      if (labels[i] >= 0 && labels[i] < rank) expected(t.cell_index[i], labels[i]) += 1.0;
    }
    const auto got = ensemble_member_cell_fractions(run, member, 3);
    REQUIRE(got.rows() == static_cast<int>(n_cells) && got.cols() == rank);
    for (int c = 0; c < static_cast<int>(n_cells); ++c) {
      for (int k = 0; k < rank; ++k) {
        const double want = totals[static_cast<std::size_t>(c)] > 0.0
            ? expected(c, k) / totals[static_cast<std::size_t>(c)]
            : 0.0;
        REQUIRE(got(c, k) == want);
      }
    }
  }

  shuffle_run_molecules(dir, 3U, 97);
  cached.mean_radius = false;
  REQUIRE(!run_cell_summary(run, cached).from_cache);
  std::filesystem::remove_all(dir);
}

TEST_CASE("Position statistics of all labelings come from one pass and equal the pass per labeling") {
  // An in-memory fit written in tile order (cells are not contiguous), with
  // molecules near the centroid flagged as over the nucleus.
  SimulationParams params;
  params.transcripts_per_cell = 40;
  params.admixture_per_target_cell = 8;
  params.seed = 9U;
  auto sim = simulate_nsclc_admixture(params);
  {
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
  const auto dir = stream_dir("celladmix_stream_positions");
  RunSourceInfo source;
  source.type = "synthetic";
  RunStorageOptions storage;
  storage.tile_size = 5.0;
  storage.parquet_row_group_size = 37;
  write_basic_run(dir.string(), source, sim.transcripts, fit, fit.resolved_options, storage,
                  std::nullopt, nullptr, &sim.cells);
  const std::string run = dir.string();
  ensure_ensemble_labels(run, 2);

  // The statistics from one table of all molecules, sums in row order.
  auto direct = [&](int member) {
    RunLoadOptions load;
    load.ensemble_member = member;
    const auto data = load_run_data(run, load);
    const auto& t = data.transcripts;
    const std::size_t n_cells = data.cells.cell_ids.size();
    std::vector<double> sum(n_cells, 0.0);
    std::vector<std::int64_t> count(n_cells, 0);
    auto distance = [&](std::size_t i) {
      const std::size_t c = static_cast<std::size_t>(t.cell_index[i]);
      const double dx = t.x[i] - data.cells.centroid_x[c];
      const double dy = t.y[i] - data.cells.centroid_y[c];
      return std::sqrt(dx * dx + dy * dy);
    };
    std::map<std::string, std::pair<std::int64_t, std::int64_t>> type_totals;
    for (std::size_t i = 0; i < t.size(); ++i) {
      const std::size_t c = static_cast<std::size_t>(t.cell_index[i]);
      sum[c] += distance(i);
      count[c] += 1;
      auto& totals = type_totals[data.cells.cell_types[c]];
      totals.first += 1;
      totals.second += t.overlaps_nucleus[i] > 0 ? 1 : 0;
    }
    struct Acc {
      std::int64_t n = 0, nuclear = 0, n_relative = 0;
      double relative = 0.0;
    };
    std::map<std::pair<std::string, int>, Acc> acc;
    for (std::size_t i = 0; i < t.size(); ++i) {
      const std::size_t c = static_cast<std::size_t>(t.cell_index[i]);
      auto& a = acc[{data.cells.cell_types[c], data.labels[i]}];
      a.n += 1;
      a.nuclear += t.overlaps_nucleus[i] > 0 ? 1 : 0;
      const double mean = sum[c] / static_cast<double>(count[c]);
      if (mean > 0.0) {
        a.relative += distance(i) / mean;
        a.n_relative += 1;
      }
    }
    FactorPositionStats out;
    out.has_overlaps_nucleus = true;
    for (const auto& [key, a] : acc) {
      out.cell_type.push_back(key.first);
      out.factor.push_back(key.second);
      out.n_molecules.push_back(a.n);
      out.nuclear_fraction.push_back(static_cast<double>(a.nuclear) / static_cast<double>(a.n));
      out.type_n_molecules.push_back(type_totals[key.first].first);
      out.type_nuclear_fraction.push_back(
          static_cast<double>(type_totals[key.first].second) / static_cast<double>(type_totals[key.first].first));
      out.relative_distance.push_back(a.relative / static_cast<double>(a.n_relative));
    }
    return out;
  };
  auto same = [](const FactorPositionStats& a, const FactorPositionStats& b) {
    return a.has_overlaps_nucleus == b.has_overlaps_nucleus && a.cell_type == b.cell_type &&
        a.factor == b.factor && a.n_molecules == b.n_molecules && a.nuclear_fraction == b.nuclear_fraction &&
        a.type_n_molecules == b.type_n_molecules && a.type_nuclear_fraction == b.type_nuclear_fraction &&
        a.relative_distance == b.relative_distance;
  };

  const std::vector<int> labelings = {-1, 0, 1, 2};
  std::map<int, FactorPositionStats> want;
  for (const int member : labelings) want[member] = direct(member);
  REQUIRE(!same(want[-1], want[read_run_manifest(run).nmf_diagnostics.selected_run == 0 ? 1 : 0]));

  // Without the cache: one labeling per call, on one and on four threads.
  for (const int threads : {1, 4}) {
    for (const int member : labelings) {
      FactorPositionOptions o;
      o.ensemble_member = member;
      o.use_cache = false;
      o.num_threads = threads;
      REQUIRE(same(factor_position_stats(run, o), want[member]));
    }
  }
  REQUIRE(!std::filesystem::exists(factor_position_stats_cache_path(run, -1)));
  REQUIRE(!std::filesystem::exists(run_cell_summary_cache_path(run)));

  // With the cache: the first call covers every labeling of the run.
  FactorPositionOptions o;
  o.ensemble_member = 1;
  o.num_threads = 3;
  const auto first = factor_position_stats(run, o);
  REQUIRE(!first.from_cache && same(first, want[1]));
  for (const int member : labelings) {
    REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, member)));
    FactorPositionOptions again;
    again.ensemble_member = member;
    const auto cached = factor_position_stats(run, again);
    REQUIRE(cached.from_cache);
    REQUIRE(same(cached, want[member]));
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("The molecules of chosen cells are read with their rows and labels") {
  const auto dir = fresh_run_copy("celladmix_stream_loader");
  const std::string run = dir.string();
  ensure_ensemble_labels(run, 1);
  for (const bool shuffled : {false, true}) {
    if (shuffled) {
      // Rows in random order: a cell's rows are spread over the file. The
      // member label files follow the old row order, so only the run's own
      // labels are read here.
      shuffle_run_molecules(dir, 17U, 113);
    }
    const auto data = load_run_data(run);
    const auto& t = data.transcripts;
    RunCellSummaryOptions options;
    options.num_threads = 2;
    const auto summary = run_cell_summary(run, options);
    for (const int member : shuffled ? std::vector<int>{-1} : std::vector<int>{-1, 0, 2}) {
      const std::vector<int> labels =
          member < 0 ? data.labels : read_labels(ensemble_labels_parquet_path(run, member));
      const auto loader = make_run_cell_molecule_loader(run, summary, member, 3);
      CellMoleculeSubset subset;
      subset.table.cells = data.cells.cell_ids;
      const std::vector<int> first = {5, 77, 3, 139, 5};
      const std::vector<int> second = {77, 0, 64};
      loader(first, subset);
      const std::size_t after_first = subset.table.size();
      loader(second, subset);
      std::vector<char> wanted(data.cells.cell_ids.size(), 0);
      for (const int c : first) wanted[static_cast<std::size_t>(c)] = 1;
      for (const int c : second) wanted[static_cast<std::size_t>(c)] = 1;
      std::size_t expected = 0;
      for (std::size_t i = 0; i < t.size(); ++i) {
        expected += wanted[static_cast<std::size_t>(t.cell_index[i])] ? 1 : 0;
      }
      REQUIRE(subset.table.size() == expected);
      REQUIRE(subset.labels.size() == expected && subset.source_row.size() == expected);
      for (std::size_t i = 0; i < expected; ++i) {
        const std::size_t row = static_cast<std::size_t>(subset.source_row[i]);
        REQUIRE(subset.table.x[i] == t.x[row] && subset.table.y[i] == t.y[row] && subset.table.z[i] == t.z[row]);
        REQUIRE(subset.table.cell_index[i] == t.cell_index[row]);
        REQUIRE(subset.labels[i] == labels[row]);
        // Rows ascend within each call.
        if (i > 0 && i != after_first) REQUIRE(subset.source_row[i] > subset.source_row[i - 1]);
      }
      for (std::size_t c = 0; c < wanted.size(); ++c) {
        REQUIRE(static_cast<bool>(subset.loaded[c]) == static_cast<bool>(wanted[c]));
        const auto& members = subset.members_by_cell[c];
        REQUIRE(static_cast<std::int64_t>(members.size()) == (wanted[c] ? summary.cell_molecules[c] : 0));
        for (std::size_t k = 0; k < members.size(); ++k) {
          REQUIRE(subset.table.cell_index[static_cast<std::size_t>(members[k])] == static_cast<int>(c));
          if (k > 0) {
            REQUIRE(subset.source_row[static_cast<std::size_t>(members[k])] >
                    subset.source_row[static_cast<std::size_t>(members[k - 1])]);
          }
        }
      }
    }
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("Bridge scores on the molecules of sampled cells equal the scores on all molecules") {
  const auto dir = fresh_run_copy("celladmix_stream_bridge");
  const std::string run = dir.string();
  ensure_ensemble_labels(run, 2);
  auto cells = load_run_cells(run);
  REQUIRE(cells.cell_types.size() == cells.cell_ids.size());

  struct Case {
    std::string name;
    BridgeTestOptions options;
  };
  std::vector<Case> cases;
  {
    BridgeTestOptions o;
    o.candidate_mode = "cell_center";
    o.max_cells_per_type_pair = 400;
    o.num_threads = 3;
    cases.push_back({"binding defaults", o});
    o.candidate_pairs_per_type_pair = 12;   // far fewer pairs than cells: most cells are not read
    o.max_cells_per_type_pair = 7;          // the summary draws a subset of the pairs
    o.cell_candidate_k = 6;
    o.num_threads = 1;
    cases.push_back({"few pairs per type pair", o});
    o.fast_null_crossing = false;
    o.null_iterations = 2;
    o.cell_candidate_halo = 2.0;
    o.num_threads = 2;
    cases.push_back({"slow null crossing with a halo", o});
    o.compute_null = false;
    cases.push_back({"no null", o});
  }
  for (int member = -1; member < 4; ++member) {
    for (const auto& c : cases) {
      RunLoadOptions load;
      load.ensemble_member = member;
      const auto want = whole_table_bridge(run, cells, member, c.options);
      const auto got = score_bridge_run(run, cells, load, c.options);
      REQUIRE(!want.candidates.empty() && !want.pair_scores.empty());
      if (c.options.compute_null) REQUIRE(!want.summaries.empty());
      const bool same = same_bridge(got, want);
      if (!same) std::cerr << "  [bridge] member " << member << ", " << c.name << ": DIFFERENT\n";
      REQUIRE(same);
    }
  }
  // The second case reads a minority of the molecules.
  {
    BridgeTestOptions o = cases[1].options;
    o.compute_null = false;
    RunCellSummaryOptions summary_options;
    summary_options.mean_radius = true;
    const auto summary = run_cell_summary(run, summary_options);
    const auto want = whole_table_bridge(run, cells, -1, o);
    std::vector<char> used(cells.cell_ids.size(), 0);
    std::int64_t sampled = 0;
    for (const auto& candidate : want.candidates) {
      for (const int cell : {candidate.target_cell, candidate.source_cell}) {
        if (!used[static_cast<std::size_t>(cell)]) sampled += summary.cell_molecules[static_cast<std::size_t>(cell)];
        used[static_cast<std::size_t>(cell)] = 1;
      }
    }
    REQUIRE(sampled > 0 && sampled < summary.n_molecules);
  }

  // Cells without a type (an annotation that leaves some out) and a cell
  // type with a single cell.
  for (std::size_t c = 0; c < cells.cell_ids.size(); ++c) {
    if (c % 11 == 0) cells.cell_types[c] = "";
  }
  cells.cell_types[4] = "D";
  for (const int member : {-1, 1}) {
    RunLoadOptions load;
    load.ensemble_member = member;
    REQUIRE(same_bridge(score_bridge_run(run, cells, load, cases[0].options),
                        whole_table_bridge(run, cells, member, cases[0].options)));
    REQUIRE(same_bridge(score_bridge_run(run, cells, load, cases[1].options),
                        whole_table_bridge(run, cells, member, cases[1].options)));
  }

  // Molecule-level candidates and a region filter load the table itself.
  {
    BridgeTestOptions o;
    o.candidate_mode = "molecule_global";
    o.num_threads = 2;
    RunLoadOptions load;
    REQUIRE(!run_score_reads_sampled_cells([] { RunLoadOptions l; l.region = CropBox{"r", 0, 1, 0, 1}; return l; }()));
    REQUIRE(run_score_reads_sampled_cells(load));
    REQUIRE(same_bridge(score_bridge_run(run, cells, load, o), whole_table_bridge(run, cells, -1, o)));
    load.region = CropBox{"part", 20.0, 120.0, 10.0, 100.0};
    const auto data = load_run_bridge_data(run, load);
    REQUIRE(data.transcripts.size() > 0 && data.transcripts.size() < static_cast<std::size_t>(read_run_manifest(run).n_transcripts));
    REQUIRE(same_bridge(score_bridge_run(run, cells, load, cases[0].options),
                        run_bridge_test(data.transcripts, cells, data.labels, cases[0].options)));
  }

  // Rows in random order (the run's own labels).
  shuffle_run_molecules(dir, 29U, 101);
  cells = load_run_cells(run);
  for (const auto& c : cases) {
    REQUIRE(same_bridge(score_bridge_run(run, cells, RunLoadOptions{}, c.options),
                        whole_table_bridge(run, cells, -1, c.options)));
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("Membrane scores on the molecules of sampled cells equal the scores on all molecules") {
  const auto& f = stream_fixture();
  const auto dir = fresh_run_copy("celladmix_stream_membrane");
  const std::string run = dir.string();
  ensure_ensemble_labels(run, 2);
  auto cells = load_run_cells(run);
  MembraneImageOptions image;
  image.image_path = f.image.string();
  image.pixel_size = f.pixel_size;

  std::vector<MembraneTestOptions> cases;
  {
    MembraneTestOptions o;
    o.max_cells_per_type_pair = 400;
    o.num_threads = 3;
    cases.push_back(o);
    o.candidate_pairs_per_type_pair = 9;
    o.max_cells_per_type_pair = 6;
    o.cell_candidate_k = 5;
    o.num_threads = 1;
    cases.push_back(o);
    o.cell_candidate_halo = 1.5;
    o.control_distance_fraction = 0.1;
    o.seed = 7U;
    o.num_threads = 2;
    cases.push_back(o);
  }
  for (int member = -1; member < 4; ++member) {
    for (std::size_t c = 0; c < cases.size(); ++c) {
      RunLoadOptions load;
      load.ensemble_member = member;
      const auto want = whole_table_membrane(run, cells, member, image, cases[c]);
      const auto got = score_membrane_run(run, cells, load, image, cases[c]);
      REQUIRE(!want.pair_scores.empty() && !want.summaries.empty());
      const bool same = same_membrane(got, want);
      if (!same) std::cerr << "  [membrane] member " << member << ", case " << c << ": DIFFERENT\n";
      REQUIRE(same);
    }
  }

  for (std::size_t c = 0; c < cells.cell_ids.size(); ++c) {
    if (c % 7 == 0) cells.cell_types[c] = "";
  }
  for (const int member : {-1, 3}) {
    RunLoadOptions load;
    load.ensemble_member = member;
    REQUIRE(same_membrane(score_membrane_run(run, cells, load, image, cases[1]),
                          whole_table_membrane(run, cells, member, image, cases[1])));
  }
  {
    RunLoadOptions load;
    load.region = CropBox{"part", 20.0, 120.0, 10.0, 100.0};
    const auto data = load_run_bridge_data(run, load);
    REQUIRE(same_membrane(score_membrane_run(run, cells, load, image, cases[0]),
                          run_membrane_test(data.transcripts, cells, data.labels, image, cases[0])));
  }

  // The control molecule of a scored molecule is chosen by the molecule's
  // row in the table of all molecules, taken as a 64-bit number: with every
  // row moved up by 2^32 (the same rows if truncated to 32 bits) the choice
  // changes, and it is the choice a table with these rows would make.
  cells = load_run_cells(run);
  {
    RunCellSummaryOptions summary_options;
    const auto run_summary = run_cell_summary(run, summary_options);
    MembraneCellSummary summary;
    summary.cell_molecules = run_summary.cell_molecules;
    summary.centroid_x = cells.centroid_x;
    summary.centroid_y = cells.centroid_y;
    summary.centroid_z = cells.centroid_z;
    summary.radius = run_summary.stored_radius;
    summary.n_factors = static_cast<int>(read_run_manifest(run).n_factors);
    const auto loader = make_run_cell_molecule_loader(run, run_summary, -1, 1);
    const std::int64_t shift = std::int64_t(1) << 32;
    const CellMoleculeLoader moved = [&](const std::vector<int>& wanted, CellMoleculeSubset& subset) {
      const std::size_t before = subset.source_row.size();
      loader(wanted, subset);
      for (std::size_t i = before; i < subset.source_row.size(); ++i) subset.source_row[i] += shift;
    };
    const auto plain = run_membrane_test(cells, summary, loader, image, cases[0]);
    const auto high = run_membrane_test(cells, summary, moved, image, cases[0]);
    REQUIRE(same_membrane(plain, whole_table_membrane(run, cells, -1, image, cases[0])));
    REQUIRE(plain.pair_scores.size() > 100);
    REQUIRE(!same_membrane(plain, high));
    REQUIRE(same_membrane(high, run_membrane_test(cells, summary, moved, image, cases[0])));
  }

  shuffle_run_molecules(dir, 31U, 89);
  cells = load_run_cells(run);
  for (const auto& o : cases) {
    REQUIRE(same_membrane(score_membrane_run(run, cells, RunLoadOptions{}, image, o),
                          whole_table_membrane(run, cells, -1, image, o)));
  }
  std::filesystem::remove_all(dir);
}

namespace {

// Equal tables; a value that is not a number in both (the nuclear fractions
// of a run without the nucleus column) counts as equal.
bool same_position_stats(const FactorPositionStats& a, const FactorPositionStats& b) {
  auto same_values = [](const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size()) return false;
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (!same_double(x[i], y[i])) return false;
    }
    return true;
  };
  return a.has_overlaps_nucleus == b.has_overlaps_nucleus && a.cell_type == b.cell_type &&
      a.factor == b.factor && a.n_molecules == b.n_molecules &&
      same_values(a.nuclear_fraction, b.nuclear_fraction) && a.type_n_molecules == b.type_n_molecules &&
      same_values(a.type_nuclear_fraction, b.type_nuclear_fraction) &&
      same_values(a.relative_distance, b.relative_distance) && !a.cell_type.empty();
}

// A label file (one int32 column "label") with the given labels.
void write_label_file(const std::string& path, const std::vector<int>& labels, int row_group_size) {
  arrow::Int32Builder builder;
  if (!builder.AppendValues(labels).ok()) throw std::runtime_error("append labels");
  std::shared_ptr<arrow::Array> array;
  if (!builder.Finish(&array).ok()) throw std::runtime_error("finish labels");
  const auto table = arrow::Table::Make(arrow::schema({arrow::field("label", arrow::int32())}), {array});
  auto sink = arrow::io::FileOutputStream::Open(path).ValueOrDie();
  if (!parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, row_group_size).ok()) {
    throw std::runtime_error("write " + path);
  }
  if (!sink->Close().ok()) throw std::runtime_error("close " + path);
}

// The message of the exception a call throws; empty when it throws none.
template <class Call>
std::string thrown_message(Call&& call) {
  try {
    call();
  } catch (const std::exception& error) {
    return std::string(error.what()).empty() ? std::string("(no message)") : std::string(error.what());
  }
  return std::string();
}

}  // namespace

TEST_CASE("Position statistics do not fail because of the label file of another member") {
  const auto dir = fresh_run_copy("celladmix_stream_stale_labels");
  const std::string run = dir.string();
  REQUIRE(ensure_ensemble_labels(run, 2) == 4);
  const auto n = read_labels(ensemble_labels_parquet_path(run, 0)).size();
  const int row_group = read_run_manifest(run).storage_options.parquet_row_group_size;

  // What each labeling gives when it is read alone.
  std::map<int, FactorPositionStats> want;
  for (const int member : {-1, 0, 1}) {
    FactorPositionOptions o;
    o.ensemble_member = member;
    o.use_cache = false;
    want[member] = factor_position_stats(run, o);
  }

  // Member 2: a label file of another number of rows, as a fit of other
  // cells in the same folder leaves. Member 3: a file that is not Parquet,
  // as a write cut short leaves.
  write_label_file(ensemble_labels_parquet_path(run, 2), std::vector<int>(n / 2, 0), row_group);
  {
    std::ofstream out(ensemble_labels_parquet_path(run, 3), std::ios::binary | std::ios::trunc);
    out << "PAR1 cut short";
  }
  for (const int threads : {1, 3}) {
    std::filesystem::remove_all(dir / "scores");
    for (const int member : {-1, 0, 1}) {
      FactorPositionOptions o;
      o.ensemble_member = member;
      o.num_threads = threads;
      const auto got = factor_position_stats(run, o);
      REQUIRE(same_position_stats(got, want[member]));
    }
    // The first call covered the other good labelings and left out the two
    // files that cannot be used.
    REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, 0)));
    REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, 1)));
    REQUIRE(!std::filesystem::exists(factor_position_stats_cache_path(run, 2)));
    REQUIRE(!std::filesystem::exists(factor_position_stats_cache_path(run, 3)));
  }
  // A request for such a member reports its file.
  for (const int member : {2, 3}) {
    FactorPositionOptions o;
    o.ensemble_member = member;
    const auto message = thrown_message([&] { factor_position_stats(run, o); });
    REQUIRE(!message.empty());
    if (member == 2) REQUIRE(message.find("do not match molecules.parquet row count") != std::string::npos);
  }

  // Member 2 with the right number of rows and a damaged body: the check of
  // the row count passes, and whatever reading it does, the requested
  // labeling gives its own result.
  {
    const std::string path = ensemble_labels_parquet_path(run, 2);
    write_label_file(path, std::vector<int>(n, 1), row_group);
    std::string bytes = file_bytes(path);
    REQUIRE(bytes.size() > 64);
    // The footer (at the end of the file) is kept; the pages before it are overwritten.
    const std::size_t damaged = std::min<std::size_t>(bytes.size() / 2, 4096);
    for (std::size_t i = 4; i < 4 + damaged; ++i) bytes[i] = static_cast<char>(0xff);
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  }
  std::filesystem::remove_all(dir / "scores");
  for (const int member : {-1, 1}) {
    FactorPositionOptions o;
    o.ensemble_member = member;
    o.num_threads = 2;
    REQUIRE(same_position_stats(factor_position_stats(run, o), want[member]));
  }
  std::filesystem::remove_all(dir);
}

#if defined(__linux__)
TEST_CASE("The pass over all labelings keeps at most two files open per thread") {
  const auto dir = fresh_run_copy("celladmix_stream_open_files");
  const std::string run = dir.string();
  REQUIRE(ensure_ensemble_labels(run, 2) == 4);
  std::map<int, FactorPositionStats> want;
  for (const int member : {-1, 0, 1, 2, 3}) {
    FactorPositionOptions o;
    o.ensemble_member = member;
    o.use_cache = false;
    want[member] = factor_position_stats(run, o);
  }
  // The largest descriptor in use, and a limit that leaves room for 20 more:
  // eight threads with the molecule file and one label file each need 16;
  // a reader per thread and labeling would need 8 x 5 = 40.
  int highest = 2;
  for (const auto& entry : std::filesystem::directory_iterator("/proc/self/fd")) {
    try {
      highest = std::max(highest, std::stoi(entry.path().filename().string()));
    } catch (const std::exception&) {
    }
  }
  struct rlimit before {};
  REQUIRE(getrlimit(RLIMIT_NOFILE, &before) == 0);
  struct rlimit low = before;
  low.rlim_cur = static_cast<rlim_t>(highest + 1 + 20);
  REQUIRE(low.rlim_cur <= before.rlim_max);
  REQUIRE(setrlimit(RLIMIT_NOFILE, &low) == 0);
  std::string message;
  FactorPositionStats got;
  {
    FactorPositionOptions o;
    o.ensemble_member = -1;
    o.num_threads = 8;
    message = thrown_message([&] { got = factor_position_stats(run, o); });
  }
  REQUIRE(setrlimit(RLIMIT_NOFILE, &before) == 0);
  if (!message.empty()) std::cerr << "  [open files] " << message << "\n";
  REQUIRE(message.empty());
  REQUIRE(same_position_stats(got, want[-1]));
  // The one pass covered every labeling.
  for (const int member : {0, 1, 2, 3}) {
    REQUIRE(std::filesystem::exists(factor_position_stats_cache_path(run, member)));
    FactorPositionOptions o;
    o.ensemble_member = member;
    const auto cached = factor_position_stats(run, o);
    REQUIRE(cached.from_cache);
    REQUIRE(same_position_stats(cached, want[member]));
  }
  std::filesystem::remove_all(dir);
}
#endif

TEST_CASE("The end of a label block is the same when the scan is resumed") {
  // Cells of very different sizes, among them cells much longer than the
  // target, arriving in pieces: the block ends found with the scan carried
  // from call to call are those found by scanning from the target each time.
  std::mt19937 rng(41U);
  std::vector<int> all;
  for (int cell = 0; cell < 300; ++cell) {
    const int size = cell % 37 == 5 ? 4000 + static_cast<int>(rng() % 3000) : 1 + static_cast<int>(rng() % 40);
    all.insert(all.end(), static_cast<std::size_t>(size), cell % 11 == 3 ? cell - 1 : cell);
  }
  for (const std::int64_t target : {1, 7, 64, 513}) {
    for (const std::size_t piece : {std::size_t(1), std::size_t(13), std::size_t(211)}) {
      std::vector<int> plain_buffer;
      std::vector<int> resumed_buffer;
      std::vector<std::int64_t> plain_ends;
      std::vector<std::int64_t> resumed_ends;
      std::int64_t scanned = 0;
      for (std::size_t at = 0; at < all.size(); at += piece) {
        const auto first = all.begin() + static_cast<std::ptrdiff_t>(at);
        const auto last = all.begin() + static_cast<std::ptrdiff_t>(std::min(all.size(), at + piece));
        plain_buffer.insert(plain_buffer.end(), first, last);
        resumed_buffer.insert(resumed_buffer.end(), first, last);
        const bool at_end = at + piece >= all.size();
        while (!plain_buffer.empty()) {
          const std::int64_t end = label_block_end(plain_buffer, target, at_end);
          if (end < 0) break;
          plain_ends.push_back(end);
          plain_buffer.erase(plain_buffer.begin(), plain_buffer.begin() + static_cast<std::ptrdiff_t>(end));
        }
        while (!resumed_buffer.empty()) {
          const std::int64_t end = label_block_end(resumed_buffer, target, at_end, &scanned);
          if (end < 0) {
            // Every buffered row was examined; the next call starts after them.
            REQUIRE(static_cast<std::size_t>(resumed_buffer.size()) <= static_cast<std::size_t>(target) ||
                    scanned == static_cast<std::int64_t>(resumed_buffer.size()));
            break;
          }
          REQUIRE(scanned == 0);
          resumed_ends.push_back(end);
          resumed_buffer.erase(resumed_buffer.begin(), resumed_buffer.begin() + static_cast<std::ptrdiff_t>(end));
        }
      }
      REQUIRE(plain_buffer.empty() && resumed_buffer.empty());
      REQUIRE(plain_ends == resumed_ends);
      REQUIRE(std::accumulate(plain_ends.begin(), plain_ends.end(), std::int64_t(0)) ==
              static_cast<std::int64_t>(all.size()));
    }
  }
}

TEST_CASE("A labeling with labels below zero only is refused by the membrane test on sampled cells as on all molecules") {
  const auto& f = stream_fixture();
  const auto dir = fresh_run_copy("celladmix_stream_negative_labels");
  const std::string run = dir.string();
  REQUIRE(ensure_ensemble_labels(run, 2) == 4);
  const auto cells = load_run_cells(run);
  MembraneImageOptions image;
  image.image_path = f.image.string();
  image.pixel_size = f.pixel_size;
  MembraneTestOptions options;
  options.min_factor_molecules = 1;
  options.min_pairs = 1;
  options.num_threads = 2;
  const int row_group = read_run_manifest(run).storage_options.parquet_row_group_size;

  // The largest label of each labeling is that of its labels read whole.
  for (const int member : {-1, 0, 2}) {
    RunLoadOptions load;
    load.ensemble_member = member;
    const auto labels = load_run_bridge_data(run, load).labels;
    for (const int threads : {1, 3}) {
      REQUIRE(run_labeling_max_label(run, member, threads) == *std::max_element(labels.begin(), labels.end()));
    }
  }

  // Member 1 with every label below zero.
  const auto n = read_labels(ensemble_labels_parquet_path(run, 1)).size();
  write_label_file(ensemble_labels_parquet_path(run, 1), std::vector<int>(n, -1), row_group);
  REQUIRE(run_labeling_max_label(run, 1, 2) == -1);
  RunLoadOptions load;
  load.ensemble_member = 1;
  const auto on_all = thrown_message([&] { whole_table_membrane(run, cells, 1, image, options); });
  const auto on_sampled = thrown_message([&] { score_membrane_run(run, cells, load, image, options); });
  REQUIRE(on_all == "Membrane scoring requires non-negative factor labels");
  REQUIRE(on_sampled == on_all);

  // Member 2, whose labels do not reach the last factor of the run once the
  // largest label is replaced: the number of factors follows the labels on
  // both paths, and the scores are equal.
  {
    auto labels = read_labels(ensemble_labels_parquet_path(run, 2));
    const int largest = *std::max_element(labels.begin(), labels.end());
    REQUIRE(largest > 0);
    for (auto& label : labels) {
      if (label == largest) label = 0;
    }
    write_label_file(ensemble_labels_parquet_path(run, 2), labels, row_group);
    REQUIRE(run_labeling_max_label(run, 2, 2) < largest);
    RunLoadOptions member_load;
    member_load.ensemble_member = 2;
    const auto want = whole_table_membrane(run, cells, 2, image, options);
    REQUIRE(!want.pair_scores.empty());
    REQUIRE(same_membrane(score_membrane_run(run, cells, member_load, image, options), want));
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("Cell-by-gene counts collected by row groups equal the counts of the molecule table") {
  const auto& f = stream_fixture();
  // The counts of a run from its table of all molecules: per cell a map from gene to molecules.
  auto table_counts = [](const std::string& run) {
    const auto data = load_run_data(run);
    std::vector<std::map<int, std::uint32_t>> by_cell(data.cells.cell_ids.size());
    for (std::size_t i = 0; i < data.transcripts.size(); ++i) {
      by_cell[static_cast<std::size_t>(data.transcripts.cell_index[i])][data.transcripts.gene_index[i]] += 1U;
    }
    return by_cell;
  };
  auto same_as_table = [](const CellGeneCounts& counts, const std::vector<std::map<int, std::uint32_t>>& by_cell) {
    if (counts.n_cells() != by_cell.size() || counts.begin.size() != by_cell.size() ||
        counts.end.size() != by_cell.size()) return false;
    if (counts.gene.size() != counts.count.size() ||
        counts.n_entries() > static_cast<std::int64_t>(counts.gene.size())) return false;
    std::int64_t entries = 0;
    for (const auto& cell : by_cell) entries += static_cast<std::int64_t>(cell.size());
    if (entries != counts.n_entries()) return false;
    for (std::size_t c = 0; c < by_cell.size(); ++c) {
      std::int64_t p = counts.begin[c];
      if (counts.end[c] - p != static_cast<std::int64_t>(by_cell[c].size())) return false;
      for (const auto& [gene, n] : by_cell[c]) {   // a map iterates in ascending gene order
        if (counts.gene[static_cast<std::size_t>(p)] != gene || counts.count[static_cast<std::size_t>(p)] != n) return false;
        ++p;
      }
    }
    return true;
  };

  // A run stored cell by cell in the order of its cell table; the same run
  // with its rows in random order (every cell in many stretches, small row
  // groups); with each cell's rows together but the cells in another
  // order; and, below, with some of those cells split in two.
  const auto ordered = fresh_run_copy("celladmix_counts_ordered");
  const auto shuffled = fresh_run_copy("celladmix_counts_shuffled");
  const auto blocks = fresh_run_copy("celladmix_counts_blocks");
  shuffle_run_molecules(shuffled, 77U, 97);
  shuffle_run_molecules(blocks, 78U, 97, true);
  // ... and with a tenth of the cells split in two stretches, as tiles split them.
  const auto split = fresh_run_copy("celladmix_counts_split");
  shuffle_run_molecules(split, 79U, 97, true, 2);
  // ... and with those cells in three stretches, in row groups small enough
  // that stretches run over the boundary between two row groups.
  const auto split3 = fresh_run_copy("celladmix_counts_split3");
  shuffle_run_molecules(split3, 80U, 23, true, 3);
  {
    // The first three layouts are what they are meant to be.
    auto stretches_and_order = [](const std::string& run) {
      const auto cells = load_run_data(run).transcripts.cell_index;
      std::size_t stretches = cells.empty() ? 0 : 1;
      bool ascending = true;
      for (std::size_t i = 1; i < cells.size(); ++i) {
        if (cells[i] != cells[i - 1]) ++stretches;
        if (cells[i] < cells[i - 1]) ascending = false;
      }
      return std::make_pair(stretches, ascending);
    };
    const std::size_t n_with_molecules = stretches_and_order(ordered.string()).first;
    REQUIRE(stretches_and_order(ordered.string()).second);
    REQUIRE(stretches_and_order(shuffled.string()).first > 5 * n_with_molecules);
    REQUIRE(stretches_and_order(blocks.string()).first == n_with_molecules);
    REQUIRE(!stretches_and_order(blocks.string()).second);
  }
  {
    const auto cells = load_run_data(split.string()).transcripts.cell_index;
    std::map<int, int> stretches_of;
    for (std::size_t i = 0; i < cells.size(); ++i) {
      if (i == 0 || cells[i] != cells[i - 1]) stretches_of[cells[i]] += 1;
    }
    int in_two = 0;
    for (const auto& [cell, n] : stretches_of) {
      REQUIRE(n <= 2);
      if (n == 2) ++in_two;
    }
    REQUIRE(in_two >= 5);
    REQUIRE(in_two * 4 < static_cast<int>(stretches_of.size()));
  }
  {
    // In the last layout a cell lies in three stretches of which one runs
    // over the boundary between two row groups (of 23 rows).
    const auto cells = load_run_data(split3.string()).transcripts.cell_index;
    std::map<int, int> stretches_of;
    std::map<int, bool> over_boundary;
    for (std::size_t i = 0; i < cells.size(); ++i) {
      if (i == 0 || cells[i] != cells[i - 1]) stretches_of[cells[i]] += 1;
      else if (i % 23 == 0) over_boundary[cells[i]] = true;
    }
    int in_three_over_boundary = 0;
    for (const auto& [cell, n] : stretches_of) {
      REQUIRE(n <= 3);
      if (n == 3 && over_boundary[cell]) ++in_three_over_boundary;
    }
    REQUIRE(in_three_over_boundary >= 3);
  }
  for (const auto& dir : {ordered, shuffled, blocks, split, split3}) {
    const std::string run = dir.string();
    const auto want = table_counts(run);
    std::size_t n_entries = 0;
    for (const auto& cell : want) n_entries += cell.size();
    REQUIRE(n_entries > 500);
    for (const int threads : {1, 3}) {
      const CellGeneCounts counts = collect_run_cell_gene_counts(run, threads);
      REQUIRE(same_as_table(counts, want));
      REQUIRE(counts.cell_ids == load_run_cells(run).cell_ids);
      REQUIRE(counts.genes == read_run_manifest(run).genes);
      REQUIRE(counts.cell_x == load_run_cells(run).centroid_x);
      // The count matrix of the accessors: the same entries as double values.
      const CellCountMatrix matrix = collect_run_counts(run, {}, threads);
      REQUIRE(matrix.indptr == cell_row_pointer(counts));
      REQUIRE(static_cast<std::int64_t>(matrix.indices.size()) == counts.n_entries());
      for (std::size_t c = 0; c < want.size(); ++c) {
        std::int64_t p = matrix.indptr[c];
        for (const auto& [gene, n] : want[c]) {
          REQUIRE(matrix.indices[static_cast<std::size_t>(p)] == gene);
          REQUIRE(matrix.values[static_cast<std::size_t>(p)] == static_cast<double>(n));
          ++p;
        }
        REQUIRE(p == matrix.indptr[c + 1]);
      }
      for (std::size_t c = 0; c < want.size(); ++c) {
        std::int64_t total = 0;
        for (const auto& [gene, n] : want[c]) total += n;
        REQUIRE(matrix.transcript_counts[c] == static_cast<int>(total));
      }
      // The compact form made from the matrix is the collected one.
      const CellGeneCounts back = to_cell_gene_counts(matrix);
      REQUIRE(same_as_table(back, want));
    }
  }

  // The sums against sums over the table counts, on one and on four threads.
  {
    const std::string run = shuffled.string();
    const auto want = table_counts(run);
    const CellGeneCounts counts = collect_run_cell_gene_counts(run, 2);
    const int n_cells = static_cast<int>(counts.n_cells());
    const int n_genes = static_cast<int>(counts.n_genes());
    std::vector<int> cells;
    for (int c = 0; c < n_cells; ++c) {
      if (c % 3 != 1) cells.push_back((c * 7) % n_cells);
    }
    cells.push_back(cells.front());                    // a cell listed twice counts twice
    const std::vector<int> genes = {n_genes - 1, 0, 3, 3, 7};   // gene 3 listed twice
    std::vector<double> want_totals(static_cast<std::size_t>(n_cells), 0.0);
    for (int c = 0; c < n_cells; ++c) {
      for (const auto& [gene, n] : want[static_cast<std::size_t>(c)]) want_totals[static_cast<std::size_t>(c)] += n;
    }
    std::vector<double> want_gene(static_cast<std::size_t>(n_genes), 0.0);
    std::vector<double> want_set;
    for (const int c : cells) {
      double in_set = 0.0;
      for (const auto& [gene, n] : want[static_cast<std::size_t>(c)]) {
        want_gene[static_cast<std::size_t>(gene)] += n;
        in_set += static_cast<double>(n) * static_cast<double>(std::count(genes.begin(), genes.end(), gene));
      }
      want_set.push_back(in_set);
    }
    for (const int threads : {1, 4}) {
      REQUIRE(cell_totals(counts, threads) == want_totals);
      REQUIRE(gene_sums_over_cells(counts, cells, threads) == want_gene);
      REQUIRE(gene_set_sums_by_cell(counts, genes, cells, threads) == want_set);
    }
    REQUIRE(gene_sums_over_cells(counts, {}, 2) == std::vector<double>(static_cast<std::size_t>(n_genes), 0.0));
    REQUIRE(gene_set_sums_by_cell(counts, genes, {}, 2).empty());
    REQUIRE(!thrown_message([&] { gene_sums_over_cells(counts, {n_cells}, 1); }).empty());
    REQUIRE(!thrown_message([&] { gene_set_sums_by_cell(counts, {n_genes}, {0}, 1); }).empty());
    REQUIRE(!thrown_message([&] { gene_set_sums_by_cell(counts, {0}, {-1}, 1); }).empty());
  }

  // The counts of the input store, and the refusal of counts that are not whole molecules.
  {
    const std::string store = (f.root / "input_store").string();
    const CellCountMatrix matrix = load_input_store_counts(store);
    // (the count file read on several threads gives the same matrix)
    for (const int threads : {2, 7}) {
      const CellCountMatrix again = load_input_store_counts(store, threads);
      REQUIRE(again.indptr == matrix.indptr);
      REQUIRE(again.indices == matrix.indices);
      REQUIRE(again.values == matrix.values);
      REQUIRE(again.transcript_counts == matrix.transcript_counts);
      REQUIRE(again.cells.cell_ids == matrix.cells.cell_ids);
    }
    const CellGeneCounts counts = collect_store_cell_gene_counts(store);
    REQUIRE(counts.cell_ids == matrix.cells.cell_ids);
    REQUIRE(counts.genes == matrix.genes);
    REQUIRE(cell_row_pointer(counts) == matrix.indptr);
    REQUIRE(counts.n_entries() == static_cast<std::int64_t>(matrix.values.size()));
    {
      // entry by entry, in the order of the matrix of the accessor
      std::vector<std::int32_t> gene;
      std::vector<double> value;
      ordered_entries(counts, gene, value);
      REQUIRE(std::vector<int>(gene.begin(), gene.end()) == matrix.indices);
      REQUIRE(value == matrix.values);
      REQUIRE(counts.cell_x == matrix.cells.centroid_x);
      REQUIRE(counts.cell_y == matrix.cells.centroid_y);
    }
    double total = 0.0;
    for (const double v : matrix.values) total += v;
    const auto totals = cell_totals(counts, 2);
    REQUIRE(std::accumulate(totals.begin(), totals.end(), 0.0) == total);
    CellCountMatrix fractional = matrix;
    fractional.values[0] = 1.5;
    REQUIRE(thrown_message([&] { to_cell_gene_counts(fractional); }).find("whole numbers") != std::string::npos);
    CellCountMatrix stray = matrix;
    stray.indices[0] = static_cast<int>(matrix.genes.size());
    REQUIRE(thrown_message([&] { to_cell_gene_counts(stray); }).find("gene index out of range") != std::string::npos);

    // Unusual rows in the count file of a store. A count of zero is loaded
    // by the accessor as an entry of zero, and the compact form holds the
    // same entry; no sum changes. A gene index outside the genes and a
    // count below zero are loaded by the accessor without a check (sums
    // over such a matrix read outside it, or count molecules negatively):
    // the compact form refuses both.
    const auto rewrite_counts = [&](const std::string& name, int cell, int gene, int count) {
      const auto copy = std::filesystem::temp_directory_path() / ("celladmix_counts_store_" + name);
      std::filesystem::remove_all(copy);
      std::filesystem::copy(store, copy, std::filesystem::copy_options::recursive);
      const auto path = (copy / "cell_gene_counts.parquet").string();
      const auto table = read_parquet(path);
      std::vector<std::shared_ptr<arrow::Array>> arrays;
      for (const std::string column : {"cell_idx", "gene_idx", "count"}) {
        const auto& in = static_cast<const arrow::Int32Array&>(*table->GetColumnByName(column)->chunk(0));
        arrow::Int32Builder b;
        for (std::int64_t i = 0; i < in.length(); ++i) (void)b.Append(in.Value(i));
        (void)b.Append(column == "cell_idx" ? cell : column == "gene_idx" ? gene : count);
        arrays.push_back(b.Finish().ValueOrDie());
      }
      const auto changed = arrow::Table::Make(
          arrow::schema({arrow::field("cell_idx", arrow::int32()), arrow::field("gene_idx", arrow::int32()),
                         arrow::field("count", arrow::int32())}), arrays);
      auto sink = arrow::io::FileOutputStream::Open(path).ValueOrDie();
      REQUIRE(parquet::arrow::WriteTable(*changed, arrow::default_memory_pool(), sink, 64).ok());
      (void)sink->Close();
      return copy;
    };
    const int n_genes = static_cast<int>(matrix.genes.size());
    {
      const auto with_zero = rewrite_counts("zero", 2, 1, 0);
      const CellCountMatrix zero_matrix = load_input_store_counts(with_zero.string());
      // The row added last belongs to an earlier cell: the file is no
      // longer in the order of the cells, and several threads still give
      // the matrix of one.
      const CellCountMatrix zero_again = load_input_store_counts(with_zero.string(), 5);
      REQUIRE(zero_again.indptr == zero_matrix.indptr);
      REQUIRE(zero_again.indices == zero_matrix.indices);
      REQUIRE(zero_again.values == zero_matrix.values);
      const CellGeneCounts zero_counts = collect_store_cell_gene_counts(with_zero.string());
      REQUIRE(zero_matrix.values.size() == matrix.values.size() + 1);
      REQUIRE(std::count(zero_matrix.values.begin(), zero_matrix.values.end(), 0.0) == 1);
      REQUIRE(cell_row_pointer(zero_counts) == zero_matrix.indptr);
      std::vector<std::int32_t> gene;
      std::vector<double> value;
      ordered_entries(zero_counts, gene, value);
      REQUIRE(std::vector<int>(gene.begin(), gene.end()) == zero_matrix.indices);
      REQUIRE(value == zero_matrix.values);
      REQUIRE(cell_totals(zero_counts, 2) == totals);
      std::vector<int> every_cell(counts.n_cells());
      std::iota(every_cell.begin(), every_cell.end(), 0);
      REQUIRE(gene_sums_over_cells(zero_counts, every_cell, 2) == gene_sums_over_cells(counts, every_cell, 2));
      // (the conversion from the accessor's matrix keeps the entry of zero as well)
      REQUIRE(to_cell_gene_counts(zero_matrix).count == zero_counts.count);
      std::filesystem::remove_all(with_zero);
    }
    for (const int gene : {n_genes, n_genes + 3, -1}) {
      const auto with_stray = rewrite_counts("stray_gene", 2, gene, 2);
      REQUIRE(load_input_store_counts(with_stray.string()).indices.size() == matrix.indices.size() + 1);
      REQUIRE(thrown_message([&] { collect_store_cell_gene_counts(with_stray.string()); })
                  .find("gene_idx out of range") != std::string::npos);
      std::filesystem::remove_all(with_stray);
    }
    {
      const auto with_negative = rewrite_counts("negative", 2, 1, -2);
      REQUIRE(load_input_store_counts(with_negative.string()).values.back() < 1e9);   // loaded
      REQUIRE(thrown_message([&] { collect_store_cell_gene_counts(with_negative.string()); })
                  .find("count below zero") != std::string::npos);
      std::filesystem::remove_all(with_negative);
    }
  }

  // A run without molecules: no entries, every sum zero.
  {
    const auto empty = fresh_run_copy("celladmix_counts_empty");
    {
      const auto path = (empty / "molecules.parquet").string();
      const auto table = read_parquet(path);
      auto sink = arrow::io::FileOutputStream::Open(path).ValueOrDie();
      REQUIRE(parquet::arrow::WriteTable(*table->Slice(0, 0), arrow::default_memory_pool(), sink, 64).ok());
      (void)sink->Close();
    }
    for (const int threads : {1, 3}) {
      const CellGeneCounts none = collect_run_cell_gene_counts(empty.string(), threads);
      REQUIRE(none.n_cells() == load_run_cells(empty.string()).cell_ids.size());
      REQUIRE(none.n_cells() > 0);
      REQUIRE(none.n_entries() == 0);
      REQUIRE(none.begin == none.end);
      REQUIRE(cell_row_pointer(none) == std::vector<std::int64_t>(none.n_cells() + 1, 0));
      REQUIRE(cell_totals(none, threads) == std::vector<double>(none.n_cells(), 0.0));
      REQUIRE(gene_sums_over_cells(none, {0, 1}, threads) == std::vector<double>(none.n_genes(), 0.0));
      REQUIRE(gene_set_sums_by_cell(none, {0}, {0, 1}, threads) == std::vector<double>(2, 0.0));
      const CellCountMatrix matrix = collect_run_counts(empty.string(), {}, threads);
      REQUIRE(matrix.indices.empty());
      REQUIRE(matrix.indptr == std::vector<std::int64_t>(none.n_cells() + 1, 0));
    }
    std::filesystem::remove_all(empty);
  }
  std::filesystem::remove_all(split3);
  std::filesystem::remove_all(ordered);
  std::filesystem::remove_all(shuffled);
  std::filesystem::remove_all(blocks);
  std::filesystem::remove_all(split);
}

TEST_CASE("The neighbor counts and nearest distances of cells do not depend on the number of threads") {
  // Cells on a jittered grid with some at the same place, five types and unlabeled cells.
  std::mt19937 rng(101U);
  std::uniform_real_distribution<double> jitter(-3.0, 3.0);
  std::vector<double> x;
  std::vector<double> y;
  std::vector<int> codes;
  for (int i = 0; i < 4000; ++i) {
    x.push_back(10.0 * (i % 80) + jitter(rng));
    y.push_back(10.0 * (i / 80) + jitter(rng));
    codes.push_back(i % 13 == 0 ? -1 : (i * 7 + i / 80) % 5);
  }
  for (int i = 0; i < 40; ++i) {   // duplicates of existing positions
    x.push_back(x[static_cast<std::size_t>(i * 50)]);
    y.push_back(y[static_cast<std::size_t>(i * 50)]);
    codes.push_back(i % 5);
  }
  for (const int k : {1, 15, 240}) {
    const DenseMatrix one = cell_neighbor_type_counts(x, y, codes, 5, k, 1);
    REQUIRE(one.rows() == static_cast<int>(x.size()));
    double total = 0.0;
    for (const double v : one.data()) total += v;
    REQUIRE(total > 0.0);
    for (const int threads : {2, 7}) {
      REQUIRE(cell_neighbor_type_counts(x, y, codes, 5, k, threads).data() == one.data());
    }
    REQUIRE(cell_neighbor_type_counts(x, y, codes, 5, k).data() == one.data());
  }
  const DenseMatrix near = cell_nearest_type_distance(x, y, codes, 6, 1);   // type 5 has no cells
  REQUIRE(std::isinf(near(0, 5)));
  REQUIRE(near(0, 0) >= 0.0);
  for (const int threads : {3, 8}) {
    REQUIRE(cell_nearest_type_distance(x, y, codes, 6, threads).data() == near.data());
  }
}

TEST_CASE("The sampled neighborhood matrix of a store is the one of the table of its cells on any number of threads") {
  const auto& f = stream_fixture();
  const std::string store = (f.root / "input_store").string();
  const auto offsets = load_input_store_cell_offsets(store);
  const auto data = load_input_store_numeric_data(store);   // every molecule, in the order of the store
  const int n_genes = static_cast<int>(data.transcripts.genes.size());
  auto same = [](const SparseRowMatrix& a, const SparseRowMatrix& b) {
    return a.rows() == b.rows() && a.cols() == b.cols() && a.indptr() == b.indptr() &&
        a.indices() == b.indices() && a.values() == b.values();
  };
  const std::vector<std::string> strata(offsets.size(), "all");
  // Samples: a few rows of some cells, about one row of every third cell
  // (cells without sampled rows between the others), and every row.
  for (const int max_rows : {400, 45, 0}) {
    const auto sample = sample_store_training_rows(offsets, strata, max_rows, 7U, 8);
    REQUIRE(!sample.rows.empty());
    for (const int ncv_k : {6, 200}) {   // 200: more than a cell holds
      NcvOptions options;
      options.k = ncv_k + 1;
      options.include_self = true;
      options.within_cell = true;
      options.query_indices.assign(sample.rows.begin(), sample.rows.end());
      const SparseRowMatrix want = build_sparse_ncv_matrix(data.transcripts, options);
      REQUIRE(want.rows() == static_cast<int>(sample.rows.size()));
      REQUIRE(want.values().size() > sample.rows.size());
      // The table builder on several threads.
      for (const int threads : {2, 5}) {
        options.num_threads = threads;
        REQUIRE(same(build_sparse_ncv_matrix(data.transcripts, options), want));
      }
      // The store builder: one range for the whole store, and ranges of a
      // few cells each (so that row groups are shared between ranges and a
      // range runs over several row groups), on one and on several threads.
      for (const auto& [span, gap] : std::vector<std::pair<std::int64_t, std::int64_t>>{{512 * 1024, 32 * 1024}, {300, 40}, {1, 0}}) {
        for (const int threads : {1, 3, 8}) {
          std::int64_t reported = -1;
          const SparseRowMatrix got = build_store_training_ncv(
              store, n_genes, offsets, sample, ncv_k, threads,
              [&](std::int64_t done, std::int64_t) { reported = done; }, span, gap);
          REQUIRE(same(got, want));
          REQUIRE(reported <= static_cast<std::int64_t>(sample.rows.size()));
        }
      }
    }
  }
  // Rows that are not rows of their cells, or out of order, are refused.
  auto sample = sample_store_training_rows(offsets, strata, 45, 7U, 8);
  auto wrong_cell = sample;
  wrong_cell.cells[0] = wrong_cell.cells.back();
  REQUIRE(!thrown_message([&] { build_store_training_ncv(store, n_genes, offsets, wrong_cell, 6, 2); }).empty());
  auto unordered = sample;
  std::swap(unordered.rows[0], unordered.rows[1]);
  std::swap(unordered.cells[0], unordered.cells[1]);
  REQUIRE(!thrown_message([&] { build_store_training_ncv(store, n_genes, offsets, unordered, 6, 2); }).empty());
}

TEST_CASE("A store molecule reader kept open gives the rows of single reads") {
  const auto& f = stream_fixture();
  const std::string store = (f.root / "input_store").string();
  InputStoreMoleculeReader reader(store);
  const InputStoreMoleculeReader second(reader, false);
  InputStoreMoleculeReader other(second, false);
  const std::int64_t n = reader.n_rows();
  REQUIRE(n > 3000);
  REQUIRE(other.n_rows() == n);
  // ranges inside one row group (512 rows), over several, at both ends, empty
  const std::vector<std::pair<std::int64_t, std::int64_t>> ranges = {
      {0, 1}, {0, 512}, {511, 513}, {100, 1900}, {1024, 1536}, {n - 7, n}, {0, n}, {700, 700}};
  for (const auto& [start, end] : ranges) {
    const auto want = load_input_store_molecule_range(store, start, end);
    REQUIRE(static_cast<std::int64_t>(want.size()) == end - start);
    for (auto* r : {&reader, &other}) {
      const auto got = r->read(start, end);
      REQUIRE(got.row_index == want.row_index);
      REQUIRE(got.obs_id == want.obs_id);
      REQUIRE(got.cell_idx == want.cell_idx);
      REQUIRE(got.gene_idx == want.gene_idx);
      REQUIRE(got.x == want.x);
      REQUIRE(got.y == want.y);
      REQUIRE(got.z == want.z);
      REQUIRE(got.qv == want.qv);
      REQUIRE(got.crop_id == want.crop_id);
      const auto positions = r->read_positions(start, end);
      REQUIRE(positions.cell_idx == want.cell_idx);
      REQUIRE(positions.gene_idx == want.gene_idx);
      REQUIRE(positions.x == want.x);
      REQUIRE(positions.y == want.y);
      REQUIRE(positions.z == want.z);
      REQUIRE(positions.row_index.empty());
    }
    if (end > start) {
      REQUIRE(want.row_index.front() == start);
      REQUIRE(want.row_index.back() == end - 1);
    }
  }
  // the rows of the whole file are those of the table of all molecules
  const auto data = load_input_store_numeric_data(store);
  const auto all = reader.read(0, n);
  REQUIRE(all.x == data.transcripts.x);
  REQUIRE(all.gene_idx == data.transcripts.gene_index);
  REQUIRE(!thrown_message([&] { reader.read(5, 2); }).empty());
}

TEST_CASE("A store fit writes the same files on any number of threads") {
  const auto& f = stream_fixture();
  const std::string store = (f.root / "input_store").string();
  auto file_bytes = [](const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  };
  // Fits with molecule blocks of about 700 rows (a dozen blocks, several at
  // a time on several threads) and with the default block; four restarts.
  for (const std::int64_t block_rows : {std::int64_t(700), std::int64_t(512 * 1024)}) {
    std::map<std::string, std::string> first;
    for (const int threads : {1, 2, 7}) {
      BasicPipelineOptions options;
      options.ncv_k = 6;
      options.rank = 4;
      options.graph_k = 4;
      options.nmf_iterations = 40;
      options.nmf_n_runs = 4;
      options.nmf_train_max_rows = 400;
      options.seed = 5U;
      options.num_threads = threads;
      RunStorageOptions storage;
      storage.tile_size = 20.0;
      storage.parquet_row_group_size = 211;
      storage.molecule_block_rows = block_rows;
      RunSourceInfo info;
      info.type = "tabular";
      info.path = (f.root / "molecules.csv").string();
      const auto dir = stream_dir("celladmix_fit_threads_" + std::to_string(block_rows) + "_" + std::to_string(threads));
      run_basic_pipeline_store(store, info, options, storage, dir.string());
      std::map<std::string, std::string> files;
      for (const auto& entry : std::filesystem::recursive_directory_iterator(dir)) {
        if (!entry.is_regular_file() || entry.path().extension() != ".parquet") continue;
        files[std::filesystem::relative(entry.path(), dir).string()] = file_bytes(entry.path());
      }
      REQUIRE(files.count("molecules.parquet") == 1);
      REQUIRE(files.size() >= 4);
      if (threads == 1) {
        first = files;
        // the run with the default block is the run of the fixture
        if (block_rows == 512 * 1024) {
          REQUIRE(files.at("molecules.parquet") == file_bytes(f.run / "molecules.parquet"));
          REQUIRE(files.at("cells.parquet") == file_bytes(f.run / "cells.parquet"));
        } else {
          // the same molecules and labels in other row groups
          const auto small = load_run_data(dir.string());
          const auto whole = load_run_data(f.run.string());
          REQUIRE(small.transcripts.x == whole.transcripts.x);
          REQUIRE(small.labels == whole.labels);
          REQUIRE(files.at("molecules.parquet") != file_bytes(f.run / "molecules.parquet"));
        }
      } else {
        REQUIRE(files.size() == first.size());
        for (const auto& [name, bytes] : files) {
          REQUIRE(first.count(name) == 1);
          if (first.at(name) != bytes) std::cerr << "  [differs between thread counts] " << name << "\n";
          REQUIRE(first.at(name) == bytes);
        }
      }
      std::filesystem::remove_all(dir);
    }
  }
}

