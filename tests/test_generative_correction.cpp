// The removal of a generative fit held apart from its result and the
// count-level correction as a file: the per-cell sums of the removal in
// both precisions against sums made here, and the file of corrected counts
// written by row groups and read back against the counts less the removal,
// for counts held in the core (in the order of the cells and scattered),
// for the arrays of a matrix with fractional values, for both removals and
// for small and large row groups.

#include "celladmix/cell_gene_counts.hpp"
#include "celladmix/generative.hpp"

#include <random>

#include "generative_fixture.hpp"
#include "test_framework.hpp"

using namespace celladmix;
using namespace celladmix::test;

namespace {

std::filesystem::path correction_dir() {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = std::filesystem::temp_directory_path() /
      ("celladmix_generative_correction_" + std::to_string(tag) + "_" + std::to_string(counter++));
  std::filesystem::remove_all(path);
  std::filesystem::create_directories(path);
  return path;
}

GenerativeOptions correction_options() {
  GenerativeOptions opt;
  opt.neighbor_k = 12;
  opt.near_min_molecules = 2000.0;
  opt.far_min_molecules = 1e18;
  opt.induced_min_excess = 20.0;
  opt.program_min_molecules = 500.0;
  opt.dose_reference_min_molecules = 2000.0;
  opt.em_iterations = 15;
  opt.init_mode = "clusters";
  opt.num_threads = 3;
  return opt;
}

// The counts of the fixture held in the core, with the cells in reverse
// order in the arrays and entries of no cell between them when scattered.
CellGeneCounts held_counts(const GenerativeRunFixture& fx, bool scattered) {
  CellGeneCounts counts;
  counts.cell_ids = fx.cell_ids;
  for (int g = 0; g < fx.n_genes; ++g) counts.genes.push_back("gene_" + std::to_string(g));
  const std::size_t n_cells = fx.cell_ids.size();
  counts.begin.assign(n_cells, 0);
  counts.end.assign(n_cells, 0);
  for (std::size_t k = 0; k < n_cells; ++k) {
    const std::size_t c = scattered ? n_cells - 1 - k : k;
    if (scattered && k % 4 == 0) {
      counts.gene.push_back(1);
      counts.count.push_back(77u);
    }
    counts.begin[c] = static_cast<std::int64_t>(counts.gene.size());
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      counts.gene.push_back(fx.indices[static_cast<std::size_t>(p)]);
      counts.count.push_back(static_cast<std::uint32_t>(fx.values[static_cast<std::size_t>(p)]));
    }
    counts.end[c] = static_cast<std::int64_t>(counts.gene.size());
  }
  return counts;
}

void require_file(const CorrectedCounts& file, const GenerativeRunFixture& fx, const std::vector<double>& values,
                  const std::vector<double>& removed, std::int64_t written) {
  REQUIRE(written == static_cast<std::int64_t>(values.size()));
  REQUIRE(file.cell_ids == fx.cell_ids);
  REQUIRE(static_cast<int>(file.genes.size()) == fx.n_genes);
  REQUIRE(file.genes[3] == "gene_3");
  REQUIRE(file.indptr == std::vector<std::int64_t>(fx.indptr.begin(), fx.indptr.end()));
  REQUIRE(file.indices == std::vector<std::int32_t>(fx.indices.begin(), fx.indices.end()));
  REQUIRE(file.counts == values);
  REQUIRE(file.corrected.size() == values.size());
  double below = 0.0;
  for (std::size_t p = 0; p < values.size(); ++p) {
    REQUIRE(file.corrected[p] == std::max(values[p] - removed[p], 0.0));
    below += file.corrected[p] < values[p] ? 1.0 : 0.0;
  }
  REQUIRE_GT(below, 100.0);
}

}  // namespace

TEST_CASE("The removal held apart from the result gives the per-cell sums of its entries in both precisions") {
  const auto fx = make_generative_run_fixture();
  const auto counts = held_counts(fx, false);
  auto res = fit_generative(counts, fx.x, fx.y, fx.type_codes, fx.n_types, "", "", fx.pairs, {}, {}, {}, correction_options());
  const std::vector<double> removed = res.removed;
  const std::vector<double> strict = res.removed_without_retention;
  const GenerativeRemoval removal = take_removal(res, cell_row_pointer(counts));
  REQUIRE(res.removed.empty());
  REQUIRE(res.removed_without_retention.empty());
  REQUIRE(removal.values(true) == removed);
  REQUIRE(removal.values(false) == strict);
  REQUIRE(removal.n_entries() == static_cast<std::int64_t>(removed.size()));
  REQUIRE(removal.n_cells() == fx.cell_ids.size());
  for (const bool retain : {true, false}) {
    const std::vector<double>& values = retain ? removed : strict;
    std::vector<double> plain(fx.cell_ids.size(), 0.0), extended(fx.cell_ids.size(), 0.0);
    bool differ = false;
    for (std::size_t c = 0; c < fx.cell_ids.size(); ++c) {
      double sum = 0.0;
      long double wide = 0.0L;
      for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
        sum += values[static_cast<std::size_t>(p)];
        wide += values[static_cast<std::size_t>(p)];
      }
      plain[c] = sum;
      extended[c] = static_cast<double>(wide);
      differ = differ || plain[c] != extended[c];
    }
    for (const int threads : {1, 2, 7}) {
      REQUIRE(removal_cell_sums(removal, retain, false, threads) == plain);
      REQUIRE(removal_cell_sums(removal, retain, true, threads) == extended);
    }
    // the two precisions are two different sums: some cell differs in its last digit
    REQUIRE(differ);
  }
  // a copy shares its vectors until one is replaced
  GenerativeRemoval other = removal;
  REQUIRE(other.removed.get() == removal.removed.get());
  other.removed = std::make_shared<std::vector<double>>(removed.size(), 0.0);
  REQUIRE(removal.values(true) == removed);
  REQUIRE(other.removed_without_retention.get() == removal.removed_without_retention.get());
  // a row pointer that does not match the result is refused
  auto again = fit_generative(counts, fx.x, fx.y, fx.type_codes, fx.n_types, "", "", fx.pairs, {}, {}, {}, correction_options());
  bool threw = false;
  try {
    auto pointer = cell_row_pointer(counts);
    pointer.back() += 1;
    take_removal(again, pointer);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  REQUIRE(again.removed == removed);
}

TEST_CASE("The file of corrected counts holds the counts less the removal, written by row groups and read back") {
  const auto fx = make_generative_run_fixture();
  const auto dir = correction_dir();
  for (const bool scattered : {false, true}) {
    const auto counts = held_counts(fx, scattered);
    auto res = fit_generative(counts, fx.x, fx.y, fx.type_codes, fx.n_types, "", "", fx.pairs, {}, {}, {}, correction_options());
    const GenerativeRemoval removal = take_removal(res, cell_row_pointer(counts));
    for (const bool retain : {true, false}) {
      for (const std::int64_t rows : {std::int64_t(700), std::int64_t(1) << 20}) {
        const std::string path = (dir / "corrected.parquet").string();
        const std::int64_t written = write_corrected_counts(counts, removal, retain, path, rows);
        require_file(read_corrected_counts(path), fx, fx.values, removal.values(retain), written);
        REQUIRE(!std::filesystem::exists(path + ".writing"));
      }
    }
    // the two removals differ where the induced share is retained
    REQUIRE(removal.values(true) != removal.values(false));
  }
  // the arrays of a matrix with fractional values
  auto values = fx.values;
  for (std::size_t p = 0; p < values.size(); p += 3) values[p] += 0.25;
  auto res = fit_generative(fx.indptr, fx.indices, values, fx.n_genes, fx.cell_ids, fx.x, fx.y, fx.type_codes, fx.n_types,
                            "", "", fx.pairs, {}, {}, {}, correction_options());
  const std::vector<std::int64_t> indptr(fx.indptr.begin(), fx.indptr.end());
  const GenerativeRemoval removal = take_removal(res, indptr);
  std::vector<std::string> genes;
  for (int g = 0; g < fx.n_genes; ++g) genes.push_back("gene_" + std::to_string(g));
  const GenerativeCountArrays arrays{static_cast<std::int64_t>(fx.cell_ids.size()), indptr.data(), fx.indices.data(), values.data()};
  const std::string path = (dir / "corrected_arrays.parquet").string();
  const std::int64_t written = write_corrected_counts(arrays, genes, fx.cell_ids, removal, true, path, 4096);
  require_file(read_corrected_counts(path), fx, values, removal.values(true), written);

  // a removal of other counts and a file of another kind are refused
  bool threw = false;
  try {
    GenerativeRemoval wrong = removal;
    wrong.row_pointer[1] += 1;
    wrong.row_pointer[2] += 1;
    write_corrected_counts(arrays, genes, fx.cell_ids, wrong, true, path, 4096);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  threw = false;
  const auto run = write_generative_run(fx, dir / "run", MoleculeOrder::ByCell, 4096);
  try {
    read_corrected_counts(run.first);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  std::filesystem::remove_all(dir);
}

TEST_CASE("The file of corrected counts holds cells without counts and the ids of millions of cells") {
  // three million cells with ids of 36 characters (108 MB of ids, more than the footer of a Parquet file is
  // read with), one or two count entries each, and no entry in every thousandth cell, the first and the last
  const std::size_t n_cells = 3000000;
  const int n_genes = 5;
  CellGeneCounts counts;
  for (int g = 0; g < n_genes; ++g) counts.genes.push_back("gene_" + std::to_string(g));
  counts.cell_ids.reserve(n_cells);
  counts.begin.reserve(n_cells);
  counts.end.reserve(n_cells);
  const auto id_of = [](std::size_t c) {
    std::string digits = std::to_string(c);
    return "cell-" + std::string(31 - digits.size(), '0') + digits;
  };
  const auto empty = [&](std::size_t c) { return c % 1000 == 0 || c + 1 == n_cells; };
  for (std::size_t c = 0; c < n_cells; ++c) {
    counts.cell_ids.push_back(id_of(c));
    counts.begin.push_back(static_cast<std::int64_t>(counts.gene.size()));
    if (!empty(c)) {
      counts.gene.push_back(static_cast<std::int32_t>(c % 3));
      counts.count.push_back(static_cast<std::uint32_t>(1 + c % 4));
      if (c % 7 == 0) {
        counts.gene.push_back(4);
        counts.count.push_back(2u);
      }
    }
    counts.end.push_back(static_cast<std::int64_t>(counts.gene.size()));
  }
  REQUIRE(counts.cell_ids[12].size() == 36u);
  GenerativeRemoval removal;
  removal.row_pointer = cell_row_pointer(counts);
  const auto n_entries = static_cast<std::size_t>(removal.n_entries());
  removal.removed = std::make_shared<std::vector<double>>(n_entries);
  removal.removed_without_retention = std::make_shared<std::vector<double>>(n_entries);
  for (std::size_t p = 0; p < n_entries; ++p) {
    (*removal.removed)[p] = 0.125 * static_cast<double>(p % 5);
    (*removal.removed_without_retention)[p] = 0.25 * static_cast<double>(p % 5);
  }
  const auto dir = correction_dir();
  const std::string path = (dir / "corrected_many_cells.parquet").string();
  const std::int64_t written = write_corrected_counts(counts, removal, true, path, std::int64_t(1) << 18);
  REQUIRE(written == static_cast<std::int64_t>(n_entries));
  // the file is far smaller than its ids written once per row would be
  REQUIRE_LT(std::filesystem::file_size(path), std::uintmax_t(400) << 20);
  const CorrectedCounts file = read_corrected_counts(path);
  REQUIRE(file.genes == counts.genes);
  REQUIRE(file.cell_ids == counts.cell_ids);
  REQUIRE(file.indptr == removal.row_pointer);
  REQUIRE(file.indices == counts.gene);
  REQUIRE(file.counts.size() == n_entries);
  REQUIRE(file.indptr[1] == 0);
  REQUIRE(file.indptr[n_cells] == file.indptr[n_cells - 1]);
  bool equal = true;
  for (std::size_t p = 0; p < n_entries && equal; ++p) {
    const double value = static_cast<double>(counts.count[p]);
    equal = file.counts[p] == value && file.corrected[p] == std::max(value - (*removal.removed)[p], 0.0);
  }
  REQUIRE(equal);
  std::filesystem::remove_all(dir);
}
