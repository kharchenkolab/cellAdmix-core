// The tallies the generative model takes from a run's molecule file by row
// groups (tally_run_molecules) against the same tallies made from one table
// of all molecules: the per-cell gene counts outside and inside nuclei and
// the factor tables, for files with and without the nucleus flag, for the
// three ways of counting the compartments, for rows in the order of the
// cells, with cells split over distant stretches and in no order, for small
// and large row groups, on one, two and seven threads. Every comparison is
// for exact equality.

#include "celladmix/run_stream.hpp"

#include <random>

#include "generative_fixture.hpp"
#include "test_framework.hpp"

using namespace celladmix;
using namespace celladmix::test;

namespace {

std::filesystem::path tally_dir() {
  static int counter = 0;
  static const unsigned int tag = std::random_device{}();
  auto path = std::filesystem::temp_directory_path() /
      ("celladmix_generative_tally_" + std::to_string(tag) + "_" + std::to_string(counter++));
  std::filesystem::remove_all(path);
  std::filesystem::create_directories(path);
  return path;
}

// The tallies from all molecules at once, as a fit that holds the whole
// table makes them: a sorted key per molecule, collapsed per cell.
struct TableTally {
  std::vector<std::vector<std::pair<int, std::uint32_t>>> outside, inside;
  std::vector<std::vector<double>> factor_gene;
  std::vector<std::vector<double>> type_factor_gene;   // per type: factors x genes, row-major
  std::vector<std::vector<double>> type_factor_share;  // per type: factors
  int n_factors = 0;
  std::int64_t molecules_outside = 0, molecules_inside = 0;
};

TableTally table_tally(const GenerativeRunFixture& fx, bool nucleus_flag, MoleculeCompartments compartments) {
  const int G = fx.n_genes;
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  TableTally out;
  out.outside.resize(static_cast<std::size_t>(n_cells));
  out.inside.resize(static_cast<std::size_t>(n_cells));
  for (const auto& m : fx.molecules) out.n_factors = std::max(out.n_factors, m.label + 1);
  out.factor_gene.assign(static_cast<std::size_t>(out.n_factors), std::vector<double>(static_cast<std::size_t>(G), 0.0));
  out.type_factor_gene.assign(static_cast<std::size_t>(fx.n_types),
                              std::vector<double>(static_cast<std::size_t>(out.n_factors) * G, 0.0));
  out.type_factor_share.assign(static_cast<std::size_t>(fx.n_types), std::vector<double>(static_cast<std::size_t>(out.n_factors), 0.0));
  const bool count_all = !nucleus_flag || compartments == MoleculeCompartments::Whole;
  const bool split = nucleus_flag && compartments == MoleculeCompartments::Split;
  std::vector<std::int64_t> keys, keys_nuc;
  for (const auto& m : fx.molecules) {
    if (m.run_cell < 0 || m.run_cell >= static_cast<int>(fx.column_of_run_cell.size())) continue;
    const int col = fx.column_of_run_cell[static_cast<std::size_t>(m.run_cell)];
    if (col < 0) continue;
    const int t = fx.type_codes[static_cast<std::size_t>(col)];
    if (m.label >= 0) {
      out.factor_gene[static_cast<std::size_t>(m.label)][static_cast<std::size_t>(m.gene)] += 1.0;
      if (t >= 0) {
        out.type_factor_gene[static_cast<std::size_t>(t)][static_cast<std::size_t>(m.label) * G + m.gene] += 1.0;
        out.type_factor_share[static_cast<std::size_t>(t)][static_cast<std::size_t>(m.label)] += 1.0;
      }
    }
    if (count_all || m.nucleus == 0) keys.push_back(static_cast<std::int64_t>(col) * G + m.gene);
    else if (split) keys_nuc.push_back(static_cast<std::int64_t>(col) * G + m.gene);
  }
  const auto collapse = [&](std::vector<std::int64_t>& ks, std::vector<std::vector<std::pair<int, std::uint32_t>>>& tally) {
    std::sort(ks.begin(), ks.end());
    for (std::size_t i = 0; i < ks.size();) {
      std::size_t j = i;
      while (j < ks.size() && ks[j] == ks[i]) ++j;
      tally[static_cast<std::size_t>(ks[i] / G)].push_back({static_cast<int>(ks[i] % G), static_cast<std::uint32_t>(j - i)});
      i = j;
    }
  };
  out.molecules_outside = static_cast<std::int64_t>(keys.size());
  out.molecules_inside = static_cast<std::int64_t>(keys_nuc.size());
  collapse(keys, out.outside);
  collapse(keys_nuc, out.inside);
  return out;
}

void require_same_entries(const CellGeneEntries& got, const std::vector<std::vector<std::pair<int, std::uint32_t>>>& want) {
  REQUIRE(got.begin.size() == want.size());
  REQUIRE(got.end.size() == want.size());
  std::int64_t n = 0;
  for (std::size_t c = 0; c < want.size(); ++c) {
    REQUIRE(got.end[c] - got.begin[c] == static_cast<std::int64_t>(want[c].size()));
    for (std::size_t e = 0; e < want[c].size(); ++e) {
      const std::size_t p = static_cast<std::size_t>(got.begin[c]) + e;
      REQUIRE(got.gene[p] == want[c][e].first);
      REQUIRE(got.count[p] == want[c][e].second);
    }
    n += static_cast<std::int64_t>(want[c].size());
  }
  REQUIRE(got.n_entries() == n);
}

}  // namespace

TEST_CASE("The molecule tally by row groups equals the tally of the whole table") {
  const auto fx = make_generative_run_fixture();
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  int checked = 0;
  for (const bool flag : {true, false}) {
    for (const auto order : {MoleculeOrder::ByCell, MoleculeOrder::SplitCells, MoleculeOrder::Shuffled}) {
      for (const int rows : {257, 4096, 1 << 20}) {
        const auto dir = tally_dir();
        const auto files = write_generative_run(fx, dir, order, rows, flag);
        for (const auto compartments : {MoleculeCompartments::Whole, MoleculeCompartments::Outside, MoleculeCompartments::Split}) {
          const auto want = table_tally(fx, flag, compartments);
          for (const int threads : {1, 2, 7}) {
            const auto got = tally_run_molecules(files.first, fx.column_of_run_cell, n_cells, fx.type_codes, fx.n_types,
                                                 fx.n_genes, compartments, threads,
                                                 threads == 2 ? static_cast<std::int64_t>(fx.values.size()) : 0);
            REQUIRE(got.n_molecules == static_cast<std::int64_t>(fx.molecules.size()));
            REQUIRE(got.has_nucleus == flag);
            REQUIRE(got.n_factors == want.n_factors);
            REQUIRE(got.molecules_outside == want.molecules_outside);
            REQUIRE(got.molecules_inside == want.molecules_inside);
            require_same_entries(got.outside, want.outside);
            require_same_entries(got.inside, want.inside);
            REQUIRE(got.factor_gene == want.factor_gene);
            REQUIRE(static_cast<int>(got.type_factor_gene.size()) == fx.n_types);
            for (int t = 0; t < fx.n_types; ++t) {
              REQUIRE(got.type_factor_gene[static_cast<std::size_t>(t)].data() == want.type_factor_gene[static_cast<std::size_t>(t)]);
              for (int k = 0; k < want.n_factors; ++k) {
                REQUIRE(got.type_factor_share(t, k) == want.type_factor_share[static_cast<std::size_t>(t)][static_cast<std::size_t>(k)]);
              }
            }
            ++checked;
          }
        }
        std::filesystem::remove_all(dir);
      }
    }
  }
  REQUIRE(checked == 2 * 3 * 3 * 3 * 3);
  // the fixture holds what the cases are about: molecules inside nuclei, cells without molecules, an untyped cell
  const auto want = table_tally(fx, true, MoleculeCompartments::Split);
  REQUIRE_GT(want.molecules_inside, 1000);
  int empty = 0;
  for (const auto& cell : want.outside) empty += cell.empty() ? 1 : 0;
  REQUIRE_GT(empty, 0);
  REQUIRE(std::count(fx.type_codes.begin(), fx.type_codes.end(), -1) > 0);
}

TEST_CASE("The molecule tally refuses a gene outside the genes and a cell outside the cells tallied") {
  auto fx = make_generative_run_fixture();
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  const auto dir = tally_dir();
  const auto files = write_generative_run(fx, dir, MoleculeOrder::ByCell, 4096);
  bool threw = false;
  try {
    tally_run_molecules(files.first, fx.column_of_run_cell, n_cells, fx.type_codes, fx.n_types, fx.n_genes - 1,
                        MoleculeCompartments::Split, 2);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  threw = false;
  try {
    tally_run_molecules(files.first, fx.column_of_run_cell, n_cells - 1,
                        std::vector<int>(fx.type_codes.begin(), fx.type_codes.end() - 1), fx.n_types, fx.n_genes,
                        MoleculeCompartments::Split, 2);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  std::filesystem::remove_all(dir);
}
