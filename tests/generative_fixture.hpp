// A small fitted run for the tests of the generative model: cells of three
// types in vertical bands on a grid, every molecule with its gene, cell,
// factor label and nucleus flag, the counts of cells by genes that follow
// from the molecules, and the run's two Parquet files written in a chosen
// order of rows and size of row groups. Everything is drawn from one
// generator by integer arithmetic, so the fixture is the same on every
// platform. Some cells hold no molecule, some carry no type, one cell of
// the run is absent from the counts, and some molecules lie in no cell.

#pragma once

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <parquet/arrow/writer.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "celladmix/generative.hpp"

namespace celladmix::test {

struct RunMolecule {
  int gene = 0;
  int run_cell = -1;   // cell_idx of the run's cell table; -1: in no cell
  int label = -1;
  int nucleus = 0;
};

struct GenerativeRunFixture {
  int n_genes = 30;
  int n_types = 3;
  // the cells of the count matrix, in its column order
  std::vector<std::string> cell_ids;
  std::vector<double> x, y;
  std::vector<int> type_codes;              // -1 for a cell without a type
  // counts of cells by genes, by cell, genes ascending
  std::vector<int> indptr{0};
  std::vector<int> indices;
  std::vector<double> values;
  // the run: its cell table (in another order than the columns, with one
  // cell more) and its molecules
  std::vector<std::string> run_cell_ids;
  std::vector<int> column_of_run_cell;      // -1 for the cell absent from the counts
  std::vector<RunMolecule> molecules;       // cell after cell, in the order of the columns
  std::vector<GenerativePairSpec> pairs;
};

inline GenerativeRunFixture make_generative_run_fixture() {
  GenerativeRunFixture fx;
  std::mt19937 rng(20261225u);
  const auto draw = [&](unsigned int n) { return static_cast<int>(rng() % n); };
  const int side = 40;
  const int n_cells = side * side;
  // per column the molecules of each gene, outside and inside nuclei, by label
  std::vector<std::vector<RunMolecule>> by_cell(static_cast<std::size_t>(n_cells));
  for (int iy = 0; iy < side; ++iy) {
    for (int ix = 0; ix < side; ++ix) {
      const int c = iy * side + ix;
      fx.cell_ids.push_back("cell_" + std::to_string(c));
      fx.x.push_back(ix * 12.0 + 0.25 * draw(8));
      fx.y.push_back(iy * 12.0 + 0.25 * draw(8));
      const int band = ix < 13 ? 0 : ix < 27 ? 1 : 2;
      const bool untyped = draw(97) == 0;
      fx.type_codes.push_back(untyped ? -1 : band);
      if (draw(61) == 0) continue;          // a cell without molecules
      auto& mols = by_cell[static_cast<std::size_t>(c)];
      // own expression: the ten genes of the band, two programs by row parity
      for (int g = 10 * band; g < 10 * band + 10; ++g) {
        const int level = ((g + iy) % 2 == 0 ? 9 : 4) + draw(5);
        for (int m = 0; m < level; ++m) {
          mols.push_back({g, c, draw(20) == 0 ? -1 : 2 * band + (g + iy) % 2, draw(3) == 0 ? 1 : 0});
        }
      }
      // material of the neighboring bands, falling with the distance to the border
      for (int other = 0; other < 3; ++other) {
        if (other == band || std::abs(other - band) != 1) continue;
        const int border = (other < band) ? (band == 1 ? 13 : 27) : (band == 0 ? 13 : 27);
        const int dist = other < band ? ix - border : border - 1 - ix;
        // (the amount varies from cell to cell around the level of the cell's distance)
        const int dose = (dist == 0 ? 5 : dist == 1 ? 3 : dist == 2 ? 1 : 0) * draw(3);
        for (int g = 10 * other; g < 10 * other + 10; ++g) {
          const int n = (dose * (g % 10 < 3 ? 3 : 1) + draw(2) * (dose > 0 ? 1 : 0)) / 2;
          for (int m = 0; m < n; ++m) {
            mols.push_back({g, c, draw(4) == 0 ? -1 : 2 * other + g % 2, draw(6) == 0 ? 1 : 0});
          }
        }
        // a response of the middle band to the band on its left: one gene of the left band, far above its share
        if (band == 1 && other == 0 && dist <= 1) {
          for (int m = 0; m < 20; ++m) mols.push_back({9, c, 2, 0});
        }
      }
      // a thin background on every gene
      for (int g = 0; g < fx.n_genes; ++g) {
        if (draw(15) == 0) mols.push_back({g, c, -1, draw(2)});
      }
    }
  }
  for (int c = 0; c < n_cells; ++c) {
    std::map<int, int> per_gene;
    for (const auto& m : by_cell[static_cast<std::size_t>(c)]) per_gene[m.gene] += 1;
    for (const auto& [g, n] : per_gene) {
      fx.indices.push_back(g);
      fx.values.push_back(static_cast<double>(n));
    }
    fx.indptr.push_back(static_cast<int>(fx.values.size()));
  }
  // the run's cell table: the columns in reverse, and one cell the counts do not hold at position 5
  for (int c = n_cells - 1; c >= 0; --c) {
    if (static_cast<int>(fx.run_cell_ids.size()) == 5) {
      fx.run_cell_ids.push_back("cell_outside_the_counts");
      fx.column_of_run_cell.push_back(-1);
    }
    fx.run_cell_ids.push_back(fx.cell_ids[static_cast<std::size_t>(c)]);
    fx.column_of_run_cell.push_back(c);
  }
  std::vector<int> run_cell_of_column(static_cast<std::size_t>(n_cells), -1);
  for (std::size_t r = 0; r < fx.column_of_run_cell.size(); ++r) {
    if (fx.column_of_run_cell[r] >= 0) run_cell_of_column[static_cast<std::size_t>(fx.column_of_run_cell[r])] = static_cast<int>(r);
  }
  for (int c = 0; c < n_cells; ++c) {
    for (auto m : by_cell[static_cast<std::size_t>(c)]) {
      m.run_cell = run_cell_of_column[static_cast<std::size_t>(c)];
      fx.molecules.push_back(m);
    }
    if (c % 7 == 0) {
      fx.molecules.push_back({draw(30), -1, draw(6), 0});   // a molecule in no cell
      fx.molecules.push_back({draw(30), 5, draw(6), 1});    // a molecule of the cell the counts do not hold
    }
  }
  for (int s = 0; s < 3; ++s) {
    for (int t = 0; t < 3; ++t) {
      if (std::abs(s - t) != 1) continue;
      GenerativePairSpec pair;
      pair.source_type = s;
      pair.target_type = t;
      for (int g = 10 * s; g < 10 * s + 10; ++g) pair.pool.push_back(g);
      pair.strict = {10 * s, 10 * s + 1, 10 * s + 2};
      fx.pairs.push_back(pair);
    }
  }
  return fx;
}

// How the rows of the molecule file are ordered: cell after cell as the
// fixture holds them; the same with every third cell's rows cut in two
// pieces that lie far apart (cells in two stretches); or in a random order
// (a file in no order of cells).
enum class MoleculeOrder { ByCell, SplitCells, Shuffled };

inline std::vector<RunMolecule> ordered_molecules(const GenerativeRunFixture& fx, MoleculeOrder order) {
  std::vector<RunMolecule> rows = fx.molecules;
  if (order == MoleculeOrder::Shuffled) {
    std::mt19937 rng(99u);
    for (std::size_t i = rows.size(); i > 1; --i) std::swap(rows[i - 1], rows[rng() % i]);
  } else if (order == MoleculeOrder::SplitCells) {
    std::vector<RunMolecule> kept, moved;
    std::size_t first = 0;
    while (first < rows.size()) {
      std::size_t last = first + 1;
      while (last < rows.size() && rows[last].run_cell == rows[first].run_cell) ++last;
      const bool split = rows[first].run_cell >= 0 && rows[first].run_cell % 3 == 0;
      const std::size_t cut = split ? first + (last - first) / 2 : last;
      kept.insert(kept.end(), rows.begin() + static_cast<std::ptrdiff_t>(first), rows.begin() + static_cast<std::ptrdiff_t>(cut));
      moved.insert(moved.end(), rows.begin() + static_cast<std::ptrdiff_t>(cut), rows.begin() + static_cast<std::ptrdiff_t>(last));
      first = last;
    }
    kept.insert(kept.end(), moved.begin(), moved.end());
    rows = std::move(kept);
  }
  return rows;
}

inline std::shared_ptr<arrow::Array> int32_array(const std::vector<int>& values) {
  arrow::Int32Builder builder;
  if (!builder.AppendValues(values).ok()) throw std::runtime_error("fixture: building an integer column failed");
  std::shared_ptr<arrow::Array> out;
  if (!builder.Finish(&out).ok()) throw std::runtime_error("fixture: finishing an integer column failed");
  return out;
}

// Write cells.parquet and molecules.parquet of the fixture into dir and
// return their paths (molecules first). Without the nucleus flag the
// molecule file has no overlaps_nucleus column.
inline std::pair<std::string, std::string> write_generative_run(
    const GenerativeRunFixture& fx, const std::filesystem::path& dir, MoleculeOrder order,
    int row_group_size, bool nucleus_flag = true) {
  std::filesystem::create_directories(dir);
  const auto write = [&](const std::shared_ptr<arrow::Table>& table, const std::string& path, int group) {
    auto sink = arrow::io::FileOutputStream::Open(path).ValueOrDie();
    if (!parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, group).ok()) {
      throw std::runtime_error("fixture: writing " + path + " failed");
    }
  };
  {
    arrow::StringBuilder ids;
    if (!ids.AppendValues(fx.run_cell_ids).ok()) throw std::runtime_error("fixture: cell ids");
    std::shared_ptr<arrow::Array> id_array;
    if (!ids.Finish(&id_array).ok()) throw std::runtime_error("fixture: cell ids");
    std::vector<int> idx(fx.run_cell_ids.size());
    for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = static_cast<int>(i);
    write(arrow::Table::Make(arrow::schema({arrow::field("cell_id", arrow::utf8()), arrow::field("cell_idx", arrow::int32())}),
                             {id_array, int32_array(idx)}),
          (dir / "cells.parquet").string(), 1 << 20);
  }
  const auto rows = ordered_molecules(fx, order);
  std::vector<int> gene, cell, label, nucleus, extra;
  for (const auto& m : rows) {
    gene.push_back(m.gene);
    cell.push_back(m.run_cell);
    label.push_back(m.label);
    nucleus.push_back(m.nucleus);
    extra.push_back(m.gene * 3 + 1);       // a column the fit does not read
  }
  std::vector<std::shared_ptr<arrow::Field>> fields = {
      arrow::field("unused", arrow::int32()), arrow::field("gene_idx", arrow::int32()),
      arrow::field("cell_idx", arrow::int32()), arrow::field("factor_label", arrow::int32())};
  std::vector<std::shared_ptr<arrow::Array>> arrays = {int32_array(extra), int32_array(gene), int32_array(cell), int32_array(label)};
  if (nucleus_flag) {
    fields.push_back(arrow::field("overlaps_nucleus", arrow::int32()));
    arrays.push_back(int32_array(nucleus));
  }
  write(arrow::Table::Make(arrow::schema(fields), arrays), (dir / "molecules.parquet").string(), row_group_size);
  return {(dir / "molecules.parquet").string(), (dir / "cells.parquet").string()};
}

// ---- digests of a fit's result ----

struct ResultDigest {
  std::uint64_t value = 1469598103934665603ull;
  void bytes(const void* data, std::size_t n) {
    const auto* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < n; ++i) {
      value ^= p[i];
      value *= 1099511628211ull;
    }
  }
  void add(double v) { bytes(&v, sizeof v); }
  void add(int v) { const std::int64_t w = v; bytes(&w, sizeof w); }
  void add(const std::vector<double>& v) { add(static_cast<int>(v.size())); if (!v.empty()) bytes(v.data(), v.size() * sizeof(double)); }
  void add(const std::vector<int>& v) { add(static_cast<int>(v.size())); for (const int x : v) add(x); }
  template <class T> void add(const std::vector<std::vector<T>>& v) { add(static_cast<int>(v.size())); for (const auto& x : v) add(x); }
};

// One digest per group of result fields, so that a difference names its group.
inline std::vector<std::pair<std::string, std::uint64_t>> result_digests(const GenerativeResult& res) {
  std::vector<std::pair<std::string, std::uint64_t>> out;
  const auto one = [&](const std::string& name, const auto& fill) {
    ResultDigest d;
    fill(d);
    out.push_back({name, d.value});
  };
  one("removed", [&](ResultDigest& d) { d.add(res.removed); });
  one("removed_without_retention", [&](ResultDigest& d) { d.add(res.removed_without_retention); });
  one("pair_cells", [&](ResultDigest& d) { d.add(res.pair_cells); });
  one("pair_dose", [&](ResultDigest& d) { d.add(res.pair_dose); });
  one("pair_alpha", [&](ResultDigest& d) { d.add(res.pair_alpha); });
  one("pair_rho", [&](ResultDigest& d) { d.add(res.pair_rho); });
  one("pair_induced", [&](ResultDigest& d) { d.add(res.pair_induced); });
  one("ambient_scale", [&](ResultDigest& d) { d.add(res.ambient_scale); });
  one("type_programs", [&](ResultDigest& d) { d.add(res.type_programs); d.add(res.n_programs_used); });
  one("cell_weights", [&](ResultDigest& d) { d.add(res.cell_weights); });
  one("pair_profile", [&](ResultDigest& d) { d.add(res.pair_profile); d.add(res.pair_induced_profile); });
  one("type_ambient_profile", [&](ResultDigest& d) { d.add(res.type_ambient_profile); });
  one("induced", [&](ResultDigest& d) {
    for (const auto& r : res.induced) { d.add(r.pair); d.add(r.gene); d.add(r.excess); d.add(r.expected); d.add(r.z); }
  });
  one("pairs", [&](ResultDigest& d) {
    for (const auto& r : res.pairs) {
      d.add(r.pair); d.add(r.prior_molecules); d.add(r.posterior_molecules); d.add(r.induced_molecules);
      d.add(r.mean_dose_exposed); d.add(r.prior_unexposed_molecules); d.add(r.cross_attributed_molecules);
      d.add(r.prior_strength); d.add(r.nuclear_share);
    }
  });
  one("decisions", [&](ResultDigest& d) {
    d.add(res.factor_alignment); d.add(res.gene_owner); d.add(res.gene_owner2); d.add(res.whole_cell_profiles ? 1 : 0);
    for (const auto& c : res.close_types) { d.add(c.type_a); d.add(c.type_b); d.add(c.tv_distance); }
  });
  return out;
}

}  // namespace celladmix::test
