// Sums over blocks of the compact cell-by-gene counts, and conversions
// between the compact form and the count matrix of the accessors. The run
// collector lives with the other row-group passes (run_stream.cpp), the
// store collector with the store's readers (input_store.cpp).

#include "celladmix/cell_gene_counts.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "celladmix/clustering.hpp"
#include "celladmix/input_store.hpp"
#include "celladmix/parallel.hpp"

namespace celladmix {

namespace {

// Cells handed to a thread at a time: enough entries per chunk that the
// hand-out costs nothing next to the sums.
constexpr int kCellChunk = 256;

int checked_index(int index, std::size_t size, const char* what) {
  if (index < 0 || static_cast<std::size_t>(index) >= size) {
    throw std::runtime_error(std::string(what) + " index out of range for the counts");
  }
  return index;
}

}  // namespace

CellGeneCounts to_cell_gene_counts(const CellCountMatrix& counts) {
  CellGeneCounts out;
  out.cell_ids = counts.cells.cell_ids;
  out.genes = counts.genes;
  out.cell_x = counts.cells.centroid_x;
  out.cell_y = counts.cells.centroid_y;
  std::vector<std::int64_t> indptr = counts.indptr;
  if (indptr.empty()) indptr.assign(out.cell_ids.size() + 1, 0);
  if (indptr.size() != out.cell_ids.size() + 1) {
    throw std::runtime_error("count matrix row pointer does not match its cells");
  }
  out.begin.assign(indptr.begin(), indptr.end() - 1);
  out.end.assign(indptr.begin() + 1, indptr.end());
  out.gene.reserve(counts.indices.size());
  out.count.reserve(counts.values.size());
  for (std::size_t i = 0; i < counts.indices.size(); ++i) {
    const double value = counts.values[i];
    // (an entry of zero is kept as it is)
    if (!(value >= 0.0) || value > static_cast<double>(std::numeric_limits<std::uint32_t>::max()) ||
        value != std::floor(value)) {
      throw std::runtime_error("cell-by-gene counts must be whole numbers of molecules");
    }
    if (counts.indices[i] < 0 || static_cast<std::size_t>(counts.indices[i]) >= out.genes.size()) {
      throw std::runtime_error("gene index out of range in the count matrix");
    }
    out.gene.push_back(static_cast<std::int32_t>(counts.indices[i]));
    out.count.push_back(static_cast<std::uint32_t>(value));
  }
  return out;
}

std::vector<std::int64_t> cell_row_pointer(const CellGeneCounts& counts) {
  std::vector<std::int64_t> indptr(counts.n_cells() + 1, 0);
  for (std::size_t c = 0; c < counts.n_cells(); ++c) indptr[c + 1] = indptr[c] + counts.cell_entries(c);
  return indptr;
}

void ordered_entries(
    const CellGeneCounts& counts,
    std::vector<std::int32_t>& gene,
    std::vector<double>& value) {
  gene.clear();
  value.clear();
  gene.reserve(counts.gene.size());
  value.reserve(counts.count.size());
  for (std::size_t c = 0; c < counts.n_cells(); ++c) {
    for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
      gene.push_back(counts.gene[static_cast<std::size_t>(p)]);
      value.push_back(static_cast<double>(counts.count[static_cast<std::size_t>(p)]));
    }
  }
}

void fill_count_matrix(const CellGeneCounts& counts, CellCountMatrix& out) {
  out.indptr = cell_row_pointer(counts);
  std::vector<std::int32_t> gene;
  ordered_entries(counts, gene, out.values);
  out.indices.assign(gene.begin(), gene.end());
}

std::vector<double> cell_totals(const CellGeneCounts& counts, int num_threads) {
  const int n_cells = static_cast<int>(counts.n_cells());
  std::vector<double> out(counts.n_cells(), 0.0);
  parallelize_on_demand(std::max(1, num_threads), n_cells, kCellChunk * 16, [&](int, int start, int length) {
    for (int c = start; c < start + length; ++c) {
      std::int64_t total = 0;
      for (std::int64_t p = counts.begin[static_cast<std::size_t>(c)];
           p < counts.end[static_cast<std::size_t>(c)]; ++p) {
        total += counts.count[static_cast<std::size_t>(p)];
      }
      out[static_cast<std::size_t>(c)] = static_cast<double>(total);
    }
  });
  return out;
}

std::vector<double> gene_sums_over_cells(
    const CellGeneCounts& counts,
    const std::vector<int>& cells,
    int num_threads) {
  const std::size_t n_genes = counts.n_genes();
  const int n = static_cast<int>(cells.size());
  const int workers = std::max(1, std::min(std::max(1, num_threads), n / kCellChunk + 1));
  // One integer accumulator per thread, added up at the end: the sums are
  // whole numbers, so the order of addition does not matter.
  std::vector<std::vector<std::int64_t>> acc(static_cast<std::size_t>(workers));
  parallelize_on_demand(workers, n, kCellChunk, [&](int worker, int start, int length) {
    auto& sums = acc[static_cast<std::size_t>(worker)];
    if (sums.empty()) sums.assign(n_genes, 0);
    for (int i = start; i < start + length; ++i) {
      const std::size_t c = static_cast<std::size_t>(
          checked_index(cells[static_cast<std::size_t>(i)], counts.n_cells(), "cell"));
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        sums[static_cast<std::size_t>(counts.gene[static_cast<std::size_t>(p)])] +=
            counts.count[static_cast<std::size_t>(p)];
      }
    }
  });
  std::vector<double> out(n_genes, 0.0);
  std::vector<std::int64_t> total(n_genes, 0);
  for (const auto& sums : acc) {
    for (std::size_t g = 0; g < sums.size(); ++g) total[g] += sums[g];
  }
  for (std::size_t g = 0; g < n_genes; ++g) out[g] = static_cast<double>(total[g]);
  return out;
}

std::vector<double> gene_set_sums_by_cell(
    const CellGeneCounts& counts,
    const std::vector<int>& genes,
    const std::vector<int>& cells,
    int num_threads) {
  // How many times each gene is listed (0 for the genes outside the set).
  std::vector<std::uint32_t> listed(counts.n_genes(), 0);
  for (const int g : genes) listed[static_cast<std::size_t>(checked_index(g, counts.n_genes(), "gene"))] += 1;
  for (const int c : cells) checked_index(c, counts.n_cells(), "cell");
  const int n = static_cast<int>(cells.size());
  std::vector<double> out(cells.size(), 0.0);
  parallelize_on_demand(std::max(1, num_threads), n, kCellChunk, [&](int, int start, int length) {
    for (int i = start; i < start + length; ++i) {
      const std::size_t c = static_cast<std::size_t>(cells[static_cast<std::size_t>(i)]);
      std::int64_t sum = 0;
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        const std::uint32_t times = listed[static_cast<std::size_t>(counts.gene[static_cast<std::size_t>(p)])];
        if (times != 0) sum += static_cast<std::int64_t>(times) * counts.count[static_cast<std::size_t>(p)];
      }
      out[static_cast<std::size_t>(i)] = static_cast<double>(sum);
    }
  });
  return out;
}

std::vector<std::int64_t> gene_entry_positions(
    const CellGeneCounts& counts,
    const std::vector<int>& genes,
    const std::vector<int>& cells,
    int num_threads) {
  // the row of each listed gene (-1 for the genes not listed; a gene listed twice keeps its first row)
  std::vector<int> row_of_gene(counts.n_genes(), -1);
  for (std::size_t r = genes.size(); r-- > 0;) {
    row_of_gene[static_cast<std::size_t>(checked_index(genes[r], counts.n_genes(), "gene"))] = static_cast<int>(r);
  }
  for (const int c : cells) checked_index(c, counts.n_cells(), "cell");
  const std::vector<std::int64_t> pointer = cell_row_pointer(counts);
  const std::size_t n = cells.size();
  std::vector<std::int64_t> out(genes.size() * n, -1);
  parallelize_on_demand(std::max(1, num_threads), static_cast<int>(n), kCellChunk, [&](int, int start, int length) {
    for (int i = start; i < start + length; ++i) {
      const std::size_t c = static_cast<std::size_t>(cells[static_cast<std::size_t>(i)]);
      for (std::int64_t p = counts.begin[c]; p < counts.end[c]; ++p) {
        const int row = row_of_gene[static_cast<std::size_t>(counts.gene[static_cast<std::size_t>(p)])];
        if (row >= 0) out[static_cast<std::size_t>(row) * n + static_cast<std::size_t>(i)] = pointer[c] + (p - counts.begin[c]);
      }
    }
  });
  // a gene listed more than once has the positions of its first row in every row
  for (std::size_t r = 0; r < genes.size(); ++r) {
    const std::size_t first = static_cast<std::size_t>(row_of_gene[static_cast<std::size_t>(genes[r])]);
    if (first != r) std::copy(out.begin() + static_cast<std::ptrdiff_t>(first * n), out.begin() + static_cast<std::ptrdiff_t>((first + 1) * n), out.begin() + static_cast<std::ptrdiff_t>(r * n));
  }
  return out;
}

}  // namespace celladmix
