// Molecule counts of cells by genes held in the core, and sums over blocks
// of them.
//
// The admixture audit and its evaluation of a correction need the counts
// only as sums: molecules of a set of genes in each of some cells, and
// molecules of each gene over a set of cells. CellGeneCounts holds the
// counts once, by cell, in 8 bytes per nonzero entry (a 32-bit gene index
// and a 32-bit count; the positions of the cells' first entries are
// 64-bit, so the number of entries is not limited to 2^31), and answers
// these sums on several threads. A binding keeps a handle to it and
// receives vectors per cell or per gene; neither binding has to hold the
// matrix. The counts are whole molecules and the sums are accumulated as
// integers, so a sum does not depend on the order in which entries are
// added or on the number of threads, and equals the sum a sparse matrix
// of the same counts gives.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace celladmix {

struct CellCountMatrix;

struct CellGeneCounts {
  std::vector<std::string> cell_ids;  // one per cell, in the order of the run or store
  std::vector<std::string> genes;     // one per gene
  std::vector<double> cell_x;         // centroid of each cell (empty when not read)
  std::vector<double> cell_y;
  std::vector<std::int64_t> indptr;   // n_cells + 1 positions into gene and count
  std::vector<std::int32_t> gene;     // gene index of each entry, ascending within a cell
  std::vector<std::uint32_t> count;   // molecules of the entry (at least 1)

  std::size_t n_cells() const { return cell_ids.size(); }
  std::size_t n_genes() const { return genes.size(); }
  std::int64_t n_entries() const { return indptr.empty() ? 0 : indptr.back(); }
};

// Counts of a run (a fit run or a corrected run) from its molecules.parquet,
// read by row groups on num_threads threads and reduced in row order. Each
// stretch of rows of one cell is turned into sorted (gene, count) entries as
// it is read; a cell whose molecules lie in several stretches (a run not
// stored cell by cell) has them merged at the end. No structure per
// molecule is kept.
//   run_path_or_dir: the run directory or its run.json.
CellGeneCounts collect_run_cell_gene_counts(const std::string& run_path_or_dir, int num_threads = 1);

// Counts of an input store (its cell_gene_counts.parquet).
CellGeneCounts collect_store_cell_gene_counts(const std::string& store_dir);

// The same counts in the compact form, from a count matrix by cell.
// Values must be whole numbers from 1 to 2^32 - 1.
CellGeneCounts to_cell_gene_counts(const CellCountMatrix& counts);

// The counts as a matrix by cell with double values (12 bytes per entry),
// as the count accessors return it.
void fill_count_matrix(const CellGeneCounts& counts, CellCountMatrix& out);

// Molecules of each cell.
std::vector<double> cell_totals(const CellGeneCounts& counts, int num_threads = 1);

// Molecules of each gene summed over the given cells (cell indices; a cell
// listed twice counts twice). One value per gene.
std::vector<double> gene_sums_over_cells(
    const CellGeneCounts& counts,
    const std::vector<int>& cells,
    int num_threads = 1);

// Molecules of the given genes (gene indices; a gene listed twice counts
// twice) in each of the given cells. One value per listed cell, in the
// order given.
std::vector<double> gene_set_sums_by_cell(
    const CellGeneCounts& counts,
    const std::vector<int>& genes,
    const std::vector<int>& cells,
    int num_threads = 1);

}  // namespace celladmix
