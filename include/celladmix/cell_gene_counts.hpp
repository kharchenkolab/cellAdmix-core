// Molecule counts of cells by genes held in the core, and sums over blocks
// of them.
//
// The admixture audit and its evaluation of a correction need the counts
// only as sums: molecules of a set of genes in each of some cells, and
// molecules of each gene over a set of cells. CellGeneCounts holds the
// counts once, by cell, in 8 bytes per nonzero entry (a 32-bit gene index
// and a 32-bit count; the positions of the cells' first entries are
// 64-bit, so the number of entries is not limited to 2^31), and answers
// these sums on several threads. The entries of a cell lie together, the
// cells in the order in which the molecule file holds them (a corrected run
// is written tile by tile, not in the order of its cell table), so a run
// is counted without a second copy to reorder it. A binding keeps a handle to it and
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
  std::vector<std::int64_t> begin;    // per cell: its first entry in gene and count
  std::vector<std::int64_t> end;      // per cell: one past its last entry (begin == end: no molecules)
  std::vector<std::int32_t> gene;     // gene index of each entry (ascending within a cell for a run)
  std::vector<std::uint32_t> count;   // molecules of the entry (at least 1)

  std::size_t n_cells() const { return cell_ids.size(); }
  std::size_t n_genes() const { return genes.size(); }
  // Nonzero cell-gene entries: the sum of the cells' entries. gene and count
  // can hold more (the stretches of cells that were merged, left unused).
  std::int64_t n_entries() const {
    std::int64_t n = 0;
    for (std::size_t c = 0; c < begin.size(); ++c) n += end[c] - begin[c];
    return n;
  }
  std::int64_t cell_entries(std::size_t cell) const { return end[cell] - begin[cell]; }
};

// The row pointer of the counts as a matrix by cell in the order of the
// cell table (n_cells + 1 positions).
std::vector<std::int64_t> cell_row_pointer(const CellGeneCounts& counts);

// Counts of a run (a fit run or a corrected run) from its molecules.parquet,
// read by row groups on num_threads threads and reduced in row order. Each
// stretch of rows of one cell is turned into sorted (gene, count) entries as
// it is read and stays where it was appended. The stretches of a cell that
// lies in several (the cells that reach over a tile border in a run written
// tile by tile) are merged into entries appended at the end; when such
// cells hold most of the entries (a run in no order of cells), the entries
// are copied once into the order of the cells. No structure per molecule
// is kept.
//   run_path_or_dir: the run directory or its run.json.
CellGeneCounts collect_run_cell_gene_counts(const std::string& run_path_or_dir, int num_threads = 1);

// Counts of an input store, read from its cell_gene_counts.parquet by row
// groups straight into the compact form (the entries of a cell in the
// order of the file, as load_input_store_counts places them).
CellGeneCounts collect_store_cell_gene_counts(const std::string& store_dir);

// The same counts in the compact form, from a count matrix by cell.
// Values must be whole numbers from 1 to 2^32 - 1.
CellGeneCounts to_cell_gene_counts(const CellCountMatrix& counts);

// The counts as a matrix by cell with double values (12 bytes per entry),
// cells in the order of the cell table, as the count accessors return it.
void fill_count_matrix(const CellGeneCounts& counts, CellCountMatrix& out);

// The entries in the order of the cell table: the gene index and the count
// of every entry, cell after cell (for a sparse matrix of a binding).
void ordered_entries(
    const CellGeneCounts& counts,
    std::vector<std::int32_t>& gene,
    std::vector<double>& value);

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

// Where the given genes lie among the entries of the given cells: for each
// listed gene (rows) and listed cell (columns), row-major, the position of
// the cell's entry of that gene among the entries taken cell after cell in
// the order of the cell table (the position of its value in the matrix by
// cell), or -1 where the cell holds no molecule of the gene. Positions are
// 64-bit.
std::vector<std::int64_t> gene_entry_positions(
    const CellGeneCounts& counts,
    const std::vector<int>& genes,
    const std::vector<int>& cells,
    int num_threads = 1);

}  // namespace celladmix
