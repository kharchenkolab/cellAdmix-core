// Streaming access to the molecules of a persisted run.
//
// The steps that follow a fit (ensemble member labels, scoring, position
// statistics, cell factor fractions) read molecules.parquet row group by row
// group. Rows and molecule counts are 64-bit throughout; what is held in
// memory is per cell, per block of row groups, or the molecules of the cells
// a score samples. The row groups are decoded on several threads and reduced
// in row order, so floating-point sums are accumulated in the order of the
// rows, exactly as a pass over one table of all molecules would.

#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "celladmix/matrix.hpp"
#include "celladmix/types.hpp"

namespace celladmix {

// --- Limits of tables indexed by int ---

// Largest number of molecules one in-memory molecule table can hold: its
// rows, the within-cell graphs and the spatial index are addressed by int.
inline constexpr std::int64_t kMaxTableMolecules =
    static_cast<std::int64_t>(std::numeric_limits<int>::max());

// Throw when a step that needs n_molecules in one in-memory table cannot
// hold them. `what` names the step and the way around it.
void require_molecule_table_capacity(std::int64_t n_molecules, const std::string& what);

// --- Row arithmetic on row groups (64-bit) ---

// First row of each row group and the total number of rows.
struct RowGroupLayout {
  std::vector<std::int64_t> start;  // one per row group
  std::int64_t n_rows = 0;

  int num_groups() const { return static_cast<int>(start.size()); }
  std::int64_t rows_in(int group) const {
    const std::size_t g = static_cast<std::size_t>(group);
    return (g + 1 < start.size() ? start[g + 1] : n_rows) - start[g];
  }
  // Row group holding a row (0 <= row < n_rows).
  int group_of(std::int64_t row) const;
};

// Layout from the row counts of the groups, in order.
RowGroupLayout make_row_group_layout(const std::vector<std::int64_t>& rows_per_group);

// Row groups that hold at least one row of the given closed row ranges
// [first, last]; ranges with first < 0 are skipped. Ascending, unique.
std::vector<int> row_groups_for_ranges(
    const RowGroupLayout& layout,
    std::vector<std::pair<std::int64_t, std::int64_t>> ranges);

// End (exclusive, relative to the first buffered row) of the next block of
// molecules to label: target_rows rows, extended while the following row
// belongs to the same cell as the one before it. cell_index holds the
// buffered rows; at_end tells that no rows follow them. Returns -1 when more
// rows must be buffered before the end is known.
// scanned (optional, in and out) carries the scan from one call to the next
// while rows are appended to the same buffer: the number of buffered rows
// already found to continue the cell of the target row (0 for a new
// buffer). The scan resumes there, so a cell that spans many appended
// pieces is scanned once and not once per piece. It is set back to 0 when
// an end is returned, since the caller then removes the block from the
// buffer.
std::int64_t label_block_end(
    const std::vector<int>& cell_index,
    std::int64_t target_rows,
    bool at_end,
    std::int64_t* scanned = nullptr);

// Rows per block of molecules when ensemble member labels are computed.
// The value is fixed (4 x 2^20) because on a run whose molecules are not
// stored cell by cell the labels depend on where blocks end. Tests of the
// block logic set CELLADMIX_LABEL_BLOCK_ROWS or call the setter (0 restores
// the default); on runs stored cell by cell, as every fit of an input store
// is, the labels do not depend on it.
std::int64_t label_block_rows();
void set_label_block_rows(std::int64_t rows);

// --- Per-cell summary of the molecule table ---

// Quantities of every cell (rows as in cells.parquet) that the scores and
// the position statistics derive from all molecules of a run.
struct RunCellSummary {
  std::int64_t n_molecules = 0;               // rows of molecules.parquet
  bool has_overlaps_nucleus = false;
  std::vector<std::int64_t> cell_molecules;   // molecules of the cell
  std::vector<std::int64_t> cell_nuclear;     // of them flagged overlaps_nucleus
  std::vector<std::int64_t> first_row;        // first and last row of the cell
  std::vector<std::int64_t> last_row;         // in molecules.parquet; -1 if none
  // Mean molecule position of the cell (0 for a cell without molecules).
  std::vector<double> mean_x;
  std::vector<double> mean_y;
  std::vector<double> mean_z;
  // Relative to the centroid stored in cells.parquet: the largest and the
  // summed distance (x and y) of the cell's molecules.
  std::vector<double> stored_radius;
  std::vector<double> stored_distance_sum;
  // Largest distance (x and y) from the mean molecule position; empty until
  // requested.
  std::vector<double> mean_radius;
  bool from_cache = false;
};

struct RunCellSummaryOptions {
  int num_threads = 1;
  // Also compute mean_radius (a second pass over the coordinates).
  bool mean_radius = false;
  // Reuse and write scores/cell_molecule_summary.parquet, valid for the
  // molecule and cell files it was computed from.
  bool use_cache = true;
};

RunCellSummary run_cell_summary(
    const std::string& run_path_or_dir,
    const RunCellSummaryOptions& options = {});

std::string run_cell_summary_cache_path(const std::string& run_path_or_dir);

// --- Per-cell factor counts under one labeling ---

struct RunCellFactorCounts {
  int n_cells = 0;
  int n_factors = 0;                      // columns: max(largest label + 1, min_factors)
  int max_label = -1;                     // largest label of any molecule
  std::vector<int> counts;                // n_cells x n_factors, row-major
  std::vector<std::int64_t> cell_molecules;  // all molecules of the cell
};

// The largest factor label of any molecule under the run's own labels
// (ensemble_member < 0) or a member's persisted labels: one pass over the
// label column, decoded on num_threads threads. -1 for a run without
// molecules or with labels below zero only.
int run_labeling_max_label(
    const std::string& run_path_or_dir,
    int ensemble_member = -1,
    int num_threads = 1);

// Molecules per cell and factor label under the run's own labels
// (ensemble_member < 0) or a member's persisted labels. Labels below zero
// count toward the cell's molecules only.
RunCellFactorCounts run_cell_factor_counts(
    const std::string& run_path_or_dir,
    int ensemble_member,
    int num_threads = 1,
    int min_factors = 0);

// --- Molecule tallies of the generative model ---

// Which molecules of a cell are tallied apart for the source profiles of
// the generative model, where the molecule file flags the molecules that
// overlap a nucleus (column overlaps_nucleus): every molecule in one tally
// (Whole), the molecules outside the nuclei alone (Outside), or the
// molecules outside and inside the nuclei in two tallies (Split). A file
// without the flag has every molecule in one tally, whatever is asked.
enum class MoleculeCompartments { Whole, Outside, Split };

// Molecules of each gene in each cell, by cell: the entries of cell c are
// gene[begin[c] .. end[c]) with their counts, genes ascending, each gene
// once (8 bytes per entry; the positions are 64-bit).
struct CellGeneEntries {
  std::vector<std::int64_t> begin;
  std::vector<std::int64_t> end;
  std::vector<std::int32_t> gene;
  std::vector<std::uint32_t> count;

  std::int64_t n_entries() const {
    std::int64_t n = 0;
    for (std::size_t c = 0; c < begin.size(); ++c) n += end[c] - begin[c];
    return n;
  }
};

// What the generative model takes from the molecules of a fit run.
struct RunMoleculeTally {
  std::int64_t n_molecules = 0;       // rows of the molecule file
  bool has_nucleus = false;           // the file holds overlaps_nucleus
  int n_factors = 0;                  // largest factor label of any molecule, plus one
  // Per cell (as numbered by cell_of_run_cell) the molecules of each gene:
  // those outside the nuclei, or all molecules (Whole, or no flag), and
  // those inside the nuclei (Split with the flag; otherwise no entries).
  CellGeneEntries outside;
  CellGeneEntries inside;
  std::int64_t molecules_outside = 0;  // molecules tallied in `outside`
  std::int64_t molecules_inside = 0;   // molecules tallied in `inside`
  // Molecules with a factor label (0 or above) in the tallied cells: per
  // factor and gene over all those cells, per type, factor and gene over
  // the cells of each type, and per type and factor.
  std::vector<std::vector<double>> factor_gene;   // n_factors x n_genes
  std::vector<DenseMatrix> type_factor_gene;      // per type: n_factors x n_genes
  DenseMatrix type_factor_share;                  // n_types x n_factors
};

// One pass over the row groups of a run's molecules.parquet, reading only
// gene_idx, cell_idx, factor_label and overlaps_nucleus (when present), on
// num_threads threads, reduced in row order. cell_of_run_cell gives, for
// every cell index of the file, the cell under which its molecules are
// tallied (0 .. n_cells - 1), or -1 to leave them out, as are the molecules
// whose cell index lies outside it; type_of_cell gives each tallied cell's
// type (0 .. n_types - 1, or -1). Every tally is a count of whole molecules,
// so it does not depend on the number of threads or on how the rows of a
// cell are spread over the row groups. No structure per molecule is kept:
// the memory is the entries (8 bytes each), the factor tables, and the row
// groups being decoded. reserve_entries, when positive, reserves room for
// that many entries in each tally (address space that is used only as
// entries are written).
RunMoleculeTally tally_run_molecules(
    const std::string& molecules_parquet,
    const std::vector<int>& cell_of_run_cell,
    int n_cells,
    const std::vector<int>& type_of_cell,
    int n_types,
    int n_genes,
    MoleculeCompartments compartments,
    int num_threads = 1,
    std::int64_t reserve_entries = 0);

// --- Molecules of chosen cells ---

// The molecules of some cells of a run in one table. Rows keep the order of
// molecules.parquet among the cells loaded together; cell indices are those
// of cells.parquet, and source_row is the row in molecules.parquet.
struct CellMoleculeSubset {
  TranscriptTable table;                          // x, y, z, cell_index; cells = all cell ids
  std::vector<int> labels;
  std::vector<std::int64_t> source_row;
  std::vector<std::vector<int>> members_by_cell;  // rows of `table`; empty if not loaded
  std::vector<char> loaded;                       // per cell
};

// Appends the molecules of the cells that are not loaded yet.
using CellMoleculeLoader =
    std::function<void(const std::vector<int>& cells, CellMoleculeSubset& subset)>;

// Loader over a run: reads only the row groups that hold rows of the
// requested cells, on num_threads threads, with the run's own labels or a
// member's. The summary must outlive the loader.
CellMoleculeLoader make_run_cell_molecule_loader(
    const std::string& run_path_or_dir,
    const RunCellSummary& summary,
    int ensemble_member,
    int num_threads);

// --- Ensemble member labels by blocks ---

// Label the molecules of a run under the given member profiles block by
// block and write one ensemble_labels_m<k>.parquet per member, row for row
// with molecules.parquet. `pending` are the members to project and smooth;
// when write_selected is set, the run's own labels are also written as the
// labels of member `selected`. Files are written under temporary names and
// renamed when complete.
void write_ensemble_member_labels(
    const std::string& run_path_or_dir,
    const std::vector<DenseMatrix>& pool,
    const std::vector<int>& pending,
    int selected,
    bool write_selected,
    int num_threads);

// --- Position statistics under several labelings in one pass ---

struct PositionAccumulator {
  std::int64_t n = 0;
  std::int64_t nuclear = 0;
  std::int64_t n_relative = 0;
  double relative_sum = 0.0;
};

// For each requested labeling (-1: the run's own labels, otherwise a member
// with persisted labels) the accumulators per cell-type code and factor
// label; cell_code gives the type code of every cell (-1: left out).
// Distances are relative to the cell's mean distance from the centroid
// stored in cells.parquet (summary.stored_distance_sum / cell_molecules).
std::vector<std::vector<std::vector<PositionAccumulator>>> accumulate_factor_positions(
    const std::string& run_path_or_dir,
    const RunCellSummary& summary,
    const std::vector<int>& cell_code,
    int n_codes,
    const std::vector<int>& labelings,
    int num_threads);

}  // namespace celladmix
