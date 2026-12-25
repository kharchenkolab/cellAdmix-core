// Generative admixture model: per-target-type Poisson mixture over genes.
//
// For each annotated target cell type, the observed molecule counts of each
// cell are modeled as a mixture of the cell's own expression programs,
// contamination from each detected source type (proportional to the source's
// interface-local expression profile, with a per-cell fraction tied to
// the measured exposure dose), an ambient background on the strict genes,
// a sparse induced-expression term on genes whose exposure-linked excess is
// disproportionate to the transfer expectation, and a small uniform floor.
// Each observed count is split among the components in proportion to their
// fitted rates; the removed mass is the contamination + ambient share.
// docs/generative.md describes the model and its validation.

#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "celladmix/matrix.hpp"

namespace celladmix {

struct CellGeneCounts;

struct GenerativeOptions {
  // Contamination fraction: prior strength (pseudo-molecules), cap on the
  // per-cell update relative to the dose prior, and cap on the prior itself.
  // A cell with t molecules weights its own counts by t / (t + strength)
  // against the pair's dose prior. With alpha_prior_strength = 0 (the
  // default) the strength is estimated per pair: a first pass at alpha_strength_start
  // gives each cell's fraction as its counts attribute it, the between-cell
  // variance of that fraction around the prior (net of binomial counting
  // variance) gives the beta prior's pseudo-count, mean(l (1 - l)) /
  // variance - 1, bounded to [alpha_strength_min, alpha_strength_max], and
  // the fit continues with it. A positive value fixes the strength.
  double alpha_prior_strength = 0.0;
  double alpha_strength_start = 10.0;
  double alpha_strength_min = 5.0;
  double alpha_strength_max = 1000.0;
  double alpha_cap = 5.0;
  double lambda_max = 0.6;
  // Ambient tier (strict genes): prior strength and per-cell scale cap.
  double ambient_prior_strength = 300.0;
  double ambient_cap = 5.0;
  // Uniform floor as a fraction of cell content spread over all genes.
  double floor_total = 0.002;
  // Induced-expression screen: deviation threshold in combined-noise units,
  // minimum excess molecules, and the relative profile-uncertainty allowance.
  double induced_z = 8.0;
  double induced_min_excess = 50.0;
  double profile_cv = 0.15;
  // Per-cell induced activity: Gamma prior shape and cap.
  double rho_shape = 2.0;
  double rho_cap = 30.0;
  // Interface-local source profiles: radius (um) and the minimum molecule
  // count below which the radius widens (100 um, then all source cells).
  double near_um = 30.0;
  double near_min_molecules = 30000.0;
  // Which molecules of the bordering source cells form a pair's source
  // profile when the molecule table flags nuclear overlap: "fitted" mixes
  // the profile of the molecules inside nuclei with that of the molecules
  // outside them, with one nuclear share per source type estimated before
  // the fit from the excess of the source's genes in exposed target cells
  // (the mix that best predicts the excess of the type's pairs; pairs with
  // fewer than 50 exposed or 50 unexposed target cells do not contribute,
  // and a type without a contributing pair keeps the outside profile);
  // "outside" counts the molecules outside the nuclear mask only, "whole"
  // all molecules. Without the flag every setting counts all molecules.
  std::string profile_compartment = "fitted";
  // How a pair's source profile treats the genes the target's group owns
  // (the genes at their highest level in that group): "zero" sets them to
  // zero, so that no molecule of such a gene is attributed to the source;
  // "measured" keeps the bordering source cells' level; "unexposed" sets
  // them to the level in the source's cells that have no cell of the
  // target's group among their nearest neighbors, scaled to the bordering
  // profile on the other genes (the source's own level of those genes, free
  // of material received from the target).
  std::string owned_gene_profile = "zero";
  // Source groups: per cell the code of the group its type belongs to, with
  // the number of groups and their names. Empty: every type is its own
  // group. With groups, a pair's source_type is a group code and its
  // target_type a type code; the group acts as the source (exposure,
  // bordering cells, profile, owned genes, dose-response), the type as the
  // target with its own programs, and the genes a group owns are left to
  // the own expression of every type in it. Every typed cell needs a group,
  // and all cells of a type the same one.
  std::vector<int> source_codes;
  int n_source_types = 0;
  std::vector<std::string> source_names;
  // The level at which genes are owned: per cell the code of its ownership
  // group, with the number of groups. Empty: the source groups (the types
  // without source groups). A gene is owned by the ownership group with
  // its highest level; a source or target owns a gene when its cells lie
  // in that group (the two groupings must nest, in either direction).
  std::vector<int> owner_codes;
  int n_owner_types = 0;
  // Gene ownership given from outside: per gene the code of the ownership
  // group that owns it, or -1 for the fit to decide as usual (the group
  // with the gene's highest level). Empty: every gene decided by the fit.
  // Several samples fitted with one ownership, pooled over their profiles,
  // treat each gene alike everywhere; result.gene_owner reports the
  // ownership a fit used.
  std::vector<int> gene_owner;
  // A second owner per gene (-1 none), given with gene_owner: a gene owned
  // by two groups is untouchable in both. Empty: none given.
  std::vector<int> gene_owner2;
  // The fit's own rule may own a gene by two groups: when the group with
  // the second-highest level reaches the highest divided by this margin,
  // the gene is contested and both own it. 1 (the default) keeps one
  // owner per gene; 1.5 says a gene within a factor of 1.5 of its top
  // level in another group belongs to that group too.
  double owner_margin = 1.0;
  // Two source types whose pooled expression profiles lie closer than this
  // total-variation distance are reported as close (result.close_types):
  // two labels of one cell type, to be grouped, or one type made largely
  // of the other's material; the fit treats each one's material in the
  // other as contamination. 0 disables.
  double close_types_tv = 0.15;
  // How the induced-expression screen's selections are shared among the
  // targets of one source group (the finer labels under one audit type):
  // "group" grants a gene selected in one target of the group to the
  // group's other targets for the same source, retaining in each the part
  // of its excess the transfer profile does not explain (selections made
  // so far, so from the previous round and the targets fitted earlier in
  // the round); "cluster" keeps each target's own selections only.
  std::string induced_share = "group";
  // How the source profiles are corrected between outer rounds: "own_share"
  // multiplies the measured profile by the source type's per-gene share of
  // molecules attributed to its own programs in the previous round;
  // "kept_counts" rebuilds the profile from the bordering cells' counted
  // molecules, each cell-gene count weighted by the share the previous
  // round kept in that cell (own, induced and floor), so that the profile
  // is the fitted own expression of the bordering cells.
  std::string profile_update = "own_share";
  // Own-program learning down-weights each cell by
  // 1 / (1 + dose_weight * prior contamination fraction).
  double dose_weight = 20.0;
  // Ambient reference: minimum lateral distance (um) from any source cell
  // and the minimum molecule count for the far-cell estimate; otherwise the
  // level falls back to half the pooled zero-exposure strict rate.
  double far_um = 250.0;
  double far_min_molecules = 20000.0;
  // Expectation-maximization schedule.
  int em_iterations = 40;
  int outer_rounds = 2;
  // Exposure: number of nearest cells defining each pair's dose covariate.
  int neighbor_k = 15;
  // Expression-program initialization from factor-labeled molecules:
  // minimum molecules for a program and the minimum share of a type's
  // molecules for an unaligned factor to join its programs.
  double program_min_molecules = 5000.0;
  double program_share_min = 0.05;
  // Factor-to-type alignment derivation (used when no explicit alignment is
  // supplied): minimum cosine and required margin over the second-best type.
  double align_min_cosine = 0.3;
  double align_margin = 1.15;
  // Component switches: the production configuration has both on. Turning
  // the ambient tier off gives the exposure-permutation control its meaning
  // (an exposure-independent removal would register as power under any
  // permutation); turning the induced term off removes retention.
  bool use_ambient = true;
  bool use_induced = true;
  int num_threads = 1;
  // Expression-program initialization: "factors" uses the run's
  // factor-labeled molecules (requires a molecule table; falls back to
  // pseudobulk without one), "clusters" derives programs by clustering each
  // type's cells with weights favoring lightly dosed cells, "pseudobulk"
  // uses one pooled profile per type. Explicit programs passed to
  // fit_generative override the mode.
  std::string init_mode = "factors";
  int n_programs = 4;
  // Whether the iterations re-estimate the programs' gene profiles; false
  // keeps them at their initialization (for programs supplied from a
  // reference, or to test the fit with known profiles).
  bool update_programs = true;
  unsigned int seed = 1;
  // Dose prior estimation. "marginal" fits each pair's guide-gene content
  // on that source's exposure alone; "joint" fits all pairs of a target
  // type additively on every source's exposure (backfitting of monotone
  // components), so content that a co-located source explains is not
  // credited to the pair. dose_ladder lists neighbor counts (ascending, all
  // above neighbor_k) by which unexposed cells are stratified according to
  // how many nearest neighbors must be inspected before a source cell
  // appears; empty keeps the single unexposed stratum. With a ladder the
  // prior's reference level (where the prior is zero) is the deepest
  // stratum that accumulates dose_reference_min_molecules, as for the
  // audit's ambient reference, and never above the pooled rate of all
  // unexposed strata (the audit's cap);
  // when the unexposed strata together fall short of that minimum, all of
  // them pooled serve as the reference, as without a ladder.
  std::string dose_mode = "joint";
  std::vector<int> dose_ladder{30, 60, 120, 240};
  double dose_reference_min_molecules = 20000.0;
  // A dose-response enters the prior only when the guide-gene content of
  // the exposed cells exceeds the unexposed cells' by this many standard
  // errors (cell-to-cell variation, so heterogeneity beyond Poisson
  // counting widens the error); a monotone fit of a covariate carrying no
  // signal otherwise drifts upward. 0 disables.
  double dose_min_z = 3.0;
  // Control: permute each target cell's spatial covariates (all sources'
  // exposures and ladder strata together) across the type's cells with this
  // seed; 0 leaves them in place.
  unsigned int permute_covariates_seed = 0;
  // Progress reporting: when set, called with a message and the seconds
  // elapsed since the previous message at each stage boundary (spatial
  // covariates, molecule-table preparation, program initialization,
  // interface profiles, and each target type's dose prior, induced-gene
  // screen and expectation-maximization passes),
  // and from within long loops at most every progress_interval_sec seconds.
  // Messages name types by type_names when it holds one name per type code.
  std::function<void(const std::string&, double)> progress;
  double progress_interval_sec = 5.0;
  std::vector<std::string> type_names;
};

// One source -> target pair, from the admixture audit. Gene sets are indices
// into the count matrix rows. guide defaults to pool when empty; a held-out
// evaluation can restrict it (and set excluded_genes) without touching the
// model itself.
struct GenerativePairSpec {
  int source_type = -1;
  int target_type = -1;
  std::vector<int> pool;
  std::vector<int> strict;
  std::vector<int> guide;
  // Optional per-target-cell exposure override, aligned with the cells of
  // the target type in column order. Empty -> computed from positions.
  std::vector<double> exposure;
  // Genes granted to the pair's induced term from outside (the screen's
  // selections in another sample of the same tissue): a granted gene the
  // pair's own screen does not select keeps the part of its excess the
  // transfer profile does not explain, as a gene selected in another
  // target of the source group does under induced_share "group". Empty:
  // the pair's own screen alone.
  std::vector<int> induced_grant;
  // The pair's source profile given from outside (one share per gene,
  // summing to one): used in every round in place of the profile measured
  // on the bordering source cells and its between-round correction, zeroed
  // on the genes the target's group owns like a measured one. Empty: the
  // measured profile. Several samples fitted with one profile per pair,
  // pooled over their fits, remove material of one composition everywhere.
  std::vector<double> profile;
};

struct GenerativeInducedGene {
  int pair = 0;
  int gene = 0;
  double excess = 0.0;
  double expected = 0.0;
  double z = 0.0;
};

struct GenerativePairSummary {
  int pair = 0;
  double prior_molecules = 0.0;
  double posterior_molecules = 0.0;
  double induced_molecules = 0.0;
  double mean_dose_exposed = 0.0;
  // Prior contamination molecules in cells with no source among their
  // neighbor_k nearest (nonzero only with a dose ladder).
  double prior_unexposed_molecules = 0.0;
  // Guide-gene molecules of the pair explained by other sources' exposures
  // under the joint dose fit (zero under the marginal fit).
  double cross_attributed_molecules = 0.0;
  // The prior strength the per-cell fraction was fitted with (the
  // configured value, or the per-pair estimate).
  double prior_strength = 0.0;
  // Share of the source profile taken from the molecules inside nuclei: the
  // source type's estimate under profile_compartment "fitted" with a flagged
  // run, 0 otherwise.
  double nuclear_share = 0.0;
};

// Two source types whose pooled profiles lie within close_types_tv.
struct GenerativeCloseTypes {
  int type_a = -1;
  int type_b = -1;
  double tv_distance = 0.0;
};

struct GenerativeResult {
  // Removed molecule mass on the pattern of the input counts: value p of
  // the result belongs to entry p of the counts taken cell after cell in
  // the order of the cells (value p of the input matrix).
  std::vector<double> removed;
  // The same split with the induced share reallocated to removal, so a
  // correction without retention derives from the fitted model directly.
  std::vector<double> removed_without_retention;
  // Number of expression programs fitted per type.
  std::vector<int> n_programs_used;
  // Per pair: the target cells (columns of the count matrix), the prior
  // contamination fraction from the dose, the fitted per-cell fraction, and
  // the per-cell induced activity.
  std::vector<std::vector<int>> pair_cells;
  std::vector<std::vector<double>> pair_dose;
  std::vector<std::vector<double>> pair_alpha;
  std::vector<std::vector<double>> pair_rho;
  // Per pair per target cell: the fitted induced share of the cell's
  // molecules (the content retained by the induced term).
  std::vector<std::vector<double>> pair_induced;
  // Per cell: fitted ambient scale (zero for cells of types without one).
  std::vector<double> ambient_scale;
  // The fitted components, for instruments that read the model's
  // expectation per cell and gene: per type its expression programs
  // (programs x genes, row-major; empty for a type without pairs), per
  // cell its program weights as fractions of the cell's molecules (empty
  // for cells of a type without pairs), per pair the decontaminated
  // transfer profile and the induced profile (each summing to one over
  // genes; the induced profile is zero without induced genes), and per
  // type the ambient profile (summing to one; zero without an ambient
  // tier). The expectation of a cell at a gene is the cell's total times
  // the sum of its weights by the programs, its pair fractions
  // (pair_alpha) by the transfer profiles, its ambient scale by the
  // ambient profile, its pair induced shares (pair_induced) by the
  // induced profiles, and the uniform floor.
  std::vector<std::vector<double>> type_programs;
  std::vector<std::vector<double>> cell_weights;
  std::vector<std::vector<double>> pair_profile;
  std::vector<std::vector<double>> pair_induced_profile;
  std::vector<std::vector<double>> type_ambient_profile;
  std::vector<GenerativeInducedGene> induced;
  std::vector<GenerativePairSummary> pairs;
  // Pairs of source types (codes of the source level) closer than
  // close_types_tv, nearest first.
  std::vector<GenerativeCloseTypes> close_types;
  // Factor-to-type alignment used for the program initializations
  // (factor index -> type code, -1 unaligned).
  std::vector<int> factor_alignment;
  // Per gene the code of the ownership group that owns it (the level of
  // owner_codes, else the source groups), as the fit used it: given by
  // options.gene_owner or decided by the gene's highest level; and the
  // second owner of a contested gene (-1 none).
  std::vector<int> gene_owner;
  std::vector<int> gene_owner2;
  // True when the source profiles count every molecule of the bordering
  // cells: the run carries no nucleus-overlap flag, or profile_compartment
  // is "whole".
  bool whole_cell_profiles = false;
};

// Fit the model on a fitted run, from the counts held in the core: the fit
// reads each cell's entries where the counts hold them and copies none of
// them, so that what it holds besides the counts is the two removals of the
// result (8 bytes per entry each), the molecule tallies (8 bytes per
// tallied entry, while the source profiles are made), one rate per entry of
// the target type being fitted, and tables per cell and per gene. x, y and
// type_codes are aligned with the cells of the counts (type_codes use -1
// for unannotated cells), whose ids are matched with the run's cell table.
// molecules_parquet may be empty, in which case expression programs are
// initialized from type pseudobulk profiles and transfer profiles from
// whole-cell counts (used by unit tests and runs without factor labels).
// factor_to_type supplies an explicit factor alignment (factor index ->
// type code, -1 unaligned); empty derives it from the data. Explicit
// expression-program initializations may be passed as programs_flat (one
// row per program, row-major over genes) with program_type giving each
// row's type code; empty uses options.init_mode. Positions of entries are
// 64-bit throughout, so the number of entries is not limited to 2^31 - 1.
// The result does not depend on the number of threads.
GenerativeResult fit_generative(
    const CellGeneCounts& counts,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options);

// The counts as the arrays of a sparse matrix by cell (compressed-sparse-
// column form of the gene x cell matrix): indptr with n_cells + 1 positions
// from zero, and per entry its gene index and its value. The arrays are
// read in place.
struct GenerativeCountArrays {
  std::int64_t n_cells = 0;
  const std::int64_t* indptr = nullptr;
  const std::int32_t* indices = nullptr;
  const double* values = nullptr;
};

// The same fit from the arrays of a sparse matrix, for counts that exist
// only as a matrix (an audit built from one; values need not be whole
// numbers). cell_ids are the column names used to match the run's cell
// table; x, y, type_codes are aligned with the columns. Value p of each
// removal aligns with value p of the matrix. The values of a matrix of
// whole counts and the same counts held in the core give the same result,
// bit for bit, when the entries of every cell are in the same order.
GenerativeResult fit_generative(
    const GenerativeCountArrays& counts,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options);

// The arrays given as vectors, with the row pointer in 64 or in 32 bits.
GenerativeResult fit_generative(
    const std::vector<std::int64_t>& counts_indptr,
    const std::vector<int>& counts_indices,
    const std::vector<double>& counts_values,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options);
GenerativeResult fit_generative(
    const std::vector<int>& counts_indptr,
    const std::vector<int>& counts_indices,
    const std::vector<double>& counts_values,
    int n_genes,
    const std::vector<std::string>& cell_ids,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<int>& type_codes,
    int n_types,
    const std::string& molecules_parquet,
    const std::string& cells_parquet,
    const std::vector<GenerativePairSpec>& pairs,
    const std::vector<int>& factor_to_type,
    const std::vector<double>& programs_flat,
    const std::vector<int>& program_type,
    const GenerativeOptions& options);

// The two removals of a fit held apart from the rest of its result, for a
// binding that keeps them in the core: 8 bytes per count entry each, at the
// entries' positions among the entries taken cell after cell in the order
// of the cells (row_pointer gives each cell's first position, n_cells + 1
// of them). A binding holds a handle, receives sums, and gets a vector only
// when asked. The two vectors are shared between copies, so a model derived
// from another one (responses retained in one removal) holds only the
// vector that differs.
struct GenerativeRemoval {
  std::vector<std::int64_t> row_pointer;
  std::shared_ptr<std::vector<double>> removed;                     // the induced share retained
  std::shared_ptr<std::vector<double>> removed_without_retention;   // the induced share removed too

  const std::vector<double>& values(bool retain_induced) const {
    return retain_induced ? *removed : *removed_without_retention;
  }
  std::int64_t n_entries() const { return row_pointer.empty() ? 0 : row_pointer.back(); }
  std::size_t n_cells() const { return row_pointer.empty() ? 0 : row_pointer.size() - 1; }
};

// Move the two removals out of a result (which is left without them) into
// a GenerativeRemoval with the row pointer of the counts the fit read:
// cell_row_pointer(counts) for counts held in the core, the row pointer of
// the matrix otherwise.
GenerativeRemoval take_removal(GenerativeResult& result, std::vector<std::int64_t> row_pointer);

// Per cell, the sum of a removal over the cell's entries, added in the
// order of the entries. The entries are fractional, so the order and the
// precision of the accumulator decide the last digits: with
// extended_precision the sum of a cell is accumulated in long double and
// rounded once (the sum R's sum() gives), otherwise in double (the sum of
// numpy.bincount). Each cell is summed on its own, so the result does not
// depend on the number of threads.
std::vector<double> removal_cell_sums(
    const GenerativeRemoval& removal,
    bool retain_induced,
    bool extended_precision = false,
    int num_threads = 1);

// --- The count-level correction as a file ---
//
// The corrected count of an entry is its count less its removal, never
// below zero. write_corrected_counts writes these fractional counts to one
// Parquet file by row groups, without a matrix: one row per nonzero count
// entry, cell after cell in the order of the cells, with the columns
// cell_idx and gene_idx (32-bit positions among the cells and genes),
// cell_id (the id of the cell), count (the count before the correction)
// and corrected. A cell without counts has one row with empty gene_idx,
// count and corrected. The names of the genes are stored in the footer of
// the file and the ids of the cells in their column (each row group holds
// the ids of its cells once), so that the file is read without the run it
// came from and holds any number of cells. Returns the number of count
// entries written.
std::int64_t write_corrected_counts(
    const CellGeneCounts& counts,
    const GenerativeRemoval& removal,
    bool retain_induced,
    const std::string& path,
    std::int64_t rows_per_group = std::int64_t(1) << 20);

// The same file for counts that exist as the arrays of a sparse matrix.
std::int64_t write_corrected_counts(
    const GenerativeCountArrays& counts,
    const std::vector<std::string>& genes,
    const std::vector<std::string>& cell_ids,
    const GenerativeRemoval& removal,
    bool retain_induced,
    const std::string& path,
    std::int64_t rows_per_group = std::int64_t(1) << 20);

// A file of corrected counts read back: the genes and cells, and the
// entries as the arrays of a sparse matrix by cell, with the corrected
// values and the counts before the correction.
struct CorrectedCounts {
  std::vector<std::string> genes;
  std::vector<std::string> cell_ids;
  std::vector<std::int64_t> indptr;     // n_cells + 1
  std::vector<std::int32_t> indices;    // gene of each entry
  std::vector<double> corrected;
  std::vector<double> counts;
};

// Read a file written by write_corrected_counts, row group by row group.
CorrectedCounts read_corrected_counts(const std::string& path);

// The row ranges over which the fit sums the cells of a target type: about
// 65,536 nonzero counts each, at most 64, as boundaries (the first row of
// each range, then n), from the type's row pointer over its entries (64-bit
// positions). They depend on the data alone, so the sums reduced range by
// range in order are the same for any number of threads. Exposed for tests.
std::vector<int> generative_row_chunks(const std::vector<std::int64_t>& rowptr, int n);

// Weighted pool-adjacent-violators: monotone non-decreasing fit of y with
// weights w. Exposed for tests.
std::vector<double> pava_increasing(
    const std::vector<double>& y, const std::vector<double>& w);

// Additive model of a rate on several ordered covariates, each entering
// through a monotone non-decreasing component that is zero at its
// reference level (values below the reference are clipped to zero), fitted
// by backfitting with weighted pool-adjacent-violators steps. y and w are
// per-row rates and weights; strata[c][i] is row i's level index on
// covariate c (0 .. n_levels[c]-1); reference[c] is covariate c's reference
// level. Exposed for tests.
struct AdditiveIsotonicFit {
  double intercept = 0.0;
  std::vector<std::vector<double>> components;  // per covariate, per level
  int cycles = 0;
};
// cap_upto[c] (optional; -1 to skip) names the last level of a span of
// low levels whose weighted mean fit also bounds the reference level from
// above: the component is zero at the smaller of the fit at the reference
// level and that mean, so a reference level whose rate exceeds its span's pooled
// rate cannot lower the component (the audit's rule for its reference).
AdditiveIsotonicFit additive_isotonic_fit(
    const std::vector<double>& y,
    const std::vector<double>& w,
    const std::vector<std::vector<int>>& strata,
    const std::vector<int>& n_levels,
    const std::vector<int>& reference,
    int max_cycles = 100,
    double tol = 1e-10,
    const std::vector<int>& cap_upto = {});

}  // namespace celladmix
