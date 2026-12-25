// Molecule-level removal from count-level amounts.
//
// A count-level correction (the generative model) says how many molecules
// of each gene to remove from each cell, as a fractional amount. Two
// operations turn such amounts into a keep mask over a run's molecules:
// limiting an existing molecule-level removal (the factor-based cleanup's
// vote) so that no cell and gene loses more than its amount, and drawing a
// removal of exactly the amount at random from each cell's molecules of the
// gene. Both round a fractional amount stochastically (the integer part
// plus one with probability equal to the fraction), so the expected number
// removed equals the amount.
//
// The draw is made per cell and gene from a generator keyed by the seed,
// the cell identifier and the gene name: the key gives the rounding of the
// amount and, molecule after molecule in the order of the molecule file,
// whether the molecule is taken (sequential selection: the molecule at
// rank r of n is taken with probability (k - taken so far) / (n - r), which
// takes exactly k of the n, every subset of k with equal probability). A
// cell and gene therefore loses the same molecules whatever else the file
// holds, however its rows are split into row groups, and on any number of
// threads; the draw is named kCountDraw in the manifest of the run it
// produced.

#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "celladmix/types.hpp"

namespace celladmix {

// Removal amounts per (cell identifier, gene name); entries absent from
// the lists have an amount of zero.
struct CountRemoval {
  std::vector<std::string> cell_ids;
  std::vector<std::string> genes;
  std::vector<double> amounts;
};

struct CountRemovalResult {
  std::vector<bool> keep_mask;
  // The summed fractional amounts over the cells and genes the operation
  // touched, the rounded limits, the molecules restored by a limit (zero
  // for a draw), and the molecules removed in the end.
  double amount_molecules = 0.0;
  std::int64_t limit_molecules = 0;
  std::int64_t restored = 0;
  std::int64_t removed = 0;
};

// Limit a removal to the amounts times scale: within each cell and gene the
// molecules the removal took (keep_mask false) beyond the rounded limit are
// restored, those with the fewest votes first and at random among equal
// votes. votes may be empty (all equal).
CountRemovalResult limit_removal(const TranscriptTable& transcripts,
                                 const std::vector<int>& votes,
                                 const std::vector<bool>& keep_mask,
                                 const CountRemoval& amounts,
                                 double scale,
                                 unsigned int seed);

// Integer codes of a CountRemoval: cell identifiers and gene names coded in
// order of first appearance, and the summed non-negative amount per key
// cell_code * n_genes + gene_code.
struct CountRemovalCodes {
  std::unordered_map<std::string, int> cell_code;
  std::unordered_map<std::string, int> gene_code;
  std::int64_t n_genes = 0;
  std::unordered_map<std::int64_t, double> amount_of;
  // The key of a cell and gene, or -1 when either is absent or the pair
  // has no amount.
  std::int64_t key(const std::string& cell_id, const std::string& gene) const;
};
CountRemovalCodes count_removal_codes(const CountRemoval& amounts);

// The molecules a removal took, for limiting: ascending molecule indices
// out of n_molecules, with their votes (or none) and keys. A key >= 0 is a
// cell and gene with an amount; the other cells and genes carry keys
// -2, -3, ... in order of their first removed molecule.
struct RemovedMolecules {
  std::uint64_t n_molecules = 0;
  std::vector<std::uint64_t> index;
  std::vector<int> votes;
  std::vector<std::int64_t> key;
};

// The limit of limit_removal on the removed molecules alone; restore[p] is
// set for the removed molecules (positions p in removed.index) put back.
// The keep mask that limit_removal returns differs from the original one
// exactly at these molecules.
struct LimitOutcome {
  std::vector<char> restore;
  double amount_molecules = 0.0;
  std::int64_t limit_molecules = 0;
  std::int64_t restored = 0;
};
LimitOutcome limit_removed_molecules(const RemovedMolecules& removed,
                                     const CountRemovalCodes& codes,
                                     double scale,
                                     unsigned int seed);

// The name of the draw, recorded with a run it produced.
inline constexpr const char* kCountDraw = "cell_gene_sequential/1";

// The key of a cell and gene under a seed, from hashes of the cell
// identifier and of the gene name (count_draw_name_hash).
std::uint64_t count_draw_name_hash(const std::string& name);
std::uint64_t count_draw_key(std::uint64_t seed, std::uint64_t cell_hash, std::uint64_t gene_hash);

// The number of molecules a cell and gene loses: the amount rounded at
// random under the key (the integer part, plus one with probability equal
// to the fraction), at most the n molecules it has.
std::uint64_t count_draw_number(std::uint64_t key, double amount, std::uint64_t n);

// Whether the molecule at rank `rank` (from 0, in the order of the molecule
// file) among the n molecules of a cell and gene is taken, when k are to be
// taken and `taken` were taken at the ranks before it.
bool count_draw_takes(std::uint64_t key, std::uint64_t rank, std::uint64_t n, std::uint64_t k, std::uint64_t taken);

// The draw over molecules that arrive in file order: for each molecule its
// group (any identifier of its cell and gene, such as the position of the
// count entry), the group's key, its number of molecules and the number to
// take. A group is remembered only between its first molecule and its last.
class SequentialCountDraw {
 public:
  bool take(std::int64_t group, std::uint64_t key, std::uint64_t n, std::uint64_t k);

 private:
  struct Progress {
    std::uint64_t rank = 0;
    std::uint64_t taken = 0;
  };
  std::unordered_map<std::int64_t, Progress> open_;
};

// A check that the molecules of a table, arriving in any order, number for
// every count entry (a cell and gene) what the counts give for it: one bit
// per entry, and a counter only while an entry has some of its molecules.
class CountEntryCheck {
 public:
  explicit CountEntryCheck(std::int64_t n_entries);
  // One more molecule of an entry whose count is n. False when the entry
  // already had its n molecules: the table holds more than the count.
  bool add(std::int64_t entry, std::uint32_t n);
  // The number of entries that have received exactly their molecules.
  std::int64_t complete() const { return n_complete_; }
  // Whether an entry has received its molecules, and how many it has so far
  // when it has not.
  bool complete(std::int64_t entry) const;
  std::uint32_t partial(std::int64_t entry) const;

 private:
  std::vector<std::uint64_t> done_;
  std::unordered_map<std::int64_t, std::uint32_t> open_;
  std::int64_t n_complete_ = 0;
};

// Remove the rounded amount of every cell and gene, drawn at random from
// the cell's molecules of that gene (all of them when the amount exceeds
// their number), the molecules taken in the order of the table.
CountRemovalResult draw_removal(const TranscriptTable& transcripts,
                                const CountRemoval& amounts,
                                unsigned int seed);

}  // namespace celladmix
