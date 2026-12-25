#include "celladmix/count_removal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_map>

namespace celladmix {

namespace {

std::string molecule_cell(const TranscriptTable& t, std::size_t i) {
  if (!t.cell_index.empty() && t.cell_index[i] >= 0 &&
      static_cast<std::size_t>(t.cell_index[i]) < t.cells.size()) {
    return t.cells[static_cast<std::size_t>(t.cell_index[i])];
  }
  return t.orig_cell_id[i];
}

std::string molecule_gene(const TranscriptTable& t, std::size_t i) {
  if (!t.gene_key.empty()) return t.gene_key[i];
  return t.genes[static_cast<std::size_t>(t.gene_index[i])];
}

// The amount of every molecule's cell and gene (negative when absent).
std::vector<double> molecule_amounts(const TranscriptTable& t, const CountRemovalCodes& codes,
                                     std::vector<std::int64_t>& key_of) {
  const std::size_t n = t.size();
  std::vector<double> out(n, -1.0);
  key_of.assign(n, -1);
  for (std::size_t i = 0; i < n; ++i) {
    const std::int64_t key = codes.key(molecule_cell(t, i), molecule_gene(t, i));
    if (key < 0) continue;
    out[i] = codes.amount_of.find(key)->second;
    key_of[i] = key;
  }
  return out;
}

// A bit per molecule with the rank of every set bit (its position among the
// set bits), for the removed molecules of a limit.
class RankedBits {
 public:
  RankedBits(std::uint64_t n, const std::vector<std::uint64_t>& ascending)
      : words_(static_cast<std::size_t>((n + 63) / 64), 0ULL),
        prefix_(words_.size() + 1, 0ULL) {
    for (const auto i : ascending) {
      words_[static_cast<std::size_t>(i / 64)] |= 1ULL << (i % 64);
    }
    for (std::size_t w = 0; w < words_.size(); ++w) {
      prefix_[w + 1] = prefix_[w] + static_cast<std::uint64_t>(__builtin_popcountll(words_[w]));
    }
  }
  bool test(std::uint64_t i) const {
    return ((words_[static_cast<std::size_t>(i / 64)] >> (i % 64)) & 1ULL) != 0ULL;
  }
  std::uint64_t rank(std::uint64_t i) const {
    const std::size_t w = static_cast<std::size_t>(i / 64);
    const std::uint64_t below =
        (i % 64) == 0 ? 0ULL : (words_[w] & ((1ULL << (i % 64)) - 1ULL));
    return prefix_[w] + static_cast<std::uint64_t>(__builtin_popcountll(below));
  }

 private:
  std::vector<std::uint64_t> words_;
  std::vector<std::uint64_t> prefix_;
};

std::int64_t rounded(double amount, std::mt19937_64& rng) {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const double base = std::floor(amount);
  return static_cast<std::int64_t>(base) + (unit(rng) < amount - base ? 1 : 0);
}

}  // namespace

CountRemovalCodes count_removal_codes(const CountRemoval& a) {
  if (a.cell_ids.size() != a.genes.size() || a.genes.size() != a.amounts.size()) {
    throw std::runtime_error("count removal: cell_ids, genes and amounts must have equal length");
  }
  CountRemovalCodes codes;
  for (const auto& c : a.cell_ids) codes.cell_code.emplace(c, static_cast<int>(codes.cell_code.size()));
  for (const auto& g : a.genes) codes.gene_code.emplace(g, static_cast<int>(codes.gene_code.size()));
  codes.n_genes = static_cast<std::int64_t>(codes.gene_code.size());
  codes.amount_of.reserve(a.amounts.size() * 2);
  for (std::size_t r = 0; r < a.amounts.size(); ++r) {
    const std::int64_t key = static_cast<std::int64_t>(codes.cell_code[a.cell_ids[r]]) * codes.n_genes +
        codes.gene_code[a.genes[r]];
    codes.amount_of[key] += std::max(a.amounts[r], 0.0);
  }
  return codes;
}

std::int64_t CountRemovalCodes::key(const std::string& cell_id, const std::string& gene) const {
  const auto c = cell_code.find(cell_id);
  if (c == cell_code.end()) return -1;
  const auto g = gene_code.find(gene);
  if (g == gene_code.end()) return -1;
  const std::int64_t k = static_cast<std::int64_t>(c->second) * n_genes + g->second;
  return amount_of.find(k) == amount_of.end() ? -1 : k;
}

LimitOutcome limit_removed_molecules(const RemovedMolecules& removed,
                                     const CountRemovalCodes& codes,
                                     double scale,
                                     unsigned int seed) {
  if (removed.key.size() != removed.index.size() ||
      (!removed.votes.empty() && removed.votes.size() != removed.index.size())) {
    throw std::runtime_error("limit_removal: removed molecule keys and votes must match");
  }
  LimitOutcome outcome;
  outcome.restore.assign(removed.index.size(), 0);
  std::mt19937_64 rng(seed);
  // Groups are filled in the order of a random permutation of all molecules;
  // the permutation breaks ties among equal votes, and the group order fixes
  // the order of the rounding draws. The element type of the permuted vector
  // does not change the permutation.
  const RankedBits is_removed(removed.n_molecules, removed.index);
  std::unordered_map<std::int64_t, std::vector<std::size_t>> groups;
  const auto fill = [&](auto& order) {
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);
    for (const auto i : order) {
      if (!is_removed.test(i)) continue;
      const auto p = static_cast<std::size_t>(is_removed.rank(i));
      groups[removed.key[p]].push_back(p);
    }
  };
  if (removed.n_molecules <= std::numeric_limits<std::uint32_t>::max()) {
    std::vector<std::uint32_t> order(static_cast<std::size_t>(removed.n_molecules));
    fill(order);
  } else {
    std::vector<std::uint64_t> order(static_cast<std::size_t>(removed.n_molecules));
    fill(order);
  }
  for (auto& [key, idx] : groups) {
    double a = 0.0;
    if (key >= 0) a = codes.amount_of.find(key)->second * scale;
    const std::int64_t limit = key >= 0 ? rounded(a, rng) : 0;
    outcome.amount_molecules += a;
    outcome.limit_molecules += limit;
    if (static_cast<std::int64_t>(idx.size()) <= limit) continue;
    // most votes first; the permutation above breaks ties at random
    if (!removed.votes.empty()) {
      std::stable_sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) {
        return removed.votes[x] > removed.votes[y];
      });
    }
    for (std::size_t r = static_cast<std::size_t>(std::max<std::int64_t>(limit, 0)); r < idx.size(); ++r) {
      outcome.restore[idx[r]] = 1;
      ++outcome.restored;
    }
  }
  return outcome;
}

CountRemovalResult limit_removal(const TranscriptTable& transcripts,
                                 const std::vector<int>& votes,
                                 const std::vector<bool>& keep_mask,
                                 const CountRemoval& amounts,
                                 double scale,
                                 unsigned int seed) {
  const std::size_t n = transcripts.size();
  if (keep_mask.size() != n || (!votes.empty() && votes.size() != n)) {
    throw std::runtime_error("limit_removal: keep_mask and votes must match the molecules");
  }
  if (!(scale >= 0.0)) throw std::runtime_error("limit_removal: scale must be non-negative");
  const auto codes = count_removal_codes(amounts);
  // molecules removed in a cell and gene without an amount have a limit of
  // zero; give them a (negative) key of their own per cell and gene
  RemovedMolecules removed;
  removed.n_molecules = n;
  std::unordered_map<std::string, std::int64_t> extra_key;
  for (std::size_t i = 0; i < n; ++i) {
    if (keep_mask[i]) continue;
    const std::string cell = molecule_cell(transcripts, i);
    const std::string gene = molecule_gene(transcripts, i);
    std::int64_t key = codes.key(cell, gene);
    if (key < 0) {
      key = extra_key.emplace(cell + '\t' + gene, -2 - static_cast<std::int64_t>(extra_key.size()))
                .first->second;
    }
    removed.index.push_back(i);
    removed.key.push_back(key);
    if (!votes.empty()) removed.votes.push_back(votes[i]);
  }
  const auto outcome = limit_removed_molecules(removed, codes, scale, seed);
  CountRemovalResult result;
  result.keep_mask = keep_mask;
  for (std::size_t p = 0; p < removed.index.size(); ++p) {
    if (outcome.restore[p]) result.keep_mask[static_cast<std::size_t>(removed.index[p])] = true;
  }
  result.amount_molecules = outcome.amount_molecules;
  result.limit_molecules = outcome.limit_molecules;
  result.restored = outcome.restored;
  for (std::size_t i = 0; i < n; ++i) result.removed += result.keep_mask[i] ? 0 : 1;
  return result;
}

// ---- the draw per cell and gene ---------------------------------------------

namespace {

// A 64-bit mixing function (the finalizer of SplitMix64).
std::uint64_t mix64(std::uint64_t z) {
  z += 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// A uniform number in [0, 1) from the key and a counter.
double draw_unit(std::uint64_t key, std::uint64_t counter) {
  return static_cast<double>(mix64(key ^ mix64(counter)) >> 11) * (1.0 / 9007199254740992.0);
}

}  // namespace

std::uint64_t count_draw_name_hash(const std::string& name) {
  std::uint64_t h = 1469598103934665603ULL;   // FNV-1a
  for (const unsigned char c : name) {
    h ^= c;
    h *= 1099511628211ULL;
  }
  return h;
}

std::uint64_t count_draw_key(std::uint64_t seed, std::uint64_t cell_hash, std::uint64_t gene_hash) {
  return mix64(mix64(mix64(seed) ^ cell_hash) ^ gene_hash);
}

std::uint64_t count_draw_number(std::uint64_t key, double amount, std::uint64_t n) {
  if (!(amount > 0.0) || n == 0) return 0;
  const double base = std::floor(amount);
  if (base >= static_cast<double>(n)) return n;
  // (counter 0 rounds the amount; the molecules use the counters from 1)
  const std::uint64_t k = static_cast<std::uint64_t>(base) + (draw_unit(key, 0) < amount - base ? 1 : 0);
  return std::min(k, n);
}

bool count_draw_takes(std::uint64_t key, std::uint64_t rank, std::uint64_t n, std::uint64_t k, std::uint64_t taken) {
  if (taken >= k || rank >= n) return false;
  const std::uint64_t left = n - rank;        // molecules from this one on
  const std::uint64_t wanted = k - taken;     // still to take
  if (wanted >= left) return true;
  return draw_unit(key, rank + 1) * static_cast<double>(left) < static_cast<double>(wanted);
}

bool SequentialCountDraw::take(std::int64_t group, std::uint64_t key, std::uint64_t n, std::uint64_t k) {
  if (k == 0) return false;
  if (k >= n) return true;
  auto it = open_.try_emplace(group).first;
  Progress& progress = it->second;
  const bool taken = count_draw_takes(key, progress.rank, n, k, progress.taken);
  progress.rank += 1;
  progress.taken += taken ? 1 : 0;
  if (progress.rank >= n) open_.erase(it);
  return taken;
}

CountEntryCheck::CountEntryCheck(std::int64_t n_entries)
    : done_(static_cast<std::size_t>((std::max<std::int64_t>(n_entries, 0) + 63) / 64), 0ULL) {}

bool CountEntryCheck::complete(std::int64_t entry) const {
  return (done_[static_cast<std::size_t>(entry / 64)] >> (entry % 64)) & 1ULL;
}

std::uint32_t CountEntryCheck::partial(std::int64_t entry) const {
  const auto it = open_.find(entry);
  return it == open_.end() ? 0U : it->second;
}

bool CountEntryCheck::add(std::int64_t entry, std::uint32_t n) {
  std::uint64_t& word = done_[static_cast<std::size_t>(entry / 64)];
  const std::uint64_t bit = 1ULL << (entry % 64);
  if (n == 0 || (word & bit)) return false;
  if (n > 1) {
    const auto it = open_.try_emplace(entry, 0U).first;
    if (++it->second < n) return true;
    open_.erase(it);
  }
  word |= bit;
  ++n_complete_;
  return true;
}

CountRemovalResult draw_removal(const TranscriptTable& transcripts,
                                const CountRemoval& amounts,
                                unsigned int seed) {
  const std::size_t n = transcripts.size();
  std::vector<std::int64_t> key_of;
  const auto amount = molecule_amounts(transcripts, count_removal_codes(amounts), key_of);
  // the molecules of each cell and gene with an amount, and the key of its draw
  std::unordered_map<std::int64_t, std::uint64_t> group_size;
  std::unordered_map<std::int64_t, std::uint64_t> group_key;
  for (std::size_t i = 0; i < n; ++i) {
    if (key_of[i] < 0) continue;
    if (++group_size[key_of[i]] == 1) {
      group_key[key_of[i]] = count_draw_key(seed, count_draw_name_hash(molecule_cell(transcripts, i)),
                                            count_draw_name_hash(molecule_gene(transcripts, i)));
    }
  }
  CountRemovalResult result;
  result.keep_mask.assign(n, true);
  // the number each cell and gene loses, then the molecules in the order of the table
  std::unordered_map<std::int64_t, std::uint64_t> group_number;
  SequentialCountDraw draw;
  for (std::size_t i = 0; i < n; ++i) {
    const std::int64_t key = key_of[i];
    if (key < 0) continue;
    auto found = group_number.find(key);
    if (found == group_number.end()) {
      const double a = amount[i];
      const std::uint64_t k = count_draw_number(group_key[key], a, group_size[key]);
      if (a > 0.0) {
        result.amount_molecules += a;
        result.limit_molecules += static_cast<std::int64_t>(k);
      }
      found = group_number.emplace(key, k).first;
    }
    if (draw.take(key, group_key[key], group_size[key], found->second)) {
      result.keep_mask[i] = false;
      result.removed += 1;
    }
  }
  return result;
}

}  // namespace celladmix
