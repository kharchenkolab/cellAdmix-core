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

// Molecule indices grouped by key, in a random order within each group.
std::unordered_map<std::int64_t, std::vector<std::size_t>> groups_of(
    const std::vector<std::int64_t>& key_of, const std::vector<char>& member, std::mt19937_64& rng) {
  std::vector<std::size_t> order(key_of.size());
  std::iota(order.begin(), order.end(), 0);
  std::shuffle(order.begin(), order.end(), rng);
  std::unordered_map<std::int64_t, std::vector<std::size_t>> groups;
  for (const std::size_t i : order) {
    if (member[i] && key_of[i] >= 0) groups[key_of[i]].push_back(i);
  }
  return groups;
}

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

CountRemovalResult draw_removal(const TranscriptTable& transcripts,
                                const CountRemoval& amounts,
                                unsigned int seed) {
  const std::size_t n = transcripts.size();
  std::vector<std::int64_t> key_of;
  const auto amount = molecule_amounts(transcripts, count_removal_codes(amounts), key_of);
  std::mt19937_64 rng(seed);
  std::vector<char> member(n, 1);
  auto groups = groups_of(key_of, member, rng);
  CountRemovalResult result;
  result.keep_mask.assign(n, true);
  for (auto& [key, idx] : groups) {
    const double a = amount[idx.front()];
    if (a <= 0.0) continue;
    const std::int64_t count = std::min<std::int64_t>(rounded(a, rng), static_cast<std::int64_t>(idx.size()));
    result.amount_molecules += a;
    result.limit_molecules += count;
    for (std::int64_t r = 0; r < count; ++r) result.keep_mask[idx[static_cast<std::size_t>(r)]] = false;
    result.removed += count;
  }
  return result;
}

}  // namespace celladmix
