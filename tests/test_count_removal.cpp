#include "celladmix/count_removal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "test_framework.hpp"

using namespace celladmix;

namespace {

// Two cells, two genes: cell c1 has five molecules of g1 and two of g2,
// cell c2 has three molecules of g1.
TranscriptTable make_table() {
  TranscriptTable t;
  const std::vector<std::pair<std::string, std::string>> rows = {
      {"c1", "g1"}, {"c1", "g1"}, {"c1", "g1"}, {"c1", "g1"}, {"c1", "g1"},
      {"c1", "g2"}, {"c1", "g2"}, {"c2", "g1"}, {"c2", "g1"}, {"c2", "g1"}};
  for (const auto& [cell, gene] : rows) {
    t.orig_cell_id.push_back(cell);
    t.gene_key.push_back(gene);
    t.x.push_back(0.0);
    t.y.push_back(0.0);
  }
  return t;
}

int removed_in(const CountRemovalResult& r, std::size_t from, std::size_t to) {
  int n = 0;
  for (std::size_t i = from; i < to; ++i) n += r.keep_mask[i] ? 0 : 1;
  return n;
}

}  // namespace

TEST_CASE("A drawn removal takes the integer amounts and stays within each cell and gene") {
  const auto t = make_table();
  const CountRemoval amounts{{"c1", "c2", "c1"}, {"g1", "g1", "g2"}, {3.0, 10.0, 0.0}};
  const auto r = draw_removal(t, amounts, 7);
  REQUIRE_EQ(removed_in(r, 0, 5), 3);   // c1 g1: three of five
  REQUIRE_EQ(removed_in(r, 5, 7), 0);   // c1 g2: amount zero
  REQUIRE_EQ(removed_in(r, 7, 10), 3);  // c2 g1: all three (amount above the count)
  REQUIRE_EQ(r.removed, 6);
}

TEST_CASE("A fractional amount is rounded to its expectation over draws") {
  const auto t = make_table();
  const CountRemoval amounts{{"c1"}, {"g1"}, {2.25}};
  int total = 0;
  for (unsigned int seed = 0; seed < 400; ++seed) {
    const auto r = draw_removal(t, amounts, seed);
    const int k = removed_in(r, 0, 5);
    REQUIRE(k == 2 || k == 3);
    total += k;
  }
  const double mean = total / 400.0;
  REQUIRE(mean > 2.15 && mean < 2.35);
}

TEST_CASE("A limit restores the removed molecules with the fewest votes beyond the amount") {
  const auto t = make_table();
  // the vote removed four molecules of c1 g1 and both of c2's first two
  std::vector<bool> keep(10, true);
  std::vector<int> votes(10, 0);
  for (std::size_t i = 0; i < 4; ++i) {
    keep[i] = false;
    votes[i] = static_cast<int>(i) + 1;  // molecule 3 has the most votes
  }
  keep[7] = false;
  keep[8] = false;
  votes[7] = votes[8] = 2;
  const CountRemoval amounts{{"c1"}, {"g1"}, {2.0}};
  const auto r = limit_removal(t, votes, keep, amounts, 1.0, 3);
  // c1 g1 keeps its two most-voted removals (molecules 2 and 3)
  REQUIRE(r.keep_mask[0] && r.keep_mask[1]);
  REQUIRE(!r.keep_mask[2] && !r.keep_mask[3]);
  // c2 g1 has no amount: its removals are restored
  REQUIRE(r.keep_mask[7] && r.keep_mask[8]);
  REQUIRE_EQ(r.restored, 4);
  REQUIRE_EQ(r.removed, 2);
  // a scale of two lets all four of c1 g1 stand
  const auto r2 = limit_removal(t, votes, keep, amounts, 2.0, 3);
  REQUIRE_EQ(removed_in(r2, 0, 5), 4);
}

TEST_CASE("The sequential draw takes exactly the number asked for, every molecule equally often") {
  // k of n for several n and k: exactly k taken, whatever the key
  for (const std::uint64_t n : {1u, 2u, 5u, 40u}) {
    for (std::uint64_t k = 0; k <= n; ++k) {
      for (std::uint64_t trial = 0; trial < 50; ++trial) {
        const std::uint64_t key = count_draw_key(trial, count_draw_name_hash("cell" + std::to_string(n)),
                                                 count_draw_name_hash("gene" + std::to_string(k)));
        std::uint64_t taken = 0;
        for (std::uint64_t r = 0; r < n; ++r) taken += count_draw_takes(key, r, n, k, taken) ? 1 : 0;
        REQUIRE(taken == k);
      }
    }
  }
  // 2 of 5 over many keys: every molecule is taken in two fifths of the draws, every pair in a tenth
  std::vector<int> per_molecule(5, 0);
  std::map<int, int> per_pair;
  const int draws = 20000;
  for (int seed = 0; seed < draws; ++seed) {
    const std::uint64_t key = count_draw_key(static_cast<std::uint64_t>(seed), count_draw_name_hash("c"), count_draw_name_hash("g"));
    std::uint64_t taken = 0;
    int code = 0;
    for (std::uint64_t r = 0; r < 5; ++r) {
      if (count_draw_takes(key, r, 5, 2, taken)) {
        ++taken;
        per_molecule[static_cast<std::size_t>(r)] += 1;
        code = code * 10 + static_cast<int>(r) + 1;
      }
    }
    per_pair[code] += 1;
  }
  for (const int count : per_molecule) REQUIRE(std::abs(count - 0.4 * draws) < 0.02 * draws);
  REQUIRE(per_pair.size() == 10);
  for (const auto& [code, count] : per_pair) REQUIRE(std::abs(count - 0.1 * draws) < 0.015 * draws);
  // the rounding of an amount: the integer part, plus one in the fraction of the keys; never more than the molecules
  int ups = 0;
  for (int seed = 0; seed < 4000; ++seed) {
    const std::uint64_t key = count_draw_key(static_cast<std::uint64_t>(seed), count_draw_name_hash("c"), count_draw_name_hash("g"));
    const std::uint64_t k = count_draw_number(key, 3.3, 10);
    REQUIRE(k == 3 || k == 4);
    ups += k == 4 ? 1 : 0;
    REQUIRE(count_draw_number(key, 3.3, 2) == 2);
    REQUIRE(count_draw_number(key, 0.0, 10) == 0);
    REQUIRE(count_draw_number(key, -1.0, 10) == 0);
    REQUIRE(count_draw_number(key, 7.0, 10) == 7);
  }
  REQUIRE(std::abs(ups - 0.3 * 4000) < 0.03 * 4000);
  // the key depends on the seed, the cell and the gene, and on which is which
  const auto c = count_draw_name_hash("a"), g = count_draw_name_hash("b");
  REQUIRE(count_draw_key(1, c, g) != count_draw_key(2, c, g));
  REQUIRE(count_draw_key(1, c, g) != count_draw_key(1, g, c));
  REQUIRE(count_draw_key(1, c, g) == count_draw_key(1, count_draw_name_hash("a"), count_draw_name_hash("b")));
}

TEST_CASE("Molecules of several cells and genes that arrive interleaved are drawn as each group alone") {
  // three groups of 7, 4 and 9 molecules, taking 3, 4 and 0
  const std::uint64_t n[3] = {7, 4, 9}, k[3] = {3, 4, 0};
  std::uint64_t key[3];
  for (int j = 0; j < 3; ++j) key[j] = count_draw_key(11, count_draw_name_hash("cell"), count_draw_name_hash("g" + std::to_string(j)));
  std::vector<std::vector<bool>> alone(3);
  for (int j = 0; j < 3; ++j) {
    std::uint64_t taken = 0;
    for (std::uint64_t r = 0; r < n[j]; ++r) {
      const bool take = count_draw_takes(key[j], r, n[j], k[j], taken);
      taken += take ? 1 : 0;
      alone[static_cast<std::size_t>(j)].push_back(take);
    }
  }
  // the molecules in an interleaved order of the groups
  std::vector<int> order;
  for (int r = 0; r < 9; ++r) {
    for (int j = 0; j < 3; ++j) {
      if (static_cast<std::uint64_t>(r) < n[j]) order.push_back(j);
    }
  }
  SequentialCountDraw draw;
  std::vector<std::vector<bool>> together(3);
  for (const int j : order) together[static_cast<std::size_t>(j)].push_back(draw.take(j, key[j], n[j], k[j]));
  REQUIRE(together == alone);
  REQUIRE(std::count(alone[0].begin(), alone[0].end(), true) == 3);
  REQUIRE(std::count(alone[1].begin(), alone[1].end(), true) == 4);
  REQUIRE(std::count(alone[2].begin(), alone[2].end(), true) == 0);
}

TEST_CASE("The check of count entries accepts exactly the stated number of molecules of every entry") {
  CountEntryCheck check(200);
  // entries of one, three and two molecules, their molecules interleaved
  REQUIRE(check.add(5, 3));
  REQUIRE(check.add(130, 1));
  REQUIRE(check.complete(130));
  REQUIRE(check.add(7, 2));
  REQUIRE(check.add(5, 3));
  REQUIRE(!check.complete(5));
  REQUIRE(check.partial(5) == 2u);
  REQUIRE(check.partial(6) == 0u);
  REQUIRE(check.add(5, 3));
  REQUIRE(check.complete(5));
  REQUIRE(check.complete() == 2);
  // a molecule beyond the stated number, and a molecule of an entry stated as empty
  REQUIRE(!check.add(5, 3));
  REQUIRE(!check.add(130, 1));
  REQUIRE(!check.add(9, 0));
  REQUIRE(check.complete() == 2);
  REQUIRE(!check.complete(7));
  REQUIRE(check.partial(7) == 1u);
  REQUIRE(check.add(7, 2));
  REQUIRE(check.complete() == 3);
}

TEST_CASE("A drawn removal takes the same molecules of a cell and gene whatever else the table holds") {
  const auto t = make_table();
  const CountRemoval both{{"c1", "c2"}, {"g1", "g1"}, {2.5, 1.5}};
  const CountRemoval only{{"c1"}, {"g1"}, {2.5}};
  for (unsigned int seed = 0; seed < 20; ++seed) {
    const auto a = draw_removal(t, both, seed);
    const auto b = draw_removal(t, only, seed);
    for (std::size_t i = 0; i < 5; ++i) REQUIRE(a.keep_mask[i] == b.keep_mask[i]);
    REQUIRE(removed_in(b, 5, 10) == 0);
    const int k = removed_in(a, 7, 10);
    REQUIRE(k == 1 || k == 2);
  }
}
