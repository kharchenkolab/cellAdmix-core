#include "celladmix/generative.hpp"
#include "celladmix/clustering.hpp"

#include <cmath>
#include <iostream>
#include <map>
#include <algorithm>
#include <random>
#include <string>
#include <vector>

#include "test_framework.hpp"

using namespace celladmix;

namespace {

// Two cell types on a split grid: type 0 (source) on the left, type 1
// (target) on the right. Target cells express their own genes; source-owned
// gene content is planted into target cells in proportion to how close they
// sit to the boundary, sampling the source profile (transfer), except one
// low-share gene that receives a large disproportionate extra (induction).
struct Fixture {
  std::vector<int> indptr{0};
  std::vector<int> indices;
  std::vector<double> values;
  std::vector<std::string> cell_ids;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<int> type_codes;
  int n_genes = 8;
  double planted_transfer = 0.0;
  double planted_induced = 0.0;
  std::vector<double> target_exposure;  // per target cell, in column order
  GenerativePairSpec pair;
  // With a third type: its cells fill the top four rows, express genes 8 and
  // 9, and shed them into the cells of the two rows below (types 0 and 1).
  GenerativePairSpec pair_third;
  double planted_third_into_source = 0.0;
  // With shared expression: gene 7 is expressed by both types, far more by
  // the target (which therefore owns it), and the source sheds it into the
  // target cells with the other genes; the source cells at the boundary
  // also hold target-owned genes 4..6 received from the targets.
  double planted_shared = 0.0;
};

Fixture make_fixture(bool with_induction, bool with_third_type = false, bool with_shared = false) {
  Fixture fx;
  // genes 0..3 source-owned (decreasing profile), genes 4..6 target-owned,
  // gene 3 is the low-share source gene that carries the induction.
  const double src_profile[4] = {400.0, 200.0, 100.0, 20.0};
  std::mt19937 rng(7);
  const int side = 32;
  if (with_third_type) fx.n_genes = 10;
  for (int iy = 0; iy < side; ++iy) {
    for (int ix = 0; ix < side; ++ix) {
      const int c = static_cast<int>(fx.cell_ids.size());
      fx.cell_ids.push_back("c" + std::to_string(c));
      fx.x.push_back(ix * 30.0);
      fx.y.push_back(iy * 30.0);
      const bool third = with_third_type && iy >= side - 4;
      const bool source = !third && ix < side / 2;
      fx.type_codes.push_back(third ? 2 : source ? 0 : 1);
      std::vector<double> gene_counts(static_cast<std::size_t>(fx.n_genes), 0.0);
      if (with_third_type && !third && iy >= side - 6) {
        const double dose = iy == side - 5 ? 0.12 : 0.07;
        for (int g = 8; g < 10; ++g) {
          gene_counts[static_cast<std::size_t>(g)] += dose * 100.0;
          if (source) fx.planted_third_into_source += dose * 100.0;
        }
      }
      if (third) {
        for (int g = 8; g < 10; ++g) gene_counts[static_cast<std::size_t>(g)] = 100.0;
      } else if (source) {
        for (int g = 0; g < 4; ++g) gene_counts[static_cast<std::size_t>(g)] = src_profile[g] / 4.0;
        if (with_shared && ix == side / 2 - 1) {
          for (int g = 4; g < 7; ++g) gene_counts[static_cast<std::size_t>(g)] = 7.2;
        }
      } else {
        for (int g = 4; g < 7; ++g) gene_counts[static_cast<std::size_t>(g)] = 60.0;
        // transfer: decays with distance from the boundary column
        const int dist = ix - side / 2;
        const double dose = std::max(0.0, 0.12 - 0.05 * dist);
        for (int g = 0; g < 4; ++g) {
          const double add = dose * src_profile[g];
          gene_counts[static_cast<std::size_t>(g)] += add;
          fx.planted_transfer += add;
        }
        if (with_shared) {
          gene_counts[7] += 60.0 + dose * 40.0;
          fx.planted_shared += dose * 40.0;
        }
        if (with_induction && dist <= 1) {
          gene_counts[3] += 40.0;  // far beyond gene 3's transfer share
          fx.planted_induced += 40.0;
        }
      }
      // shared background gene 7 everywhere (with shared expression: 10 in
      // the source cells, a quarter of the shed level like the other genes,
      // 60 in the target cells before the transfer)
      gene_counts[7] += with_shared ? (source ? 10.0 : (third ? 30.0 : 0.0)) : 30.0;
      for (int g = 0; g < fx.n_genes; ++g) {
        if (gene_counts[static_cast<std::size_t>(g)] <= 0.0) continue;
        fx.indices.push_back(g);
        fx.values.push_back(gene_counts[static_cast<std::size_t>(g)]);
      }
      fx.indptr.push_back(static_cast<int>(fx.values.size()));
    }
  }
  fx.pair.source_type = 0;
  fx.pair.target_type = 1;
  fx.pair.pool = {0, 1, 2, 3};
  fx.pair.strict = {0, 1, 2};
  fx.pair_third.source_type = 2;
  fx.pair_third.target_type = 0;
  fx.pair_third.pool = {8, 9};
  fx.pair_third.strict = {8, 9};
  return fx;
}

double removed_from_targets(const Fixture& fx, const GenerativeResult& res,
                            int gene_lo, int gene_hi) {
  double out = 0.0;
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  for (int c = 0; c < n_cells; ++c) {
    if (fx.type_codes[static_cast<std::size_t>(c)] != 1) continue;
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      const int g = fx.indices[static_cast<std::size_t>(p)];
      if (g >= gene_lo && g <= gene_hi) out += res.removed[static_cast<std::size_t>(p)];
    }
  }
  return out;
}

GenerativeOptions test_options() {
  GenerativeOptions opt;
  opt.neighbor_k = 14;
  opt.near_min_molecules = 100.0;
  opt.far_min_molecules = 1e18;    // force the exposure-0 ambient fallback
  opt.induced_min_excess = 20.0;
  opt.num_threads = 2;
  return opt;
}

}  // namespace

TEST_CASE("PAVA produces a monotone weighted fit") {
  const std::vector<double> y{1.0, 0.5, 2.0, 1.5, 3.0};
  const std::vector<double> w{1.0, 1.0, 1.0, 1.0, 1.0};
  const auto fit = pava_increasing(y, w);
  for (std::size_t i = 1; i < fit.size(); ++i) REQUIRE_GE(fit[i], fit[i - 1]);
  REQUIRE_NEAR(fit[0], 0.75, 1e-9);
  REQUIRE_NEAR(fit[1], 0.75, 1e-9);
  REQUIRE_NEAR(fit[4], 3.0, 1e-9);
}

TEST_CASE("Generative fit removes planted transfer, never target-owned genes") {
  const auto fx = make_fixture(false);
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, test_options());
  const double removed = removed_from_targets(fx, res, 0, 3);
  std::cerr << "[debug] transfer removed " << removed << " of "
            << fx.planted_transfer << "\n";
  REQUIRE_GT(removed, 0.6 * fx.planted_transfer);
  // target-owned genes are structurally untouchable
  REQUIRE_NEAR(removed_from_targets(fx, res, 4, 6), 0.0, 1e-9);
  REQUIRE_EQ(static_cast<int>(res.pairs.size()), 1);
  REQUIRE_GT(res.pairs[0].posterior_molecules, 0.0);
}

TEST_CASE("Generative fit flags and retains disproportionate induction") {
  const auto fx = make_fixture(true);
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, test_options());
  bool flagged = false;
  for (const auto& row : res.induced) {
    std::cerr << "[debug] induced gene " << row.gene << " excess " << row.excess
              << " expected " << row.expected << " z " << row.z << "\n";
    flagged = flagged || row.gene == 3;
  }
  REQUIRE(flagged);
  // the induced gene keeps most of its content; without the induced term it
  // would be removed like the other source genes
  const double removed_ind = removed_from_targets(fx, res, 3, 3);
  auto opt_noind = test_options();
  opt_noind.use_induced = false;
  const auto res_noind = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt_noind);
  const double removed_noind = removed_from_targets(fx, res_noind, 3, 3);
  REQUIRE_LT(removed_ind, 0.5 * removed_noind);
}

TEST_CASE("Cluster and explicit program initializations behave") {
  const auto fx = make_fixture(false);
  auto opt = test_options();
  opt.init_mode = "clusters";
  opt.n_programs = 3;
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  REQUIRE_GT(removed_from_targets(fx, res, 0, 3), 0.6 * fx.planted_transfer);
  REQUIRE_NEAR(removed_from_targets(fx, res, 4, 6), 0.0, 1e-9);
  REQUIRE_GE(res.n_programs_used[1], 1);
  // explicit programs: the true target profile, one program
  std::vector<double> prog(static_cast<std::size_t>(2 * fx.n_genes), 0.0);
  for (int g = 4; g < 7; ++g) prog[static_cast<std::size_t>(fx.n_genes + g)] = 60.0;
  prog[static_cast<std::size_t>(fx.n_genes + 7)] = 30.0;
  for (int g = 0; g < 4; ++g) prog[static_cast<std::size_t>(g)] = 1.0;
  prog[7] = 30.0;
  const auto res2 = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, prog, {0, 1}, test_options());
  REQUIRE_GT(removed_from_targets(fx, res2, 0, 3), 0.6 * fx.planted_transfer);
}

TEST_CASE("The no-retention split removes the induced share") {
  const auto fx = make_fixture(true);
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, test_options());
  double kept3 = 0.0;
  double kept3_strict = 0.0;
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  for (int c = 0; c < n_cells; ++c) {
    if (fx.type_codes[static_cast<std::size_t>(c)] != 1) continue;
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      if (fx.indices[static_cast<std::size_t>(p)] != 3) continue;
      kept3 += fx.values[static_cast<std::size_t>(p)] - res.removed[static_cast<std::size_t>(p)];
      kept3_strict += fx.values[static_cast<std::size_t>(p)] -
          res.removed_without_retention[static_cast<std::size_t>(p)];
    }
  }
  REQUIRE_LT(kept3_strict, 0.6 * kept3);
}

TEST_CASE("Permuted exposure collapses generative removal") {
  auto fx = make_fixture(false);
  // exposure override: the true exposures, shuffled across target cells
  std::vector<double> expo;
  {
    // reproduce column order of target cells and their true exposures via a
    // second fit? Not needed: pass a constant permutation seed and shuffle
    // the boundary-distance-derived exposure levels.
    std::vector<int> target_cols;
    for (std::size_t c = 0; c < fx.cell_ids.size(); ++c) {
      if (fx.type_codes[c] == 1) target_cols.push_back(static_cast<int>(c));
    }
    expo.resize(target_cols.size());
    for (std::size_t i = 0; i < target_cols.size(); ++i) {
      const double xi = fx.x[static_cast<std::size_t>(target_cols[i])];
      expo[i] = xi < 17 * 30.0 ? 3.0 : (xi < 18 * 30.0 ? 1.0 : 0.0);
    }
    std::mt19937 rng(3);
    std::shuffle(expo.begin(), expo.end(), rng);
  }
  fx.pair.exposure = expo;
  auto opt = test_options();
  opt.use_ambient = false;  // control convention: no exposure-independent removal
  opt.dose_ladder.clear();  // the override permutes exposures only; see the
                            // covariate control below for the ladder
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  const double removed = removed_from_targets(fx, res, 0, 3);
  std::cerr << "[debug] permuted removed " << removed << " of "
            << fx.planted_transfer << "\n";
  REQUIRE_LT(removed, 0.05 * fx.planted_transfer);
}

// ---- dose covariates: ladder strata and joint estimation -----------------------

TEST_CASE("Nearest-type rank reports the neighbor position of the first cell of a type") {
  // Five cells on a line: type 0 at 0 and 40, type 1 at 10, 20, 30.
  const std::vector<double> x{0.0, 10.0, 20.0, 30.0, 40.0};
  const std::vector<double> y{0.0, 0.0, 0.0, 0.0, 0.0};
  const std::vector<int> types{0, 1, 1, 1, 0};
  const auto rank = cell_nearest_type_rank(x, y, types, 2, 3);
  // Cell at 30: neighbors in order 20 (type 1), 40 (type 0), 10 (type 1).
  REQUIRE_NEAR(rank(3, 1), 1.0, 1e-12);
  REQUIRE_NEAR(rank(3, 0), 2.0, 1e-12);
  // Cell at 20: neighbors 10, 30 (type 1), then 0 or 40 (type 0) at rank 3.
  REQUIRE_NEAR(rank(2, 0), 3.0, 1e-12);
  // Cell at 0 with max_k = 1: its single neighbor is type 1, so type 0 is
  // beyond the window and reports max_k + 1.
  const auto rank1 = cell_nearest_type_rank(x, y, types, 2, 1);
  REQUIRE_NEAR(rank1(0, 0), 2.0, 1e-12);
  REQUIRE_NEAR(rank1(0, 1), 1.0, 1e-12);
}

TEST_CASE("Additive isotonic fit separates two correlated monotone components") {
  // Rows carry two ordered covariates whose levels are correlated (level b
  // tends to follow level a); the rate is an additive function of both.
  std::mt19937 rng(11);
  std::uniform_int_distribution<int> da(0, 3);
  std::uniform_real_distribution<double> noise(-0.005, 0.005);
  const double fa[4] = {0.0, 0.02, 0.05, 0.09};
  const double fb[3] = {0.0, 0.03, 0.03};
  std::vector<double> yv;
  std::vector<double> wv;
  std::vector<int> sa;
  std::vector<int> sb;
  for (int i = 0; i < 4000; ++i) {
    const int a = da(rng);
    // b correlates with a: mostly the same band, sometimes shifted
    int b = std::min(a, 2);
    if (rng() % 3 == 0) b = std::max(0, b - 1);
    yv.push_back(0.10 + fa[a] + fb[b] + noise(rng));
    wv.push_back(1.0);
    sa.push_back(a);
    sb.push_back(b);
  }
  const auto fit = additive_isotonic_fit(yv, wv, {sa, sb}, {4, 3}, {0, 0});
  REQUIRE_NEAR(fit.intercept, 0.10, 0.01);
  for (int a = 0; a < 4; ++a) REQUIRE_NEAR(fit.components[0][a], fa[a], 0.01);
  for (int b = 0; b < 3; ++b) REQUIRE_NEAR(fit.components[1][b], fb[b], 0.01);
  // The marginal fit of the same rate on covariate b alone credits b with
  // part of a's effect, which the joint fit does not.
  std::vector<double> mb(3, 0.0);
  std::vector<double> wb(3, 0.0);
  for (std::size_t i = 0; i < yv.size(); ++i) {
    mb[static_cast<std::size_t>(sb[i])] += yv[i];
    wb[static_cast<std::size_t>(sb[i])] += 1.0;
  }
  for (int b = 0; b < 3; ++b) mb[static_cast<std::size_t>(b)] /= wb[static_cast<std::size_t>(b)];
  const auto marginal_b = pava_increasing(mb, wb);
  REQUIRE_GT(marginal_b[2] - marginal_b[0], fb[2] + 0.02);
}

namespace {

// Three types on a grid: a pure source-A region on the left, a mixed zone in
// which each cell is A or B at random, and the target region on the right.
// Transfer into a target cell comes from B only, in proportion to the number
// of B cells among its nearest neighbors, and B's profile carries a gene that
// A owns. Across columns both A and B exposures rise toward the zone, so A
// exposure co-varies with B's transfer; within a column the two counts vary
// independently, which is what lets a joint fit tell them apart.
struct ConfoundedFixture {
  std::vector<int> indptr{0};
  std::vector<int> indices;
  std::vector<double> values;
  std::vector<std::string> cell_ids;
  std::vector<double> x;
  std::vector<double> y;
  std::vector<int> type_codes;
  int n_genes = 9;
  double planted_b = 0.0;
  GenerativePairSpec pair_a;
  GenerativePairSpec pair_b;
};

ConfoundedFixture make_confounded_fixture(int neighbor_k) {
  ConfoundedFixture fx;
  const int side = 32;
  std::mt19937 rng(23);
  std::vector<int> col_of;
  for (int iy = 0; iy < side; ++iy) {
    for (int ix = 0; ix < side; ++ix) {
      const int c = static_cast<int>(fx.cell_ids.size());
      fx.cell_ids.push_back("c" + std::to_string(c));
      fx.x.push_back(ix * 30.0);
      fx.y.push_back(iy * 30.0);
      col_of.push_back(ix);
      int type = 2;
      if (ix < 10) {
        type = 0;
      } else if (ix < 14) {
        type = (rng() % 2 == 0) ? 0 : 1;
      }
      fx.type_codes.push_back(type);
    }
  }
  const int n = static_cast<int>(fx.cell_ids.size());
  // B exposure per cell: B cells among the neighbor_k nearest (brute force).
  std::vector<int> b_count(static_cast<std::size_t>(n), 0);
  for (int c = 0; c < n; ++c) {
    std::vector<std::pair<double, int>> d;
    d.reserve(static_cast<std::size_t>(n));
    for (int o = 0; o < n; ++o) {
      if (o == c) continue;
      const double dx = fx.x[static_cast<std::size_t>(o)] - fx.x[static_cast<std::size_t>(c)];
      const double dy = fx.y[static_cast<std::size_t>(o)] - fx.y[static_cast<std::size_t>(c)];
      d.emplace_back(dx * dx + dy * dy, o);
    }
    std::partial_sort(d.begin(), d.begin() + neighbor_k, d.end());
    for (int h = 0; h < neighbor_k; ++h) {
      if (fx.type_codes[static_cast<std::size_t>(d[static_cast<std::size_t>(h)].second)] == 1) {
        ++b_count[static_cast<std::size_t>(c)];
      }
    }
  }
  // genes 0,1: A-owned (gene 1 also expressed by B); genes 2,3: B-owned;
  // genes 4..6: target-owned; gene 7: shared background.
  for (int c = 0; c < n; ++c) {
    std::vector<double> gene_counts(static_cast<std::size_t>(fx.n_genes), 0.0);
    const int type = fx.type_codes[static_cast<std::size_t>(c)];
    if (type == 0) {
      gene_counts[0] = 120.0;
      gene_counts[1] = 120.0;
    } else if (type == 1) {
      gene_counts[1] = 40.0;
      gene_counts[2] = 100.0;
      gene_counts[3] = 100.0;
    } else {
      for (int g = 4; g < 7; ++g) gene_counts[static_cast<std::size_t>(g)] = 60.0;
      const double dose = 0.025 * b_count[static_cast<std::size_t>(c)];
      const double prof[3] = {40.0, 100.0, 100.0};
      const int gidx[3] = {1, 2, 3};
      for (int k = 0; k < 3; ++k) {
        const double add = dose * prof[k];
        gene_counts[static_cast<std::size_t>(gidx[k])] += add;
        fx.planted_b += add;
      }
    }
    gene_counts[7] = 30.0;
    for (int g = 0; g < fx.n_genes; ++g) {
      if (gene_counts[static_cast<std::size_t>(g)] <= 0.0) continue;
      fx.indices.push_back(g);
      fx.values.push_back(gene_counts[static_cast<std::size_t>(g)]);
    }
    fx.indptr.push_back(static_cast<int>(fx.values.size()));
  }
  fx.pair_a.source_type = 0;
  fx.pair_a.target_type = 2;
  fx.pair_a.pool = {0, 1};
  fx.pair_a.strict = {0, 1};
  fx.pair_b.source_type = 1;
  fx.pair_b.target_type = 2;
  fx.pair_b.pool = {2, 3};
  fx.pair_b.strict = {2, 3};
  return fx;
}

}  // namespace

TEST_CASE("Joint dose does not credit a co-located source with another's transfer") {
  auto opt = test_options();
  const auto fx = make_confounded_fixture(opt.neighbor_k);
  opt.use_induced = false;
  opt.dose_mode = "marginal";
  opt.dose_ladder.clear();
  const auto marginal = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair_a, fx.pair_b}, {}, {}, {}, opt);
  opt.dose_mode = "joint";
  const auto joint = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair_a, fx.pair_b}, {}, {}, {}, opt);
  REQUIRE_EQ(static_cast<int>(marginal.pairs.size()), 2);
  REQUIRE_EQ(static_cast<int>(joint.pairs.size()), 2);
  std::cerr << "[debug] A prior marginal " << marginal.pairs[0].prior_molecules
            << " joint " << joint.pairs[0].prior_molecules
            << "; B prior marginal " << marginal.pairs[1].prior_molecules
            << " joint " << joint.pairs[1].prior_molecules
            << "; A cross-attributed " << joint.pairs[0].cross_attributed_molecules << "\n";
  // The marginal fit credits A with transfer it never made; the joint fit
  // attributes that content to B's exposure instead.
  REQUIRE_GT(marginal.pairs[0].prior_molecules, 0.1 * marginal.pairs[1].prior_molecules);
  REQUIRE_LT(joint.pairs[0].prior_molecules, 0.25 * marginal.pairs[0].prior_molecules);
  REQUIRE_GT(joint.pairs[0].cross_attributed_molecules, 0.0);
  // B's own dose is essentially unchanged.
  REQUIRE_GT(joint.pairs[1].prior_molecules, 0.8 * marginal.pairs[1].prior_molecules);
  REQUIRE_NEAR(marginal.pairs[0].cross_attributed_molecules, 0.0, 1e-12);
}

TEST_CASE("A dose ladder reaches transfer in cells with no source among the nearest neighbors") {
  // The fixture's transfer decays over three columns from the boundary, so
  // the outermost planted cells can sit with no source cell among their
  // nearest neighbors; with neighbor_k small, the ladder must find them.
  auto fx = make_fixture(false);
  auto opt = test_options();
  opt.neighbor_k = 6;
  opt.use_induced = false;
  opt.dose_reference_min_molecules = 2000.0;
  opt.dose_ladder.clear();
  const auto plain = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  opt.dose_ladder = {12, 24, 48};
  const auto ladder = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  const double removed_plain = removed_from_targets(fx, plain, 0, 3);
  const double removed_ladder = removed_from_targets(fx, ladder, 0, 3);
  std::cerr << "[debug] planted " << fx.planted_transfer << " removed plain "
            << removed_plain << " ladder " << removed_ladder
            << " unexposed prior " << ladder.pairs[0].prior_unexposed_molecules << "\n";
  REQUIRE_NEAR(plain.pairs[0].prior_unexposed_molecules, 0.0, 1e-9);
  REQUIRE_GT(ladder.pairs[0].prior_unexposed_molecules, 0.0);
  REQUIRE_GT(removed_ladder, removed_plain);
  REQUIRE_LE(removed_ladder, 1.05 * fx.planted_transfer);
  REQUIRE_NEAR(removed_from_targets(fx, ladder, 4, 6), 0.0, 1e-9);
}

TEST_CASE("Permuting the covariates inside the fit collapses removal under joint dose and a ladder") {
  auto fx = make_fixture(false);
  auto opt = test_options();
  opt.use_ambient = false;
  opt.use_induced = false;
  opt.dose_mode = "joint";
  opt.dose_ladder = {20, 40};
  opt.dose_reference_min_molecules = 2000.0;
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  opt.permute_covariates_seed = 5;
  const auto control = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  const double removed = removed_from_targets(fx, res, 0, 3);
  const double removed_control = removed_from_targets(fx, control, 0, 3);
  std::cerr << "[debug] joint+ladder removed " << removed << " control " << removed_control
            << "; control prior " << control.pairs[0].prior_molecules
            << " (unexposed " << control.pairs[0].prior_unexposed_molecules << ")"
            << " posterior " << control.pairs[0].posterior_molecules
            << "; fit prior " << res.pairs[0].prior_molecules << "\n";
  REQUIRE_GT(removed, 0.6 * fx.planted_transfer);
  REQUIRE_LT(removed_control, 0.05 * fx.planted_transfer);
}

TEST_CASE("Source profiles rebuilt from kept counts shed the material the source cells received") {
  // Type 2 sheds genes 8 and 9 into the type-0 cells of the two rows below it,
  // so the raw profile of type 0 toward type 1 carries those genes; the pair
  // 2 -> 0 is fitted, and the second round's profile of 0 -> 1 is rebuilt
  // from what that fit kept in the bordering type-0 cells.
  const auto fx = make_fixture(false, true);
  auto opt = test_options();
  opt.outer_rounds = 1;
  const auto one_round = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair, fx.pair_third}, {}, {}, {}, opt);
  opt.outer_rounds = 2;
  opt.profile_update = "kept_counts";
  const auto kept = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair, fx.pair_third}, {}, {}, {}, opt);
  opt.profile_update = "own_share";
  const auto shares = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair, fx.pair_third}, {}, {}, {}, opt);
  const auto foreign = [&](const GenerativeResult& r) {
    return r.pair_profile[0][8] + r.pair_profile[0][9];
  };
  std::cerr << "[debug] genes 8+9 in the 0 -> 1 profile: one round " << foreign(one_round)
            << ", two rounds with own shares " << foreign(shares)
            << ", two rounds with kept counts " << foreign(kept) << "\n";
  REQUIRE_GT(foreign(one_round), 0.003);
  REQUIRE_LT(foreign(kept), 0.5 * foreign(one_round));
  REQUIRE_LT(foreign(shares), 0.5 * foreign(one_round));
  // the rebuilt profile sums to one and stays zero on target-owned genes
  double sum = 0.0;
  for (int g = 0; g < fx.n_genes; ++g) sum += kept.pair_profile[0][static_cast<std::size_t>(g)];
  REQUIRE_NEAR(sum, 1.0, 1e-9);
  for (int g = 4; g < 7; ++g) REQUIRE_NEAR(kept.pair_profile[0][static_cast<std::size_t>(g)], 0.0, 1e-12);
  REQUIRE_GT(removed_from_targets(fx, kept, 0, 3), 0.6 * fx.planted_transfer);
  REQUIRE_NEAR(removed_from_targets(fx, kept, 4, 6), 0.0, 1e-9);
  // the update acts between rounds only: with one round both rules give the same fit
  opt.outer_rounds = 1;
  opt.profile_update = "kept_counts";
  const auto one_kept = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 3, "", "", {fx.pair, fx.pair_third}, {}, {}, {}, opt);
  double diff = 0.0;
  for (std::size_t p = 0; p < one_kept.removed.size(); ++p) diff += std::abs(one_kept.removed[p] - one_round.removed[p]);
  REQUIRE_NEAR(diff, 0.0, 1e-9);
}

TEST_CASE("A target split into two labels under one source group is corrected as the unsplit target") {
  const auto fx = make_fixture(false);
  auto opt = test_options();
  const auto plain = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  // the target cells alternate between two labels; both lie in the target's group
  std::vector<int> split_codes = fx.type_codes;
  std::vector<int> groups = fx.type_codes;
  int flip = 0;
  for (std::size_t c = 0; c < split_codes.size(); ++c) {
    if (split_codes[c] == 1 && (flip++ % 2)) split_codes[c] = 2;
  }
  auto grouped = opt;
  grouped.source_codes = groups;
  grouped.n_source_types = 2;
  grouped.source_names = {"source", "target"};
  GenerativePairSpec to_first = fx.pair, to_second = fx.pair;
  to_second.target_type = 2;
  const auto res = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      split_codes, 3, "", "", {to_first, to_second}, {}, {}, {}, grouped);
  REQUIRE(res.pairs.size() == 2);
  double transfer_plain = 0.0, transfer_split = 0.0, own_split = 0.0;
  for (std::size_t c = 0; c < fx.cell_ids.size(); ++c) {
    if (fx.type_codes[c] != 1) continue;
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      const int g = fx.indices[static_cast<std::size_t>(p)];
      if (g <= 3) {
        transfer_plain += plain.removed[static_cast<std::size_t>(p)];
        transfer_split += res.removed[static_cast<std::size_t>(p)];
      } else if (g >= 4 && g <= 6) {
        own_split += res.removed[static_cast<std::size_t>(p)];
      }
    }
  }
  // the group owns the target genes, so neither label loses them, and the transfer is removed as before
  REQUIRE_NEAR(own_split, 0.0, 1e-9);
  REQUIRE(std::abs(transfer_split - transfer_plain) < 0.05 * transfer_plain);
  // the same split without groups: the two labels remove each other's genes, as they would with any over-fine annotation
  GenerativePairSpec between = fx.pair;
  between.source_type = 1;
  between.target_type = 2;
  between.pool = {4, 5, 6};
  between.strict = {4, 5, 6};
  const auto ungrouped = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      split_codes, 3, "", "", {to_first, to_second, between}, {}, {}, {}, opt);
  double own_ungrouped = 0.0;
  for (std::size_t c = 0; c < fx.cell_ids.size(); ++c) {
    if (split_codes[c] != 2) continue;
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      const int g = fx.indices[static_cast<std::size_t>(p)];
      if (g >= 4 && g <= 6) own_ungrouped += ungrouped.removed[static_cast<std::size_t>(p)];
    }
  }
  REQUIRE(own_ungrouped > 1.0);
  // a type whose cells lie in two groups is refused
  bool threw = false;
  auto bad = grouped;
  bad.source_codes[static_cast<std::size_t>(fx.cell_ids.size() - 1)] = 0;
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   split_codes, 3, "", "", {to_first, to_second}, {}, {}, {}, bad);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
}

TEST_CASE("Profile compartment settings without a nucleus flag count every molecule, and bad settings throw") {
  const auto fx = make_fixture(false);
  auto opt = test_options();
  const auto plain = fit_generative(
      fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
      fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  REQUIRE(plain.whole_cell_profiles);
  for (const char* setting : {"whole", "outside"}) {
    opt.profile_compartment = setting;
    const auto res = fit_generative(
        fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
        fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
    REQUIRE(res.whole_cell_profiles);
    double diff = 0.0;
    for (std::size_t p = 0; p < res.removed.size(); ++p) diff += std::abs(res.removed[p] - plain.removed[p]);
    REQUIRE_NEAR(diff, 0.0, 1e-9);
    REQUIRE_NEAR(res.pairs[0].nuclear_share, 0.0, 1e-12);
  }
  bool threw = false;
  opt.profile_compartment = "inside";
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
  threw = false;
  opt.profile_compartment = "outside";
  opt.profile_update = "always";
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
}

TEST_CASE("Owned genes in the pair profile: zero leaves them, measured removes the source's share of them, unexposed does so without the material the source received") {
  const auto fx = make_fixture(false, false, true);
  REQUIRE_GT(fx.planted_shared, 0.0);
  auto opt = test_options();
  std::map<std::string, GenerativeResult> res;
  for (const char* setting : {"zero", "measured", "unexposed"}) {
    opt.owned_gene_profile = setting;
    res.emplace(setting, fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                        fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt));
  }
  for (const auto& [setting, r] : res) {
    std::cerr << "[debug] " << setting << ": transfer removed " << removed_from_targets(fx, r, 0, 3) << " of "
              << fx.planted_transfer << ", shared gene " << removed_from_targets(fx, r, 7, 7) << " of "
              << fx.planted_shared << ", target-owned genes " << removed_from_targets(fx, r, 4, 6) << "\n";
    REQUIRE_GT(removed_from_targets(fx, r, 0, 3), 0.6 * fx.planted_transfer);
  }
  // the target owns gene 7: zeroed, none of its planted share is removed
  REQUIRE_NEAR(removed_from_targets(fx, res.at("zero"), 7, 7), 0.0, 1e-9);
  REQUIRE_NEAR(removed_from_targets(fx, res.at("zero"), 4, 6), 0.0, 1e-9);
  // at the source's level, a good part of the planted share goes
  REQUIRE_GT(removed_from_targets(fx, res.at("measured"), 7, 7), 0.3 * fx.planted_shared);
  REQUIRE_GT(removed_from_targets(fx, res.at("unexposed"), 7, 7), 0.3 * fx.planted_shared);
  REQUIRE_LT(removed_from_targets(fx, res.at("unexposed"), 7, 7), 1.5 * fx.planted_shared);
  // the bordering source cells hold target genes received from the targets: the measured
  // profile carries them into the removal, the unexposed level does not
  REQUIRE_GT(removed_from_targets(fx, res.at("measured"), 4, 6), 10.0 * removed_from_targets(fx, res.at("unexposed"), 4, 6) + 1.0);
  REQUIRE_LT(removed_from_targets(fx, res.at("unexposed"), 4, 6), 0.01 * 60.0 * 3.0 * 512.0);
  bool threw = false;
  opt.owned_gene_profile = "never";
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, opt);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
}

TEST_CASE("Programs held at their initialization are not updated by the iterations") {
  const auto fx = make_fixture(false);
  // explicit programs: a deliberately wrong target profile (its genes equal)
  std::vector<double> prog(static_cast<std::size_t>(2 * fx.n_genes), 0.0);
  for (int g = 0; g < 4; ++g) prog[static_cast<std::size_t>(g)] = 1.0;
  prog[7] = 30.0;
  for (int g = 4; g < 8; ++g) prog[static_cast<std::size_t>(fx.n_genes + g)] = 1.0;
  auto opt = test_options();
  opt.update_programs = false;
  const auto fixed = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                    fx.type_codes, 2, "", "", {fx.pair}, {}, prog, {0, 1}, opt);
  opt.update_programs = true;
  const auto updated = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                      fx.type_codes, 2, "", "", {fx.pair}, {}, prog, {0, 1}, opt);
  const auto& pf = fixed.type_programs[1];
  const auto& pu = updated.type_programs[1];
  REQUIRE_EQ(static_cast<int>(pf.size()), fx.n_genes);
  // held: genes 4..7 stay at equal shares; updated: genes 4..6 (60 molecules
  // each against 30 of gene 7) rise well above gene 7
  REQUIRE_NEAR(pf[4], pf[7], 1e-9);
  REQUIRE_GT(pu[4], 1.5 * pu[7]);
  REQUIRE_GT(removed_from_targets(fx, updated, 0, 3), 0.6 * fx.planted_transfer);
}

TEST_CASE("Two source types with nearly the same profile are reported as close, and the report can be turned off") {
  const auto fx = make_fixture(false);
  // the source cells alternate between two type codes with the same expression
  std::vector<int> codes = fx.type_codes;
  int flip = 0;
  for (auto& c : codes) {
    if (c == 0) c = (flip++ % 2) ? 2 : 0;
  }
  GenerativePairSpec second = fx.pair;
  second.source_type = 2;
  auto opt = test_options();
  const auto res = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                  codes, 3, "", "", {fx.pair, second}, {}, {}, {}, opt);
  REQUIRE_EQ(static_cast<int>(res.close_types.size()), 1);
  REQUIRE_EQ(std::min(res.close_types[0].type_a, res.close_types[0].type_b), 0);
  REQUIRE_EQ(std::max(res.close_types[0].type_a, res.close_types[0].type_b), 2);
  REQUIRE_LT(res.close_types[0].tv_distance, 0.05);
  // the two halves of the source still remove the planted transfer together
  REQUIRE_GT(removed_from_targets(fx, res, 0, 3), 0.6 * fx.planted_transfer);
  opt.close_types_tv = 0.0;
  const auto off = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                  codes, 3, "", "", {fx.pair, second}, {}, {}, {}, opt);
  REQUIRE_EQ(static_cast<int>(off.close_types.size()), 0);
  // distinct types are not reported
  const auto plain = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                    fx.type_codes, 2, "", "", {fx.pair}, {}, {}, {}, test_options());
  REQUIRE_EQ(static_cast<int>(plain.close_types.size()), 0);
}

TEST_CASE("Genes owned at a coarser level than the sources are left to every type of the group") {
  const auto fx = make_fixture(false, false, true);
  // the target cells carry two type codes (1 and 2) under one ownership group; the source is type 0
  std::vector<int> codes = fx.type_codes;
  int flip = 0;
  for (auto& c : codes) {
    if (c == 1) c = (flip++ % 2) ? 2 : 1;
  }
  GenerativePairSpec to_second = fx.pair;
  to_second.target_type = 2;
  auto opt = test_options();
  opt.owner_codes = fx.type_codes;   // ownership at the level of the two original types
  opt.n_owner_types = 2;
  const auto owned = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                    codes, 3, "", "", {fx.pair, to_second}, {}, {}, {}, opt);
  // gene 7 is owned by the target group: zeroed in both targets' profiles, none of it removed
  double g7 = 0.0, transfer = 0.0;
  const int n_cells = static_cast<int>(fx.cell_ids.size());
  for (int c = 0; c < n_cells; ++c) {
    if (codes[static_cast<std::size_t>(c)] == 0) continue;
    for (int p = fx.indptr[c]; p < fx.indptr[c + 1]; ++p) {
      const int g = fx.indices[static_cast<std::size_t>(p)];
      if (g == 7) g7 += owned.removed[static_cast<std::size_t>(p)];
      if (g <= 3) transfer += owned.removed[static_cast<std::size_t>(p)];
    }
  }
  REQUIRE_NEAR(g7, 0.0, 1e-9);
  REQUIRE_GT(transfer, 0.6 * fx.planted_transfer);
  bool threw = false;
  opt.owner_codes.resize(3);
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   codes, 3, "", "", {fx.pair, to_second}, {}, {}, {}, opt);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
}

TEST_CASE("A response selected in one target of a group is granted to its sibling for the part the profile does not explain") {
  auto fx = make_fixture(true);
  // the target cells alternate between two labels under one group; the planted
  // induction (+40 of gene 3 in the two boundary columns) stays in the first
  // label and is lowered to +2 in the second, too weak for the screen alone
  std::vector<int> split_codes = fx.type_codes;
  std::vector<int> groups = fx.type_codes;
  int flip = 0;
  const int side = 32;
  double induced_second = 0.0;
  for (std::size_t c = 0; c < split_codes.size(); ++c) {
    if (split_codes[c] != 1) continue;
    const bool second = (flip++ % 2) != 0;
    if (!second) continue;
    split_codes[c] = 2;
    const int ix = static_cast<int>(c) % side;
    if (ix - side / 2 <= 1) {
      for (int p = fx.indptr[static_cast<int>(c)]; p < fx.indptr[static_cast<int>(c) + 1]; ++p) {
        if (fx.indices[static_cast<std::size_t>(p)] == 3) {
          fx.values[static_cast<std::size_t>(p)] -= 38.0;
          induced_second += 2.0;
        }
      }
    }
  }
  REQUIRE_GT(induced_second, 0.0);
  auto opt = test_options();
  opt.neighbor_k = 60;   // each label needs 50 exposed cells for its screen
  opt.dose_ladder = {120, 240};
  opt.source_codes = groups;
  opt.n_source_types = 2;
  opt.source_names = {"source", "target"};
  GenerativePairSpec to_first = fx.pair, to_second = fx.pair;
  to_second.target_type = 2;
  opt.induced_share = "cluster";
  const auto own = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                  split_codes, 3, "", "", {to_first, to_second}, {}, {}, {}, opt);
  opt.induced_share = "group";   // the default
  const auto shared = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                     split_codes, 3, "", "", {to_first, to_second}, {}, {}, {}, opt);
  const auto removed_gene3 = [&](const GenerativeResult& r, int code) {
    double out = 0.0;
    for (std::size_t c = 0; c < split_codes.size(); ++c) {
      if (split_codes[c] != code) continue;
      for (int p = fx.indptr[static_cast<int>(c)]; p < fx.indptr[static_cast<int>(c) + 1]; ++p) {
        if (fx.indices[static_cast<std::size_t>(p)] == 3) out += r.removed[static_cast<std::size_t>(p)];
      }
    }
    return out;
  };
  const auto selected_in = [&](const GenerativeResult& r, int pair) {
    for (const auto& row : r.induced) {
      if (row.pair == pair && row.gene == 3) return true;
    }
    return false;
  };
  std::cerr << "[debug] gene 3 removed from the second label: own screen " << removed_gene3(own, 2)
            << ", shared " << removed_gene3(shared, 2) << ", planted induction there " << induced_second << "\n";
  REQUIRE(selected_in(own, 0));
  REQUIRE(!selected_in(own, 1));
  REQUIRE(selected_in(shared, 1));
  // the sibling keeps part of its weak induction once the selection is shared
  REQUIRE_GT(removed_gene3(own, 2) - removed_gene3(shared, 2), 0.2 * induced_second);
  // the first label's fit is the same under both settings
  REQUIRE_NEAR(removed_gene3(own, 1), removed_gene3(shared, 1), 1e-6 + 0.01 * removed_gene3(own, 1));
  bool threw = false;
  opt.induced_share = "all";
  try {
    fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                   split_codes, 3, "", "", {to_first, to_second}, {}, {}, {}, opt);
  } catch (const std::runtime_error&) {
    threw = true;
  }
  REQUIRE(threw);
}

namespace {

// The additive isotonic fit as first written: each component's partial
// residual sums the other components afresh for every row.
AdditiveIsotonicFit reference_additive_fit(const std::vector<double>& y, const std::vector<double>& w,
                                           const std::vector<std::vector<int>>& strata,
                                           const std::vector<int>& n_levels, const std::vector<int>& reference,
                                           int max_cycles, double tol) {
  const std::size_t n = y.size();
  const int C = static_cast<int>(strata.size());
  AdditiveIsotonicFit fit;
  fit.components.resize(static_cast<std::size_t>(C));
  for (int c = 0; c < C; ++c) fit.components[static_cast<std::size_t>(c)].assign(static_cast<std::size_t>(n_levels[c]), 0.0);
  double wsum = 0.0, acc = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    wsum += w[i];
    acc += w[i] * y[i];
  }
  fit.intercept = acc / wsum;
  const auto predict = [&](std::size_t i, int skip) {
    double s = 0.0;
    for (int c = 0; c < C; ++c) {
      if (c != skip) s += fit.components[static_cast<std::size_t>(c)][static_cast<std::size_t>(strata[c][i])];
    }
    return s;
  };
  for (int cycle = 0; cycle < max_cycles; ++cycle) {
    double max_change = 0.0;
    for (int c = 0; c < C; ++c) {
      auto& comp = fit.components[static_cast<std::size_t>(c)];
      const std::size_t nl = comp.size();
      std::vector<double> m(nl, 0.0), ww(nl, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        const auto s = static_cast<std::size_t>(strata[c][i]);
        m[s] += w[i] * (y[i] - fit.intercept - predict(i, c));
        ww[s] += w[i];
      }
      std::vector<double> rate(nl, 0.0), wt(nl, 1e-12);
      for (std::size_t l = 0; l < nl; ++l) {
        if (ww[l] > 0.0) {
          rate[l] = m[l] / ww[l];
          wt[l] = ww[l];
        }
      }
      const auto fitted = pava_increasing(rate, wt);
      const double base = fitted[static_cast<std::size_t>(std::min(std::max(reference[c], 0), static_cast<int>(nl) - 1))];
      for (std::size_t l = 0; l < nl; ++l) {
        const double v = std::max(fitted[l] - base, 0.0);
        max_change = std::max(max_change, std::fabs(v - comp[l]));
        comp[l] = v;
      }
    }
    acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) acc += w[i] * (y[i] - predict(i, -1));
    fit.intercept = acc / wsum;
    fit.cycles = cycle + 1;
    if (max_change < tol) break;
  }
  return fit;
}

// Three types on a 120 x 120 grid in vertical bands (0, 1, 2), 60 genes with
// Poisson counts: each type expresses its own block of genes and a shared
// background, and a cell near another type's band receives that type's
// genes in proportion to its closeness. Each type holds 4,800 cells
// and well over one chunk of nonzero counts, so the fit splits its cells.
Fixture make_large_fixture() {
  Fixture fx;
  fx.n_genes = 60;
  std::mt19937 rng(23);
  const int side = 120;
  const auto band = [&](int ix) { return ix < side / 3 ? 0 : ix < 2 * side / 3 ? 1 : 2; };
  for (int iy = 0; iy < side; ++iy) {
    for (int ix = 0; ix < side; ++ix) {
      const int c = static_cast<int>(fx.cell_ids.size());
      fx.cell_ids.push_back("c" + std::to_string(c));
      fx.x.push_back(ix * 12.0);
      fx.y.push_back(iy * 12.0);
      const int t = band(ix);
      fx.type_codes.push_back(t);
      for (int g = 0; g < fx.n_genes; ++g) {
        const int owner = g < 45 ? g / 15 : -1;
        double mu = owner == t ? 3.0 + (g % 15) * 0.4 : owner < 0 ? 2.0 : 0.0;
        for (int s = 0; s < 3; ++s) {
          if (s == t || owner != s) continue;
          const int edge = s < t ? (t == 1 ? side / 3 : 2 * side / 3) : (t == 0 ? side / 3 : 2 * side / 3);
          const int dist = std::abs(ix - edge) + (s < t ? 0 : 1);
          mu += std::max(0.0, 0.15 - 0.05 * dist) * (3.0 + (g % 15) * 0.4);
        }
        if (mu <= 0.0) continue;
        const int v = std::poisson_distribution<int>(mu)(rng);
        if (v == 0) continue;
        fx.indices.push_back(g);
        fx.values.push_back(v);
      }
      fx.indptr.push_back(static_cast<int>(fx.values.size()));
    }
  }
  return fx;
}

}  // namespace

TEST_CASE("The additive isotonic fit with a running prediction matches the fit that sums the components afresh") {
  std::mt19937 rng(31);
  const int n = 3000, C = 5;
  std::vector<std::vector<int>> strata(C, std::vector<int>(n));
  std::vector<int> n_levels{4, 3, 6, 2, 5};
  std::vector<double> y(n), w(n);
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  for (int i = 0; i < n; ++i) {
    double v = 0.1;
    for (int c = 0; c < C; ++c) {
      // correlated levels: each covariate follows the first one part of the time
      const int lvl = (c > 0 && unif(rng) < 0.5) ? std::min(strata[0][i], n_levels[c] - 1)
                                                 : static_cast<int>(unif(rng) * n_levels[c]);
      strata[c][i] = lvl;
      v += 0.01 * (c + 1) * lvl;
    }
    y[i] = v + 0.02 * (unif(rng) - 0.5);
    w[i] = 1.0 + 30.0 * unif(rng);
  }
  const std::vector<int> ref{0, 0, 0, 0, 0};
  const auto fast = additive_isotonic_fit(y, w, strata, n_levels, ref, 100, 1e-12);
  const auto slow = reference_additive_fit(y, w, strata, n_levels, ref, 100, 1e-12);
  REQUIRE_NEAR(fast.intercept, slow.intercept, 1e-10);
  for (int c = 0; c < C; ++c) {
    for (int l = 0; l < n_levels[c]; ++l) {
      REQUIRE_NEAR(fast.components[c][l], slow.components[c][l], 1e-10);
    }
  }
}

TEST_CASE("The generative fit gives the same result on one thread and on four") {
  const auto fx = make_large_fixture();
  std::vector<GenerativePairSpec> pairs;
  for (int s = 0; s < 3; ++s) {
    for (int t = 0; t < 3; ++t) {
      if (s == t || std::abs(s - t) != 1) continue;
      GenerativePairSpec p;
      p.source_type = s;
      p.target_type = t;
      for (int g = 15 * s; g < 15 * s + 15; ++g) p.pool.push_back(g);
      p.strict = {15 * s, 15 * s + 1, 15 * s + 2};
      pairs.push_back(p);
    }
  }
  int target_nnz = 0;
  for (int c = 0; c < static_cast<int>(fx.cell_ids.size()); ++c) {
    if (fx.type_codes[static_cast<std::size_t>(c)] == 1) target_nnz += fx.indptr[c + 1] - fx.indptr[c];
  }
  std::cout << "[debug] " << target_nnz << " nonzero counts in the cells of type 1\n";
  REQUIRE_GT(target_nnz, 2 * 65536);
  auto opt = test_options();
  opt.init_mode = "clusters";
  opt.num_threads = 1;
  const auto one = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                  fx.type_codes, 3, "", "", pairs, {}, {}, {}, opt);
  opt.num_threads = 4;
  const auto four = fit_generative(fx.indptr, fx.indices, fx.values, fx.n_genes, fx.cell_ids, fx.x, fx.y,
                                   fx.type_codes, 3, "", "", pairs, {}, {}, {}, opt);
  double removed = 0.0;
  for (const double v : one.removed) removed += v;
  std::cout << "[debug] removed " << removed << " molecules on one thread\n";
  REQUIRE_GT(removed, 100.0);
  REQUIRE(one.removed == four.removed);
  REQUIRE(one.removed_without_retention == four.removed_without_retention);
  REQUIRE(one.ambient_scale == four.ambient_scale);
  REQUIRE(one.pair_alpha == four.pair_alpha);
  REQUIRE(one.pair_dose == four.pair_dose);
  REQUIRE(one.type_programs == four.type_programs);
  REQUIRE(one.cell_weights == four.cell_weights);
}
