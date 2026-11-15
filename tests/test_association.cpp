#include "celladmix/association.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <random>
#include <vector>

#include "test_framework.hpp"

using namespace celladmix;

namespace {

// A small problem with known structure: a rank-two own term, a rank-one
// admixed term, a rank-two fixed background, and neighbor-count covariates;
// counts drawn from the model with planted covariate rates.
struct Problem {
  int n_cells = 0;
  int n_genes = 0;
  std::vector<LowRankTerm> terms;
  LowRankTerm fixed;
  int m = 0;
  std::vector<double> covariates;     // n_cells x m
  std::vector<int> covariate_group;
  std::vector<int> gene_group;
  std::vector<double> truth;          // (terms + m) x genes
  std::vector<double> dense;          // n_cells x n_genes counts
  std::vector<int> indptr{0};
  std::vector<int> indices;
  std::vector<double> values;
};

Problem make_problem(int n_cells, int n_genes, unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  std::poisson_distribution<int> nb(0.8);
  Problem p;
  p.n_cells = n_cells;
  p.n_genes = n_genes;
  LowRankTerm own{2, {}, {}};
  LowRankTerm adm{1, {}, {}};
  p.fixed = LowRankTerm{2, {}, {}};
  p.m = 3;
  for (int c = 0; c < n_cells; ++c) {
    const double total = 20.0 + 60.0 * unif(rng);
    const double w = unif(rng);
    own.cell_factors.push_back(total * w);
    own.cell_factors.push_back(total * (1.0 - w));
    adm.cell_factors.push_back(total * 0.1 * unif(rng));
    p.fixed.cell_factors.push_back(total * 0.02);
    p.fixed.cell_factors.push_back(total);
    for (int j = 0; j < p.m; ++j) p.covariates.push_back(static_cast<double>(nb(rng)));
  }
  for (int r = 0; r < 2; ++r) {
    for (int g = 0; g < n_genes; ++g) own.gene_loadings.push_back((0.5 + unif(rng)) / n_genes);
  }
  for (int g = 0; g < n_genes; ++g) adm.gene_loadings.push_back(g % 3 == 0 ? 0.0 : (0.5 + unif(rng)) / n_genes);
  for (int g = 0; g < n_genes; ++g) p.fixed.gene_loadings.push_back(1.0 / n_genes);
  for (int g = 0; g < n_genes; ++g) p.fixed.gene_loadings.push_back(0.001 / n_genes);
  p.terms = {own, adm};
  p.covariate_group = {0, 1, 2};
  for (int g = 0; g < n_genes; ++g) p.gene_group.push_back(g % 4 == 0 ? 0 : -1);
  const int K = 2;
  p.truth.assign(static_cast<std::size_t>(K + p.m) * n_genes, 0.0);
  for (int g = 0; g < n_genes; ++g) {
    p.truth[0 * n_genes + g] = 1.0;
    p.truth[1 * n_genes + g] = 0.8;
  }
  p.truth[(K + 0) * n_genes + 1] = 0.6;     // gene 1 rises with covariate 0
  p.truth[(K + 2) * n_genes + 2] = 0.3;     // gene 2 rises with covariate 2
  p.dense.assign(static_cast<std::size_t>(n_cells) * n_genes, 0.0);
  for (int c = 0; c < n_cells; ++c) {
    for (int g = 0; g < n_genes; ++g) {
      double mu = 0.0;
      for (int k = 0; k < K; ++k) {
        const auto& t = p.terms[k];
        double v = 0.0;
        for (int r = 0; r < t.rank; ++r) v += t.cell_factors[c * t.rank + r] * t.gene_loadings[r * n_genes + g];
        mu += p.truth[k * n_genes + g] * v;
      }
      for (int r = 0; r < 2; ++r) mu += p.fixed.cell_factors[c * 2 + r] * p.fixed.gene_loadings[r * n_genes + g];
      for (int j = 0; j < p.m; ++j) mu += p.truth[(K + j) * n_genes + g] * p.covariates[c * p.m + j];
      std::poisson_distribution<int> draw(mu);
      p.dense[static_cast<std::size_t>(c) * n_genes + g] = draw(rng);
    }
  }
  for (int c = 0; c < n_cells; ++c) {
    for (int g = 0; g < n_genes; ++g) {
      const double y = p.dense[static_cast<std::size_t>(c) * n_genes + g];
      if (y > 0) {
        p.indices.push_back(g);
        p.values.push_back(y);
      }
    }
    p.indptr.push_back(static_cast<int>(p.indices.size()));
  }
  return p;
}

AssociationFit fit(const Problem& p, int threads, int n_iter = 200) {
  return fit_association_terms(p.indptr, p.indices, p.values, p.n_genes, p.terms, p.fixed,
                               p.covariates, p.m, p.covariate_group, p.gene_group, n_iter, 1e-6, threads);
}

// The dense estimator the host languages ran before: the multiplicative
// update over every cell and gene and the expected information.
struct Dense {
  std::vector<double> coef;   // k x G
  std::vector<double> info;   // G x k x k
};

Dense dense_reference(const Problem& p, int n_iter) {
  const int N = p.n_cells, G = p.n_genes, K = static_cast<int>(p.terms.size()), m = p.m, k = K + m;
  std::vector<double> X(static_cast<std::size_t>(N) * G * k), F(static_cast<std::size_t>(N) * G);
  for (int c = 0; c < N; ++c) {
    for (int g = 0; g < G; ++g) {
      for (int t = 0; t < K; ++t) {
        double v = 0.0;
        const auto& term = p.terms[t];
        for (int r = 0; r < term.rank; ++r) v += term.cell_factors[c * term.rank + r] * term.gene_loadings[r * G + g];
        X[(static_cast<std::size_t>(c) * G + g) * k + t] = v;
      }
      for (int j = 0; j < m; ++j) X[(static_cast<std::size_t>(c) * G + g) * k + K + j] = p.covariates[c * m + j];
      double f = 0.0;
      for (int r = 0; r < p.fixed.rank; ++r) f += p.fixed.cell_factors[c * p.fixed.rank + r] * p.fixed.gene_loadings[r * G + g];
      F[static_cast<std::size_t>(c) * G + g] = f;
    }
  }
  Dense d;
  d.coef.assign(static_cast<std::size_t>(k) * G, 0.1);
  for (int it = 0; it < n_iter; ++it) {
    std::vector<double> num(static_cast<std::size_t>(k) * G, 0.0), col(static_cast<std::size_t>(k) * G, 0.0);
    for (int c = 0; c < N; ++c) {
      for (int g = 0; g < G; ++g) {
        const double* x = &X[(static_cast<std::size_t>(c) * G + g) * k];
        double mu = F[static_cast<std::size_t>(c) * G + g];
        for (int a = 0; a < k; ++a) mu += d.coef[a * G + g] * x[a];
        const double ratio = p.dense[static_cast<std::size_t>(c) * G + g] / std::max(mu, 1e-12);
        for (int a = 0; a < k; ++a) {
          num[a * G + g] += x[a] * ratio;
          col[a * G + g] += x[a];
        }
      }
    }
    double change = 0.0;
    std::vector<double> next(d.coef.size());
    for (std::size_t i = 0; i < next.size(); ++i) {
      next[i] = col[i] > 0 ? d.coef[i] * num[i] / std::max(col[i], 1e-12) : 0.0;
      change = std::max(change, std::abs(next[i] - d.coef[i]) / std::max(d.coef[i], 1e-8));
    }
    d.coef = next;
    if (change < 1e-6) break;
  }
  d.info.assign(static_cast<std::size_t>(G) * k * k, 0.0);
  for (int c = 0; c < N; ++c) {
    for (int g = 0; g < G; ++g) {
      const double* x = &X[(static_cast<std::size_t>(c) * G + g) * k];
      double mu = F[static_cast<std::size_t>(c) * G + g];
      for (int a = 0; a < k; ++a) mu += d.coef[a * G + g] * x[a];
      const double w = 1.0 / std::max(mu, 1e-12);
      for (int a = 0; a < k; ++a) {
        for (int b = 0; b < k; ++b) d.info[(static_cast<std::size_t>(g) * k + a) * k + b] += x[a] * x[b] * w;
      }
    }
  }
  return d;
}

double rel_diff(double a, double b) { return std::abs(a - b) / std::max({std::abs(a), std::abs(b), 1e-12}); }

}  // namespace

TEST_CASE("The association regression matches the dense estimator") {
  const Problem p = make_problem(300, 9, 7);
  const AssociationFit f = fit(p, 1);
  const Dense d = dense_reference(p, 200);
  const int k = f.n_terms + f.n_covariates;
  REQUIRE(k == 5);
  for (int a = 0; a < k; ++a) {
    for (int g = 0; g < p.n_genes; ++g) {
      const double x = f.coef[a * p.n_genes + g], y = d.coef[a * p.n_genes + g];
      REQUIRE(std::abs(x - y) <= 1e-9 * std::max(1.0, std::abs(y)));
    }
  }
  // the standard error of every coefficient from the dense information
  for (int g = 0; g < p.n_genes; ++g) {
    std::vector<double> info(d.info.begin() + static_cast<std::ptrdiff_t>(g) * k * k,
                             d.info.begin() + static_cast<std::ptrdiff_t>(g + 1) * k * k);
    // the information is well conditioned here: invert by Gauss-Jordan
    std::vector<double> inv(static_cast<std::size_t>(k) * k, 0.0);
    for (int i = 0; i < k; ++i) inv[i * k + i] = 1.0;
    for (int col = 0; col < k; ++col) {
      int piv = col;
      for (int r = col + 1; r < k; ++r) if (std::abs(info[r * k + col]) > std::abs(info[piv * k + col])) piv = r;
      for (int j = 0; j < k; ++j) { std::swap(info[col * k + j], info[piv * k + j]); std::swap(inv[col * k + j], inv[piv * k + j]); }
      const double div = info[col * k + col];
      for (int j = 0; j < k; ++j) { info[col * k + j] /= div; inv[col * k + j] /= div; }
      for (int r = 0; r < k; ++r) {
        if (r == col) continue;
        const double fac = info[r * k + col];
        for (int j = 0; j < k; ++j) { info[r * k + j] -= fac * info[col * k + j]; inv[r * k + j] -= fac * inv[col * k + j]; }
      }
    }
    for (int a = 0; a < k; ++a) {
      if (f.coef[a * p.n_genes + g] == 0.0) continue;   // a scale at the boundary: the information is singular there
      const double dense_se = std::sqrt(std::max(inv[a * k + a], 0.0));
      if (rel_diff(f.se[a * p.n_genes + g], dense_se) >= 1e-6) {
        throw std::runtime_error("gene " + std::to_string(g) + " scale " + std::to_string(a) + " value " +
                                 std::to_string(f.coef[a * p.n_genes + g]) + " se " + std::to_string(f.se[a * p.n_genes + g]) +
                                 " dense " + std::to_string(dense_se));
      }
    }
  }
  REQUIRE(f.iterations >= 1 && f.iterations <= 200);
}

TEST_CASE("The association regression is the same on any number of threads") {
  const Problem p = make_problem(400, 13, 11);
  const AssociationFit one = fit(p, 1);
  const AssociationFit four = fit(p, 4);
  REQUIRE(one.coef == four.coef);
  REQUIRE(one.se == four.se);
  REQUIRE(one.joint_stat == four.joint_stat);
  REQUIRE(one.iterations == four.iterations);
}

TEST_CASE("The association regression recovers planted covariate rates") {
  const Problem p = make_problem(6000, 6, 3);
  const AssociationFit f = fit(p, 4, 2000);
  const int G = p.n_genes, K = 2;
  // gene 1 rises with covariate 0 by 0.6, gene 2 with covariate 2 by 0.3
  const double b1 = f.coef[(K + 0) * G + 1], s1 = f.se[(K + 0) * G + 1];
  const double b2 = f.coef[(K + 2) * G + 2], s2 = f.se[(K + 2) * G + 2];
  REQUIRE(std::abs(b1 - 0.6) < 4 * s1 && b1 / s1 > 6);
  REQUIRE(std::abs(b2 - 0.3) < 4 * s2 && b2 / s2 > 6);
  // no covariate of a gene without a planted rate reaches a z of 4
  for (int g : {3, 4, 5}) {
    for (int j = 0; j < 3; ++j) {
      const double se = f.se[(K + j) * G + g];
      REQUIRE(se <= 0 || f.coef[(K + j) * G + g] / se < 4);
    }
  }
  // the joint test excludes the gene's own group: gene 4 belongs to group 0
  REQUIRE(f.joint_df[4] == 2);
  REQUIRE(f.joint_df[1] == 3);
  REQUIRE(f.joint_stat[1] > 36.0);
  REQUIRE(f.observed[1] > 0);
}

TEST_CASE("The association regression handles empty genes and covariates and checks its input") {
  Problem p = make_problem(200, 5, 5);
  // gene 4 without any count, covariate 1 zero everywhere
  std::vector<int> indptr{0}, indices;
  std::vector<double> values;
  for (int c = 0; c < p.n_cells; ++c) {
    for (int q = p.indptr[c]; q < p.indptr[c + 1]; ++q) {
      if (p.indices[q] == 4) continue;
      indices.push_back(p.indices[q]);
      values.push_back(p.values[q]);
    }
    indptr.push_back(static_cast<int>(indices.size()));
    p.covariates[c * p.m + 1] = 0.0;
  }
  p.indptr = indptr;
  p.indices = indices;
  p.values = values;
  const AssociationFit f = fit(p, 2);
  const int G = p.n_genes, K = 2;
  REQUIRE(f.observed[4] == 0.0);
  for (int a = 0; a < K + p.m; ++a) REQUIRE(f.coef[a * G + 4] == 0.0);
  for (int g = 0; g < G; ++g) REQUIRE(f.coef[(K + 1) * G + g] == 0.0);
  for (double v : f.se) REQUIRE(std::isfinite(v));
  for (double v : f.joint_stat) REQUIRE(std::isfinite(v));
  bool threw = false;
  try {
    fit_association_terms(p.indptr, p.indices, p.values, p.n_genes, p.terms, p.fixed,
                          std::vector<double>(3), p.m, p.covariate_group, p.gene_group, 10, 1e-6, 1);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  REQUIRE(threw);
}
