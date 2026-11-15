#include "celladmix/association.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <Eigen/Dense>

namespace celladmix {

namespace {

// Run fn(i) for i in [0, n) on up to num_threads threads, handing out
// chunks of indices as threads become free (genes differ in their nonzeros).
void parallel_for(int n, int num_threads, const std::function<void(int)>& fn) {
  const int workers = std::max(1, std::min(num_threads, n));
  if (workers <= 1) {
    for (int i = 0; i < n; ++i) fn(i);
    return;
  }
  constexpr int kChunk = 4;
  std::atomic<int> next{0};
  std::vector<std::thread> threads;
  threads.reserve(static_cast<std::size_t>(workers));
  for (int w = 0; w < workers; ++w) {
    threads.emplace_back([&]() {
      for (;;) {
        const int begin = next.fetch_add(kChunk);
        if (begin >= n) break;
        const int end = std::min(n, begin + kChunk);
        for (int i = begin; i < end; ++i) fn(i);
      }
    });
  }
  for (auto& t : threads) t.join();
}

// Pseudo-inverse of a symmetric matrix: eigenvalues of absolute value below
// 1e-15 of the largest are dropped (the cutoff of numpy's pinv).
Eigen::MatrixXd symmetric_pinv(const Eigen::MatrixXd& a) {
  if (a.rows() == 0) return a;
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(a);
  const Eigen::VectorXd& lambda = eig.eigenvalues();
  const double top = std::max(lambda.cwiseAbs().maxCoeff(), 1e-300);
  Eigen::VectorXd inv(lambda.size());
  for (Eigen::Index i = 0; i < lambda.size(); ++i) {
    inv[i] = std::abs(lambda[i]) > 1e-15 * top ? 1.0 / lambda[i] : 0.0;
  }
  return eig.eigenvectors() * inv.asDiagonal() * eig.eigenvectors().transpose();
}

}  // namespace

AssociationFit fit_association_terms(
    const std::vector<int>& counts_indptr,
    const std::vector<int>& counts_indices,
    const std::vector<double>& counts_values,
    int n_genes,
    const std::vector<LowRankTerm>& terms,
    const LowRankTerm& fixed,
    const std::vector<double>& covariates,
    int n_covariates,
    const std::vector<int>& covariate_group,
    const std::vector<int>& gene_group,
    int n_iter,
    double tol,
    int num_threads) {
  const int n_cells = static_cast<int>(counts_indptr.size()) - 1;
  const int G = n_genes;
  const int K = static_cast<int>(terms.size());
  const int m = n_covariates;
  const int k_all = K + m;
  if (n_cells < 1) throw std::invalid_argument("fit_association_terms: no cells");
  if (G < 1) throw std::invalid_argument("fit_association_terms: no genes");
  if (counts_indices.size() != counts_values.size() ||
      static_cast<int>(counts_indices.size()) != counts_indptr.back()) {
    throw std::invalid_argument("fit_association_terms: counts arrays do not agree");
  }
  if (static_cast<long long>(covariates.size()) != static_cast<long long>(n_cells) * m) {
    throw std::invalid_argument("fit_association_terms: covariates must be n_cells x n_covariates");
  }
  if (static_cast<int>(covariate_group.size()) != m || static_cast<int>(gene_group.size()) != G) {
    throw std::invalid_argument("fit_association_terms: group codes do not match covariates and genes");
  }
  auto check_term = [&](const LowRankTerm& t, const std::string& what) {
    if (t.rank < 0 ||
        static_cast<long long>(t.cell_factors.size()) != static_cast<long long>(n_cells) * t.rank ||
        static_cast<long long>(t.gene_loadings.size()) != static_cast<long long>(t.rank) * G) {
      throw std::invalid_argument("fit_association_terms: " + what + " has the wrong shape");
    }
  };
  for (int k = 0; k < K; ++k) check_term(terms[k], "term " + std::to_string(k));
  check_term(fixed, "the fixed term");

  // the terms' cell factors side by side (n_cells x R) and, per factor
  // column, its term; the loadings gene-major (G x R) for one gene's lookup
  int R = 0;
  std::vector<int> col_term;
  for (int k = 0; k < K; ++k) {
    R += terms[k].rank;
    col_term.insert(col_term.end(), terms[k].rank, k);
  }
  const int Rf = fixed.rank;
  std::vector<double> U(static_cast<std::size_t>(n_cells) * R);
  std::vector<double> V(static_cast<std::size_t>(G) * R);
  {
    int offset = 0;
    for (int k = 0; k < K; ++k) {
      const int r = terms[k].rank;
      for (int c = 0; c < n_cells; ++c) {
        for (int j = 0; j < r; ++j) U[static_cast<std::size_t>(c) * R + offset + j] = terms[k].cell_factors[static_cast<std::size_t>(c) * r + j];
      }
      for (int j = 0; j < r; ++j) {
        for (int g = 0; g < G; ++g) V[static_cast<std::size_t>(g) * R + offset + j] = terms[k].gene_loadings[static_cast<std::size_t>(j) * G + g];
      }
      offset += r;
    }
  }
  std::vector<double> Vf(static_cast<std::size_t>(G) * Rf);
  for (int j = 0; j < Rf; ++j) {
    for (int g = 0; g < G; ++g) Vf[static_cast<std::size_t>(g) * Rf + j] = fixed.gene_loadings[static_cast<std::size_t>(j) * G + g];
  }
  const std::vector<double>& Uf = fixed.cell_factors;

  // the nonzero counts gene by gene
  std::vector<int> gene_ptr(G + 1, 0);
  for (int idx : counts_indices) {
    if (idx < 0 || idx >= G) throw std::invalid_argument("fit_association_terms: gene index out of range");
    ++gene_ptr[idx + 1];
  }
  for (int g = 0; g < G; ++g) gene_ptr[g + 1] += gene_ptr[g];
  std::vector<int> gene_cell(counts_indices.size());
  std::vector<double> gene_y(counts_indices.size());
  {
    std::vector<int> fill(gene_ptr.begin(), gene_ptr.end() - 1);
    for (int c = 0; c < n_cells; ++c) {
      for (int p = counts_indptr[c]; p < counts_indptr[c + 1]; ++p) {
        const int pos = fill[counts_indices[p]]++;
        gene_cell[pos] = c;
        gene_y[pos] = counts_values[p];
      }
    }
  }

  AssociationFit out;
  out.n_terms = K;
  out.n_covariates = m;
  out.n_genes = G;
  out.observed.assign(G, 0.0);
  for (int g = 0; g < G; ++g) {
    double s = 0.0;
    for (int p = gene_ptr[g]; p < gene_ptr[g + 1]; ++p) s += gene_y[p];
    out.observed[g] = s;
  }
  // the column sums of every term and covariate (the update's denominators)
  std::vector<double> u_sum(R, 0.0);
  for (int c = 0; c < n_cells; ++c) {
    for (int j = 0; j < R; ++j) u_sum[j] += U[static_cast<std::size_t>(c) * R + j];
  }
  out.term_totals.assign(static_cast<std::size_t>(K) * G, 0.0);
  for (int g = 0; g < G; ++g) {
    for (int j = 0; j < R; ++j) {
      out.term_totals[static_cast<std::size_t>(col_term[j]) * G + g] += u_sum[j] * V[static_cast<std::size_t>(g) * R + j];
    }
  }
  out.covariate_totals.assign(m, 0.0);
  for (int c = 0; c < n_cells; ++c) {
    for (int j = 0; j < m; ++j) out.covariate_totals[j] += covariates[static_cast<std::size_t>(c) * m + j];
  }

  // value of every term and covariate (x, length k_all) and of the fixed
  // background at cell c for gene g
  auto design = [&](int c, int g, double* x) -> double {
    for (int k = 0; k < K; ++k) x[k] = 0.0;
    const double* u = U.data() + static_cast<std::size_t>(c) * R;
    const double* v = V.data() + static_cast<std::size_t>(g) * R;
    for (int j = 0; j < R; ++j) x[col_term[j]] += u[j] * v[j];
    const double* cv = covariates.data() + static_cast<std::size_t>(c) * m;
    for (int j = 0; j < m; ++j) x[K + j] = cv[j];
    double f = 0.0;
    const double* uf = Uf.data() + static_cast<std::size_t>(c) * Rf;
    const double* vf = Vf.data() + static_cast<std::size_t>(g) * Rf;
    for (int j = 0; j < Rf; ++j) f += uf[j] * vf[j];
    return f;
  };

  // multiplicative updates, all genes together
  std::vector<double> coef(static_cast<std::size_t>(G) * k_all, 0.1);   // gene-major internally
  std::vector<double> next(coef.size());
  std::vector<double> change(G, 0.0);
  int it = 0;
  double max_change = 0.0;
  for (it = 0; it < n_iter; ++it) {
    parallel_for(G, num_threads, [&](int g) {
      std::vector<double> x(k_all), num(k_all, 0.0);
      const double* b = coef.data() + static_cast<std::size_t>(g) * k_all;
      for (int p = gene_ptr[g]; p < gene_ptr[g + 1]; ++p) {
        const double f = design(gene_cell[p], g, x.data());
        double mu = f;
        for (int k = 0; k < k_all; ++k) mu += b[k] * x[k];
        const double ratio = gene_y[p] / std::max(mu, 1e-12);
        for (int k = 0; k < k_all; ++k) num[k] += x[k] * ratio;
      }
      double* nb = next.data() + static_cast<std::size_t>(g) * k_all;
      double ch = 0.0;
      for (int k = 0; k < k_all; ++k) {
        const double total = k < K ? out.term_totals[static_cast<std::size_t>(k) * G + g] : out.covariate_totals[k - K];
        nb[k] = total > 0 ? b[k] * num[k] / std::max(total, 1e-12) : 0.0;
        ch = std::max(ch, std::abs(nb[k] - b[k]) / std::max(b[k], 1e-8));
      }
      change[g] = ch;
    });
    max_change = *std::max_element(change.begin(), change.end());
    coef.swap(next);
    if (max_change < tol) {
      ++it;
      break;
    }
  }
  out.iterations = it;
  out.final_change = max_change;

  // the expected information at the estimate, its pseudo-inverse and the
  // joint test, gene by gene
  out.coef.assign(static_cast<std::size_t>(k_all) * G, 0.0);
  out.se.assign(static_cast<std::size_t>(k_all) * G, 0.0);
  out.joint_stat.assign(G, 0.0);
  out.joint_df.assign(G, 0);
  out.joint_response.assign(G, 0.0);
  parallel_for(G, num_threads, [&](int g) {
    const double* b = coef.data() + static_cast<std::size_t>(g) * k_all;
    std::vector<double> x(k_all);
    Eigen::MatrixXd info = Eigen::MatrixXd::Zero(k_all, k_all);
    for (int c = 0; c < n_cells; ++c) {
      const double f = design(c, g, x.data());
      double mu = f;
      for (int k = 0; k < k_all; ++k) mu += b[k] * x[k];
      const double w = 1.0 / std::max(mu, 1e-12);
      for (int a = 0; a < k_all; ++a) {
        const double xa = x[a] * w;
        if (xa == 0.0) continue;
        for (int d = a; d < k_all; ++d) info(a, d) += xa * x[d];
      }
    }
    for (int a = 0; a < k_all; ++a) {
      for (int d = 0; d < a; ++d) info(a, d) = info(d, a);
    }
    const Eigen::MatrixXd cov = symmetric_pinv(info);
    for (int k = 0; k < k_all; ++k) {
      out.coef[static_cast<std::size_t>(k) * G + g] = b[k];
      out.se[static_cast<std::size_t>(k) * G + g] = std::sqrt(std::max(cov(k, k), 0.0));
    }
    std::vector<int> sel;
    for (int j = 0; j < m; ++j) {
      if (gene_group[g] < 0 || covariate_group[j] != gene_group[g]) sel.push_back(j);
    }
    if (!sel.empty()) {
      const int s = static_cast<int>(sel.size());
      Eigen::MatrixXd sub(s, s);
      Eigen::VectorXd bs(s);
      double response = 0.0;
      for (int i = 0; i < s; ++i) {
        bs[i] = b[K + sel[i]];
        response += b[K + sel[i]] * out.covariate_totals[sel[i]];
        for (int j = 0; j < s; ++j) sub(i, j) = cov(K + sel[i], K + sel[j]);
      }
      out.joint_stat[g] = bs.dot(symmetric_pinv(sub) * bs);
      out.joint_df[g] = s;
      out.joint_response[g] = response;
    }
  });
  return out;
}

}  // namespace celladmix
