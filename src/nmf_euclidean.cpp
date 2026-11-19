#include "celladmix/nmf_euclidean.hpp"

#include "celladmix/nmf_stability.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_map>

#include "subpar/range.hpp"

namespace celladmix {

// Weighted Euclidean/least-squares NMF implementation backing the ls_nmf path.

// Derive inverse column-frequency weights from a dense matrix.
std::vector<double> default_column_weights(const DenseMatrix& x) {
  auto sums = x.col_sums();
  for (double& value : sums) {
    value = 1.0 / std::max(value, 1e-8);
  }
  return sums;
}

// Derive inverse column-frequency weights from a sparse matrix.
std::vector<double> default_column_weights(const SparseRowMatrix& x) {
  auto sums = x.col_sums();
  for (double& value : sums) {
    value = 1.0 / std::max(value, 1e-8);
  }
  return sums;
}

// Evaluate weighted squared reconstruction error for dense inputs.
double weighted_reconstruction_loss(
    const DenseMatrix& x,
    const DenseMatrix& reconstruction,
    const std::vector<double>& column_weights) {
  if (x.rows() != reconstruction.rows() || x.cols() != reconstruction.cols()) {
    throw std::runtime_error("Matrices must match for weighted_reconstruction_loss");
  }
  if (static_cast<int>(column_weights.size()) != x.cols()) {
    throw std::runtime_error("column_weights length must match matrix columns");
  }

  double loss = 0.0;
  for (int i = 0; i < x.rows(); ++i) {
    for (int j = 0; j < x.cols(); ++j) {
      const double diff = x(i, j) - reconstruction(i, j);
      loss += column_weights[static_cast<std::size_t>(j)] * diff * diff;
    }
  }
  return loss;
}

// Evaluate weighted squared reconstruction error for sparse inputs.
double weighted_reconstruction_loss(
    const SparseRowMatrix& x,
    const DenseMatrix& reconstruction,
    const std::vector<double>& column_weights) {
  if (x.rows() != reconstruction.rows() || x.cols() != reconstruction.cols()) {
    throw std::runtime_error("Matrices must match for weighted_reconstruction_loss");
  }
  if (static_cast<int>(column_weights.size()) != x.cols()) {
    throw std::runtime_error("column_weights length must match matrix columns");
  }

  double loss = 0.0;
  for (int i = 0; i < reconstruction.rows(); ++i) {
    for (int j = 0; j < reconstruction.cols(); ++j) {
      const double value = reconstruction(i, j);
      loss += column_weights[static_cast<std::size_t>(j)] * value * value;
    }
  }
  for (int i = 0; i < x.rows(); ++i) {
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      const int j = x.indices()[static_cast<std::size_t>(p)];
      const double value = x.values()[static_cast<std::size_t>(p)];
      loss += column_weights[static_cast<std::size_t>(j)] *
          (value * value - 2.0 * value * reconstruction(i, j));
    }
  }
  return loss;
}

namespace {

// Estimate a dense matrix scale for legacy initialization.
double dense_mean(const DenseMatrix& x) {
  return std::accumulate(x.data().begin(), x.data().end(), 0.0) /
      static_cast<double>(std::max(1, x.rows() * x.cols()));
}

// Estimate a dense matrix maximum for RNMF-style initialization.
double dense_max(const DenseMatrix& x) {
  return x.data().empty() ? 0.0 : *std::max_element(x.data().begin(), x.data().end());
}

// Estimate a sparse matrix scale for legacy initialization.
double sparse_mean(const SparseRowMatrix& x) {
  return std::accumulate(x.values().begin(), x.values().end(), 0.0) /
      static_cast<double>(std::max(1, x.rows() * x.cols()));
}

// Estimate a sparse matrix maximum for RNMF-style initialization.
double sparse_max(const SparseRowMatrix& x) {
  return x.values().empty() ? 0.0 : *std::max_element(x.values().begin(), x.values().end());
}

// Clamp the requested worker count to the available amount of work.
int effective_workers(int requested, int num_tasks) {
  if (num_tasks <= 0) {
    return 1;
  }
  return std::max(1, subpar::sanitize_num_workers(requested, num_tasks));
}

// Randomly initialize W under the requested initialization style.
DenseMatrix initialize_w(
    int rows,
    int rank,
    double scale_x,
    const WeightedNmfOptions& options,
    std::mt19937& rng) {
  DenseMatrix w(rows, rank, 0.0);
  if (options.random_init == "rnmf") {
    std::uniform_real_distribution<double> random_uniform(0.0, std::max(scale_x, 1.0));
    for (int i = 0; i < w.rows(); ++i) {
      for (int a = 0; a < w.cols(); ++a) {
        w(i, a) = std::max(random_uniform(rng), 1e-12);
      }
    }
  } else {
    std::uniform_real_distribution<double> random_unit(0.2, 1.0);
    for (int i = 0; i < w.rows(); ++i) {
      for (int a = 0; a < w.cols(); ++a) {
        w(i, a) = std::max(1e-3, scale_x * random_unit(rng));
      }
    }
  }
  return w;
}

// Randomly initialize H under the requested initialization style.
DenseMatrix initialize_h(
    int rank,
    int cols,
    double scale_x,
    const WeightedNmfOptions& options,
    std::mt19937& rng) {
  DenseMatrix h(rank, cols, 0.0);
  if (options.random_init == "rnmf") {
    std::uniform_real_distribution<double> random_uniform(0.0, std::max(scale_x, 1.0));
    for (int a = 0; a < h.rows(); ++a) {
      for (int j = 0; j < h.cols(); ++j) {
        h(a, j) = std::max(random_uniform(rng), 1e-12);
      }
    }
  } else {
    std::uniform_real_distribution<double> random_unit(0.2, 1.0);
    for (int a = 0; a < h.rows(); ++a) {
      for (int j = 0; j < h.cols(); ++j) {
        h(a, j) = std::max(1e-3, scale_x * random_unit(rng));
      }
    }
  }
  return h;
}

// Compute dense row sums used by group-aware initialization.
std::vector<double> dense_row_sums(const DenseMatrix& x) {
  std::vector<double> sums(static_cast<std::size_t>(x.rows()), 0.0);
  for (int i = 0; i < x.rows(); ++i) {
    double total = 0.0;
    for (int j = 0; j < x.cols(); ++j) {
      total += x(i, j);
    }
    sums[static_cast<std::size_t>(i)] = total;
  }
  return sums;
}

// Compute sparse row sums used by group-aware initialization.
std::vector<double> sparse_row_sums(const SparseRowMatrix& x) {
  std::vector<double> sums(static_cast<std::size_t>(x.rows()), 0.0);
  for (int i = 0; i < x.rows(); ++i) {
    double total = 0.0;
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      total += x.values()[static_cast<std::size_t>(p)];
    }
    sums[static_cast<std::size_t>(i)] = total;
  }
  return sums;
}

// Choose the largest initialization groups when there are more groups than factors.
std::vector<int> select_top_init_groups(const std::vector<int>& init_groups, int rank) {
  std::unordered_map<int, int> counts;
  for (const int group : init_groups) {
    if (group >= 0) {
      ++counts[group];
    }
  }
  std::vector<std::pair<int, int>> ordered(counts.begin(), counts.end());
  std::sort(
      ordered.begin(),
      ordered.end(),
      [](const std::pair<int, int>& lhs, const std::pair<int, int>& rhs) {
        if (lhs.second != rhs.second) {
          return lhs.second > rhs.second;
        }
        return lhs.first < rhs.first;
      });
  if (static_cast<int>(ordered.size()) > rank) {
    ordered.resize(static_cast<std::size_t>(rank));
  }
  std::vector<int> out;
  out.reserve(ordered.size());
  for (const auto& item : ordered) {
    out.push_back(item.first);
  }
  return out;
}

// Decide whether group-informed initialization is informative enough to use.
bool should_use_group_init(const std::vector<int>& init_groups, int rank) {
  return select_top_init_groups(init_groups, rank).size() >= 2U;
}

// Seed H from dense group averages when cluster-aware initialization is requested.
DenseMatrix group_init_h_dense(
    const DenseMatrix& x,
    const std::vector<int>& init_groups,
    DenseMatrix h) {
  const auto top_groups = select_top_init_groups(init_groups, h.rows());
  if (top_groups.size() < 2U) {
    return h;
  }

  std::unordered_map<int, int> factor_by_group;
  for (std::size_t factor = 0; factor < top_groups.size(); ++factor) {
    factor_by_group.emplace(top_groups[factor], static_cast<int>(factor));
  }

  std::vector<int> counts(static_cast<std::size_t>(h.rows()), 0);
  for (int i = 0; i < x.rows(); ++i) {
    const auto it = factor_by_group.find(init_groups[static_cast<std::size_t>(i)]);
    if (it == factor_by_group.end()) {
      continue;
    }
    const int factor = it->second;
    ++counts[static_cast<std::size_t>(factor)];
    for (int j = 0; j < x.cols(); ++j) {
      h(factor, j) += x(i, j);
    }
  }

  for (int factor = 0; factor < static_cast<int>(top_groups.size()); ++factor) {
    const double denom = static_cast<double>(std::max(counts[static_cast<std::size_t>(factor)], 1));
    for (int j = 0; j < h.cols(); ++j) {
      h(factor, j) = std::max(h(factor, j) / denom, 1e-10);
    }
  }
  return h;
}

// Seed H from sparse group averages when cluster-aware initialization is requested.
DenseMatrix group_init_h_sparse(
    const SparseRowMatrix& x,
    const std::vector<int>& init_groups,
    DenseMatrix h) {
  const auto top_groups = select_top_init_groups(init_groups, h.rows());
  if (top_groups.size() < 2U) {
    return h;
  }

  std::unordered_map<int, int> factor_by_group;
  for (std::size_t factor = 0; factor < top_groups.size(); ++factor) {
    factor_by_group.emplace(top_groups[factor], static_cast<int>(factor));
  }

  std::vector<int> counts(static_cast<std::size_t>(h.rows()), 0);
  for (int i = 0; i < x.rows(); ++i) {
    const auto it = factor_by_group.find(init_groups[static_cast<std::size_t>(i)]);
    if (it == factor_by_group.end()) {
      continue;
    }
    const int factor = it->second;
    ++counts[static_cast<std::size_t>(factor)];
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      h(factor, x.indices()[static_cast<std::size_t>(p)]) += x.values()[static_cast<std::size_t>(p)];
    }
  }

  for (int factor = 0; factor < static_cast<int>(top_groups.size()); ++factor) {
    const double denom = static_cast<double>(std::max(counts[static_cast<std::size_t>(factor)], 1));
    for (int j = 0; j < h.cols(); ++j) {
      h(factor, j) = std::max(h(factor, j) / denom, 1e-10);
    }
  }
  return h;
}

// Initialize W by projecting dense rows onto a seeded H matrix.
DenseMatrix initialized_w_from_h(
    const DenseMatrix& x,
    const DenseMatrix& h,
    const WeightedNmfOptions& options,
    std::mt19937& rng,
    double scale_x) {
  DenseMatrix w = initialize_w(x.rows(), h.rows(), scale_x, options, rng);
  const DenseMatrix scores = project_to_factors(x, h);
  const auto totals = dense_row_sums(x);
  for (int i = 0; i < w.rows(); ++i) {
    const double scale = std::max(totals[static_cast<std::size_t>(i)], 1.0);
    for (int a = 0; a < w.cols(); ++a) {
      w(i, a) = std::max(scores(i, a) * scale, 1e-10);
    }
  }
  return w;
}

// Initialize W by projecting sparse rows onto a seeded H matrix.
DenseMatrix initialized_w_from_h(
    const SparseRowMatrix& x,
    const DenseMatrix& h,
    const WeightedNmfOptions& options,
    std::mt19937& rng,
    double scale_x) {
  DenseMatrix w = initialize_w(x.rows(), h.rows(), scale_x, options, rng);
  const DenseMatrix scores = project_to_factors(x, h);
  const auto totals = sparse_row_sums(x);
  for (int i = 0; i < w.rows(); ++i) {
    const double scale = std::max(totals[static_cast<std::size_t>(i)], 1.0);
    for (int a = 0; a < w.cols(); ++a) {
      w(i, a) = std::max(scores(i, a) * scale, 1e-10);
    }
  }
  return w;
}

// Renormalize factor scales without changing the W*H reconstruction.
void renormalize_factors(DenseMatrix& w, DenseMatrix& h) {
  for (int a = 0; a < h.rows(); ++a) {
    double row_sum = 0.0;
    for (int j = 0; j < h.cols(); ++j) {
      row_sum += h(a, j);
    }
    if (row_sum > 0.0) {
      for (int j = 0; j < h.cols(); ++j) {
        h(a, j) /= row_sum;
      }
      for (int i = 0; i < w.rows(); ++i) {
        w(i, a) *= row_sum;
      }
    }
  }
}

// Apply one guarded multiplicative-update step.
double multiplicative_update(
    double current,
    double numerator,
    double denominator,
    const WeightedNmfOptions& options) {
  if (options.lee_style_epsilon) {
    return std::max(current * numerator, options.update_epsilon) /
        (denominator + options.update_epsilon);
  }
  const double updated = current * numerator / std::max(denominator, options.update_epsilon);
  return std::max(updated, options.update_epsilon);
}

// Form the dense Gram matrix X^T X over rows.
DenseMatrix gram_rows(const DenseMatrix& x) {
  DenseMatrix out(x.cols(), x.cols(), 0.0);
  for (int i = 0; i < x.rows(); ++i) {
    for (int a = 0; a < x.cols(); ++a) {
      const double left = x(i, a);
      for (int b = 0; b < x.cols(); ++b) {
        out(a, b) += left * x(i, b);
      }
    }
  }
  return out;
}

// Form a column-weighted Gram matrix for H updates.
DenseMatrix weighted_gram_rows(const DenseMatrix& h, const std::vector<double>& column_weights) {
  DenseMatrix out(h.rows(), h.rows(), 0.0);
  for (int a = 0; a < h.rows(); ++a) {
    for (int b = 0; b < h.rows(); ++b) {
      double sum = 0.0;
      for (int j = 0; j < h.cols(); ++j) {
        sum += column_weights[static_cast<std::size_t>(j)] * h(a, j) * h(b, j);
      }
      out(a, b) = sum;
    }
  }
  return out;
}

// Update H for dense weighted Euclidean NMF.
void update_h_dense(
    const DenseMatrix& x,
    const std::vector<double>& column_weights,
    const DenseMatrix& w,
    const DenseMatrix& h,
    DenseMatrix& out_h,
    const WeightedNmfOptions& options) {
  DenseMatrix wh = multiply(w, h);
  for (int a = 0; a < h.rows(); ++a) {
    for (int j = 0; j < h.cols(); ++j) {
      double numerator = 0.0;
      double denominator = 0.0;
      for (int i = 0; i < x.rows(); ++i) {
        const double weight = column_weights[static_cast<std::size_t>(j)];
        numerator += w(i, a) * weight * x(i, j);
        denominator += w(i, a) * weight * wh(i, j);
      }
      out_h(a, j) = multiplicative_update(out_h(a, j), numerator, denominator, options);
    }
  }
}

// Update W for dense weighted Euclidean NMF.
void update_w_dense(
    const DenseMatrix& x,
    const std::vector<double>& column_weights,
    const DenseMatrix& w,
    const DenseMatrix& h,
    DenseMatrix& out_w,
    const WeightedNmfOptions& options) {
  DenseMatrix wh = multiply(w, h);
  for (int i = 0; i < w.rows(); ++i) {
    for (int a = 0; a < w.cols(); ++a) {
      double numerator = 0.0;
      double denominator = 0.0;
      for (int j = 0; j < x.cols(); ++j) {
        const double weight = column_weights[static_cast<std::size_t>(j)];
        numerator += h(a, j) * weight * x(i, j);
        denominator += h(a, j) * weight * wh(i, j);
      }
      out_w(i, a) = multiplicative_update(out_w(i, a), numerator, denominator, options);
    }
  }
}

// Compute the sparse numerator needed for Euclidean H updates.
DenseMatrix sparse_numerator_h(
    const SparseRowMatrix& x,
    const DenseMatrix& w,
    const std::vector<double>& column_weights) {
  DenseMatrix numerator(w.cols(), x.cols(), 0.0);
  for (int i = 0; i < x.rows(); ++i) {
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      const int j = x.indices()[static_cast<std::size_t>(p)];
      const double value = x.values()[static_cast<std::size_t>(p)];
      const double weight = column_weights[static_cast<std::size_t>(j)];
      for (int a = 0; a < w.cols(); ++a) {
        numerator(a, j) += w(i, a) * weight * value;
      }
    }
  }
  return numerator;
}

// Compute the sparse numerator needed for Euclidean W updates.
DenseMatrix sparse_numerator_w(
    const SparseRowMatrix& x,
    const DenseMatrix& h,
    const std::vector<double>& column_weights) {
  DenseMatrix numerator(x.rows(), h.rows(), 0.0);
  for (int i = 0; i < x.rows(); ++i) {
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      const int j = x.indices()[static_cast<std::size_t>(p)];
      const double value = x.values()[static_cast<std::size_t>(p)];
      const double weight = column_weights[static_cast<std::size_t>(j)];
      for (int a = 0; a < h.rows(); ++a) {
        numerator(i, a) += h(a, j) * weight * value;
      }
    }
  }
  return numerator;
}

// Rows are processed in blocks whose size depends only on the row count, and
// the partial sums of the blocks are combined in block order, so that a result
// does not depend on the number of threads.
int row_block_size(int rows) {
  return std::max(1024, (rows + 63) / 64);
}

// Run body(block, start, end) over the blocks of n_items items on up to
// workers threads.
template <typename Body>
void for_each_block(int n_items, int block, int workers, const Body& body) {
  const int n_blocks = (n_items + block - 1) / block;
  auto run_block = [&](int b) {
    const int start = b * block;
    body(b, start, std::min(n_items, start + block));
  };
  if (workers <= 1 || n_blocks <= 1) {
    for (int b = 0; b < n_blocks; ++b) {
      run_block(b);
    }
    return;
  }
  subpar::parallelize_range<true>(std::min(workers, n_blocks), n_blocks, [&](int, int start, int length) {
    for (int b = start; b < start + length; ++b) {
      run_block(b);
    }
  });
}

// The profiles stored by column, ht[j * rank + a] = h(a, j), so that a pass
// over the nonzeros reads each column's profile contiguously.
std::vector<double> profiles_by_column(const DenseMatrix& h) {
  const std::size_t rank = static_cast<std::size_t>(h.rows());
  std::vector<double> ht(static_cast<std::size_t>(h.cols()) * rank);
  for (int a = 0; a < h.rows(); ++a) {
    for (int j = 0; j < h.cols(); ++j) {
      ht[static_cast<std::size_t>(j) * rank + static_cast<std::size_t>(a)] = h(a, j);
    }
  }
  return ht;
}

void profiles_from_columns(const std::vector<double>& ht, DenseMatrix& h) {
  const std::size_t rank = static_cast<std::size_t>(h.rows());
  for (int a = 0; a < h.rows(); ++a) {
    for (int j = 0; j < h.cols(); ++j) {
      h(a, j) = ht[static_cast<std::size_t>(j) * rank + static_cast<std::size_t>(a)];
    }
  }
}

// The column-weighted Gram matrix of the profiles, sum_j w_j h(:, j) h(:, j)^T.
std::vector<double> weighted_gram_by_column(
    const std::vector<double>& ht,
    const std::vector<double>& column_weights,
    int rank) {
  const std::size_t r = static_cast<std::size_t>(rank);
  std::vector<double> gram(r * r, 0.0);
  for (std::size_t j = 0; j < column_weights.size(); ++j) {
    const double* hj = ht.data() + j * r;
    const double wj = column_weights[j];
    for (std::size_t a = 0; a < r; ++a) {
      const double left = wj * hj[a];
      for (std::size_t c = 0; c < r; ++c) {
        gram[a * r + c] += left * hj[c];
      }
    }
  }
  return gram;
}

// Run one dense Euclidean NMF fit from a single seed.
WeightedNmfResult weighted_nmf_single(
    const DenseMatrix& x,
    const std::vector<double>& column_weights,
    const WeightedNmfOptions& options) {
  std::mt19937 rng(options.seed);
  const double init_scale = options.random_init == "rnmf" ? dense_max(x) : dense_mean(x);
  DenseMatrix h = initialize_h(options.rank, x.cols(), init_scale, options, rng);
  const bool use_group_init = !options.init_groups.empty() &&
      should_use_group_init(options.init_groups, options.rank);
  if (!options.init_groups.empty()) {
    if (static_cast<int>(options.init_groups.size()) != x.rows()) {
      throw std::runtime_error("init_groups length must match NMF matrix rows");
    }
    if (use_group_init) {
      h = group_init_h_dense(x, options.init_groups, std::move(h));
    }
  }
  DenseMatrix w = !use_group_init
      ? initialize_w(x.rows(), options.rank, init_scale, options, rng)
      : initialized_w_from_h(x, h, options, rng, init_scale);

  WeightedNmfResult result;
  double previous_loss = std::numeric_limits<double>::infinity();

  for (int iteration = 0; iteration < options.max_iterations; ++iteration) {
    DenseMatrix wh = multiply(w, h);
    const double loss = weighted_reconstruction_loss(x, wh, column_weights);
    result.losses.push_back(loss);
    if (std::abs(previous_loss - loss) / std::max(loss, 1e-8) < options.tolerance) {
      break;
    }
    previous_loss = loss;

    update_h_dense(x, column_weights, w, h, h, options);
    if (options.renormalize_each_iteration) {
      renormalize_factors(w, h);
    }
    update_w_dense(x, column_weights, w, h, w, options);
  }

  result.w = std::move(w);
  result.h = std::move(h);
  result.selected_seed = options.seed;
  result.selected_run = 0;
  result.candidate_final_losses = {result.losses.empty() ? std::numeric_limits<double>::infinity() : result.losses.back()};
  result.candidate_matched_correlations = {1.0};
  result.selected_factor_stability = std::vector<double>(static_cast<std::size_t>(result.h.rows()), 1.0);
  result.stability_comparison_runs = 0;
  result.stable_factor_count = 0;
  result.stability_threshold = kStableFactorThreshold;
  return result;
}

// Run one sparse Euclidean NMF fit from a single seed.
// Run one sparse Euclidean NMF fit from a single seed. Each iteration makes
// two passes over the nonzeros: the first accumulates, per row block, W^T W,
// the cross term of the loss and the numerator of the H update; the second
// forms the numerator of the W update and updates each row in place. The
// blocks are combined in a fixed order, so the fit is the same for any
// number of threads.
WeightedNmfResult weighted_nmf_single(
    const SparseRowMatrix& x,
    const std::vector<double>& column_weights,
    const WeightedNmfOptions& options) {
  std::mt19937 rng(options.seed);
  const double init_scale = options.random_init == "rnmf" ? sparse_max(x) : sparse_mean(x);
  DenseMatrix h = initialize_h(options.rank, x.cols(), init_scale, options, rng);
  const bool use_group_init = !options.init_groups.empty() &&
      should_use_group_init(options.init_groups, options.rank);
  if (!options.init_groups.empty()) {
    if (static_cast<int>(options.init_groups.size()) != x.rows()) {
      throw std::runtime_error("init_groups length must match NMF matrix rows");
    }
    if (use_group_init) {
      h = group_init_h_sparse(x, options.init_groups, std::move(h));
    }
  }
  DenseMatrix w = !use_group_init
      ? initialize_w(x.rows(), options.rank, init_scale, options, rng)
      : initialized_w_from_h(x, h, options, rng, init_scale);

  const int rank = options.rank;
  const std::size_t r = static_cast<std::size_t>(rank);
  const int n_rows = x.rows();
  const int n_cols = x.cols();
  const std::size_t col_stride = static_cast<std::size_t>(n_cols) * r;
  const auto& indptr = x.indptr();
  const auto& indices = x.indices();
  const auto& values = x.values();
  const int workers = effective_workers(options.num_threads, n_rows);
  const int block = row_block_size(n_rows);
  const int n_blocks = (n_rows + block - 1) / block;

  std::vector<double> ht = profiles_by_column(h);
  std::vector<double>& wd = w.data();

  WeightedNmfResult result;
  double previous_loss = std::numeric_limits<double>::infinity();

  // Constant data term of the weighted squared loss.
  double x_squared_weighted = 0.0;
  for (std::size_t p = 0; p < values.size(); ++p) {
    x_squared_weighted += column_weights[static_cast<std::size_t>(indices[p])] * values[p] * values[p];
  }

  std::vector<double> block_numerator(static_cast<std::size_t>(n_blocks) * col_stride);
  std::vector<double> block_gram(static_cast<std::size_t>(n_blocks) * r * r);
  std::vector<double> block_cross(static_cast<std::size_t>(n_blocks));
  std::vector<double> gram_w(r * r);
  std::vector<double> numerator_h(col_stride);

  for (int iteration = 0; iteration < options.max_iterations; ++iteration) {
    // First pass: per row block, W^T W, the cross term sum_ij w_j x_ij (WH)_ij
    // of the loss, and sum_i x_ij w(i, a) for the H update.
    std::fill(block_numerator.begin(), block_numerator.end(), 0.0);
    std::fill(block_gram.begin(), block_gram.end(), 0.0);
    for_each_block(n_rows, block, workers, [&](int b, int start, int end) {
      double* numerator = block_numerator.data() + static_cast<std::size_t>(b) * col_stride;
      double* gram = block_gram.data() + static_cast<std::size_t>(b) * r * r;
      double cross = 0.0;
      for (int i = start; i < end; ++i) {
        const double* wi = wd.data() + static_cast<std::size_t>(i) * r;
        for (std::size_t a = 0; a < r; ++a) {
          for (std::size_t c = 0; c < r; ++c) {
            gram[a * r + c] += wi[a] * wi[c];
          }
        }
        for (int p = indptr[static_cast<std::size_t>(i)];
             p < indptr[static_cast<std::size_t>(i + 1)];
             ++p) {
          const std::size_t j = static_cast<std::size_t>(indices[static_cast<std::size_t>(p)]);
          const double value = values[static_cast<std::size_t>(p)];
          const double* hj = ht.data() + j * r;
          double* nj = numerator + j * r;
          double fitted = 0.0;
          for (std::size_t a = 0; a < r; ++a) {
            fitted += wi[a] * hj[a];
            nj[a] += value * wi[a];
          }
          cross += column_weights[j] * value * fitted;
        }
      }
      block_cross[static_cast<std::size_t>(b)] = cross;
    });
    std::fill(gram_w.begin(), gram_w.end(), 0.0);
    std::fill(numerator_h.begin(), numerator_h.end(), 0.0);
    double cross = 0.0;
    for (int b = 0; b < n_blocks; ++b) {
      const double* gram = block_gram.data() + static_cast<std::size_t>(b) * r * r;
      for (std::size_t q = 0; q < r * r; ++q) {
        gram_w[q] += gram[q];
      }
      const double* numerator = block_numerator.data() + static_cast<std::size_t>(b) * col_stride;
      for (std::size_t q = 0; q < col_stride; ++q) {
        numerator_h[q] += numerator[q];
      }
      cross += block_cross[static_cast<std::size_t>(b)];
    }

    // Gram-form loss: sum_ij w_j (x - WH)^2 =
    // tr((W^T W)(H diag(w) H^T)) - 2 sum_nnz w_j x_ij (WH)_ij + sum_nnz w_j x_ij^2,
    // which avoids materializing the dense reconstruction each iteration.
    const std::vector<double> gram_h_loss = weighted_gram_by_column(ht, column_weights, rank);
    double fit_energy = 0.0;
    for (std::size_t q = 0; q < r * r; ++q) {
      fit_energy += gram_w[q] * gram_h_loss[q];
    }
    const double loss = fit_energy - 2.0 * cross + x_squared_weighted;
    result.losses.push_back(loss);
    if (std::abs(previous_loss - loss) / std::max(loss, 1e-8) < options.tolerance) {
      break;
    }
    previous_loss = loss;

    // H update, each column from its old values.
    {
      std::vector<double> denominator(r);
      for (int j = 0; j < n_cols; ++j) {
        double* hj = ht.data() + static_cast<std::size_t>(j) * r;
        const double* nj = numerator_h.data() + static_cast<std::size_t>(j) * r;
        const double wj = column_weights[static_cast<std::size_t>(j)];
        for (std::size_t a = 0; a < r; ++a) {
          double d = 0.0;
          for (std::size_t c = 0; c < r; ++c) {
            d += gram_w[a * r + c] * hj[c];
          }
          denominator[a] = wj * d;
        }
        for (std::size_t a = 0; a < r; ++a) {
          hj[a] = multiplicative_update(hj[a], wj * nj[a], denominator[a], options);
        }
      }
    }

    if (options.renormalize_each_iteration) {
      profiles_from_columns(ht, h);
      renormalize_factors(w, h);
      ht = profiles_by_column(h);
    }

    // Second pass: the numerator sum_j h(a, j) w_j x_ij of the W update, and
    // the update of each row from its old values.
    const std::vector<double> gram_h = weighted_gram_by_column(ht, column_weights, rank);
    for_each_block(n_rows, block, workers, [&](int, int start, int end) {
      std::vector<double> numerator(r);
      std::vector<double> denominator(r);
      for (int i = start; i < end; ++i) {
        double* wi = wd.data() + static_cast<std::size_t>(i) * r;
        std::fill(numerator.begin(), numerator.end(), 0.0);
        for (int p = indptr[static_cast<std::size_t>(i)];
             p < indptr[static_cast<std::size_t>(i + 1)];
             ++p) {
          const std::size_t j = static_cast<std::size_t>(indices[static_cast<std::size_t>(p)]);
          const double weighted = column_weights[j] * values[static_cast<std::size_t>(p)];
          const double* hj = ht.data() + j * r;
          for (std::size_t a = 0; a < r; ++a) {
            numerator[a] += weighted * hj[a];
          }
        }
        for (std::size_t a = 0; a < r; ++a) {
          double d = 0.0;
          for (std::size_t c = 0; c < r; ++c) {
            d += wi[c] * gram_h[a * r + c];
          }
          denominator[a] = d;
        }
        for (std::size_t a = 0; a < r; ++a) {
          wi[a] = multiplicative_update(wi[a], numerator[a], denominator[a], options);
        }
      }
    });
  }

  profiles_from_columns(ht, h);
  result.w = std::move(w);
  result.h = std::move(h);
  result.selected_seed = options.seed;
  result.selected_run = 0;
  result.candidate_final_losses = {result.losses.empty() ? std::numeric_limits<double>::infinity() : result.losses.back()};
  result.candidate_matched_correlations = {1.0};
  result.selected_factor_stability = std::vector<double>(static_cast<std::size_t>(result.h.rows()), 1.0);
  result.stability_comparison_runs = 0;
  result.stable_factor_count = 0;
  result.stability_threshold = kStableFactorThreshold;
  return result;
}

// Execute multiple Euclidean NMF restarts and keep the best final loss.
// Cluster initialization (init_groups) is applied to run 0 only; the other
// restarts are fully random and form the stability comparison set.
template<class Runner>
WeightedNmfResult weighted_nmf_multirun(
    const WeightedNmfOptions& options,
    Runner run_once) {
  const int n_runs = std::max(options.n_runs, 1);
  if (n_runs == 1) {
    return run_once(options);
  }

  const bool cluster_run0 = !options.init_groups.empty() &&
      should_use_group_init(options.init_groups, options.rank);

  std::vector<WeightedNmfResult> runs(static_cast<std::size_t>(n_runs));
  std::vector<double> final_losses(static_cast<std::size_t>(n_runs), std::numeric_limits<double>::infinity());
  const int workers = effective_workers(options.num_threads, n_runs);

  auto execute_range = [&](int start, int length) {
    for (int run = start; run < start + length; ++run) {
      auto run_options = options;
      run_options.n_runs = 1;
      run_options.num_threads = 1;
      run_options.seed = options.seed + static_cast<unsigned int>(run);
      if (run > 0) {
        run_options.init_groups.clear();
      }
      auto fit = run_once(run_options);
      fit.selected_seed = run_options.seed;
      fit.selected_run = run;
      final_losses[static_cast<std::size_t>(run)] =
          fit.losses.empty() ? std::numeric_limits<double>::infinity() : fit.losses.back();
      runs[static_cast<std::size_t>(run)] = std::move(fit);
    }
  };

  if (workers <= 1) {
    execute_range(0, n_runs);
  } else {
    subpar::parallelize_range<true>(workers, n_runs, [&](int, int start, int length) {
      execute_range(start, length);
    });
  }

  int best_run = 0;
  double best_loss = final_losses.front();
  for (int run = 1; run < n_runs; ++run) {
    const double candidate = final_losses[static_cast<std::size_t>(run)];
    if (candidate < best_loss) {
      best_loss = candidate;
      best_run = run;
    }
  }

  std::vector<const DenseMatrix*> candidate_h;
  candidate_h.reserve(static_cast<std::size_t>(n_runs));
  std::vector<int> comparison_runs;
  comparison_runs.reserve(static_cast<std::size_t>(n_runs));
  for (int run = 0; run < n_runs; ++run) {
    candidate_h.push_back(&runs[static_cast<std::size_t>(run)].h);
    if (run != best_run && !(cluster_run0 && run == 0)) {
      comparison_runs.push_back(run);
    }
  }
  const auto stability =
      matched_ownership_stability(candidate_h, best_run, comparison_runs);

  std::vector<DenseMatrix> retained_h;
  std::vector<unsigned int> retained_seeds;
  retained_h.reserve(static_cast<std::size_t>(n_runs));
  retained_seeds.reserve(static_cast<std::size_t>(n_runs));
  for (int run = 0; run < n_runs; ++run) {
    retained_h.push_back(runs[static_cast<std::size_t>(run)].h);
    retained_seeds.push_back(options.seed + static_cast<unsigned int>(run));
  }

  auto best = std::move(runs[static_cast<std::size_t>(best_run)]);
  best.candidate_h = std::move(retained_h);
  best.candidate_seeds = std::move(retained_seeds);
  best.selected_run = best_run;
  best.selected_seed = options.seed + static_cast<unsigned int>(best_run);
  best.candidate_final_losses = std::move(final_losses);
  best.candidate_matched_correlations = stability.run_matched_means;
  best.selected_factor_stability = stability.factor_stability;
  best.stability_comparison_runs = stability.comparison_runs;
  best.stable_factor_count = stability.stable_factor_count;
  best.stability_threshold = stability.threshold;
  return best;
}

}  // namespace

// Validate arguments and fit weighted Euclidean NMF on a dense matrix.
WeightedNmfResult weighted_nmf(
    const DenseMatrix& x,
    const std::vector<double>& column_weights,
    const WeightedNmfOptions& options) {
  if (x.rows() == 0 || x.cols() == 0) {
    throw std::runtime_error("weighted_nmf requires a non-empty matrix");
  }
  if (options.rank <= 0) {
    throw std::runtime_error("weighted_nmf rank must be positive");
  }
  if (static_cast<int>(column_weights.size()) != x.cols()) {
    throw std::runtime_error("column_weights length must match matrix columns");
  }
  return weighted_nmf_multirun(options, [&](const WeightedNmfOptions& run_options) {
    return weighted_nmf_single(x, column_weights, run_options);
  });
}

// Validate arguments and fit weighted Euclidean NMF on a sparse matrix.
WeightedNmfResult weighted_nmf(
    const SparseRowMatrix& x,
    const std::vector<double>& column_weights,
    const WeightedNmfOptions& options) {
  if (x.rows() == 0 || x.cols() == 0) {
    throw std::runtime_error("weighted_nmf requires a non-empty matrix");
  }
  if (options.rank <= 0) {
    throw std::runtime_error("weighted_nmf rank must be positive");
  }
  if (static_cast<int>(column_weights.size()) != x.cols()) {
    throw std::runtime_error("column_weights length must match matrix columns");
  }
  return weighted_nmf_multirun(options, [&](const WeightedNmfOptions& run_options) {
    return weighted_nmf_single(x, column_weights, run_options);
  });
}

// Project dense rows to factor scores with row normalization.
DenseMatrix project_to_factors(const DenseMatrix& x, const DenseMatrix& h) {
  DenseMatrix scores = transpose_multiply_right(x, h);
  scores.normalize_rows();
  return scores;
}

// Project sparse rows to factor scores with row normalization.
DenseMatrix weighted_ls_usages_fixed_h(
    const SparseRowMatrix& x,
    const DenseMatrix& h,
    const std::vector<double>& column_weights,
    int iterations,
    double epsilon,
    int num_threads) {
  if (x.cols() != h.cols()) {
    throw std::runtime_error("weighted_ls_usages_fixed_h: matrix dimensions do not match");
  }
  if (static_cast<int>(column_weights.size()) != x.cols()) {
    throw std::runtime_error("weighted_ls_usages_fixed_h: column_weights length must match columns");
  }
  const int rank = h.rows();
  const std::size_t r = static_cast<std::size_t>(rank);
  const std::vector<double> ht = profiles_by_column(h);
  const auto h_row_sums = h.row_sums();
  // The numerator (x diag(weights)) h^T is fixed; the denominator is
  // w (h diag(weights) h^T), so the Gram matrix is formed once.
  const std::vector<double> gram = weighted_gram_by_column(ht, column_weights, rank);
  const auto& indptr = x.indptr();
  const auto& indices = x.indices();
  const auto& values = x.values();
  DenseMatrix w(x.rows(), rank, 0.0);
  std::vector<double>& wd = w.data();
  const int workers = effective_workers(num_threads, x.rows());
  for_each_block(x.rows(), row_block_size(x.rows()), workers, [&](int, int start, int end) {
    std::vector<double> numerator(r);
    for (int i = start; i < end; ++i) {
      double* wi = wd.data() + static_cast<std::size_t>(i) * r;
      std::fill(numerator.begin(), numerator.end(), 0.0);
      double row_total = 0.0;
      for (int p = indptr[static_cast<std::size_t>(i)];
           p < indptr[static_cast<std::size_t>(i + 1)];
           ++p) {
        const std::size_t j = static_cast<std::size_t>(indices[static_cast<std::size_t>(p)]);
        const double value = values[static_cast<std::size_t>(p)];
        const double weighted = value * column_weights[j];
        const double* hj = ht.data() + j * r;
        row_total += value;
        for (std::size_t a = 0; a < r; ++a) {
          wi[a] += value * hj[a];
          numerator[a] += weighted * hj[a];
        }
      }
      // Start from the normalized projection scaled to the row's total mass.
      double projection_sum = 0.0;
      for (std::size_t a = 0; a < r; ++a) {
        projection_sum += wi[a];
      }
      if (projection_sum > 1e-12) {
        for (std::size_t a = 0; a < r; ++a) {
          wi[a] /= projection_sum;
        }
      }
      double fitted_total = 0.0;
      for (std::size_t a = 0; a < r; ++a) {
        fitted_total += wi[a] * h_row_sums[a];
      }
      const double scale = fitted_total > epsilon ? row_total / fitted_total : 0.0;
      for (std::size_t a = 0; a < r; ++a) {
        wi[a] *= scale;
      }
      for (int iteration = 0; iteration < iterations; ++iteration) {
        for (std::size_t a = 0; a < r; ++a) {
          double denominator = 0.0;
          for (std::size_t c = 0; c < r; ++c) {
            denominator += wi[c] * gram[c * r + a];
          }
          wi[a] *= numerator[a] / (denominator + epsilon);
        }
      }
    }
  });
  return w;
}

// Project sparse rows into Euclidean factor space with fixed H.
DenseMatrix project_to_factors(const SparseRowMatrix& x, const DenseMatrix& h) {
  if (x.cols() != h.cols()) {
    throw std::runtime_error("Matrix dimensions do not match for project_to_factors");
  }
  const std::size_t r = static_cast<std::size_t>(h.rows());
  const std::vector<double> ht = profiles_by_column(h);
  DenseMatrix scores(x.rows(), h.rows(), 0.0);
  std::vector<double>& sd = scores.data();
  for (int i = 0; i < x.rows(); ++i) {
    double* si = sd.data() + static_cast<std::size_t>(i) * r;
    for (int p = x.indptr()[static_cast<std::size_t>(i)];
         p < x.indptr()[static_cast<std::size_t>(i + 1)];
         ++p) {
      const double* hj = ht.data() + static_cast<std::size_t>(x.indices()[static_cast<std::size_t>(p)]) * r;
      const double value = x.values()[static_cast<std::size_t>(p)];
      for (std::size_t a = 0; a < r; ++a) {
        si[a] += value * hj[a];
      }
    }
  }
  scores.normalize_rows();
  return scores;
}

}  // namespace celladmix
