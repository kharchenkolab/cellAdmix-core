// Association test of the generative model: per gene, a non-negative Poisson
// regression of the counts of one target type's cells on the model's own
// and admixed expectations (each with a free scale per gene), a fixed
// background, and per-cell covariates (the numbers of neighboring cells of
// each type). docs/generative.md describes the test.
//
// Every expectation term is low rank: the value of term k at cell c and
// gene g is sum_r U_k[c, r] * V_k[r, g] (the cell's program weights or
// admixed amount times the type's programs or the pair profile). The
// regression is fitted gene by gene from the gene's nonzero counts, since
// the multiplicative update's ratio of observed to expected counts is zero
// wherever the count is zero, and only the information matrix at the end
// visits every cell.

#pragma once

#include <vector>

namespace celladmix {

// One low-rank expectation term: cell_factors is n_cells x rank and
// gene_loadings rank x n_genes, both row-major.
struct LowRankTerm {
  int rank = 0;
  std::vector<double> cell_factors;
  std::vector<double> gene_loadings;
};

struct AssociationFit {
  int n_terms = 0;
  int n_covariates = 0;
  int n_genes = 0;
  // Fitted scales, (n_terms + n_covariates) x n_genes, row-major: the
  // terms' scales first, then the covariates' rates.
  std::vector<double> coef;
  // Their standard errors from the expected Fisher information, same layout.
  std::vector<double> se;
  // Per term and gene, the term's value summed over the cells (before its
  // scale), n_terms x n_genes; per covariate, its sum over the cells.
  std::vector<double> term_totals;
  std::vector<double> covariate_totals;
  // Per gene, the observed molecules of the target cells.
  std::vector<double> observed;
  // Per gene, the Wald statistic of all covariates whose group differs from
  // the gene's group, its degrees of freedom, and the molecules those
  // covariates explain.
  std::vector<double> joint_stat;
  std::vector<int> joint_df;
  std::vector<double> joint_response;
  // Iterations run and the largest relative change of the last one.
  int iterations = 0;
  double final_change = 0.0;
};

// Fit the regression for one target type.
//
// counts_indptr / counts_indices / counts_values: the target cells' counts in
// compressed-sparse-column form (genes x cells, indptr over the n_cells
// cells). terms: the expectation terms, each with its own scale per gene;
// fixed: the fixed background (scale 1). covariates: n_cells x n_covariates,
// row-major. covariate_group gives each covariate a group code and
// gene_group each gene one; the joint test of a gene covers the covariates
// whose group differs from the gene's (-1 for a gene excludes none).
//
// The estimator: every scale starts at 0.1 and is updated multiplicatively,
// scale * sum_c(term * y / mu) / sum_c(term), for at most n_iter
// iterations, all genes together until the largest relative change of any
// scale falls below tol; the covariance is the pseudo-inverse of the
// expected information sum_c x x' / mu (eigenvalues below 1e-15 of the
// largest dropped).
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
    int n_iter = 200,
    double tol = 1e-6,
    int num_threads = 1);

}  // namespace celladmix
