# The dense estimator the association test ran in R before it moved to the
# C++ core, kept as the reference for the core's regression: multiplicative
# updates of every gene at once and the expected Fisher information.
.dense_pinv <- function(mat) {
  sv <- svd(mat)
  d <- ifelse(sv$d > 1e-15 * max(sv$d, 1e-300), 1 / sv$d, 0)
  sv$v %*% (d * t(sv$u))
}

# Non-negative Poisson regression of every gene at once,
# E[y] = fixed + sum_k c_k * terms[[k]] + sum_j b_j * covariates[, j], by
# multiplicative updates; terms are cells x genes expectations, each with its
# own scale per gene, covariates per-cell terms shared by all genes. The
# scales ((k + m) x genes), their standard errors and their covariance per
# gene ((k + m) x (k + m) x genes) from the Fisher information.
.dense_poisson_terms <- function(Y, fixed, terms, covariates, n_iter = 200L,
                                     tol = 1e-6) {
  C <- as.matrix(covariates)
  K <- length(terms); m <- ncol(C); G <- ncol(Y)
  coef <- matrix(0.1, K + m, G)
  col_t <- lapply(terms, colSums); col_c <- colSums(C)
  predict <- function(coef) {
    mu <- fixed + C %*% coef[K + seq_len(m), , drop = FALSE]
    for (k in seq_len(K)) mu <- mu + sweep(terms[[k]], 2, coef[k, ], "*")
    mu
  }
  for (it in seq_len(n_iter)) {
    ratio <- Y / pmax(predict(coef), 1e-12)
    new <- coef
    for (k in seq_len(K)) {
      new[k, ] <- ifelse(col_t[[k]] > 0, coef[k, ] * colSums(terms[[k]] * ratio) /
        pmax(col_t[[k]], 1e-12), 0)
    }
    num <- crossprod(C, ratio)
    for (j in seq_len(m)) {
      new[K + j, ] <- if (col_c[[j]] > 0) coef[K + j, ] * num[j, ] / col_c[[j]] else 0
    }
    change <- max(abs(new - coef) / pmax(coef, 1e-8))
    coef <- new
    if (change < tol) break
  }
  w <- 1 / pmax(predict(coef), 1e-12)
  k <- K + m
  info <- array(0, c(k, k, G))
  for (a in seq_len(k)) for (b in a:k) {
    v <- if (b <= K) colSums(terms[[a]] * terms[[b]] * w) else if (a <= K)
      colSums(terms[[a]] * (C[, b - K] * w)) else as.numeric(crossprod(C[, a - K] * C[, b - K], w))
    info[a, b, ] <- v; info[b, a, ] <- v
  }
  cov <- array(0, c(k, k, G))
  se <- matrix(NA_real_, k, G)
  for (g in seq_len(G)) {
    cov[, , g] <- .dense_pinv(info[, , g])
    se[, g] <- sqrt(pmax(diag(cov[, , g]), 0))
  }
  list(coef = coef, se = se, cov = cov)
}
