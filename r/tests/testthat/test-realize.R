# The molecule-level correction drawn from a generative model's removal: in
# every cell and gene the realized run loses the integer part of the model's
# amount or one more; the same seed gives the same corrected run on one and
# on several threads and for a model fitted from a matrix of the same counts;
# another seed draws other molecules; and the run names the draw.

test_that("a realized removal takes the rounded amount of every cell and gene, the same on any number of threads", {
  ds <- make_audit_fit(induced = TRUE, n_side = 26, dataset = TRUE)
  fit <- ds$get_fit("audit_fx")
  params <- list(neighbor_k = 6L, min_target_cells = 50L, min_reference_cells = 20L, min_excess = 50)
  audit <- do.call(fit$audit_admixture, params)
  held <- audit$.__enclos_env__$private$.counts
  model <- suppressWarnings(suppressMessages(audit$fit_generative(neighbor_k = 24L, induced_z = 4, num_threads = 2L,
    verbose = FALSE)))
  md5 <- function(run, file = "molecules.parquet") unname(tools::md5sum(file.path(run$run$path, file)))

  realized <- model$realize(fit, name = "realized_a", seed = 3L, removal_file = FALSE)
  expect_null(held$env$matrix)
  before <- fit$counts()
  after <- realized$counts()[rownames(before), colnames(before)]
  amount <- model$removal()[rownames(before), colnames(before)]
  gone <- as.matrix(before - after)
  n <- as.matrix(before)
  a <- as.matrix(amount)
  low <- pmin(floor(a), n); high <- pmin(ceiling(a), n)
  expect_true(all(gone >= low))
  expect_true(all(gone <= high))
  fractional <- high > low
  expect_gt(sum(fractional), 100)
  up <- mean(gone[fractional] == high[fractional])
  expect_gt(up, 0.02)
  expect_lt(up, 0.98)
  expect_equal(realized$run$n_removed, sum(gone))
  expect_identical(realized$run$realization_draw, "cell_gene_sequential/1")
  expect_equal(realized$run$realization_seed, 3)
  expect_identical(realized$run$realization$draw, "cell_gene_sequential/1")

  # the same seed on one, three and eight threads; another seed
  runs <- list(
    t1 = md5(model$realize(fit, name = "realized_t1", seed = 5L, removal_file = FALSE, num_threads = 1L)),
    t3 = md5(model$realize(fit, name = "realized_t3", seed = 5L, removal_file = FALSE, num_threads = 3L)),
    t8 = md5(model$realize(fit, name = "realized_t8", seed = 5L, removal_file = FALSE, num_threads = 8L)),
    other = md5(model$realize(fit, name = "realized_other", seed = 6L, removal_file = FALSE)))
  expect_identical(runs$t1, runs$t3)
  expect_identical(runs$t1, runs$t8)
  expect_false(identical(runs$t1, runs$other))

  # a model fitted from a matrix of the same counts realizes the same run
  from_matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = fit$counts(), cells = fit$cell_factors(), annotation = ds$annotation(as_vector = TRUE)), params)))
  on_matrix <- suppressWarnings(suppressMessages(from_matrix$fit_generative(neighbor_k = 24L, induced_z = 4,
    num_threads = 2L, verbose = FALSE, init = fit)))
  expect_identical(md5(on_matrix$realize(fit, name = "realized_matrix", seed = 5L, removal_file = FALSE)), runs$t1)

  # a model of other counts than the run holds is refused: every count
  # doubled, and every count halved and rounded up; in the order of the run's
  # cells and in another order (matched by cell id)
  counts <- fit$counts()
  expect_gt(sum(counts@x > 1), 100)
  for (label in c("doubled", "halved")) {
    other <- counts
    other@x <- if (label == "doubled") counts@x * 2 else ceiling(counts@x / 2)
    for (reordered in c(FALSE, TRUE)) {
      given <- if (reordered) other[, rev(seq_len(ncol(other)))] else other
      audit_other <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
        counts = given, cells = fit$cell_factors(), annotation = ds$annotation(as_vector = TRUE)), params)))
      model_other <- suppressWarnings(suppressMessages(audit_other$fit_generative(neighbor_k = 24L, induced_z = 4,
        num_threads = 2L, verbose = FALSE, init = fit)))
      expect_gt(sum(model_other$removed()), 10)
      name <- paste0("realized_", label, if (reordered) "_reordered" else "")
      for (threads in c(1L, 3L)) {
        expect_error(model_other$realize(fit, name = name, seed = 3L, removal_file = FALSE, num_threads = threads),
          "not the molecule numbers of the run.*of gene '")
      }
      # nothing is written for the refused model
      expect_false(file.exists(file.path(fit$run$paths$corrected_dir, name, "molecules.parquet")))
    }
  }
})
