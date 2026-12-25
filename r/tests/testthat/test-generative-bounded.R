# What the generative model holds: the counts stay in the core, where the
# audit holds them, the two removals stay in the core as well, and R builds a
# sparse matrix only when a step asks for one.

bounded_audit_params <- list(neighbor_k = 6L, min_target_cells = 50L, min_reference_cells = 20L, min_excess = 50)

bounded_fit_model <- function(audit, ...) {
  suppressWarnings(suppressMessages(audit$fit_generative(neighbor_k = 24L, induced_z = 4, num_threads = 2L,
    verbose = FALSE, ...)))
}

test_that("the fit, its summary and its correction build no sparse matrix, and give the sums of the matrix", {
  fit <- make_audit_fit(induced = TRUE, n_side = 26)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  held <- audit$.__enclos_env__$private$.counts
  expect_true(cellAdmixCore:::.celladmix_is_core_counts(held))
  model <- bounded_fit_model(audit)
  expect_null(held$env$matrix)
  summary <- model$cell_summary()
  correction <- model$correct()
  invisible(model$correct(retain_induced = FALSE)$cell_summary())
  invisible(utils::capture.output(print(model)))
  invisible(model$programs()); invisible(model$composition()); invisible(model$related_types())
  invisible(model$owner_profiles()); invisible(model$genes()); invisible(model$cells())
  expect_null(held$env$matrix)

  # the corrected counts and the removal are built on request, and the counts are still not kept as a matrix
  corrected <- correction$counts()
  removal <- model$removal()
  expect_null(held$env$matrix)
  expect_s4_class(corrected, "dgCMatrix")
  expect_identical(dim(corrected), c(length(model$genes()), length(model$cells())))

  # the same numbers as the matrix expressions give
  counts <- model$counts()
  expect_false(is.null(held$env$matrix))
  removed <- model$removed()
  expect_identical(length(removed), length(counts@x))
  expect_identical(removal@x, removed)
  expect_identical(corrected@x, pmax(counts@x - removed, 0))
  expect_identical(corrected@i, counts@i)
  expect_identical(corrected@p, counts@p)
  expect_identical(dimnames(corrected), dimnames(counts))
  column <- rep.int(seq_len(ncol(counts)), diff(counts@p))
  before <- as.numeric(Matrix::colSums(counts))
  taken <- numeric(ncol(counts))
  agg <- tapply(removed, column, sum)
  taken[as.integer(names(agg))] <- as.numeric(agg)
  taken <- pmin(pmax(taken, 0), before)
  expect_identical(summary$n_molecules_before, before)
  expect_identical(summary$n_removed, taken)
  expect_identical(correction$cell_summary()$n_removed, taken)
  expect_identical(model$counts(), counts)
  # the removal without retention takes the induced share too
  expect_gt(sum(model$removed(retain_induced = FALSE)), sum(removed) + 1)
})

test_that("a model prepared for saving carries its removal, and one saved without it says so", {
  fit <- make_audit_fit(induced = TRUE, n_side = 26)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  model <- bounded_fit_model(audit)
  removed <- model$removed()
  strict <- model$removed(retain_induced = FALSE)
  summary <- model$cell_summary()

  bare <- tempfile(fileext = ".rds")
  saveRDS(model, bare)
  back <- readRDS(bare)
  expect_error(back$removed(), "for_saving")

  kept <- tempfile(fileext = ".rds")
  saveRDS(model$for_saving(), kept)
  back <- readRDS(kept)
  expect_identical(back$removed(), removed)
  expect_identical(back$removed(retain_induced = FALSE), strict)
  expect_identical(back$cell_summary(), summary)
  expect_identical(back$correct()$counts()@x, model$correct()$counts()@x)
  unlink(c(bare, kept))
})

test_that("entry positions of counts held in the core are those of the sparse matrix", {
  fit <- make_audit_fit(n_side = 12)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  held <- audit$.__enclos_env__$private$.counts
  counts <- cellAdmixCore:::.celladmix_build_held_matrix(held)
  expect_null(held$env$matrix)
  set.seed(3)
  genes <- sample.int(nrow(counts), 4L, replace = TRUE)
  cells <- sample.int(ncol(counts), 60L, replace = TRUE)
  got <- cellAdmixCore:::.celladmix_held_entry_positions(held, genes, cells, 2L)
  from_matrix <- cellAdmixCore:::.celladmix_held_entry_positions(counts, genes, cells)
  expect_identical(dim(got), c(4L, 60L))
  expect_identical(got, from_matrix)
  expect_true(any(got == 0) && any(got > 0))
  present <- which(got > 0, arr.ind = TRUE)
  expect_identical(counts@x[got[present]], as.numeric(as.matrix(counts[genes, cells])[present]))
  expect_error(cellAdmixCore:::.celladmix_held_entry_positions(held, nrow(counts) + 1L, cells), "gene")
})

test_that("retained responses change the removal at the entries of the called genes only", {
  fit <- make_audit_fit(induced = TRUE, n_side = 26)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  model <- bounded_fit_model(audit)
  comp <- model$.__enclos_env__$private$.components
  target <- names(comp$cells_of)[[1]]
  source <- setdiff(unique(model$pairs$source), target)[[1]]
  genes <- model$genes()
  called <- data.frame(source = source, target = target, gene = genes[c(1, 3)], contact_rate = c(0.5, 0.25),
    called = TRUE, stringsAsFactors = FALSE)
  kept <- model$retain_responses(called)

  # the same change made on the matrix
  counts <- model$counts()
  expected <- model$removed()
  position <- counts
  position@x <- as.numeric(seq_along(counts@x))
  cols <- comp$cells_of[[target]]
  neighbors <- model$neighbor_counts()
  contact <- as.numeric(neighbors[cols, source])
  for (i in seq_len(nrow(called))) {
    idx <- as.numeric(position[match(called$gene[[i]], genes), cols])
    ok <- idx > 0
    expected[idx[ok]] <- pmax(expected[idx[ok]] - called$contact_rate[[i]] * contact[ok], 0)
  }
  expect_identical(kept$removed(), expected)
  expect_lt(sum(expected), sum(model$removed()))
  expect_identical(kept$removed(retain_induced = FALSE), model$removed(retain_induced = FALSE))
  expect_identical(nrow(kept$retained_responses), 2L)
})

test_that("an audit built from a matrix is fitted from the slots of that matrix and gives the removal of the counts in the core", {
  ds <- make_audit_fit(induced = TRUE, n_side = 26, dataset = TRUE)
  fit <- ds$get_fit("audit_fx")
  from_matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = fit$counts(), cells = fit$cell_factors(),
    annotation = ds$annotation(as_vector = TRUE)), bounded_audit_params)))
  on_matrix <- bounded_fit_model(from_matrix, init = fit)
  in_core <- bounded_fit_model(do.call(fit$audit_admixture, bounded_audit_params))
  expect_identical(on_matrix$removed(), in_core$removed())
  expect_identical(on_matrix$removed(retain_induced = FALSE), in_core$removed(retain_induced = FALSE))
  expect_identical(on_matrix$cell_summary(), in_core$cell_summary())
  expect_identical(on_matrix$correct()$counts()@x, in_core$correct()$counts()@x)
  expect_gt(sum(on_matrix$removed()), 100)
})
