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
  # (the matrix made from the entries in the core carries the stored cell types as fit$counts() does)
  expect_identical(attr(corrected, "cell_type"), attr(fit$counts(), "cell_type"))
  expect_identical(attr(removal, "cell_type"), attr(counts, "cell_type"))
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
  # every use of the removal stops with a message that names for_saving(); the tables of the model remain
  expect_error(back$removed(), "for_saving")
  expect_error(back$cell_summary(), "for_saving")
  expect_error(back$correct(), "for_saving")
  expect_error(back$corrected_counts(), "for_saving")
  expect_error(back$write_corrected_counts(tempfile(fileext = ".parquet")), "for_saving")
  expect_error(back$type_totals(), "for_saving")
  expect_identical(back$pairs, model$pairs)
  expect_output(print(back), "not stored with this model")
  expect_output(print(model), "removed molecules \\(expected\\): [0-9]")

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
  # the positions taken one gene at a time, and all genes at once, give the same removal
  expect_identical(cellAdmixCore:::.celladmix_position_genes(1e6), 4L)
  one_at_a_time <- local({
    old <- options(cellAdmixCore.position_values = 1)
    on.exit(options(old))
    expect_identical(cellAdmixCore:::.celladmix_position_genes(length(comp$cells_of[[target]])), 1L)
    more <- rbind(called, data.frame(source = source, target = target, gene = c(genes[c(2, 4, 1)], "not_a_gene"),
      contact_rate = c(0.1, 0.2, 0.3, 0.4), called = TRUE, stringsAsFactors = FALSE))
    list(two = model$retain_responses(called)$removed(), six = model$retain_responses(more)$removed(), rows = more)
  })
  expect_identical(one_at_a_time$two, kept$removed())
  expect_identical(one_at_a_time$six, model$retain_responses(one_at_a_time$rows)$removed())
  expect_lt(sum(one_at_a_time$six), sum(one_at_a_time$two))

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

test_that("the corrected counts written by row groups read back as the matrix of the correction", {
  ds <- make_audit_fit(induced = TRUE, n_side = 26, dataset = TRUE)
  fit <- ds$get_fit("audit_fx")
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  held <- audit$.__enclos_env__$private$.counts
  from_matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = fit$counts(), cells = fit$cell_factors(),
    annotation = ds$annotation(as_vector = TRUE)), bounded_audit_params)))
  # a matrix in which three cells hold no counts
  emptied <- fit$counts()
  emptied[, c(1L, 18L, ncol(emptied))] <- 0
  emptied <- Matrix::drop0(emptied)
  from_emptied <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = emptied, cells = fit$cell_factors(),
    annotation = ds$annotation(as_vector = TRUE)), bounded_audit_params)))
  models <- list(core = bounded_fit_model(audit), matrix = bounded_fit_model(from_matrix, init = fit),
    emptied = bounded_fit_model(from_emptied, init = fit))
  totals <- list()
  for (name in names(models)) {
    for (retain in c(TRUE, FALSE)) {
      correction <- models[[name]]$correct(retain_induced = retain)
      path <- tempfile(fileext = ".parquet")
      expect_identical(correction$write_counts(path, rows_per_group = 1000), path)
      expect_null(held$env$matrix)
      expected <- correction$counts()
      got <- celladmix_read_corrected_counts(path, original = TRUE)
      expect_s4_class(got$corrected, "dgCMatrix")
      expect_identical(got$corrected@x, expected@x)
      expect_identical(got$corrected@i, expected@i)
      expect_identical(got$corrected@p, expected@p)
      expect_identical(dimnames(got$corrected), dimnames(expected))
      expect_identical(sum(diff(got$corrected@p) == 0), if (name == "emptied") 3L else 0L)
      expect_identical(got$counts@x, models[[name]]$counts(keep = FALSE)@x)
      expect_identical(celladmix_read_corrected_counts(path)@x, expected@x)
      totals[[paste(name, retain)]] <- sum(expected@x)
      unlink(path)
    }
  }
  expect_null(held$env$matrix)
  expect_gt(totals[["core TRUE"]], totals[["core FALSE"]] + 1)
  expect_identical(totals[["core TRUE"]], totals[["matrix TRUE"]])
  expect_error(celladmix_read_corrected_counts(file.path(fit$run$path, "cells.parquet")), "corrected counts")
})

test_that("a file of corrected counts is read in a new R session, before any sparse matrix exists there", {
  fit <- make_audit_fit(induced = TRUE, n_side = 26)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  correction <- bounded_fit_model(audit)$correct()
  path <- tempfile(fileext = ".parquet")
  correction$write_counts(path, rows_per_group = 1000)
  expected <- correction$counts()
  # a new R process with the library paths of this one: the package is attached and the reader is its first call
  code <- paste0("suppressPackageStartupMessages(library(cellAdmixCore)); ",
    "m <- celladmix_read_corrected_counts(", deparse(path), "); ",
    "cat(class(m), nrow(m), ncol(m), length(m@x), format(sum(m@x), digits = 17), colnames(m)[[1]], sep = \"\\n\")")
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(code)),
    stdout = TRUE, stderr = TRUE,
    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))))
  expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
  expect_identical(out, c("dgCMatrix", as.character(nrow(expected)), as.character(ncol(expected)),
    as.character(length(expected@x)), format(sum(expected@x), digits = 17), colnames(expected)[[1]]),
    info = paste(out, collapse = "\n"))
  unlink(path)
})

test_that("the evaluation and the output parts of a correction leave no count matrix with the audit", {
  fit <- make_audit_fit(induced = TRUE, n_side = 26)
  audit <- do.call(fit$audit_admixture, bounded_audit_params)
  held <- audit$.__enclos_env__$private$.counts
  model <- bounded_fit_model(audit)
  correction <- model$correct()
  report <- suppressWarnings(audit$evaluate(correction, warn_uncovered = FALSE))
  expect_gt(nrow(report$pairs()), 0)
  parts <- cellAdmixCore:::.celladmix_output_parts(correction)
  expect_null(held$env$matrix)
  expect_identical(parts$corrected@x, correction$counts()@x)
  expect_identical(parts$counts@x, model$counts(keep = FALSE)@x)
  expect_null(held$env$matrix)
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
