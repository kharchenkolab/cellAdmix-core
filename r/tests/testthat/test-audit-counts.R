# The audit on counts held in the core against the audit on the same counts
# as a sparse matrix: the counts and their sums, every audit table, the
# evaluation of a correction stored as a run and of one that exists as a
# matrix, the exposure and remaining tables, the audit from the dataset,
# and the matrix built on demand. Every comparison is for identity.

audit_counts_args <- list(neighbor_k = 6L, min_target_cells = 50L,
  min_reference_cells = 20L, min_excess = 50)

audit_counts_state <- local({
  state <- NULL
  function() {
    if (is.null(state)) {
      fit <- make_audit_fit()
      ann <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
      core <- suppressMessages(do.call(fit$audit_admixture, audit_counts_args))
      matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data,
        c(list(counts = fit$counts(), cells = fit$cell_factors(), annotation = ann), audit_counts_args)))
      model <- core$fit_generative(num_threads = 2L)
      state <<- list(fit = fit, annotation = ann, core = core, matrix = matrix, model = model,
        realized = model$realize(fit, name = "realized_for_counts", seed = 3L),
        count_level = model$correct())
    }
    state
  }
})

# A correction that offers its counts as a matrix only.
matrix_only <- function(correction) list(counts = function() correction$counts())

expect_same_report <- function(a, b) {
  expect_identical(a$pairs(), b$pairs())
  expect_identical(a$false_removal(), b$false_removal())
  expect_identical(a$yardstick(), b$yardstick())
  expect_identical(a$yardstick_genes(), b$yardstick_genes())
  expect_identical(a$summary(), b$summary())
}

test_that("counts held in the core and their sums equal the sparse matrix", {
  s <- audit_counts_state()
  m <- s$fit$counts()
  for (threads in c(1L, 3L)) {
    held <- cellAdmixCore:::.celladmix_run_core_counts(s$fit$run$path, threads)
    expect_true(cellAdmixCore:::.celladmix_is_core_counts(held))
    expect_identical(cellAdmixCore:::.celladmix_held_genes(held), rownames(m))
    expect_identical(cellAdmixCore:::.celladmix_held_cells(held), colnames(m))
    expect_equal(held$n_entries, length(m@x))
    expect_identical(cellAdmixCore:::.celladmix_held_totals(held), Matrix::colSums(m))
    cells <- colnames(m)[seq(1L, ncol(m), by = 3L)]
    genes <- rownames(m)[c(nrow(m), 1L, 3L)]
    expect_identical(cellAdmixCore:::.celladmix_held_gene_sums(held, cells),
      Matrix::rowSums(m[, cells, drop = FALSE]))
    expect_identical(cellAdmixCore:::.celladmix_held_gene_block_sums(held, genes, cells),
      Matrix::rowSums(m[genes, cells, drop = FALSE]))
    expect_identical(cellAdmixCore:::.celladmix_held_set_sums(held, genes, cells),
      Matrix::colSums(m[genes, cells, drop = FALSE]))
    # genes and cells the counts do not hold are left out, as for a matrix
    expect_identical(cellAdmixCore:::.celladmix_held_set_sums(held, c(genes, "no such gene"), c("no such cell", cells)),
      cellAdmixCore:::.celladmix_held_set_sums(m, c(genes, "no such gene"), c("no such cell", cells)))
    expect_error(cellAdmixCore:::.celladmix_held_gene_sums(held, c(cells, "no such cell")), "not among the cells")
    built <- cellAdmixCore:::.celladmix_held_matrix(held)
    expect_identical(built@x, m@x)
    expect_identical(built@i, m@i)
    expect_identical(built@p, m@p)
    expect_identical(dimnames(built), dimnames(m))
    # with the accessor as its source the matrix is the accessor's, attributes included
    sourced <- cellAdmixCore:::.celladmix_run_core_counts(s$fit$run$path, threads, accessor = TRUE)
    expect_identical(cellAdmixCore:::.celladmix_held_matrix(sourced), m)
    # cells by position, in any number type; a logical mask (which would
    # read as the positions 0 and 1) and positions outside the cells are refused
    positions <- seq(1L, ncol(m), by = 3L)
    expect_identical(cellAdmixCore:::.celladmix_held_gene_sums(held, positions),
      Matrix::rowSums(m[, positions, drop = FALSE]))
    expect_identical(cellAdmixCore:::.celladmix_held_gene_sums(held, as.numeric(positions)),
      Matrix::rowSums(m[, positions, drop = FALSE]))
    expect_identical(cellAdmixCore:::.celladmix_held_set_sums(held, genes, positions),
      Matrix::colSums(m[genes, positions, drop = FALSE]))
    mask <- seq_len(ncol(m)) %in% positions
    expect_error(cellAdmixCore:::.celladmix_held_gene_sums(held, mask), "logical mask")
    expect_error(cellAdmixCore:::.celladmix_held_set_sums(held, genes, mask), "logical mask")
    for (beyond in list(0L, ncol(m) + 1L, 2^32 + 1, NA_integer_, 1.5)) {
      expect_error(cellAdmixCore:::.celladmix_held_gene_sums(held, c(1L, beyond)), "whole numbers from 1")
      expect_error(cellAdmixCore:::.celladmix_held_set_sums(held, genes, beyond), "whole numbers from 1")
    }
    cellAdmixCore:::.celladmix_release_counts_after(held)
    cellAdmixCore:::.celladmix_release_counts_after(sourced)
  }
})

test_that("the audit of a fit gives the tables of the audit on the matrix", {
  s <- audit_counts_state()
  pairs <- s$core$pairs()
  expect_true(any(pairs$detected))
  expect_identical(pairs, s$matrix$pairs())
  expect_identical(s$core$skipped_pairs(), s$matrix$skipped_pairs())
  expect_identical(s$core$detection_evidence(), s$matrix$detection_evidence())
  for (i in seq_len(nrow(pairs))) {
    expect_identical(s$core$markers(pairs$source[[i]], pairs$target[[i]]),
      s$matrix$markers(pairs$source[[i]], pairs$target[[i]]))
  }
  expect_identical(s$core$exposure(), s$matrix$exposure())
})

test_that("the evaluation is the same for a stored correction and for a matrix correction", {
  s <- audit_counts_state()
  pair <- s$core$pairs(detected_only = TRUE)[1L, ]
  own <- cellAdmixCore:::.celladmix_run_core_counts(s$fit$run$path, 2L)
  # A correction stored as a run is held in the core for the audit of a
  # fit; a correction that exists as a matrix stays a matrix.
  after <- cellAdmixCore:::.celladmix_held_counts_after(s$realized, own)
  expect_true(cellAdmixCore:::.celladmix_is_core_counts(after))
  cellAdmixCore:::.celladmix_release_counts_after(after)
  expect_s4_class(cellAdmixCore:::.celladmix_held_counts_after(s$count_level, own), "dgCMatrix")
  expect_s4_class(cellAdmixCore:::.celladmix_held_counts_after(s$realized, s$fit$counts()), "dgCMatrix")
  expect_true(any(s$count_level$counts()@x %% 1 != 0))
  for (correction in list(s$realized, s$count_level)) {
    on_core <- suppressWarnings(s$core$evaluate(correction, yardstick_min_molecules = 50))
    expect_gt(nrow(on_core$pairs()), 0L)
    expect_gt(nrow(on_core$yardstick_genes()), 0L)
    expect_same_report(on_core, suppressWarnings(s$matrix$evaluate(correction, yardstick_min_molecules = 50)))
    expect_same_report(on_core, suppressWarnings(s$core$evaluate(matrix_only(correction), yardstick_min_molecules = 50)))
    expect_identical(s$core$exposure(correction = correction), s$matrix$exposure(correction = correction))
    expect_identical(s$core$exposure(pair$source, pair$target, correction = correction),
      s$matrix$exposure(pair$source, pair$target, correction = correction))
    expect_identical(s$core$exposure(pair$source, pair$target, correction = correction, strict = FALSE),
      s$matrix$exposure(pair$source, pair$target, correction = correction, strict = FALSE))
    expect_identical(s$core$remaining(list(c = correction)), s$matrix$remaining(list(c = correction)))
  }
})

test_that("the generative model of the audit of a fit is that of the matrix audit", {
  s <- audit_counts_state()
  mine <- s$core$fit_generative(num_threads = 2L, init = "clusters")
  other <- s$matrix$fit_generative(num_threads = 2L, init = "clusters")
  expect_identical(mine$correct()$counts(), other$correct()$counts())
  expect_identical(s$core$type_profiles_counts(), s$matrix$type_profiles_counts())
})

test_that("the type profiles of several audits are those of their matrices", {
  s <- audit_counts_state()
  sums <- s$core$type_gene_sums()
  expect_identical(sums, s$matrix$type_gene_sums())
  tt <- s$matrix$type_profiles_counts()
  for (t in names(sums$sums)) {
    of_type <- which(!is.na(tt$cell_types) & tt$cell_types == t)
    expect_identical(sums$sums[[t]], Matrix::rowSums(tt$counts[, of_type, drop = FALSE]))
    expect_identical(unname(sums$n_cells[[t]]), length(of_type))
  }
  both <- CellAdmixCollectionAudit$new(NULL, list(s1 = s$core, s2 = s$matrix))
  twice <- CellAdmixCollectionAudit$new(NULL, list(s1 = s$matrix, s2 = s$matrix))
  expect_identical(both$sample_distances(), twice$sample_distances())
  expect_identical(both$annotation_agreement(), twice$annotation_agreement())
})

test_that("the audit of a dataset is that of the store's matrix", {
  s <- audit_counts_state()
  ds <- s$fit$dataset
  from_dataset <- suppressMessages(do.call(ds$audit_admixture, audit_counts_args))
  store <- ds$ensure_store(required = "counts", store_mode = "counts", verbose = FALSE)
  raw <- cellAdmixCore:::.celladmix_collect_input_store_counts(store$path)
  from_matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = cellAdmixCore:::.celladmix_sparse_counts_from_raw(raw),
    cells = data.frame(cell_id = raw$cells, x = raw$cell_x, y = raw$cell_y, stringsAsFactors = FALSE),
    annotation = s$annotation), audit_counts_args)))
  expect_true(any(from_dataset$pairs()$detected))
  expect_identical(from_dataset$pairs(), from_matrix$pairs())
  expect_identical(from_dataset$detection_evidence(), from_matrix$detection_evidence())
  expect_identical(from_dataset$exposure(), from_matrix$exposure())
})

test_that("the neighbor counts and nearest distances do not depend on the number of threads", {
  s <- audit_counts_state()
  cells <- s$fit$cell_factors()
  for (k in c(6L, 30L)) {
    one <- cellAdmixCore:::.celladmix_source_exposure_counts(cells, s$annotation, k)
    expect_gt(sum(one$counts), 0)
    for (threads in c(2L, 5L)) {
      expect_identical(cellAdmixCore:::.celladmix_source_exposure_counts(cells, s$annotation, k, num_threads = threads), one)
    }
  }
  near <- cellAdmixCore:::.celladmix_source_nearest_distance(cells, s$annotation)
  expect_identical(cellAdmixCore:::.celladmix_source_nearest_distance(cells, s$annotation, num_threads = 4L), near)
})

test_that("a count matrix of more entries than an R sparse matrix holds is refused", {
  # The counts held in the core have no such limit; the limit applies where
  # a sparse matrix is built from them for R.
  expect_identical(cellAdmixCore:::.celladmix_count_row_pointer(c(0, 2, 2147483647)), c(0L, 2L, 2147483647L))
  expect_error(cellAdmixCore:::.celladmix_count_row_pointer(c(0, 2, 2147483653)),
    "2147483653 nonzero cell-gene entries.*2147483647 \\(2\\^31 - 1\\)")
})

test_that("an audit saved and read back gives the same tables", {
  s <- audit_counts_state()
  audit <- suppressMessages(do.call(s$fit$audit_admixture, audit_counts_args))
  pair <- audit$pairs(detected_only = TRUE)[1L, ]
  tables <- function(a) list(pairs = a$pairs(), evidence = a$detection_evidence(), exposure = a$exposure(),
    exposure_pair = a$exposure(pair$source, pair$target, correction = s$realized),
    evaluation = suppressWarnings(a$evaluate(s$realized, yardstick_min_molecules = 50))$pairs(),
    summary = suppressWarnings(a$evaluate(s$realized, yardstick_min_molecules = 50))$summary(),
    remaining = a$remaining(list(c = s$realized)), type_sums = a$type_gene_sums(),
    matrix = a$type_profiles_counts())
  want <- tables(audit)
  file <- tempfile(fileext = ".rds")
  saveRDS(audit, file)
  # the file carries where the counts came from, not the fit or the dataset
  expect_lt(file.size(file), 2e6)
  back <- readRDS(file)
  expect_identical(tables(back), want)
  # ... also when the matrix was not built before saving
  fresh <- suppressMessages(do.call(s$fit$audit_admixture, audit_counts_args))
  saveRDS(fresh, file)
  expect_identical(tables(readRDS(file)), want)
  # the audit of a dataset likewise
  from_store <- suppressMessages(do.call(s$fit$dataset$audit_admixture, audit_counts_args))
  saveRDS(from_store, file)
  expect_identical(readRDS(file)$exposure(pair$source, pair$target, correction = s$realized),
    from_store$exposure(pair$source, pair$target, correction = s$realized))
  unlink(file)

  # The counts are read again from the run; one that is gone or holds
  # other counts is named.
  held <- cellAdmixCore:::.celladmix_run_core_counts(s$fit$run$path, 2L)
  totals <- cellAdmixCore:::.celladmix_held_totals(held)
  back <- unserialize(serialize(held, NULL))
  expect_false(.Call("_cellAdmixCore_celladmix_cell_gene_counts_valid", back$env$ptr, PACKAGE = "cellAdmixCore"))
  expect_identical(cellAdmixCore:::.celladmix_held_totals(back), totals)
  expect_true(.Call("_cellAdmixCore_celladmix_cell_gene_counts_valid", back$env$ptr, PACKAGE = "cellAdmixCore"))
  moved <- unserialize(serialize(held, NULL))
  moved$source$path <- file.path(tempdir(), "no_such_run")
  expect_error(cellAdmixCore:::.celladmix_held_totals(moved), "read again from the run.*no_such_run")
  other <- unserialize(serialize(held, NULL))
  other$cells <- rev(other$cells)
  expect_error(cellAdmixCore:::.celladmix_held_totals(other), "no longer holds the counts")
  without_source <- unserialize(serialize(cellAdmixCore:::.celladmix_matrix_core_counts(s$fit$counts()), NULL))
  expect_error(cellAdmixCore:::.celladmix_held_totals(without_source), "no source")
  cellAdmixCore:::.celladmix_release_counts_after(held)
  expect_error(cellAdmixCore:::.celladmix_held_totals(held), "released")
})
