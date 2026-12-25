# The small section and the stored tables of test-audit-stored-tables.R.
#
# data/audit_stored_inputs.json holds counts of cells by genes, a cell table
# in an order other than that of the counts which also holds cells without
# counts, labels, and the counts after a correction (the same file as in the
# Python tests). data/audit_stored_tables.rds holds the tables the audit
# gave for it when the audit summed a sparse matrix (the library of commit
# 4f3960a). write_audit_stored_tables() writes them with the installed
# library.

audit_stored_args <- list(neighbor_k = 6L, min_target_cells = 50L,
  min_reference_cells = 20L, min_excess = 50)

audit_stored_inputs <- function(dir = testthat::test_path("data")) {
  raw <- jsonlite::read_json(file.path(dir, "audit_stored_inputs.json"), simplifyVector = TRUE)
  to_matrix <- function(rows) {
    m <- methods::as(methods::as(Matrix::Matrix(t(rows) * 1, sparse = TRUE), "CsparseMatrix"), "generalMatrix")
    dimnames(m) <- list(raw$genes, raw$cells)
    m
  }
  list(counts = to_matrix(raw$counts), after = to_matrix(raw$counts_after),
    table = data.frame(cell_id = raw$table$cell_id, x = raw$table$x, y = raw$table$y, stringsAsFactors = FALSE),
    annotation = unlist(raw$annotation))
}

# A correction known by its count matrix (genes x cells) only.
audit_matrix_correction <- function(matrix) list(counts = function() matrix)

# Every table of the audit and of its evaluation of the correction.
audit_stored_tables <- function(audit, correction) {
  pairs <- audit$pairs()
  first <- pairs[pairs$detected, , drop = FALSE][1L, ]
  report <- suppressWarnings(audit$evaluate(correction, yardstick_min_molecules = 50))
  markers <- audit$markers(first$source, first$target)
  list(pairs = pairs, skipped_pairs = audit$skipped_pairs(), detection_evidence = audit$detection_evidence(),
    exposure = audit$exposure(), exposure_pair = audit$exposure(first$source, first$target),
    exposure_pair_all_markers = audit$exposure(first$source, first$target, strict = FALSE),
    exposure_corrected = audit$exposure(correction = correction),
    exposure_pair_corrected = audit$exposure(first$source, first$target, correction = correction),
    remaining = audit$remaining(list(corrected = correction)),
    evaluation_pairs = report$pairs(), false_removal = report$false_removal(), yardstick = report$yardstick(),
    yardstick_genes = report$yardstick_genes(), summary = report$summary(),
    markers = markers[c("pool", "strict", "induced")], induced_stats = markers$induced_stats)
}

write_audit_stored_tables <- function(dir = "data") {
  d <- audit_stored_inputs(dir)
  audit <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data,
    c(list(counts = d$counts, cells = d$table, annotation = d$annotation), audit_stored_args)))
  saveRDS(audit_stored_tables(audit, audit_matrix_correction(d$after)),
    file.path(dir, "audit_stored_tables.rds"), version = 2)
  cat("written with", find.package("cellAdmixCore"), "\n")
}
