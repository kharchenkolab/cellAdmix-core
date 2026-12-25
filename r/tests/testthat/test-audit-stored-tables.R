# The audit against tables stored from an earlier library (the inputs and
# the tables are described in helper-audit-stored.R). The audit on the
# matrix and the audit on counts held in the core must both give the stored
# tables: a mistake in the loop over the pairs, which both share, shows here
# and not in a comparison of the two with each other.

stored_audits <- local({
  state <- NULL
  function() {
    if (is.null(state)) {
      d <- audit_stored_inputs()
      build <- function(counts, annotation = d$annotation) suppressMessages(do.call(
        cellAdmixCore:::.celladmix_audit_from_data,
        c(list(counts = counts, cells = d$table, annotation = annotation), audit_stored_args)))
      held <- function(matrix, threads = 2L) cellAdmixCore:::.celladmix_matrix_core_counts(matrix, threads)
      state <<- list(d = d, build = build, held = held, on_matrix = build(d$counts),
        on_core = build(held(d$counts)), stored = readRDS(test_path("data", "audit_stored_tables.rds")))
    }
    state
  }
})

# A correction that offers its counts held in the core as well as a matrix.
audit_held_correction <- function(matrix, held) {
  asked <- 0L
  list(counts = function() matrix,
    .cell_gene_counts = function(num_threads) { asked <<- asked + 1L; held(matrix, num_threads) },
    asked = function() asked)
}

test_that("the audit on a matrix and on counts held in the core give the stored tables", {
  s <- stored_audits()
  d <- s$d
  expect_s4_class(d$counts, "dgCMatrix")
  expect_true(cellAdmixCore:::.celladmix_is_core_counts(s$held(d$counts)))
  # the rows of the cell table are not the positions among the counts
  expect_false(identical(d$table$cell_id[d$table$cell_id %in% colnames(d$counts)], colnames(d$counts)))
  expect_gt(length(setdiff(d$table$cell_id, colnames(d$counts))), 0L)
  expect_true(any(s$stored$pairs$detected))
  # (a gene left out of a panel as induced: its statistics depend on the profile of the interface)
  expect_gt(nrow(s$stored$induced_stats), 0L)

  correction <- audit_matrix_correction(d$after)
  from_matrix <- audit_stored_tables(s$on_matrix, correction)
  from_core <- audit_stored_tables(s$on_core, correction)
  expect_identical(names(from_matrix), names(s$stored))
  for (name in names(s$stored)) {
    expect_equal(from_matrix[[name]], s$stored[[name]], tolerance = 1e-9, info = name)
    expect_equal(from_core[[name]], s$stored[[name]], tolerance = 1e-9, info = name)
    expect_identical(from_core[[name]], from_matrix[[name]], info = name)
  }
})

test_that("a correction with its genes and cells in another order gives the same evaluation", {
  s <- stored_audits()
  d <- s$d
  reference <- audit_stored_tables(s$on_matrix, audit_matrix_correction(d$after))
  gene_order <- c(4L, 1L, 7L, 11L, 6L, 10L, 2L, 5L, 9L, 3L, 8L)
  set.seed(3L)
  cell_order <- sample(ncol(d$after))
  other_genes <- d$after[gene_order, ]
  permuted <- d$after[gene_order, cell_order]
  held <- list(audit_held_correction(d$after, s$held), audit_held_correction(other_genes, s$held),
    audit_held_correction(permuted, s$held))
  variants <- c(list(audit_matrix_correction(permuted), audit_matrix_correction(other_genes)), held)
  for (variant in variants) {
    for (audit in list(s$on_matrix, s$on_core)) {
      expect_identical(audit_stored_tables(audit, variant), reference)
    }
  }
  # the audit on counts in the core asked the held corrections for theirs,
  # the audit on the matrix did not
  for (h in held) expect_gt(h$asked(), 0L)
  only_matrix <- audit_held_correction(d$after, s$held)
  invisible(audit_stored_tables(s$on_matrix, only_matrix))
  expect_identical(only_matrix$asked(), 0L)
})

test_that("labels that are not text give the same audit", {
  s <- stored_audits()
  d <- s$d
  codes <- stats::setNames(match(d$annotation, c("A", "B")), names(d$annotation))
  kinds <- list(integers = codes, numbers = codes + 0,
    factors = stats::setNames(factor(d$annotation), names(d$annotation)))
  reference <- s$on_matrix$pairs()
  for (name in names(kinds)) {
    annotation <- kinds[[name]]
    on_matrix <- s$build(d$counts, annotation)
    on_core <- s$build(s$held(d$counts), annotation)
    pairs <- on_core$pairs()
    expect_identical(pairs, on_matrix$pairs(), info = name)
    expect_setequal(pairs$source, unique(as.character(annotation)))
    # the same estimates under the other names of the types
    expect_identical(pairs$admixed_molecules, reference$admixed_molecules, info = name)
  }
})
