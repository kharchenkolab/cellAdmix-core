# The position check on the pooled rules of a collection, and the collection
# route by blocks against the route on tables of all molecules.

position_stats_frame <- function(rows, flagged) {
  frame <- do.call(rbind, lapply(rows, function(r) data.frame(cell_type = r[[1]], factor = r[[2]],
    n_molecules = r[[3]], nuclear_fraction = r[[4]], type_n_molecules = r[[5]],
    type_nuclear_fraction = r[[6]], relative_distance = r[[7]], stringsAsFactors = FALSE)))
  attr(frame, "has_overlaps_nucleus") <- flagged
  frame
}

test_that("pooled position statistics sum counts and take shares over the summed molecules", {
  pool <- cellAdmixCore:::.celladmix_pool_position_stats
  # Sample 1 carries nucleus flags; factor 2 is absent from type A there.
  one <- position_stats_frame(list(
    list("A", 1L, 80, 0.25, 100, 0.30, 1.0),
    list("A", 3L, 20, 0.50, 100, 0.30, 0.5),
    list("B", 1L, 40, 0.10, 40, 0.10, 1.2)), TRUE)
  # Sample 2 carries them too.
  two <- position_stats_frame(list(
    list("A", 1L, 120, 0.50, 200, 0.40, 1.5),
    list("A", 2L, 80, 0.25, 200, 0.40, 2.0)), TRUE)
  # Sample 3 has no nucleus flags, and a cell whose molecules all sit at the
  # centroid gives no relative distance for (B, 2).
  three <- position_stats_frame(list(
    list("A", 1L, 100, NA_real_, 100, NA_real_, 0.9),
    list("B", 2L, 10, NA_real_, 10, NA_real_, NA_real_)), FALSE)
  pooled <- pool(list(one, two, three))
  expect_true(isTRUE(attr(pooled, "has_overlaps_nucleus")))
  expect_identical(paste(pooled$cell_type, pooled$factor), c("A 1", "A 2", "A 3", "B 1", "B 2"))
  expect_identical(pooled$n_molecules, c(300, 80, 20, 40, 10))
  # Type totals over every sample with cells of the type, whether or not the
  # factor occurs there.
  expect_identical(pooled$type_n_molecules, c(400, 400, 400, 50, 50))
  # Shares over the nucleus over the flagged samples only.
  expect_identical(pooled$nuclear_fraction, c((20 + 60) / 200, 20 / 80, 10 / 20, 4 / 40, NA_real_))
  expect_identical(pooled$type_nuclear_fraction[c(2, 5)], c((30 + 80) / 300, 4 / 40))
  # Relative distance weighted by the factor's molecules.
  expect_identical(pooled$relative_distance[[1]], (1.0 * 80 + 1.5 * 120 + 0.9 * 100) / 300)
  expect_true(is.na(pooled$relative_distance[[5]]))
  # No sample with flags: no shares.
  unflagged <- pool(list(three))
  expect_false(isTRUE(attr(unflagged, "has_overlaps_nucleus")))
  expect_true(all(is.na(unflagged$nuclear_fraction)))
  expect_identical(nrow(pool(list())), 0L)
})

collection_position <- new.env()

# Two samples of the position bundle, factors A, B, N in every sample, and a
# pool of the profiles and two rescaled copies as members.
position_consensus <- function() {
  if (!is.null(collection_position$consensus)) return(collection_position$consensus)
  datasets <- lapply(c(a = 5L, b = 6L), function(seed) {
    td <- tempfile("xenium_collection_position_")
    annotation <- write_position_bundle(td, seed = seed)
    cellAdmix(td, output_dir = tempfile("celladmix_collection_position_out_"),
      annotation = annotation, annotation_name = "cell_type",
      annotation_col = "cell_type", cell_id_col = "cell_id", num_threads = 2L)
  })
  collection <- cellAdmixCollection(datasets)
  collection$fit(annotation = "cell_type", overwrite = TRUE, rank = 3L, ncv_k = 8L, graph_k = 6L,
    nmf_n_runs = 3L, nmf_iterations = 60L, nmf_train_max_rows = 400L, seed = 3L)
  genes <- unlist(position_genes, use.names = FALSE)
  shared <- matrix(0, nrow = 3L, ncol = length(genes), dimnames = list(NULL, genes))
  for (k in 1:3) shared[k, position_genes[[c("A", "B", "N")[[k]]]]] <- 1
  collection_position$consensus <- collection$fit_profiles(shared,
    members = list(shared * 1.1, shared * 0.9), name = "position")
  collection_position$consensus
}

called_summary <- function(factors) {
  data.frame(target_cell_type = "A", source_cell_type = "B", factor = as.integer(factors),
    n_pairs = 10L, mean_score = 0.2, p_value = 0.001, neg_log10_p = 3, stringsAsFactors = FALSE)
}

# A collection score calling factors 2 and 3 in every sample.
called_collection_score <- function(consensus, factors = c(2L, 3L)) {
  scores <- lapply(consensus$fits, function(fit) {
    result <- structure(list(summary = called_summary(factors)), class = "celladmix_bridge_result")
    CellAdmixScore$new("called", "bridge", fit, result,
      annotation = list(name = "cell_type", hash = "position",
        labels = fit$dataset$annotation("cell_type", as_vector = TRUE)))
  })
  CellAdmixCollectionScore$new(consensus, "bridge", "called", scores)
}

# Remove member labels and score caches of the samples' runs.
reset_collection_runs <- function(consensus) {
  for (fit in consensus$fits) {
    unlink(list.files(fit$run$path, pattern = "^ensemble_labels_m", full.names = TRUE))
    unlink(list.files(fit$run$paths$scores_dir, full.names = TRUE), recursive = TRUE)
  }
}

test_that("the pooled position check vetoes the nuclear rule in every sample", {
  consensus <- position_consensus()
  score <- called_collection_score(consensus)
  default <- score$rules()
  expect_identical(default, score$rules(position_check = FALSE))
  expect_false(any(startsWith(names(default), "position_")))

  # The pooled statistics count the molecules of both samples.
  fit_a <- consensus$fits$a
  single <- cellAdmixCore:::.celladmix_position_stats(fit_a,
    fit_a$dataset$annotation("cell_type", as_vector = TRUE))
  both <- score$position_stats()
  expect_true(isTRUE(attr(both, "has_overlaps_nucleus")))
  pick <- function(stats, type, factor) stats[stats$cell_type == type & stats$factor == factor, ]
  expect_equal(pick(single, "A", 2L)$n_molecules, 144)
  expect_equal(pick(both, "A", 2L)$n_molecules, 288)
  # The pooled statistics of a member label the members first.
  reset_collection_runs(consensus)
  pooled_member <- score$position_stats(member = 2L)
  per_sample <- lapply(consensus$fits, function(fit) cellAdmixCore:::.celladmix_position_stats(fit,
    fit$dataset$annotation("cell_type", as_vector = TRUE), member = 2L))
  for (i in seq_len(nrow(pooled_member))) {
    rows <- lapply(per_sample, function(s) pick(s, pooled_member$cell_type[[i]], pooled_member$factor[[i]]))
    n <- vapply(rows, function(r) if (nrow(r)) r$n_molecules else 0, numeric(1))
    expect_equal(pooled_member$n_molecules[[i]], sum(n))
    nuclear <- vapply(rows, function(r) if (nrow(r)) r$nuclear_fraction * r$n_molecules else 0, numeric(1))
    expect_equal(pooled_member$nuclear_fraction[[i]], sum(nuclear) / sum(n), tolerance = 1e-12)
    distance <- vapply(rows, function(r) if (nrow(r)) r$relative_distance * r$n_molecules else 0, numeric(1))
    expect_equal(pooled_member$relative_distance[[i]], sum(distance) / sum(n), tolerance = 1e-12)
  }

  rules <- score$rules(position_check = TRUE, position_min_molecules = 10L)
  r2 <- rules[rules$factor == 2L, ]
  r3 <- rules[rules$factor == 3L, ]
  expect_identical(c(r2$native_check, r3$native_check), c("pass", "pass"))
  expect_identical(r2$position_check, "pass")
  expect_true(r2$keep)
  expect_identical(r3$position_check, "over_nucleus")
  expect_false(r3$keep)
  expect_equal(r2$position_n_molecules, 288)
  expect_gt(r3$position_nuclear_ratio, 0.9)
  expect_gt(r2$position_relative_distance, 1)
  expect_equal(r2$sample_support, 1)

  loose <- score$rules(position_check = TRUE, position_min_molecules = 10L,
    position_max_nuclear_ratio = 1e6)
  expect_identical(loose$position_check[loose$factor == 3L], "not_at_edge")
  few <- score$rules(position_check = TRUE)
  expect_true(all(few$position_check == "too_few_molecules"))
  expect_false(any(few$keep))
  alone <- score$rules(native_check = FALSE, position_check = TRUE, position_min_molecules = 10L)
  expect_false("native_check" %in% names(alone))
  expect_identical(alone$keep[order(alone$factor)], c(TRUE, FALSE))

  # The molecules of all samples count together: 144 per sample, 288 pooled,
  # against a minimum of 200.
  pooled <- score$rules(position_check = TRUE, position_min_molecules = 200L)
  expect_identical(pooled$position_check[pooled$factor == 2L], "pass")
  alone_a <- cellAdmixCore:::.celladmix_apply_position_check(default, fit = fit_a,
    annotation = fit_a$dataset$annotation("cell_type", as_vector = TRUE), min_molecules = 200L)
  expect_identical(alone_a$position_check[alone_a$factor == 2L], "too_few_molecules")
})

test_that("the shared ensemble applies the position check to every member", {
  consensus <- position_consensus()
  reset_collection_runs(consensus)
  # Every member is scored with the same summary in every sample.
  member_result <- list(summary = called_summary(c(2L, 3L)))
  testthat::local_mocked_bindings(
    .celladmix_score_member = function(fit, score_obj, member) member_result,
    .package = "cellAdmixCore")
  checked <- suppressMessages(called_collection_score(consensus)$correct(name = "pos_checked",
    ensemble = 3L, vote = 0.5, position_check = TRUE, position_min_molecules = 10L))
  unchecked <- suppressMessages(called_collection_score(consensus)$correct(name = "pos_unchecked",
    ensemble = 3L, vote = 0.5))
  expect_identical(checked$rules$position_check[order(checked$rules$factor)], c("pass", "over_nucleus"))
  expect_true(all(checked$rules$support == 1))
  expect_false("position_check" %in% names(unchecked$rules))
  expect_true(isTRUE(checked$corrections$a$params$position_check))
  expect_null(unchecked$corrections$a$params$position_check)

  gene_counts <- function(molecules, genes) table(factor(as.character(molecules$gene), levels = genes))
  for (sample in c("a", "b")) {
    fit <- consensus$fits[[sample]]
    expect_gt(unchecked$corrections[[sample]]$run$n_removed, checked$corrections[[sample]]$run$n_removed)
    before <- gene_counts(fit$molecules(), fit$run$genes)
    removed_genes <- function(correction) {
      after <- gene_counts(correction$corrections[[sample]]$molecules(), fit$run$genes)
      names(before)[before > after]
    }
    checked_genes <- removed_genes(checked)
    expect_gt(length(checked_genes), 0L)
    expect_true(all(startsWith(checked_genes, "GB")))
    expect_true(any(startsWith(removed_genes(unchecked), "GN")))
  }
})

# Bridge scores, pooled rules with both checks and the shared ensemble
# correction, from runs without member labels or caches.
collection_route <- function(consensus, name, switches = character(0)) {
  reset_collection_runs(consensus)
  withr::with_envvar(switches, {
    score <- consensus$score_bridge(name = paste0("bridge_", name), min_type_pair_contacts = 1L,
      min_factor_molecules = 1L, min_pairs = 1L)
    rules <- score$rules(p_thresh = 0.9, position_check = TRUE, position_min_molecules = 10L)
    correction <- suppressMessages(score$correct(name = name, p_thresh = 0.9, ensemble = 3L,
      vote = 0.5, position_check = TRUE, position_min_molecules = 10L))
    stats <- score$position_stats(member = 1L)
  })
  # Every sample's corrected run holds its removal file, with the states the
  # runs and the store give.
  for (sample in names(correction$corrections)) {
    made <- correction$corrections[[sample]]
    expect_true(isTRUE(made$run$removal_file_written))
    from_file <- celladmix_read_correction_source_rows(file.path(made$run$path, "correction_removal.parquet"))
    from_runs <- celladmix_read_correction_source_rows(made$run$path, parent_run = made$fit$run$path,
      input_store = file.path(dirname(dirname(made$fit$run$path)), "input_store"))
    expect_identical(from_file$state_digest, made$removed_source_rows()$state_digest)
    expect_identical(from_file$state, from_runs$state)
  }
  list(summary = score$summary(), rules = rules, final = correction$rules, stats = stats,
    digests = vapply(correction$corrections, function(x) x$removed_source_rows()$state_digest, character(1)),
    removed = vapply(correction$corrections, function(x) as.numeric(x$run$n_removed), numeric(1)),
    histograms = lapply(correction$corrections, function(x) x$run$vote_histogram))
}

test_that("the collection route is the same by blocks and on all molecules", {
  consensus <- position_consensus()
  streamed <- collection_route(consensus, "blocks")
  reference <- collection_route(consensus, "tables",
    c(CELLADMIX_LABEL_BLOCK_ROWS = "9", CELLADMIX_SCORE_WHOLE_TABLE = "1"))
  same <- function(a, b) expect_identical(lapply(as.list(a), as.vector), lapply(as.list(b), as.vector))
  same(streamed$summary, reference$summary)
  same(streamed$rules, reference$rules)
  same(streamed$final, reference$final)
  same(streamed$stats, reference$stats)
  expect_identical(streamed$digests, reference$digests)
  expect_identical(streamed$removed, reference$removed)
  expect_identical(streamed$histograms, reference$histograms)
  expect_true(any(streamed$rules$keep))
  expect_true(all(streamed$removed > 0))
  reset_collection_runs(consensus)
})
