# The files of an input store, of a fit and of a correction do not depend on
# the number of threads, and they are the files the package wrote before its
# store build, fit and correction ran on several threads.
#
# A Xenium bundle with its transcripts as a Parquet file of several row
# groups is processed on one, three and eight threads: the fit in small
# molecule blocks and small row groups, so that several blocks are labeled
# at a time and the correction reads several row groups at a time. Every
# Parquet file written is compared byte for byte, and the manifests, the
# diagnostics of the restarts and the training loss are compared as numbers.
#
# The second test compares the outputs of a fit with three restarts of the
# inverse-square-root KL factorization and two corrections with digests of
# the files the package wrote on one thread before the threaded store build,
# fit and correction (data/base_identity_r.tsv, made with the build before the
# threads by make_base_identity.R). On one thread a single KL restart and the
# training loss had their sums in the order the threaded code now keeps on
# every number of threads; with several threads they differed in the last
# digits, so the digests are made on one thread.

# A run manifest without what names the output directory or the number of
# threads.
comparable_manifest <- function(run_dir, root) {
  manifest <- jsonlite::read_json(file.path(run_dir, "run.json"))
  manifest$pipeline_options$num_threads <- NULL
  text <- as.character(jsonlite::toJSON(manifest, auto_unbox = TRUE, digits = NA, null = "null"))
  gsub(normalizePath(root), "<root>", text, fixed = TRUE)
}

test_that("the files of a store, a fit and a correction are the same on any number of threads", {
  skip_if(!threads_test_can_write_parquet(),
    "neither the arrow package nor CELLADMIX_PYTHON with pandas and pyarrow is available")
  td <- tempfile("xenium_threads_mock_")
  annotation <- threads_test_bundle(td)
  types <- sort(unique(annotation$cell_type))

  process <- function(threads) {
    out <- tempfile(paste0("celladmix_threads_out_", threads, "_"))
    ds <- cellAdmix(td, output_dir = out, annotation = annotation, annotation_name = "cell_type",
      annotation_col = "cell_type", cell_id_col = "cell_id", num_threads = threads)
    # Blocks of 1,500 molecules and row groups of 1,000 rows: several blocks
    # are labeled at a time, and the correction reads several row groups at
    # a time.
    fit <- suppressMessages(ds$fit(annotation = "cell_type", run_id = "fit", overwrite = TRUE,
      ncv_k = 8L, rank = 2L, graph_k = 4L, nmf_iterations = 30L,
      nmf_train_max_rows = 200L, nmf_n_runs = 3L, seed = 7L,
      molecule_block_rows = 1500L, parquet_row_group_size = 1000L))
    # a correction by the run's own labels, and one by the vote of three restarts
    rules <- data.frame(factor = c(0L, 1L), target_cell_type = types[1:2], stringsAsFactors = FALSE)
    own <- cellAdmixCore:::celladmix_correct(fit$run, rules,
      out_dir = file.path(fit$run$paths$corrected_dir, "own"), annotation = annotation,
      annotation_col = "cell_type", num_threads = threads)
    expect_identical(cellAdmixCore:::.celladmix_ensemble_prepare(fit$run$path, threads, 3L), 3L)
    voted <- cellAdmixCore:::celladmix_correct(fit$run, rbind(rules, rules, rules),
      out_dir = file.path(fit$run$paths$corrected_dir, "voted"), annotation = annotation,
      annotation_col = "cell_type", rule_member = c(0L, 0L, 1L, 1L, 2L, 2L), min_votes = 2L,
      num_threads = threads)
    list(
      digests = threads_test_digests(out),
      removed = c(own$n_removed, voted$n_removed),
      manifests = c(fit = comparable_manifest(fit$run$path, out),
        own = comparable_manifest(own$path, out), voted = comparable_manifest(voted$path, out)),
      diagnostics = fit$run$nmf_diagnostics,
      loss = cellAdmixCore:::.celladmix_training_loss(fit$run$path,
        cellAdmixCore:::.celladmix_fit_profiles_raw(fit), num_threads = threads),
      run_path = fit$run$path)
  }
  first <- process(1L)
  expect_gt(first$removed[[1]], 0)
  for (name in c("input_store/molecules.parquet", "input_store/cell_gene_counts.parquet",
                 "input_store/source_rows.parquet", "runs/fit/molecules.parquet", "runs/fit/cells.parquet",
                 "runs/fit/factors.parquet", "runs/fit/ensemble_labels_m1.parquet",
                 "runs/fit/corrected/own/molecules.parquet", "runs/fit/corrected/voted/molecules.parquet",
                 "runs/fit/corrected/voted/correction_removal.parquet")) {
    expect_true(name %in% names(first$digests), info = name)
  }
  # Several molecule blocks (a row group ends before the size of the row
  # groups wherever a block ends) and several row groups for the correction
  # to read side by side.
  sizes <- threads_test_row_group_sizes(file.path(first$run_path, "molecules.parquet"))
  expect_gt(length(sizes), 8L)
  expect_gt(sum(utils::head(sizes, -1L) < 1000L), 2L)
  expect_length(first$diagnostics$candidate_final_objectives, 3L)
  expect_gt(first$loss, 0)
  for (threads in c(3L, 8L)) {
    again <- process(threads)
    expect_identical(sort(names(again$digests)), sort(names(first$digests)))
    different <- names(first$digests)[again$digests[names(first$digests)] != first$digests]
    expect_identical(different, character(0), info = paste("threads", threads))
    expect_identical(again$removed, first$removed)
    expect_identical(again$manifests, first$manifests, info = paste("threads", threads))
    # the diagnostics of the restarts and the training loss, exactly
    expect_identical(again$diagnostics, first$diagnostics, info = paste("threads", threads))
    expect_identical(again$loss, first$loss, info = paste("threads", threads))
  }
})

test_that("a corrected run shorter than one row group is written as one row group", {
  skip_if(!threads_test_can_write_parquet(),
    "neither the arrow package nor CELLADMIX_PYTHON with pandas and pyarrow is available")
  td <- tempfile("xenium_short_runs_")
  annotation <- threads_test_bundle(td)
  out <- tempfile("celladmix_short_runs_")
  threads_test_base_outputs(td, annotation, out, 2L)
  fit_rows <- sum(threads_test_row_group_sizes(file.path(out, "runs", "fit", "molecules.parquet")))
  expect_lt(fit_rows, 65536)
  for (name in c("own", "voted")) {
    sizes <- threads_test_row_group_sizes(file.path(out, "runs", "fit", "corrected", name, "molecules.parquet"))
    # some molecules are removed, and those kept are fewer than the rows of one row group (65,536)
    expect_length(sizes, 1L)
    expect_gt(sum(sizes), 1000)
    expect_lt(sum(sizes), fit_rows)
  }
  unlink(c(td, out), recursive = TRUE)
})

test_that("the outputs equal those of the package before the threaded store build, fit and correction", {
  skip_if(!threads_test_can_write_parquet(),
    "neither the arrow package nor CELLADMIX_PYTHON with pandas and pyarrow is available")
  fixture <- utils::read.delim(testthat::test_path("data", "base_identity_r.tsv"), header = FALSE,
    comment.char = "#", colClasses = "character", col.names = c("name", "value"))
  recorded <- stats::setNames(fixture$value, fixture$name)
  created_by <- recorded[["created_by"]]
  recorded <- recorded[names(recorded) != "created_by"]
  td <- tempfile("xenium_base_identity_")
  annotation <- threads_test_bundle(td)
  for (threads in c(1L, 4L)) {
    out <- tempfile(paste0("celladmix_base_identity_", threads, "_"))
    got <- threads_test_base_outputs(td, annotation, out, threads)
    store <- file.path(out, "input_store", "molecules.parquet")
    size <- file.info(store)$size
    con <- file(store, "rb")
    seek(con, max(0, size - 4096))
    footer <- readBin(con, "raw", 4096)
    close(con)
    skip_if(!grepl(created_by, rawToChar(footer[footer != as.raw(0)]), fixed = TRUE, useBytes = TRUE),
      paste0("the Parquet files are written by another Arrow than the recorded '", created_by,
        "': their bytes cannot be compared"))
    expect_identical(sort(names(got)), sort(names(recorded)))
    different <- names(recorded)[got[names(recorded)] != recorded]
    expect_identical(different, character(0), info = paste(threads, "threads"))
  }
})
