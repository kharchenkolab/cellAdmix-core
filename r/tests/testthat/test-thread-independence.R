# The files of an input store, of a fit and of a correction do not depend on
# the number of threads: a Xenium bundle with its transcripts as a Parquet
# file of several row groups is processed on one, three and eight threads
# and every Parquet file written is compared byte for byte.

celladmix_simulate_nsclc <- cellAdmixCore:::celladmix_simulate_nsclc

# A Python with pandas and pyarrow (CELLADMIX_PYTHON), to write the Parquet
# file where the arrow package of R is not installed.
threads_test_python <- function() {
  python <- Sys.getenv("CELLADMIX_PYTHON", "")
  if (!nzchar(python)) return("")
  ok <- suppressWarnings(system2(python, c("-c", shQuote("import pandas, pyarrow")),
    stdout = FALSE, stderr = FALSE))
  if (identical(as.integer(ok), 0L)) python else ""
}

test_that("the files of a store, a fit and a correction are the same on any number of threads", {
  python <- threads_test_python()
  has_arrow <- requireNamespace("arrow", quietly = TRUE)
  skip_if(!has_arrow && !nzchar(python),
    "neither the arrow package nor CELLADMIX_PYTHON with pandas and pyarrow is available")
  td <- tempfile("xenium_threads_mock_")
  sim <- celladmix_simulate_nsclc(
    transcripts_per_cell = 60L,
    admixture_per_target_cell = 12L,
    seed = 9L
  )
  write_mock_xenium_bundle(td, sim, include_cell_type = TRUE)
  # The transcripts as a Parquet file in row groups of 500 rows, the form
  # the store builder parses on several threads.
  text <- file.path(td, "transcripts.csv.gz")
  parquet <- file.path(td, "transcripts.parquet")
  if (has_arrow) {
    arrow::write_parquet(utils::read.csv(gzfile(text), stringsAsFactors = FALSE), parquet, chunk_size = 500L)
  } else {
    status <- system2(python, c("-c", shQuote(paste0(
      "import pandas as pd, pyarrow as pa, pyarrow.parquet as pq; ",
      "pq.write_table(pa.Table.from_pandas(pd.read_csv('", text, "'), preserve_index=False), '",
      parquet, "', row_group_size=500)"))))
    expect_equal(as.integer(status), 0L)
  }
  expect_true(file.exists(parquet))
  unlink(text)
  annotation <- data.frame(
    cell_id = as.character(sim$cells$cell_id),
    cell_type = as.character(sim$cells$cell_type),
    stringsAsFactors = FALSE
  )
  types <- sort(unique(annotation$cell_type))

  process <- function(threads) {
    out <- tempfile(paste0("celladmix_threads_out_", threads, "_"))
    ds <- cellAdmix(td, output_dir = out, annotation = annotation, annotation_name = "cell_type",
      annotation_col = "cell_type", cell_id_col = "cell_id", num_threads = threads)
    fit <- suppressMessages(ds$fit(annotation = "cell_type", run_id = "fit", overwrite = TRUE,
      ncv_k = 8L, rank = 2L, graph_k = 4L, nmf_iterations = 30L,
      nmf_train_max_rows = 200L, nmf_n_runs = 3L, seed = 7L))
    # a correction by the run's own labels, and one by the vote of three restarts
    rules <- data.frame(factor = c(1L, 2L), target_cell_type = types[1:2], stringsAsFactors = FALSE)
    own <- cellAdmixCore:::celladmix_correct(fit$run, rules,
      out_dir = file.path(fit$run$paths$corrected_dir, "own"), annotation = annotation,
      annotation_col = "cell_type", num_threads = threads)
    expect_identical(cellAdmixCore:::.celladmix_ensemble_prepare(fit$run$path, threads, 3L), 3L)
    voted <- cellAdmixCore:::celladmix_correct(fit$run, rbind(rules, rules, rules),
      out_dir = file.path(fit$run$paths$corrected_dir, "voted"), annotation = annotation,
      annotation_col = "cell_type", rule_member = c(0L, 0L, 1L, 1L, 2L, 2L), min_votes = 2L,
      num_threads = threads)
    files <- list.files(out, pattern = "\\.parquet$", recursive = TRUE)
    # A digest of the bytes of every file; of a removal file, of its table
    # (the file records the directory of its corrected run, which differs
    # between the runs here).
    digest <- function(f) {
      path <- file.path(out, f)
      if (basename(f) == "correction_removal.parquet") {
        content <- tempfile()
        on.exit(unlink(content))
        saveRDS(celladmix_read_correction_source_rows(path)$state, content, compress = FALSE)
        path <- content
      }
      unname(tools::md5sum(path))
    }
    list(digests = vapply(stats::setNames(files, files), digest, ""),
      removed = c(own$n_removed, voted$n_removed))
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
  for (threads in c(3L, 8L)) {
    again <- process(threads)
    expect_identical(sort(names(again$digests)), sort(names(first$digests)))
    different <- names(first$digests)[again$digests[names(first$digests)] != first$digests]
    expect_identical(different, character(0), info = paste("threads", threads))
    expect_identical(again$removed, first$removed)
  }
})
