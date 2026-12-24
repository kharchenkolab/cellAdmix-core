celladmix_simulate_nsclc <- cellAdmixCore:::celladmix_simulate_nsclc

test_that("the molecules a stored correction removed are read in input order", {
  td <- tempfile("xenium_removal_mock_")
  sim <- celladmix_simulate_nsclc(
    transcripts_per_cell = 40L,
    admixture_per_target_cell = 10L,
    seed = 7L
  )
  write_mock_xenium_bundle(td, sim, include_cell_type = TRUE)
  annotation <- data.frame(
    cell_id = as.character(sim$cells$cell_id),
    cell_type = as.character(sim$cells$cell_type),
    stringsAsFactors = FALSE
  )
  ds <- cellAdmix(td, output_dir = tempfile("celladmix_removal_out_"),
    annotation = annotation, annotation_name = "cell_type",
    annotation_col = "cell_type", cell_id_col = "cell_id")
  fit <- ds$fit(annotation = "cell_type", run_id = "removal_run", overwrite = TRUE,
    ncv_k = 8L, rank = 2L, graph_k = 4L, nmf_iterations = 60L,
    nmf_train_max_rows = 40L, nmf_n_runs = 1L, seed = 7L)
  score <- fit$score_bridge(
    candidate_k = 5L, crossing_k = 5L, min_type_pair_contacts = 1L,
    min_factor_molecules = 1L, min_pairs = 1L, null_iterations = 1L,
    null_max_iterations = 2L, compute_null = TRUE)
  rules <- data.frame(factor = 1L, target_cell_type = "fibroblast",
    source_cell_type = "malignant", stringsAsFactors = FALSE)
  corr <- suppressWarnings(fit$correct(score, rules = rules, ensemble = 1, name = "removal_reader"))

  removal <- corr$removed_molecules()
  input <- utils::read.csv(gzfile(file.path(td, "transcripts.csv.gz")))
  kept <- corr$molecules()
  # Positions are compared to 1e-9: the store's text parser and R's may
  # round the last bit of a decimal coordinate differently.
  key <- function(x, y) paste(sprintf("%.9f", x), sprintf("%.9f", y))
  expected <- as.integer(key(input$x_location, input$y_location) %in% key(kept$x, kept$y))
  expect_identical(removal$state, expected)
  expect_equal(removal$n_removed, corr$run$n_removed)
  expect_gt(removal$n_removed, 0)
  expect_equal(removal$n_outside, 0)
  expect_identical(removal$chain_length, 2L)

  # The same states by row of the bundle's transcript file: the mock bundle
  # holds only molecules of genes in cells, so every row is in the store.
  rows <- corr$removed_source_rows()
  expect_identical(rows$state, removal$state)
  expect_equal(rows$n_source_rows, nrow(input))
  expect_equal(rows$n_removed, removal$n_removed)
  expect_equal(rows$n_not_seen, 0)
  expect_identical(rows$origin, "runs")
  expect_identical(rows$source_rows_origin, "stored")
  expect_identical(rows$source_name, "transcripts.csv.gz")
  expect_equal(rows$source_size, file.size(file.path(td, "transcripts.csv.gz")))
  described <- celladmix_read_correction_source_rows(corr$run$path, states = FALSE)
  expect_null(described$state)
  expect_true(is.na(described$n_kept))
  expect_identical(described$correction_id, rows$correction_id)

  # The removal file carries them without the runs.
  removal_file <- file.path(tempfile("celladmix_removal_file_"), "removal.parquet")
  written <- corr$write_removal_file(removal_file)
  expect_true(file.exists(removal_file))
  expect_identical(written$state_digest, rows$state_digest)
  from_file <- celladmix_read_correction_source_rows(removal_file, num_threads = 2L)
  expect_identical(from_file$origin, "file")
  expect_identical(from_file$state, rows$state)
  for (key in c("correction_id", "source_signature", "source_size", "n_source_rows",
                "n_kept", "n_removed", "n_not_seen", "state_digest")) {
    expect_identical(from_file[[key]], rows[[key]])
  }
  expect_error(celladmix_read_correction_source_rows(fit$run$path), "not a corrected run")

  by_store <- celladmix_read_correction_removal(corr$run$path, order = "store")
  expect_identical(sort(by_store$state), sort(removal$state))
  expect_error(celladmix_read_correction_removal(fit$run$path), "not a corrected run")
})
