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
  # The parent run given: the states are read from the runs, not from the
  # run's removal file.
  rows <- corr$removed_source_rows(parent_run = fit$run$path)
  expect_identical(rows$state, removal$state)
  expect_equal(rows$n_source_rows, nrow(input))
  expect_equal(rows$n_removed, removal$n_removed)
  expect_equal(rows$n_not_seen, 0)
  expect_identical(rows$origin, "runs")
  expect_identical(rows$source_rows_origin, "stored")
  expect_identical(rows$source_name, "transcripts.csv.gz")
  expect_equal(rows$source_size, file.size(file.path(td, "transcripts.csv.gz")))
  described <- celladmix_read_correction_source_rows(corr$run$path, states = FALSE,
    parent_run = fit$run$path)
  expect_null(described$state)
  expect_true(is.na(described$n_kept))
  expect_identical(described$correction_id, rows$correction_id)

  # The removal file carries them without the runs.
  removal_file <- file.path(tempfile("celladmix_removal_file_"), "removal.parquet")
  written <- corr$write_removal_file(removal_file)
  expect_true(file.exists(removal_file))
  expect_identical(normalizePath(written$removal_file), normalizePath(removal_file))
  expect_identical(written$state_digest, rows$state_digest)
  from_file <- celladmix_read_correction_source_rows(removal_file, num_threads = 2L)
  expect_identical(from_file$origin, "file")
  expect_identical(from_file$state, rows$state)
  for (key in c("correction_id", "source_signature", "source_size", "n_source_rows",
                "n_kept", "n_removed", "n_not_seen", "state_digest")) {
    expect_identical(from_file[[key]], rows[[key]])
  }
  expect_error(celladmix_read_correction_source_rows(fit$run$path), "not a corrected run")

  # The correction wrote the removal file into its run; without options the
  # reader answers from it, with the states the runs give.
  own_file <- file.path(corr$run$path, "correction_removal.parquet")
  expect_true(file.exists(own_file))
  expect_true(corr$run$removal_file_written)
  expect_identical(corr$run$removal_file_reason, "")
  own <- corr$removed_source_rows()
  expect_identical(own$origin, "file")
  expect_identical(own$state, rows$state)
  expect_identical(own$correction_id, rows$correction_id)
  # Every field of the record, from the file and from the runs.
  fields <- c("state", "n_kept", "n_removed", "n_not_seen", "state_digest", "source_file",
    "source_name", "source_size", "source_signature", "n_source_rows", "correction_id",
    "correction_name", "corrected_run", "fit_run", "input_store", "chain_length",
    "origin", "path", "source_rows_origin")
  for (record in list(own, rows)) {
    expect_setequal(names(record), fields)
    expect_identical(normalizePath(record$corrected_run), normalizePath(corr$run$path))
    expect_identical(normalizePath(record$fit_run), normalizePath(fit$run$path))
    expect_identical(normalizePath(record$input_store), normalizePath(ds$store()$path))
    expect_identical(record$correction_name, "removal_reader")
    expect_equal(record$chain_length, 2)
    expect_identical(basename(record$source_file), "transcripts.csv.gz")
    expect_identical(record$source_rows_origin, "stored")
  }
  expect_identical(normalizePath(own$path), normalizePath(own_file))
  expect_identical(normalizePath(rows$path), normalizePath(corr$run$path))
  # The writer, with the runs given explicitly and two threads.
  explicit <- file.path(tempfile("celladmix_removal_explicit_"), "explicit.parquet")
  written_explicit <- celladmix_write_correction_removal_file(corr, explicit,
    parent_run = fit$run$path, num_threads = 2L)
  expect_identical(normalizePath(written_explicit$removal_file), normalizePath(explicit))
  expect_identical(written_explicit$origin, "runs")
  expect_identical(celladmix_read_correction_source_rows(explicit)$state_digest, rows$state_digest)

  # Switched off: no file, and the file of the earlier correction of the
  # same name is removed.
  off <- suppressWarnings(fit$correct(score, rules = rules, ensemble = 1, name = "removal_reader",
    removal_file = FALSE))
  expect_false(file.exists(own_file))
  expect_false(off$run$removal_file_written)
  expect_identical(off$run$removal_file_reason, "not requested")
  expect_identical(celladmix_read_correction_source_rows(off$run$path)$origin, "runs")
  corr <- suppressWarnings(fit$correct(score, rules = rules, ensemble = 1, name = "removal_reader"))
  expect_true(file.exists(own_file))

  # A corrected run copied alone reads its states from its file.
  alone_root <- tempfile("celladmix_removal_alone_")
  dir.create(alone_root)
  file.copy(corr$run$path, alone_root, recursive = TRUE)
  alone <- file.path(alone_root, basename(corr$run$path))
  run_json <- readLines(file.path(alone, "run.json"))
  run_json <- sub('"parent_run": ".*"', '"parent_run": "/nonexistent/fit"', run_json)
  writeLines(run_json, file.path(alone, "run.json"))
  alone_rows <- celladmix_read_correction_source_rows(alone)
  expect_identical(alone_rows$origin, "file")
  expect_identical(alone_rows$state, rows$state)

  # The file of another correction (a different number of kept molecules)
  # is ignored: the runs answer.
  other <- suppressWarnings(fit$correct(score, ensemble = 1, name = "removal_other",
    rules = data.frame(factor = c(1L, 2L, 1L, 2L),
      target_cell_type = c("fibroblast", "fibroblast", "malignant", "malignant"),
      source_cell_type = c("malignant", "malignant", "fibroblast", "fibroblast"),
      stringsAsFactors = FALSE)))
  other_file <- file.path(other$run$path, "correction_removal.parquet")
  expect_false(identical(celladmix_read_correction_source_rows(other_file)$n_kept, rows$n_kept))
  copy <- file.path(fit$run$paths$corrected_dir, "removal_copy")
  dir.create(copy)
  file.copy(list.files(corr$run$path, full.names = TRUE), copy, recursive = TRUE)
  file.copy(other_file, file.path(copy, "correction_removal.parquet"), overwrite = TRUE)
  mismatched <- celladmix_read_correction_source_rows(copy)
  expect_identical(mismatched$origin, "runs")
  expect_identical(mismatched$state, rows$state)

  # Every rule vetoed: the corrected run removes nothing and still carries
  # its removal file.
  vetoed <- rules
  vetoed$keep <- FALSE
  none <- suppressWarnings(fit$correct(score, rules = vetoed, ensemble = 1, name = "removal_vetoed"))
  expect_equal(none$run$n_removed, 0)
  expect_true(none$run$removal_file_written)
  none_rows <- none$removed_source_rows()
  expect_identical(none_rows$origin, "file")
  expect_equal(none_rows$n_removed, 0)
  none_off <- suppressWarnings(score$correct(rules = vetoed, ensemble = 1, name = "removal_vetoed",
    removal_file = FALSE))
  expect_false(none_off$run$removal_file_written)
  expect_false(file.exists(file.path(none_off$run$path, "correction_removal.parquet")))

  by_store <- celladmix_read_correction_removal(corr$run$path, order = "store")
  expect_identical(sort(by_store$state), sort(removal$state))
  expect_error(celladmix_read_correction_removal(fit$run$path), "not a corrected run")
})

# The batch scripts run on a bundle where bridge scoring calls admixture:
# type A on the left half of a grid, type B on the right, and A-gene
# molecules at the edge of the B cells of the three columns next to A that
# faces A (20, 14 and 8 per cell). Three molecules per cell lie outside
# cells, rows of the transcript file that the store does not hold.
write_edge_bundle <- function(root, side = 24L, seed = 5L) {
  set.seed(seed)
  genes <- list(A = paste0("GA", 0:5), B = paste0("GB", 0:5))
  cells <- list()
  rows <- list()
  for (gy in seq_len(side) - 1L) {
    for (gx in seq_len(side) - 1L) {
      type <- if (gx < side %/% 2L) "A" else "B"
      id <- paste0("c", gy * side + gx)
      cx <- gx * 20 + 10
      cy <- gy * 20 + 10
      cells[[length(cells) + 1L]] <- data.frame(cell_id = id, x_centroid = cx, y_centroid = cy,
        cell_type = type)
      r <- 8 * sqrt(stats::runif(50))
      a <- stats::runif(50, 0, 2 * pi)
      rows[[length(rows) + 1L]] <- data.frame(cell_id = id,
        feature_name = sample(genes[[type]], 50, replace = TRUE),
        x_location = cx + r * cos(a), y_location = cy + r * sin(a))
      column <- gx - side %/% 2L
      if (type == "B" && column < 3L) {
        n <- 20L - 6L * column
        rows[[length(rows) + 1L]] <- data.frame(cell_id = id,
          feature_name = sample(genes$A, n, replace = TRUE),
          x_location = cx - stats::runif(n, 7, 9.5), y_location = cy + stats::runif(n, -4, 4))
      }
      rows[[length(rows) + 1L]] <- data.frame(cell_id = "UNASSIGNED",
        feature_name = sample(genes[[type]], 3L, replace = TRUE),
        x_location = cx + stats::runif(3, -10, 10), y_location = cy + stats::runif(3, -10, 10))
    }
  }
  tx <- do.call(rbind, rows)
  tx <- data.frame(transcript_id = seq_len(nrow(tx)) - 1L, tx,
    z_location = stats::runif(nrow(tx), 0, 2), qv = 30)
  cells <- do.call(rbind, cells)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  writeLines('{"run_name": "edge", "pixel_size": 0.2125}', file.path(root, "experiment.xenium"))
  utils::write.csv(tx, gzfile(file.path(root, "transcripts.csv.gz")), row.names = FALSE)
  utils::write.csv(cells[, c("cell_id", "x_centroid", "y_centroid")],
    gzfile(file.path(root, "cells.csv.gz")), row.names = FALSE)
  annotation <- file.path(dirname(root), "annotation.csv")
  utils::write.csv(cells[, c("cell_id", "cell_type")], annotation, row.names = FALSE)
  annotation
}

batch_script <- function(name) {
  normalizePath(file.path(testthat::test_path(), "..", "..", "..", "scripts", name), mustWork = FALSE)
}

# Run a batch script on the edge bundle; returns its log, summary and
# corrected run.
run_batch <- function(command, script, root, annotation, output, extra = character(0)) {
  args <- c(shQuote(script), "--input", shQuote(file.path(root, "bundle")),
    "--output", shQuote(file.path(root, output)), "--annotation", shQuote(annotation),
    "--annotation-col", "cell_type", "--rank", "2", "--score", "bridge",
    "--nmf-runs", "3", "--threads", "2", "--seed", "1", extra)
  log <- suppressWarnings(system2(command, args, stdout = TRUE, stderr = TRUE,
    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = ":")))))
  status <- attr(log, "status") %||% 0L
  run <- Sys.glob(file.path(root, output, "runs", "*", "corrected", "bridge_clean"))
  list(status = status, log = paste(log, collapse = "\n"), run = run,
    summary = read_batch_summary(file.path(root, output, "batch_summary.csv")))
}

read_batch_summary <- function(path) {
  if (!file.exists(path)) return(NULL)
  utils::read.csv(path, stringsAsFactors = FALSE)
}

test_that("the store records the rows of the transcript file it holds", {
  root <- tempfile("celladmix_store_rows_")
  annotation <- write_edge_bundle(file.path(root, "bundle"), side = 8L)
  ann <- utils::read.csv(annotation, stringsAsFactors = FALSE)
  ds <- cellAdmix(file.path(root, "bundle"), output_dir = file.path(root, "out"),
    annotation = ann, annotation_name = "cell_type", annotation_col = "cell_type",
    cell_id_col = "cell_id")
  manifest <- ds$store()
  transcripts <- utils::read.csv(gzfile(file.path(root, "bundle", "transcripts.csv.gz")),
    stringsAsFactors = FALSE)
  expected <- transcripts$cell_id != "UNASSIGNED"
  expect_true(manifest$has_source_rows)
  expect_equal(manifest$n_source_rows, nrow(transcripts))
  expect_identical(basename(manifest$molecule_source_file), "transcripts.csv.gz")
  expect_equal(manifest$molecule_source_size,
    file.size(file.path(root, "bundle", "transcripts.csv.gz")))
  expect_true(nzchar(manifest$molecule_source_signature))
  rows <- celladmix_read_input_store_source_rows(manifest)
  expect_identical(rows$origin, "stored")
  expect_identical(rows$in_store, expected)
  expect_equal(rows$n_molecules, sum(expected))
  expect_equal(rows$n_source_rows, nrow(transcripts))
  expect_identical(rows$source_signature, manifest$molecule_source_signature)
  described <- celladmix_read_input_store_source_rows(manifest$path, rows = FALSE)
  expect_null(described$in_store)
  expect_equal(described$n_source_rows, nrow(transcripts))
})

test_that("rows are replayed from a moved transcript file, and a correction on such a store says why it has no file", {
  python <- Sys.getenv("CELLADMIX_PYTHON", "")
  skip_if(!nzchar(python), "CELLADMIX_PYTHON with the celladmix test fixture is not configured")
  fixture <- normalizePath(file.path(testthat::test_path(), "..", "..", "..", "python", "tests"),
    mustWork = FALSE)
  skip_if(!file.exists(file.path(fixture, "test_correction_removal.py")), "the Python test fixture is not available")
  root <- tempfile("celladmix_replay_")
  dir.create(root)
  # The Parquet bundle (only a Xenium Parquet transcript file can be
  # replayed) is written by the Python fixture.
  status <- system2(python, c("-c", shQuote(paste0(
    "import sys; sys.path.insert(0, '", fixture, "'); from pathlib import Path; ",
    "from test_correction_removal import make_edge_bundle; make_edge_bundle(Path('",
    file.path(root, "bundle"), "'), side=8, parquet=True)"))), stdout = FALSE, stderr = FALSE)
  skip_if(!identical(as.integer(status), 0L), "CELLADMIX_PYTHON cannot run the fixture")
  ann <- utils::read.csv(file.path(root, "annotation.csv"), stringsAsFactors = FALSE)
  ds <- cellAdmix(file.path(root, "bundle"), output_dir = file.path(root, "out"),
    annotation = ann, annotation_name = "cell_type", annotation_col = "cell_type",
    cell_id_col = "cell_id")
  fit <- ds$fit(annotation = "cell_type", run_id = "replay", overwrite = TRUE, ncv_k = 8L,
    rank = 2L, nmf_iterations = 30L, nmf_n_runs = 1L, seed = 3L)
  score <- fit$score_bridge(candidate_k = 5L, crossing_k = 5L, min_type_pair_contacts = 1L,
    min_factor_molecules = 1L, min_pairs = 1L, null_iterations = 1L,
    null_max_iterations = 2L, compute_null = TRUE)
  rules <- data.frame(factor = 1L, target_cell_type = "B", source_cell_type = "A",
    stringsAsFactors = FALSE)
  before <- suppressWarnings(fit$correct(score, rules = rules, ensemble = 1, name = "before"))
  store <- ds$store()
  stored <- celladmix_read_input_store_source_rows(store)
  states <- before$removed_source_rows(parent_run = fit$run$path)
  expect_identical(states$source_rows_origin, "stored")
  # The store as a build without the record of its rows left it, and the
  # transcript file moved.
  file.remove(file.path(store$path, "source_rows.parquet"))
  manifest <- readLines(file.path(store$path, "store.json"))
  manifest <- sub('"has_source_rows": true', '"has_source_rows": false', manifest, fixed = TRUE)
  writeLines(manifest, file.path(store$path, "store.json"))
  moved <- file.path(root, "moved.parquet")
  file.rename(file.path(root, "bundle", "transcripts.parquet"), moved)
  expect_error(celladmix_read_input_store_source_rows(store$path))
  replayed <- celladmix_read_input_store_source_rows(store$path, source_file = moved, num_threads = 2L)
  expect_identical(replayed$origin, "replayed")
  expect_identical(replayed$in_store, stored$in_store)
  rows <- celladmix_read_correction_source_rows(before, source_file = moved, num_threads = 2L)
  expect_identical(rows$origin, "runs")
  expect_identical(rows$source_rows_origin, "replayed")
  expect_identical(rows$state, states$state)
  # A correction on this store writes no removal file and says why.
  after <- suppressWarnings(fit$correct(score, rules = rules, ensemble = 1, name = "after"))
  expect_false(after$run$removal_file_written)
  expect_match(after$run$removal_file_reason, "does not record the rows")
  expect_false(file.exists(file.path(after$run$path, "correction_removal.parquet")))
})

test_that("the R batch script writes the removal file into its run and reports it", {
  script <- batch_script("celladmix_batch.R")
  skip_if(!file.exists(script), "the batch script is not next to the tests")
  rscript <- file.path(R.home("bin"), "Rscript")
  skip_if(!file.exists(rscript), "Rscript is not available")
  root <- tempfile("celladmix_batch_r_")
  annotation <- write_edge_bundle(file.path(root, "bundle"))

  on <- run_batch(rscript, script, root, annotation, "on")
  expect_equal(on$status, 0L, info = on$log)
  expect_length(on$run, 1L)
  file <- file.path(on$run, "correction_removal.parquet")
  expect_true(file.exists(file))
  expect_identical(normalizePath(on$summary$removal_file), normalizePath(file))
  expect_match(on$log, "Removal file .*correction_removal.parquet: [0-9]+ rows kept")
  rows <- celladmix_read_correction_source_rows(on$run)
  expect_identical(rows$origin, "file")
  expect_gt(rows$n_removed, 0)
  expect_gt(rows$n_not_seen, 0)
  runs <- celladmix_read_correction_source_rows(on$run, parent_run = dirname(dirname(on$run)))
  expect_identical(runs$state_digest, rows$state_digest)

  off <- run_batch(rscript, script, root, annotation, "off", "--no-removal-file")
  expect_equal(off$status, 0L, info = off$log)
  expect_false(file.exists(file.path(off$run, "correction_removal.parquet")))
  expect_true(is.na(off$summary$removal_file) || !nzchar(off$summary$removal_file))
  expect_match(off$log, "No removal file: not requested", fixed = TRUE)
  rows_off <- celladmix_read_correction_source_rows(off$run)
  expect_identical(rows_off$origin, "runs")
  # The switch changes only the file, not the correction.
  expect_identical(rows_off$state_digest, rows$state_digest)
})

test_that("the R and Python batch scripts make the same correction and removal file", {
  python <- Sys.getenv("CELLADMIX_PYTHON", "")
  skip_if(!nzchar(python), "CELLADMIX_PYTHON with the celladmix package is not configured")
  ok <- suppressWarnings(system2(python, c("-c", shQuote("import celladmix")), stdout = FALSE, stderr = FALSE))
  skip_if(!identical(as.integer(ok), 0L), "CELLADMIX_PYTHON has no celladmix package")
  r_script <- batch_script("celladmix_batch.R")
  py_script <- batch_script("celladmix_batch.py")
  fixture <- normalizePath(file.path(testthat::test_path(), "..", "..", "..", "python", "tests"),
    mustWork = FALSE)
  skip_if(!file.exists(r_script) || !file.exists(py_script) ||
    !file.exists(file.path(fixture, "test_correction_removal.py")),
    "the batch scripts or the Python test fixture are not next to the tests")
  root <- tempfile("celladmix_batch_both_")
  dir.create(root)
  status <- system2(python, c("-c", shQuote(paste0(
    "import sys; sys.path.insert(0, '", fixture, "'); from pathlib import Path; ",
    "from test_correction_removal import make_edge_bundle; make_edge_bundle(Path('",
    file.path(root, "bundle"), "'))"))))
  expect_equal(as.integer(status), 0L)
  annotation <- file.path(root, "annotation.csv")

  r <- run_batch(file.path(R.home("bin"), "Rscript"), r_script, root, annotation, "r")
  py <- run_batch(python, py_script, root, annotation, "py")
  expect_equal(r$status, 0L, info = r$log)
  expect_equal(py$status, 0L, info = py$log)
  from_r <- celladmix_read_correction_source_rows(r$run)
  from_py <- celladmix_read_correction_source_rows(py$run)
  expect_identical(from_r$origin, "file")
  expect_identical(from_py$origin, "file")
  expect_gt(from_r$n_removed, 0)
  # The same fit options, seed, rules and vote on the same store give the
  # same molecules removed.
  expect_identical(from_r$state_digest, from_py$state_digest)
  expect_identical(from_r$correction_id, from_py$correction_id)
})

test_that("a correction takes the default thread count, and an error while making its removal file is recorded and warned", {
  td <- tempfile("xenium_removal_error_mock_")
  sim <- celladmix_simulate_nsclc(transcripts_per_cell = 40L, admixture_per_target_cell = 10L, seed = 7L)
  write_mock_xenium_bundle(td, sim, include_cell_type = TRUE)
  annotation <- data.frame(
    cell_id = as.character(sim$cells$cell_id),
    cell_type = as.character(sim$cells$cell_type),
    stringsAsFactors = FALSE
  )
  root <- tempfile("celladmix_removal_error_out_")
  ds <- cellAdmix(td, output_dir = root, annotation = annotation, annotation_name = "cell_type",
    annotation_col = "cell_type", cell_id_col = "cell_id")
  fit <- suppressMessages(ds$fit(annotation = "cell_type", run_id = "fit", overwrite = TRUE,
    ncv_k = 8L, rank = 2L, graph_k = 4L, nmf_iterations = 40L,
    nmf_train_max_rows = 40L, nmf_n_runs = 1L, seed = 7L))
  rules <- data.frame(factor = 1L, target_cell_type = "fibroblast", stringsAsFactors = FALSE)
  correct <- function(run, name, ...) {
    cellAdmixCore:::celladmix_correct(run, rules, out_dir = file.path(run$paths$corrected_dir, name),
      annotation = annotation, annotation_col = "cell_type", ...)
  }

  # NULL, zero and negative thread counts: the default, or one thread; the
  # corrected run is the same.
  one <- correct(fit$run, "threads_one", num_threads = 1L)
  want <- unname(tools::md5sum(file.path(one$path, "molecules.parquet")))
  for (label in c("null", "zero", "negative", "many")) {
    threads <- switch(label, null = NULL, zero = 0L, negative = -3L, many = 64L)
    got <- correct(fit$run, paste0("threads_", label), num_threads = threads)
    expect_identical(got$n_removed, one$n_removed)
    expect_identical(unname(tools::md5sum(file.path(got$path, "molecules.parquet"))), want, info = label)
  }

  # A store whose record of the source rows is damaged: the correction is
  # written, the removal file is not, and the reason and a warning say why.
  damaged <- file.path(tempfile("celladmix_removal_damaged_"))
  dir.create(file.path(damaged, "runs"), recursive = TRUE)
  file.copy(file.path(root, "input_store"), damaged, recursive = TRUE)
  writeLines("not a parquet file", file.path(damaged, "input_store", "source_rows.parquet"))
  file.copy(fit$run$path, file.path(damaged, "runs"), recursive = TRUE)
  fit_copy <- file.path(damaged, "runs", basename(fit$run$path))
  manifest <- jsonlite::read_json(file.path(fit_copy, "run.json"))
  for (i in seq_along(manifest$source$files)) {
    if (identical(manifest$source$files[[i]]$role, "input_store_manifest")) {
      manifest$source$files[[i]]$path <- file.path(damaged, "input_store", "store.json")
    }
  }
  jsonlite::write_json(manifest, file.path(fit_copy, "run.json"), auto_unbox = TRUE, digits = NA,
    null = "null", pretty = TRUE)
  run_copy <- celladmix_read_run(fit_copy)
  expect_warning(corrected <- correct(run_copy, "c", num_threads = 2L),
    "No removal file was written for corrected run c")
  prefix <- cellAdmixCore:::.celladmix_removal_file_error_prefix()
  expect_identical(prefix, "error while making the removal file: ")
  expect_true(startsWith(corrected$removal_file_reason, prefix))
  expect_false(isTRUE(corrected$removal_file_written))
  expect_gt(corrected$n_removed, 0)
  expect_false(file.exists(file.path(corrected$path, "correction_removal.parquet")))
  unlink(c(td, root, damaged), recursive = TRUE)
})
