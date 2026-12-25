# Helpers of test-thread-independence.R and of make_base_identity.R: a mock
# Xenium bundle with its transcripts as a Parquet file of several row
# groups, the digests of the Parquet files of an output directory, and the
# scenario whose outputs are compared with those of the package before its
# store build, fit and correction ran on several threads.

# A Python with pandas and pyarrow (CELLADMIX_PYTHON), to write and inspect
# Parquet files where the arrow package of R is not installed.
threads_test_python <- function() {
  python <- Sys.getenv("CELLADMIX_PYTHON", "")
  if (!nzchar(python)) return("")
  ok <- suppressWarnings(system2(python, c("-c", shQuote("import pandas, pyarrow")),
    stdout = FALSE, stderr = FALSE))
  if (identical(as.integer(ok), 0L)) python else ""
}

threads_test_can_write_parquet <- function() {
  requireNamespace("arrow", quietly = TRUE) || nzchar(threads_test_python())
}

# A split grid of 20 x 20 cells, type A on the left and type B on the
# right, about 55 molecules per cell, with A-gene molecules planted at the
# edge of the B cells of the three columns next to A (about 22,000
# molecules); in the layout of write_mock_xenium_bundle.
threads_test_simulation <- function(side = 20L, seed = 13L) {
  set.seed(seed)
  genes <- list(A = paste0("a", 0:3), B = paste0("b", 0:3))
  cells <- list()
  rows <- list()
  for (gy in seq_len(side) - 1L) {
    for (gx in seq_len(side) - 1L) {
      type <- if (gx < side %/% 2L) "A" else "B"
      id <- sprintf("c%03d", gy * side + gx)
      cx <- gx * 20 + 10
      cy <- gy * 20 + 10
      cells[[length(cells) + 1L]] <- data.frame(cell_id = id, x = cx, y = cy, z = 0, cell_type = type)
      n <- 45L + sample.int(20L, 1L)
      r <- 8 * sqrt(stats::runif(n))
      a <- stats::runif(n, 0, 2 * pi)
      gene <- c(sample(genes[[type]], n - 5L, replace = TRUE), rep("h1", 5L))
      x <- cx + r * cos(a)
      y <- cy + r * sin(a)
      column <- gx - side %/% 2L
      if (type == "B" && column < 3L) {
        planted <- 18L - 6L * column
        gene <- c(gene, sample(genes$A, planted, replace = TRUE))
        x <- c(x, cx - stats::runif(planted, 7, 9.5))
        y <- c(y, cy + stats::runif(planted, -4, 4))
      }
      rows[[length(rows) + 1L]] <- data.frame(cell = id, gene = gene, x = x, y = y,
        z = stats::runif(length(gene), 0, 2))
    }
  }
  transcripts <- do.call(rbind, rows)
  transcripts$transcript_id <- seq_len(nrow(transcripts))
  list(transcripts = transcripts, cells = do.call(rbind, cells))
}

# The simulated bundle in `td` with transcripts.parquet in row groups of 700
# rows; returns the annotation (cell_id, cell_type).
threads_test_bundle <- function(td) {
  sim <- threads_test_simulation()
  write_mock_xenium_bundle(td, sim, include_cell_type = TRUE)
  text <- file.path(td, "transcripts.csv.gz")
  parquet <- file.path(td, "transcripts.parquet")
  if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::write_parquet(utils::read.csv(gzfile(text), stringsAsFactors = FALSE), parquet, chunk_size = 700L)
  } else {
    status <- system2(threads_test_python(), c("-c", shQuote(paste0(
      "import pandas as pd, pyarrow as pa, pyarrow.parquet as pq; ",
      "pq.write_table(pa.Table.from_pandas(pd.read_csv('", text, "'), preserve_index=False), '",
      parquet, "', row_group_size=700)"))))
    stopifnot(identical(as.integer(status), 0L))
  }
  stopifnot(file.exists(parquet))
  unlink(text)
  data.frame(
    cell_id = as.character(sim$cells$cell_id),
    cell_type = as.character(sim$cells$cell_type),
    stringsAsFactors = FALSE
  )
}

# The number of rows of every row group of a Parquet file.
threads_test_row_group_sizes <- function(path) {
  if (requireNamespace("arrow", quietly = TRUE)) {
    reader <- arrow::ParquetFileReader$create(path)
    return(vapply(seq_len(reader$num_row_groups) - 1L, function(i) {
      as.integer(reader$ReadRowGroup(i)$num_rows)
    }, integer(1)))
  }
  out <- system2(threads_test_python(), c("-c", shQuote(paste0(
    "import pyarrow.parquet as pq; m = pq.ParquetFile('", path, "').metadata; ",
    "print(' '.join(str(m.row_group(i).num_rows) for i in range(m.num_row_groups)))"))), stdout = TRUE)
  as.integer(strsplit(out[[length(out)]], " ")[[1]])
}

# A digest of every Parquet file under `root`: of the bytes of the file, and
# of a removal file of its states (one byte per row of the source file; the
# file also records the directory of its corrected run, which differs
# between runs).
threads_test_digests <- function(root) {
  files <- list.files(root, pattern = "\\.parquet$", recursive = TRUE)
  digest <- function(f) {
    path <- file.path(root, f)
    if (basename(f) == "correction_removal.parquet") {
      content <- tempfile()
      on.exit(unlink(content))
      con <- file(content, "wb")
      writeBin(as.integer(cellAdmixCore::celladmix_read_correction_source_rows(path)$state), con, size = 1L)
      close(con)
      path <- content
    }
    unname(tools::md5sum(path))
  }
  vapply(stats::setNames(files, files), digest, "")
}

# The store, a fit with three restarts of the inverse-square-root KL
# factorization and two corrections (by the run's own labels and by the
# vote of the three restarts) on `threads` threads, with the package of
# the build before the threads as with the present one. Returns the digests of the files and the
# final objectives of the restarts.
threads_test_base_outputs <- function(bundle, annotation, out, threads) {
  types <- sort(unique(annotation$cell_type))
  ds <- cellAdmixCore::cellAdmix(bundle, output_dir = out, annotation = annotation,
    annotation_name = "cell_type", annotation_col = "cell_type", cell_id_col = "cell_id",
    num_threads = threads)
  fit <- suppressMessages(ds$fit(annotation = "cell_type", run_id = "fit", overwrite = TRUE,
    ncv_k = 8L, rank = 2L, graph_k = 4L, nmf_iterations = 30L, nmf_variant = "invsqrt_kl",
    nmf_train_max_rows = 200L, nmf_n_runs = 3L, seed = 7L))
  rules <- data.frame(factor = c(0L, 1L), target_cell_type = types[1:2], stringsAsFactors = FALSE)
  correct <- cellAdmixCore:::celladmix_correct
  thread_argument <- if ("num_threads" %in% names(formals(correct))) list(num_threads = threads) else list()
  do.call(correct, c(list(fit$run, rules, out_dir = file.path(fit$run$paths$corrected_dir, "own"),
    annotation = annotation, annotation_col = "cell_type"), thread_argument))
  cellAdmixCore:::.celladmix_ensemble_prepare(fit$run$path, threads, 3L)
  do.call(correct, c(list(fit$run, rbind(rules, rules, rules),
    out_dir = file.path(fit$run$paths$corrected_dir, "voted"), annotation = annotation,
    annotation_col = "cell_type", rule_member = c(0L, 0L, 1L, 1L, 2L, 2L), min_votes = 2L),
    thread_argument))
  digests <- threads_test_digests(out)
  objectives <- unlist(fit$run$nmf_diagnostics$candidate_final_objectives)
  c(digests, "nmf_diagnostics/candidate_final_objectives" =
    paste(sprintf("%.17g", as.numeric(objectives)), collapse = " "))
}
