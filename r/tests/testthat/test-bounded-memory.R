# The steps after a fit read the run block by block: member labels, scores on
# the molecules of the sampled cells, position statistics and cell factor
# fractions give what one table of all molecules gives.
#
# Two internal switches select the paths compared here:
# CELLADMIX_LABEL_BLOCK_ROWS (rows per block when member labels are computed;
# a few rows instead of four million) and CELLADMIX_SCORE_WHOLE_TABLE (scores
# load every molecule of the run instead of the molecules of the sampled
# cells).

bounded <- new.env()

bounded_fit_args <- list(annotation = "cell_type", run_id = "bounded", rank = 3L,
  ncv_k = 8L, graph_k = 6L, nmf_n_runs = 4L, nmf_iterations = 60L,
  nmf_train_max_rows = 400L, seed = 3L)
bounded_bridge <- list(min_type_pair_contacts = 1L, min_factor_molecules = 1L, min_pairs = 1L)
bounded_membrane <- list(min_factor_molecules = 1L, min_pairs = 1L)

# An uncompressed 16-bit single-strip TIFF (little-endian baseline).
write_stain_tiff <- function(path, values) {
  width <- ncol(values)
  height <- nrow(values)
  con <- file(path, "wb")
  on.exit(close(con))
  short <- function(x) writeBin(as.integer(x), con, size = 2L, endian = "little")
  long <- function(x) writeBin(as.integer(x), con, size = 4L, endian = "little")
  entry <- function(tag, type, value) {
    short(tag); short(type); long(1L)
    if (type == 3L) { short(value); short(0L) } else long(value)
  }
  n_entries <- 9L
  data_offset <- 8L + 2L + n_entries * 12L + 4L
  writeBin(charToRaw("II"), con); short(42L); long(8L)
  short(n_entries)
  entry(256L, 4L, width)            # ImageWidth
  entry(257L, 4L, height)           # ImageLength
  entry(258L, 3L, 16L)              # BitsPerSample
  entry(259L, 3L, 1L)               # Compression: none
  entry(262L, 3L, 1L)               # Photometric: black is zero
  entry(273L, 4L, data_offset)      # StripOffsets
  entry(277L, 3L, 1L)               # SamplesPerPixel
  entry(278L, 4L, height)           # RowsPerStrip
  entry(279L, 4L, width * height * 2L)  # StripByteCounts
  long(0L)
  writeBin(as.integer(t(values)), con, size = 2L, endian = "little")
  invisible(path)
}

# The bundle, a membrane-like stain over it (bright lines along the 20 um
# cell grid on a textured background) and one fit; later fits attach to
# copies of the output directory, so that the label files and score caches
# of one comparison do not serve another.
bounded_setup <- function() {
  if (!is.null(bounded$bundle)) return(invisible())
  bounded$bundle <- tempfile("xenium_bounded_")
  bounded$annotation <- write_position_bundle(bounded$bundle)
  bounded$pixel <- 0.5
  xx <- matrix(rep(0:659, each = 260), nrow = 260)
  yy <- matrix(rep(0:259, times = 660), nrow = 260)
  to_line <- pmin((xx * bounded$pixel) %% 20, (yy * bounded$pixel) %% 20)
  bounded$stain <- tempfile("bounded_stain_", fileext = ".tif")
  write_stain_tiff(bounded$stain, ifelse(to_line < 1, 900, 100) + (xx * 7919 + yy * 104729) %% 97)
  bounded$out <- tempfile("celladmix_bounded_out_")
  ds <- cellAdmix(bounded$bundle, output_dir = bounded$out, annotation = bounded$annotation,
    annotation_name = "cell_type", annotation_col = "cell_type", cell_id_col = "cell_id",
    num_threads = 2L)
  do.call(ds$fit, bounded_fit_args)
  invisible()
}

bounded_fresh_fit <- function() {
  bounded_setup()
  out <- tempfile("celladmix_bounded_copy_")
  dir.create(out)
  file.copy(list.files(bounded$out, full.names = TRUE), out, recursive = TRUE)
  ds <- cellAdmix(bounded$bundle, output_dir = out, annotation = bounded$annotation,
    annotation_name = "cell_type", annotation_col = "cell_type", cell_id_col = "cell_id",
    num_threads = 2L)
  fit <- suppressMessages(do.call(ds$fit, bounded_fit_args))
  expect_true(isTRUE(fit$params$reused_existing))
  expect_identical(normalizePath(dirname(dirname(fit$run$path))), normalizePath(out))
  expect_length(list.files(fit$run$path, pattern = "^ensemble_labels_m"), 0L)
  fit
}

bounded_prepare <- function(fit, ...) cellAdmixCore:::.celladmix_ensemble_prepare(fit$run$path, 2L, ...)
file_bytes <- function(path) readBin(path, "raw", n = file.size(path))
# Exact equality of two result tables, whatever attributes they carry.
expect_same_table <- function(a, b) {
  expect_identical(names(a), names(b))
  expect_identical(lapply(as.list(a), as.vector), lapply(as.list(b), as.vector))
}

test_that("member labels do not depend on the block size", {
  default <- bounded_fresh_fit()
  expect_identical(bounded_prepare(default), 4L)
  selected <- as.integer(default$run$nmf_diagnostics$selected_run) - 1L
  label_files <- sprintf("ensemble_labels_m%d.parquet", 0:3)
  for (rows in c(1L, 7L, 300L)) {
    blocked <- bounded_fresh_fit()
    withr::with_envvar(c(CELLADMIX_LABEL_BLOCK_ROWS = rows), {
      expect_identical(bounded_prepare(blocked), 4L)
    })
    for (name in label_files) {
      expect_identical(file_bytes(file.path(blocked$run$path, name)),
        file_bytes(file.path(default$run$path, name)))
    }
    expect_length(list.files(blocked$run$path, pattern = "\\.tmp"), 0L)
  }
  # The selected member carries the run's own labels: its cell factor
  # fractions are those of the fit; the other members differ from it.
  cells <- default$cell_factors()
  fractions <- lapply(0:3, function(m)
    cellAdmixCore:::.celladmix_ensemble_member_fractions(default$run$path, m, 2L)$fractions)
  own <- as.matrix(cells[, paste0("factor_", 1:3, "_fraction")])
  expect_equal(unname(fractions[[selected + 1L]]), unname(own), tolerance = 1e-12)
  expect_true(any(vapply(fractions, function(f) !identical(f, fractions[[selected + 1L]]), logical(1))))
  # Two members only: the selected restart and the first other one.
  limited <- bounded_fresh_fit()
  withr::with_envvar(c(CELLADMIX_LABEL_BLOCK_ROWS = 5L), {
    expect_identical(bounded_prepare(limited, 2L), 4L)
  })
  first_other <- if (selected == 0L) 1L else 0L
  expect_setequal(list.files(limited$run$path, pattern = "^ensemble_labels_m"),
    sprintf("ensemble_labels_m%d.parquet", c(selected, first_other)))
})

test_that("scores on the sampled cells equal scores on all molecules", {
  fit <- bounded_fresh_fit()
  bounded_prepare(fit)
  image <- list(image_path = bounded$stain, pixel_size = bounded$pixel)
  few <- list(candidate_pairs_per_type_pair = 6L, max_cells_per_type_pair = 4L)
  cases <- list(
    list(method = "bridge", args = bounded_bridge),
    list(method = "bridge", args = c(bounded_bridge, few, list(cell_candidate_k = 5L))),
    list(method = "membrane", args = c(bounded_membrane, image)),
    list(method = "membrane", args = c(bounded_membrane, few, image)))
  n <- 0L
  for (case in cases) {
    for (member in -1:3) {
      n <- n + 1L
      score <- function(tag) {
        fn <- if (case$method == "bridge") fit$score_bridge else fit$score_membrane
        do.call(fn, c(list(name = paste0(tag, n), ensemble_member = member), case$args))
      }
      sampled <- score("sampled")
      whole <- withr::with_envvar(c(CELLADMIX_SCORE_WHOLE_TABLE = "1"), score("whole"))
      expect_gt(nrow(whole$pairs()), 0L)
      expect_gt(nrow(whole$summary()), 0L)
      expect_same_table(sampled$pairs(), whole$pairs())
      expect_same_table(sampled$summary(), whole$summary())
    }
  }
  expect_true(file.exists(file.path(fit$run$paths$scores_dir, "cell_molecule_summary.parquet")))
  # Molecule-level bridge candidates use the table of all molecules in
  # either setting, and a region filter loads the molecules of the region.
  global <- c(list(candidate_mode = "molecule_global", candidate_k = 5L), bounded_bridge)
  a <- do.call(fit$score_bridge, c(list(name = "global_a"), global))
  b <- withr::with_envvar(c(CELLADMIX_SCORE_WHOLE_TABLE = "1"),
    do.call(fit$score_bridge, c(list(name = "global_b"), global)))
  expect_same_table(a$summary(), b$summary())
  region <- c(list(analysis_bbox = c(xmin = 100, xmax = 300, ymin = 0, ymax = 120)), bounded_bridge)
  a <- do.call(fit$score_bridge, c(list(name = "region_a"), region))
  b <- withr::with_envvar(c(CELLADMIX_SCORE_WHOLE_TABLE = "1"),
    do.call(fit$score_bridge, c(list(name = "region_b"), region)))
  expect_gt(nrow(a$summary()), 0L)
  expect_same_table(a$summary(), b$summary())
})

test_that("position statistics and cell fractions equal a direct computation", {
  fit <- bounded_fresh_fit()
  bounded_prepare(fit)
  annotation <- fit$dataset$annotation("cell_type", as_vector = TRUE)
  molecules <- fit$molecules()
  cells <- fit$cell_factors()
  cell <- match(as.character(molecules$cell), as.character(cells$cell_id))
  expect_false(anyNA(cell))
  type <- unname(annotation[as.character(cells$cell_id)])[cell]
  distance <- sqrt((molecules$x - cells$x[cell])^2 + (molecules$y - cells$y[cell])^2)
  # Sums in row order, as a pass over the molecule table accumulates them.
  ordered_sum <- function(values) { total <- 0; for (v in values) total <- total + v; total }
  cell_mean <- vapply(split(distance, factor(cell, levels = seq_len(nrow(cells)))),
    function(d) if (length(d)) ordered_sum(d) / length(d) else 0, numeric(1))
  relative <- distance / cell_mean[cell]
  # The bundle flags the molecules within 3 um of the centroid as over the
  # nucleus (the molecule table of the R accessor does not carry the flag).
  nuclear <- distance < 3
  label <- as.integer(molecules$factor_label)
  selected <- as.integer(fit$run$nmf_diagnostics$selected_run) - 1L

  own <- cellAdmixCore:::.celladmix_position_stats(fit, annotation)
  expect_true(isTRUE(attr(own, "has_overlaps_nucleus")))
  expect_identical(nrow(own), nrow(unique(data.frame(type, label))))
  for (i in seq_len(nrow(own))) {
    pick <- type == own$cell_type[[i]] & label == own$factor[[i]]
    of_type <- type == own$cell_type[[i]]
    expect_identical(own$n_molecules[[i]], as.numeric(sum(pick)))
    expect_identical(own$type_n_molecules[[i]], as.numeric(sum(of_type)))
    expect_identical(own$nuclear_fraction[[i]], sum(nuclear[pick]) / sum(pick))
    expect_identical(own$type_nuclear_fraction[[i]], sum(nuclear[of_type]) / sum(of_type))
    expect_identical(own$relative_distance[[i]], ordered_sum(relative[pick]) / sum(pick))
  }
  # One pass served every labeling: all tables are cached after the first
  # request.
  expect_true(all(file.exists(file.path(fit$run$paths$scores_dir,
    sprintf("position_stats_%s.parquet", c("own", paste0("m", 0:3)))))))
  # The selected member's labels are the run's own.
  expect_same_table(cellAdmixCore:::.celladmix_position_stats(fit, annotation, member = selected), own)

  counts <- as.numeric(table(factor(cell, levels = seq_len(nrow(cells)))))
  for (member in 0:3) {
    raw <- cellAdmixCore:::.celladmix_ensemble_member_fractions(fit$run$path, member, 2L)
    expect_identical(as.character(raw$cell_id), as.character(cells$cell_id))
    expect_identical(raw$fractions,
      cellAdmixCore:::.celladmix_ensemble_member_fractions(fit$run$path, member)$fractions)
    member_counts <- raw$fractions * counts
    expect_equal(member_counts, round(member_counts), tolerance = 1e-9)
    if (member == selected) {
      want <- vapply(1:3, function(k)
        as.numeric(table(factor(cell[label == k], levels = seq_len(nrow(cells))))) / counts, numeric(nrow(cells)))
      expect_identical(unname(raw$fractions), unname(want))
    }
    # The member's position statistics count the molecules its cell factor
    # fractions give, per cell type and factor.
    stats <- cellAdmixCore:::.celladmix_position_stats(fit, annotation, member = member)
    cell_type <- unname(annotation[as.character(cells$cell_id)])
    for (i in seq_len(nrow(stats))) {
      of_type <- !is.na(cell_type) & cell_type == stats$cell_type[[i]]
      expect_equal(stats$n_molecules[[i]], sum(round(member_counts[of_type, stats$factor[[i]]])))
    }
  }
})

# Score, derive rules with both checks, and correct by the vote of four
# members, on a fresh copy of the fit.
bounded_ensemble_correction <- function(method, block_rows = NULL, whole_table = FALSE) {
  fit <- bounded_fresh_fit()
  switches <- character(0)
  if (!is.null(block_rows)) switches["CELLADMIX_LABEL_BLOCK_ROWS"] <- as.character(block_rows)
  if (whole_table) switches["CELLADMIX_SCORE_WHOLE_TABLE"] <- "1"
  withr::with_envvar(switches, {
    score <- if (method == "bridge") {
      do.call(fit$score_bridge, bounded_bridge)
    } else {
      do.call(fit$score_membrane, c(bounded_membrane,
        list(image_path = bounded$stain, pixel_size = bounded$pixel)))
    }
    rules <- score$rules(p_thresh = 0.9, position_check = TRUE, position_min_molecules = 10L)
    correction <- suppressMessages(score$correct(name = "ens_position", p_thresh = 0.9,
      ensemble = 4L, vote = 0.25, position_check = TRUE, position_min_molecules = 10L))
  })
  member_files <- list.files(fit$run$paths$scores_dir,
    pattern = sprintf("^ensemble_rules_%s_m", method), full.names = TRUE)
  list(score = score, rules = rules, correction = correction,
    member_rules = stats::setNames(lapply(member_files, function(f) readRDS(f)$rules), basename(member_files)),
    removal = correction$removed_source_rows())
}

test_that("the ensemble correction is the same by blocks and on all molecules", {
  for (method in c("bridge", "membrane")) {
    streamed <- bounded_ensemble_correction(method)
    reference <- bounded_ensemble_correction(method, block_rows = 9L, whole_table = TRUE)
    expect_same_table(streamed$score$summary(), reference$score$summary())
    expect_same_table(streamed$rules, reference$rules)
    expect_same_table(streamed$correction$rules, reference$correction$rules)
    expect_identical(names(streamed$member_rules), names(reference$member_rules))
    expect_length(streamed$member_rules, 3L)
    for (name in names(streamed$member_rules)) {
      expect_same_table(streamed$member_rules[[name]], reference$member_rules[[name]])
    }
    a <- streamed$correction$run
    b <- reference$correction$run
    expect_identical(a$n_removed, b$n_removed)
    expect_identical(a$vote_histogram, b$vote_histogram)
    expect_identical(streamed$correction$ensemble()$members, 4L)
    expect_identical(streamed$removal$state_digest, reference$removal$state_digest)
    expect_identical(streamed$removal$state, reference$removal$state)
    expect_equal(streamed$removal$n_removed, a$n_removed)
    # The comparison is of a correction that removes molecules.
    expect_gt(a$n_removed, 0)
    expect_true(any(streamed$rules$keep))
    expect_same_table(streamed$correction$summary(), reference$correction$summary())
    # Each corrected run holds its removal file: the states read from the
    # runs and the store are the file's, whether the molecules were read by
    # blocks or as one table.
    for (made in list(streamed, reference)) {
      run <- made$correction$run
      expect_true(isTRUE(run$removal_file_written))
      from_file <- celladmix_read_correction_source_rows(file.path(run$path, "correction_removal.parquet"))
      from_runs <- celladmix_read_correction_source_rows(run$path, parent_run = made$correction$fit$run$path,
        input_store = file.path(dirname(dirname(made$correction$fit$run$path)), "input_store"))
      expect_identical(from_file$state_digest, from_runs$state_digest)
      expect_identical(from_file$state, from_runs$state)
      expect_identical(from_file$state, streamed$removal$state)
      expect_equal(from_file$n_removed, a$n_removed)
    }
  }
})

test_that("molecule totals above 2^31 in a correction summary do not overflow", {
  # Three cells of one type with 1.5 billion molecules each: the totals pass
  # the largest R integer, where a sum of integers would be NA.
  cells <- data.frame(
    cell_id = c("a", "b", "c", "d"), cell_type = c("T", "T", "T", "B"),
    n_molecules_before = c(1500000000L, 1500000000L, 1500000000L, 10L),
    n_molecules_after = c(1400000000L, 1500000000L, 1300000000L, 8L),
    n_removed = c(100000000L, 0L, 200000000L, 2L),
    fraction_removed = c(1 / 15, 0, 2 / 15, 0.2), stringsAsFactors = FALSE)
  out <- cellAdmixCore:::.celladmix_compact_correction_summary(cells)
  all_row <- out[out$cell_type == "all", ]
  expect_equal(all_row$molecules_before, 4500000010)
  expect_equal(all_row$molecules_after, 4200000008)
  expect_equal(all_row$molecules_removed, 300000002)
  expect_equal(all_row$fraction_molecules_removed, 300000002 / 4500000010)
  t_row <- out[out$cell_type == "T", ]
  expect_equal(t_row$molecules_before, 4500000000)
  expect_false(anyNA(out$molecules_before))
  # Totals that fit stay integers, as for every run below the limit.
  small <- cellAdmixCore:::.celladmix_compact_correction_summary(cells[4, ])
  expect_identical(small$molecules_before, c(10L, 10L))
  expect_identical(cellAdmixCore:::.celladmix_sum_counts(c(2147483647L, 0L)), 2147483647L)
  expect_identical(cellAdmixCore:::.celladmix_sum_counts(c(2147483647L, 1L)), 2147483648)
})
