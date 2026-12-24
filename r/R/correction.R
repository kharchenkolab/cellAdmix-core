#' Total of per-cell molecule counts
#'
#' The per-cell counts are integers, and their total over a section can
#' exceed the largest R integer (2^31 - 1), where `sum()` of integers gives
#' `NA`. The total is taken in double precision and returned as an integer
#' when it fits.
#' @noRd
.celladmix_sum_counts <- function(x) {
  total <- sum(as.numeric(x), na.rm = TRUE)
  if (total <= .Machine$integer.max) as.integer(total) else total
}

#' High-Level cellAdmix Correction
#' @noRd
.celladmix_compact_correction_summary <- function(summary) {
  if (!is.data.frame(summary) || !nrow(summary)) {
    return(data.frame())
  }
  required <- c("cell_type", "n_molecules_before", "n_molecules_after",
    "n_removed", "fraction_removed")
  missing <- setdiff(required, names(summary))
  if (length(missing)) {
    stop("correction summary is missing columns: ", paste(missing, collapse = ", "))
  }
  df <- summary
  df$cell_type <- ifelse(is.na(df$cell_type) | !nzchar(df$cell_type),
    "unknown", as.character(df$cell_type))
  df$modified <- df$n_removed > 0

  summarize_group <- function(x, label) {
    modified <- x[x$modified, , drop = FALSE]
    data.frame(
      cell_type = label,
      n_cells = nrow(x),
      n_modified_cells = sum(x$modified, na.rm = TRUE),
      fraction_cells_modified = sum(x$modified, na.rm = TRUE) / max(1L, nrow(x)),
      molecules_before = .celladmix_sum_counts(x$n_molecules_before),
      molecules_after = .celladmix_sum_counts(x$n_molecules_after),
      molecules_removed = .celladmix_sum_counts(x$n_removed),
      fraction_molecules_removed = sum(as.numeric(x$n_removed), na.rm = TRUE) /
        max(1, sum(as.numeric(x$n_molecules_before), na.rm = TRUE)),
      median_removed_per_modified_cell = if (nrow(modified)) {
        stats::median(modified$n_removed, na.rm = TRUE)
      } else 0,
      median_fraction_removed_per_modified_cell = if (nrow(modified)) {
        stats::median(modified$fraction_removed, na.rm = TRUE)
      } else 0,
      stringsAsFactors = FALSE
    )
  }

  pieces <- c(
    list(summarize_group(df, "all")),
    lapply(split(df, df$cell_type), function(x) summarize_group(x, unique(x$cell_type)[[1]]))
  )
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}

#' Corrected cellAdmix Run
#'
#' Handle for a persisted corrected run produced by `score$correct()` or
#' `fit$correct()`. Provides access to corrected counts (`$counts()`),
#' per-cell and per-type removal summaries (`$summary()`, `$cell_summary()`),
#' ensemble vote details (`$ensemble()`), removal plots, corrected
#' cell-state diagnostics, the molecules of the input the correction
#' removed (`$removed_molecules()`, see [celladmix_read_correction_removal()]),
#' the same by row of the source molecule file (`$removed_source_rows()`, see
#' [celladmix_read_correction_source_rows()]), and the removal file that
#' carries those states without the runs. The correction writes that file
#' into its run's directory as `correction_removal.parquet` (unless corrected
#' with `removal_file = FALSE`) when the input store records the rows of its
#' source file; `$run$removal_file_written` and `$run$removal_file_reason`
#' tell whether it was written and, if not, why. `$write_removal_file(path)`
#' writes it to another path (see
#' [celladmix_write_correction_removal_file()]).
#'
#' @export
CellAdmixCorrection <- R6::R6Class(
  "CellAdmixCorrection",
  public = list(
    name = NULL,
    fit = NULL,
    score_name = NULL,
    run = NULL,
    params = NULL,
    rules = NULL,

    initialize = function(name, fit, score, run, params = list(), rules = NULL) {
      self$name <- .celladmix_clean_name(name, "correction")
      self$fit <- fit
      self$score_name <- score$name
      self$run <- run
      self$params <- params
      self$rules <- rules
    },

    save_metadata = function() {
      .celladmix_write_json(self$metadata(), file.path(self$run$path, "correction_metadata.json"))
      invisible(self)
    },

    metadata = function() {
      list(name = self$name, score_name = self$score_name,
        run_dir = self$run$path, params = self$params)
    },

    summary = function() .celladmix_compact_correction_summary(self$cell_summary()),
    cell_summary = function() celladmix_collect_correction_summary(self$run),
    ensemble = function() {
      histogram <- self$run$vote_histogram
      if (length(histogram)) {
        names(histogram) <- paste0("votes_", seq_along(histogram))
      }
      list(
        members = self$params$ensemble %||% 1L,
        vote = self$params$vote %||% NA_real_,
        min_votes = self$run$min_votes %||% 1L,
        n_removed = self$run$n_removed %||% NA_real_,
        vote_histogram = histogram
      )
    },
    counts = function(...) celladmix_collect_counts_sparse(self$run, ...),
    cells = function() celladmix_collect_cells(self$run),
    to_sce = function(responses = NULL) celladmix_as_sce(self, responses),
    molecules = function(...) celladmix_collect_transcripts(self$run, ...),
    cell_state_umap = function(annotation = NULL, cells_max = 5000L,
                               min_molecules = 10L, min_genes = 5L,
                               n_variable_genes = 1000L, pca_dims = 30L,
                               graph_k = 15L, cluster_resolution = 1,
                               compute_umap = TRUE, umap_neighbors = 15L,
                               umap_epochs = 200L,
                               umap_parallel_optimization = TRUE,
                               normalization_scale = 5000, seed = 1L,
                               verbose = FALSE, ...) {
      if (is.null(annotation)) {
        labels <- self$fit$dataset$annotation(as_vector = TRUE)
      } else if (is.character(annotation) && length(annotation) == 1L &&
          annotation %in% self$fit$dataset$annotations()$name) {
        labels <- self$fit$dataset$annotation(annotation, as_vector = TRUE)
      } else {
        labels <- annotation
      }
      dots <- .celladmix_dots_with_default_threads(list(...), self$fit$dataset$num_threads)
      result <- .celladmix_cluster_run_counts(
        self$run$path,
        min_molecules = min_molecules,
        min_genes = min_genes,
        cells_max = if (is.null(cells_max)) NA_integer_ else as.integer(cells_max),
        n_variable_genes = n_variable_genes,
        pca_dims = pca_dims,
        graph_k = graph_k,
        cluster_resolution = cluster_resolution,
        compute_umap = compute_umap,
        umap_neighbors = umap_neighbors,
        umap_epochs = umap_epochs,
        num_threads = dots$num_threads,
        umap_parallel_optimization = umap_parallel_optimization,
        normalization_scale = normalization_scale,
        seed = seed,
        verbose = verbose
      )
      .celladmix_clustering_frame(result, annotation = labels)
    },
    plot_removed_molecules = function(...) celladmix_plot_molecule_removal(self$run, ...),
    removed_molecules = function(...) celladmix_read_correction_removal(self, ...),
    removed_source_rows = function(...) celladmix_read_correction_source_rows(self, ...),
    write_removal_file = function(path, ...) celladmix_write_correction_removal_file(self, path, ...)
  )
)
