#' High-Level cellAdmix Dataset
#'
#' R6 object storing source metadata, active annotations, fitted runs, scores,
#' and corrections. Construct with [cellAdmix()]. `controls()` returns, per
#' cell of a Xenium-layout bundle, the counts of the control features by class
#' (`control_<class>`), read under the dataset's crops, cell filter and minimum
#' QV and never part of the gene matrix, with `cell_area` and `nucleus_area`
#' from cells.parquet. `features()` lists every feature seen in the dataset's
#' cells with its class (`"gene"` or the control class), the rule that set it
#' (`source`: `"user"` for the `feature_classes` argument, `"gene panel"` for
#' a control the bundle's gene_panel.json lists under a gene-like name,
#' `"bundle"` for the codeword category or the feature name) and its molecules
#' in the dataset's cells.
#' @export
CellAdmixDataset <- R6::R6Class(
  "CellAdmixDataset",
  public = list(
    prep = NULL,
    format = NULL,
    output_dir = NULL,
    source_info = NULL,
    active_annotation = NULL,
    active_domain = NULL,
    fits = NULL,
    num_threads = NULL,

    initialize = function(prep, format, source_info = NULL, annotation = NULL,
                          annotation_name = "manual", annotation_col = NULL,
                          cell_id_col = "cell_id", num_threads = NULL) {
      self$prep <- prep
      self$format <- format
      self$output_dir <- prep$project_dir
      self$source_info <- source_info %||% prep$source
      self$num_threads <- as.integer(num_threads %||% .celladmix_default_threads())
      self$fits <- list()
      private$.annotations <- list()
      private$.domains <- list()
      if (!is.null(annotation)) {
        self$set_annotation(
          annotation,
          name = annotation_name,
          annotation_col = annotation_col,
          cell_id_col = cell_id_col,
          active = TRUE
        )
      }
    },

    print = function(...) {
      file_label <- function(path) {
        if (is.null(path) || !length(path) || is.na(path[[1]]) || !nzchar(path[[1]])) {
          return(NULL)
        }
        basename(path[[1]])
      }
      cat("cellAdmix dataset\n")
      cat("  format:", self$format, "\n")
      cat("  output cache: configured\n")
      cat("  threads:", self$num_threads, "\n")
      probe <- self$prep$probe %||% list()
      if (!is.null(probe$transcripts$preferred_path)) {
        cat("  molecules:", file_label(probe$transcripts$preferred_path), "\n")
      } else if (!is.null(probe$molecules$path)) {
        cat("  molecules:", file_label(probe$molecules$path), "\n")
      }
      if (!is.null(probe$cells$preferred_path) && nzchar(probe$cells$preferred_path)) {
        cat("  cells:", file_label(probe$cells$preferred_path), "\n")
      }
      anns <- self$annotations()
      if (nrow(anns)) {
        active <- self$active_annotation %||% ""
        active_row <- match(active, anns$name)
        cat("  annotation:", active, " (", anns$n_cells[active_row],
            " cells, ", anns$n_labels[active_row], " labels)\n", sep = "")
      } else {
        cat("  annotation: none\n")
        cat("  note: provide annotation=, call $set_annotation(), or run $cluster()\n")
      }
      invisible(self)
    },

    summary = function() {
      list(
        format = self$format,
        output_dir = self$output_dir,
        source = self$source_info,
        annotations = self$annotations(),
        active_annotation = self$active_annotation,
        num_threads = self$num_threads,
        domains = self$domains(),
        active_domain = self$active_domain,
        fits = names(self$fits)
      )
    },

    annotations = function() {
      if (!length(private$.annotations)) {
        return(data.frame(name = character(), active = logical(), n_cells = integer(),
          n_labels = integer(), hash = character(), stringsAsFactors = FALSE))
      }
      out <- do.call(rbind, lapply(names(private$.annotations), function(name) {
        ann <- private$.annotations[[name]]
        data.frame(
          name = name,
          active = identical(name, self$active_annotation),
          n_cells = ann$n_cells,
          n_labels = ann$n_labels,
          hash = ann$hash,
          path = ann$path,
          stringsAsFactors = FALSE
        )
      }))
      rownames(out) <- NULL
      out
    },

    annotation = function(name = NULL, as_vector = FALSE) {
      name <- name %||% self$active_annotation
      if (is.null(name) || !(name %in% names(private$.annotations))) {
        stop("Unknown annotation: ", name %||% "<none>")
      }
      ann <- private$.annotations[[name]]
      if (isTRUE(as_vector)) ann$labels else ann$table
    },

    set_annotation = function(annotation, name = NULL, active = TRUE,
                              annotation_col = NULL, cell_id_col = "cell_id") {
      name <- .celladmix_clean_name(name %||% if (!length(private$.annotations)) "manual" else "annotation",
        "annotation")
      ann <- .celladmix_make_annotation(
        annotation,
        annotations_dir = self$prep$paths$annotations_dir,
        name = name,
        cell_id_col = cell_id_col,
        label_col = annotation_col
      )
      private$.annotations[[ann$name]] <- ann
      if (isTRUE(active) || is.null(self$active_annotation)) {
        self$active_annotation <- ann$name
      }
      invisible(ann)
    },

    use_annotation = function(name) {
      if (!(name %in% names(private$.annotations))) {
        stop("Unknown annotation: ", name)
      }
      self$active_annotation <- name
      invisible(self)
    },

    drop_annotation = function(name) {
      private$.annotations[[name]] <- NULL
      if (identical(self$active_annotation, name)) {
        self$active_annotation <- names(private$.annotations)[[1]] %||% NULL
      }
      invisible(self)
    },

    ensure_store = function(required = c("molecules", "counts"), ...) {
      required <- match.arg(required)
      dots <- .celladmix_dots_with_default_threads(list(...), self$num_threads)
      do.call(.celladmix_as_store, c(list(self$prep, required = required), dots))
    },

    store = function(required = c("molecules", "counts"), ...) {
      self$ensure_store(required = required, ...)
    },

    counts = function(...) {
      dots <- .celladmix_dots_with_default_threads(list(...), self$num_threads)
      do.call(celladmix_collect_store_counts, c(list(self$prep), dots))
    },

    cells = function(...) {
      # Cell table (id and position) from the input store.
      store <- self$ensure_store(required = "counts", store_mode = "counts",
        verbose = FALSE)
      raw <- .celladmix_collect_input_store_counts(store$path)
      data.frame(cell_id = raw$cells, x = raw$cell_x, y = raw$cell_y,
        stringsAsFactors = FALSE)
    },

    controls = function() {
      # Per cell of the dataset (cell_id), the counts of the bundle's control
      # features by class, control_<class> (negative control probes and
      # codewords, unassigned and blank codewords, genomic controls: the
      # bundle's codeword categories, or classes read from the feature
      # names), and the cell's cell_area and nucleus_area from cells.parquet
      # (NA when the bundle has none). Control molecules are read under the
      # dataset's crops, cell filter and minimum QV, as the genes are, and
      # never enter the gene matrix.
      if (is.null(private$.controls)) {
        if (!identical(self$prep$source$type, "xenium")) {
          stop("controls() reads a Xenium-layout bundle (Xenium, Atera, or a converted CosMx section)")
        }
        raw <- .celladmix_load_xenium_cell_controls(self$prep$source$manifest_path,
          crops = self$prep$crops, cell_filter = self$prep$defaults$cell_filter %||% NULL,
          min_qv = self$prep$defaults$min_qv %||% NA_real_,
          feature_classes = self$prep$defaults$feature_classes)
        private$.control_features <- data.frame(feature = as.character(raw$feature),
          class = as.character(raw$feature_class), molecules = as.numeric(raw$feature_molecules),
          stringsAsFactors = FALSE)
        cells <- as.character(self$cells()$cell_id)
        at <- match(cells, raw$cell_id)
        out <- data.frame(cell_id = cells, stringsAsFactors = FALSE)
        for (k in sort(names(raw$counts))) {
          v <- raw$counts[[k]][at]
          v[is.na(v)] <- 0L
          out[[paste0("control_", k)]] <- v
        }
        out$cell_area <- raw$cell_area[at]
        out$nucleus_area <- raw$nucleus_area[at]
        private$.controls <- out
      }
      private$.controls
    },

    features = function() {
      # Every feature seen in the dataset's cells: the genes of the input
      # store, then the controls by class, with the rule that set each class
      # and the feature's molecules in the cells.
      self$controls()
      store <- self$ensure_store(required = "counts", store_mode = "counts", verbose = FALSE)
      counts <- .celladmix_sparse_counts_from_raw(.celladmix_collect_input_store_counts(store$path))
      gene_rows <- data.frame(feature = rownames(counts), class = "gene",
        molecules = as.numeric(Matrix::rowSums(counts)), stringsAsFactors = FALSE)
      out <- rbind(gene_rows, private$.control_features)
      user <- names(self$prep$defaults$feature_classes)
      panel <- names(.celladmix_xenium_panel_controls(self$prep$source$manifest_path))
      out$source <- ifelse(out$feature %in% user, "user", ifelse(out$feature %in% panel, "gene panel", "bundle"))
      out <- out[order(out$class != "gene", out$class, out$feature), c("feature", "class", "source", "molecules")]
      rownames(out) <- NULL
      out
    },

    plot_annotation_tree = function(annotation = NULL, levels = NULL, ...) {
      # The labels of the active annotation (or of the given one) arranged
      # by the distance between their pooled expression profiles, with the
      # sets of labels the admixture model cannot tell apart; levels names
      # coarser annotations of the same cells drawn as strips. See
      # celladmix_plot_annotation_tree().
      ann <- private$resolve_annotation(annotation)
      store <- self$ensure_store(required = "counts", store_mode = "counts",
        verbose = FALSE)
      counts <- .celladmix_sparse_counts_from_raw(
        .celladmix_collect_input_store_counts(store$path))
      celladmix_plot_annotation_tree(counts, ann$labels, levels = levels, ...)
    },

    audit_admixture = function(annotation = NULL, ...) {
      # The admixture audit straight from the dataset: it needs only the
      # counts, cell positions, and annotation, none of which involve a
      # factorization. fit$audit_admixture() gives the same audit computed
      # from a fitted run's counts.
      ann <- private$resolve_annotation(annotation, register = TRUE)
      ann_vec <- ann$labels
      store <- self$ensure_store(required = "counts", store_mode = "counts",
        verbose = FALSE)
      # the counts of the store are held in the core, where the audit takes
      # its sums (R/counts.R)
      threads <- suppressWarnings(as.integer(self$num_threads %||% 1L))
      if (length(threads) != 1L || is.na(threads) || threads < 1L) threads <- 1L
      counts <- .celladmix_store_core_counts(store$path, threads, matrix_source = function()
        .celladmix_sparse_counts_from_raw(.celladmix_collect_input_store_counts(store$path)))
      cells <- data.frame(cell_id = counts$cells, x = counts$cell_x,
        y = counts$cell_y, stringsAsFactors = FALSE)
      .celladmix_audit_from_data(counts = counts, cells = cells,
        annotation = ann_vec, ...)
    },

    cell_state_umap = function(annotation = NULL, cells_max = 5000L,
                               min_molecules = 10L, min_genes = 5L,
                               n_variable_genes = 1000L, pca_dims = 30L,
                               graph_k = 15L, cluster_resolution = 1,
                               compute_umap = TRUE, umap_neighbors = 15L,
                               umap_epochs = 200L,
                               umap_parallel_optimization = TRUE,
                               normalization_scale = 5000, seed = 1L,
                               verbose = FALSE, ...) {
      ann <- private$resolve_annotation(annotation, register = TRUE)
      dots <- .celladmix_dots_with_default_threads(list(...), self$num_threads)
      store <- self$ensure_store(required = "counts",
        store_mode = "counts", num_threads = dots$num_threads,
        verbose = verbose)
      result <- .celladmix_cluster_store(
        store$path,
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
        clusters_out = tempfile("celladmix_state_clusters_", fileext = ".parquet"),
        embedding_out = tempfile("celladmix_state_embedding_", fileext = ".parquet"),
        verbose = verbose
      )
      .celladmix_clustering_frame(result, annotation = ann$labels)
    },

    cluster = function(name = "louvain", active = NULL, ...) {
      dots <- .celladmix_dots_with_default_threads(list(...), self$num_threads)
      clust <- do.call(celladmix_cluster_cells, c(list(self$prep, cluster_id = name), dots))
      labels <- stats::setNames(paste0("cluster_", clust$clusters$cluster), clust$clusters$cell_id)
      should_activate <- if (is.null(active)) is.null(self$active_annotation) else isTRUE(active)
      self$set_annotation(labels, name = name, active = should_activate)
      clust
    },

    identify_domains = function(name = NULL, annotation = NULL, active = TRUE, ...) {
      ann <- private$resolve_annotation(annotation, register = TRUE)
      domain_id <- .celladmix_clean_name(name %||% paste0(ann$name, "_domains"), "domains")
      dots <- .celladmix_dots_with_default_threads(list(...), self$num_threads)
      domains <- do.call(celladmix_identify_domains, c(list(
        prep = self$prep,
        annotations = ann$table,
        annotation_col = "label",
        annotation_cell_id_col = "cell_id",
        domain_id = domain_id
      ), dots))
      private$.domains[[domain_id]] <- domains
      if (isTRUE(active) || is.null(self$active_domain)) {
        self$active_domain <- domain_id
      }
      domains
    },

    load_domains = function(name) {
      domain_id <- .celladmix_clean_name(name, "domains")
      domains <- celladmix_load_domains(self$prep, domain_id)
      private$.domains[[domain_id]] <- domains
      if (is.null(self$active_domain)) {
        self$active_domain <- domain_id
      }
      domains
    },

    domains = function(name = NULL) {
      if (is.null(name)) {
        if (!length(private$.domains)) {
          return(data.frame(name = character(), active = logical(),
            n_cells = integer(), n_domains = integer(), stringsAsFactors = FALSE))
        }
        out <- do.call(rbind, lapply(names(private$.domains), function(domain_id) {
          domains <- private$.domains[[domain_id]]
          data.frame(
            name = domain_id,
            active = identical(domain_id, self$active_domain),
            n_cells = nrow(domains$domains %||% data.frame()),
            n_domains = length(unique((domains$domains %||% data.frame())$domain_label)),
            stringsAsFactors = FALSE
          )
        }))
        rownames(out) <- NULL
        return(out)
      }
      domain_id <- .celladmix_clean_name(name, "domains")
      private$.domains[[domain_id]] %||% stop("Unknown domains: ", domain_id)
    },

    list_fits = function() {
      data.frame(
        run_id = names(self$fits),
        run_dir = vapply(self$fits, function(x) x$run_dir, character(1)),
        annotation = vapply(self$fits, function(x) x$annotation_name, character(1)),
        rank = vapply(self$fits, function(x) as.integer(x$rank), integer(1)),
        stringsAsFactors = FALSE
      )
    },

    get_fit = function(run_id) {
      self$fits[[run_id]] %||% stop("Unknown fit: ", run_id)
    },

    read_fit = function(run_dir, annotation = NULL, name = NULL) {
      ann <- private$resolve_annotation(annotation, register = TRUE)
      run <- celladmix_read_run(run_dir)
      rank <- as.integer(run$n_factors %||% nrow(run$h) %||% NA_integer_)
      fit <- CellAdmixFit$new(
        dataset = self,
        run = run,
        annotation = ann,
        rank = rank,
        params = list(read_existing = TRUE)
      )
      key <- .celladmix_clean_name(name %||% basename(run$path), "fit")
      self$fits[[key]] <- fit
      fit
    },

    fit = function(annotation = NULL, rank = "auto", rank_multiplier = 1.2,
                   rank_cap = 30L, run_id = NULL, overwrite = FALSE, ...) {
      ann <- private$resolve_annotation(annotation, register = TRUE)
      resolved_rank <- if (is.null(rank) || identical(rank, "auto")) {
        .celladmix_annotation_rank(ann, multiplier = rank_multiplier, cap = rank_cap)
      } else {
        as.integer(rank[[1]])
      }
      dots <- list(...)
      dots <- .celladmix_dots_with_default_threads(dots, self$num_threads)
      nmf_variant <- dots$nmf_variant %||% "ls_nmf"
      run_id <- run_id %||% .celladmix_run_id("fit", ann, resolved_rank, nmf_variant)
      run_dir <- file.path(self$prep$paths$runs_dir, run_id)
      if (dir.exists(run_dir) && file.exists(file.path(run_dir, "run.json")) && !isTRUE(overwrite)) {
        existing <- .celladmix_read_run_manifest(run_dir)
        diff <- .celladmix_fit_param_diff(existing, requested = dots,
          rank = resolved_rank, annotation_hash = ann$hash)
        if (!length(diff)) {
          if (nzchar(existing$package_version %||% "") &&
              !identical(existing$package_version, celladmix_core_version())) {
            message("Reusing cached run ", run_id, " (parameters match; fitted with package ",
              existing$package_version, ", current ", celladmix_core_version(),
              " - pass overwrite = TRUE to refit)")
          } else {
            message("Reusing cached run ", run_id, " (parameters match)")
          }
          fit <- self$read_fit(run_dir, annotation = ann, name = run_id)
          fit$params <- c(fit$params, list(reused_existing = TRUE, requested_rank = resolved_rank))
          return(fit)
        }
        message("Parameters changed for run ", run_id, " (",
          paste(diff, collapse = ", "), "); refitting")
        unlink(run_dir, recursive = TRUE)
      } else if (isTRUE(overwrite) && dir.exists(run_dir)) {
        unlink(run_dir, recursive = TRUE)
      }
      run <- do.call(celladmix_fit, c(
        list(
          prep = self$prep,
          training_labels = ann,
          rank = resolved_rank,
          run_id = run_id,
          annotation_hash = ann$hash
        ),
        dots
      ))
      explicit_ncv_k <- dots$ncv_k
      if (!is.null(explicit_ncv_k) && is.finite(explicit_ncv_k[[1]]) &&
          explicit_ncv_k[[1]] > 0) {
        n_genes <- length(run$genes)
        if (n_genes > 100 * as.integer(explicit_ncv_k[[1]])) {
          warning(sprintf(paste0(
            "ncv_k=%d is small for a %d-gene panel: neighborhoods carry ",
            "almost no gene co-occurrence signal and NMF factors become ",
            "seed-dependent. Consider the automatic default (omit ncv_k; ",
            "~%d for this panel, subject to cell size) or gene subsetting."),
            as.integer(explicit_ncv_k[[1]]), n_genes,
            as.integer(round(20 * sqrt(n_genes / 400)))), call. = FALSE)
        }
      }
      # Fixed profiles and their member pool are recorded by shape, not
      # content, in the fit metadata.
      params_dots <- dots
      if (!is.null(dots$nmf_fixed_h)) {
        params_dots$nmf_fixed_h <- NULL
        params_dots$nmf_fixed_h_members <- NULL
        params_dots$fixed_profiles <- TRUE
        params_dots$fixed_profile_members <- length(dots$nmf_fixed_h_members %||% list())
      }
      fit <- CellAdmixFit$new(
        dataset = self,
        run = run,
        annotation = ann,
        rank = if (!is.null(dots$nmf_fixed_h)) nrow(dots$nmf_fixed_h) else resolved_rank,
        params = c(list(rank_policy = "auto_annotation", rank_multiplier = rank_multiplier,
          rank_cap = rank_cap, overwrite = isTRUE(overwrite)), params_dots)
      )
      self$fits[[run_id]] <- fit
      fit$save_metadata()
      fit
    }
  ),
  private = list(
    .annotations = NULL,
    .domains = NULL,
    .controls = NULL,
    .control_features = NULL,

    resolve_annotation = function(annotation = NULL, register = FALSE) {
      if (is.null(annotation)) {
        if (is.null(self$active_annotation)) {
          stop("No active annotation is available. Provide annotation=, call $set_annotation(), or run $cluster().")
        }
        return(private$.annotations[[self$active_annotation]])
      }
      if (inherits(annotation, "celladmix_annotation")) {
        return(annotation)
      }
      if (is.character(annotation) && length(annotation) == 1L &&
          annotation %in% names(private$.annotations)) {
        return(private$.annotations[[annotation]])
      }
      if (!isTRUE(register)) {
        return(.celladmix_make_annotation(
          annotation,
          annotations_dir = self$prep$paths$annotations_dir,
          name = "override"
        ))
      }
      name <- if (is.character(annotation) && length(annotation) == 1L && !file.exists(annotation)) {
        annotation
      } else {
        paste0("annotation_", length(private$.annotations) + 1L)
      }
      self$set_annotation(annotation, name = name, active = FALSE)
      private$.annotations[[.celladmix_clean_name(name, "annotation")]]
    }
  )
)
