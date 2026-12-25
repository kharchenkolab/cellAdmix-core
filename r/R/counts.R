# Counts of cells by genes held in the core, and the sums the admixture
# audit takes from counts in either form.
#
# The audit and its evaluation of a correction need the counts only as
# sums: the molecules of a set of genes in each of some cells, and the
# molecules of each gene over a set of cells. For a fit, a dataset and a
# correction stored as a run the counts are held once in the core (8 bytes
# per nonzero entry) and R receives the sums; no sparse matrix is built, so
# the number of entries is not limited by R's sparse matrices. The counts
# are whole molecules, so each sum equals the sum the sparse matrix gives.
# Counts given as a sparse matrix (an audit built from a matrix, the
# count-level correction of the generative model) are summed with the
# matrix expressions, as before.

# A handle to counts held in the core: the gene and cell names, the thread
# count for its sums, where the counts came from, and an environment with
# the external pointer, the sparse matrix built on demand and the cell
# positions looked up last.
#
# source says where the counts came from: list(kind = "run" or "store",
# path = the run directory or the input store, accessor = whether the
# sparse matrix on demand is the one the count accessor of the fit or the
# dataset gives, with the attributes that accessor sets). It holds no
# reference to the fit or the dataset, so an audit saved with saveRDS()
# carries the path and not the objects. The counts themselves belong to the
# session: in an audit read back from a file the pointer is empty, and the
# counts are read again from the source at their first use
# (.celladmix_core_ptr).
.celladmix_core_counts <- function(raw, num_threads = 1L, source = NULL) {
  env <- new.env(parent = emptyenv())
  env$ptr <- raw$ptr
  structure(list(genes = raw$genes, cells = raw$cells,
    cell_x = raw$cell_x, cell_y = raw$cell_y, n_entries = raw$n_entries,
    num_threads = max(1L, as.integer(num_threads)), source = source, env = env),
    class = "celladmix_core_counts")
}

.celladmix_read_core_counts <- function(source, num_threads = 1L) {
  path <- as.character(source$path[[1]])
  switch(source$kind,
    run = .Call("_cellAdmixCore_celladmix_run_cell_gene_counts", path,
      as.integer(num_threads), PACKAGE = "cellAdmixCore"),
    store = .Call("_cellAdmixCore_celladmix_store_cell_gene_counts", path,
      PACKAGE = "cellAdmixCore"),
    stop("unknown source of counts: ", source$kind))
}

.celladmix_run_core_counts <- function(run_path, num_threads = 1L, accessor = FALSE) {
  source <- list(kind = "run", path = as.character(run_path[[1]]), accessor = isTRUE(accessor))
  .celladmix_core_counts(.celladmix_read_core_counts(source, num_threads), num_threads, source)
}

.celladmix_store_core_counts <- function(store_dir, num_threads = 1L, accessor = FALSE) {
  source <- list(kind = "store", path = as.character(store_dir[[1]]), accessor = isTRUE(accessor))
  .celladmix_core_counts(.celladmix_read_core_counts(source, num_threads), num_threads, source)
}

# Counts held in the core made from a sparse matrix (genes x cells) of
# whole counts.
.celladmix_matrix_core_counts <- function(matrix, num_threads = 1L) {
  matrix <- methods::as(methods::as(matrix, "CsparseMatrix"), "generalMatrix")
  .celladmix_core_counts(.Call("_cellAdmixCore_celladmix_matrix_cell_gene_counts",
    as.numeric(matrix@p), as.integer(matrix@i), as.numeric(matrix@x),
    as.character(rownames(matrix)), as.character(colnames(matrix)),
    PACKAGE = "cellAdmixCore"), num_threads)
}

.celladmix_is_core_counts <- function(counts) inherits(counts, "celladmix_core_counts")

# The external pointer of counts held in the core. When the pointer is
# empty because the object was saved and read back, the counts are read
# again from their source, which must still hold the same genes, cells and
# number of entries.
.celladmix_core_ptr <- function(counts) {
  env <- counts$env
  if (.Call("_cellAdmixCore_celladmix_cell_gene_counts_valid", env$ptr, PACKAGE = "cellAdmixCore")) {
    return(env$ptr)
  }
  if (isTRUE(env$released)) stop("these counts were released after their use")
  source <- counts$source
  if (is.null(source)) {
    stop("the counts held in the core do not outlast the session and these have no source to be read from again")
  }
  what <- if (identical(source$kind, "run")) "run" else "input store"
  if (!file.exists(source$path)) {
    stop(sprintf(paste0("the counts of an audit read back from a file are read again from the %s the audit ",
      "was made from, and there is none at %s any more"), what, source$path))
  }
  raw <- .celladmix_read_core_counts(source, counts$num_threads)
  if (!identical(raw$genes, counts$genes) || !identical(raw$cells, counts$cells) ||
      !identical(raw$n_entries, counts$n_entries)) {
    stop(sprintf("the %s at %s no longer holds the counts the audit was made from", what, source$path))
  }
  env$ptr <- raw$ptr
  env$ptr
}

# Positions of cells among the cells of counts held in the core, given from
# 1, as zero-based integers for the core. A logical mask is not taken: it
# would be read as the positions 0 and 1.
.celladmix_core_positions <- function(counts, cells) {
  if (is.logical(cells)) {
    stop("cells are given by id or by position; a logical mask is not taken (use which())")
  }
  if (!is.numeric(cells)) stop("cells are given by id or by position")
  if (anyNA(cells) || any(cells < 1) || any(cells > length(counts$cells)) || any(cells != floor(cells))) {
    stop("cell positions must be whole numbers from 1 to the number of cells of the counts")
  }
  as.integer(cells) - 1L
}

.celladmix_held_genes <- function(counts) {
  if (.celladmix_is_core_counts(counts)) counts$genes else rownames(counts)
}

.celladmix_held_cells <- function(counts) {
  if (.celladmix_is_core_counts(counts)) counts$cells else colnames(counts)
}

# The named cells that counts held in the core hold, with their zero-based
# positions among its cells. The answer for the cell names asked for last is
# kept: the audit asks for the cells of one pair several times in a row, and
# looking names up among all cells costs a pass over them each time.
.celladmix_core_cells <- function(counts, cells) {
  env <- counts$env
  if (!is.null(env$asked) && identical(env$asked, cells)) return(env$answer)
  held <- intersect(cells, counts$cells)
  answer <- list(cells = held, positions = match(held, counts$cells) - 1L,
    complete = length(held) == length(cells))
  env$asked <- cells
  env$answer <- answer
  answer
}

# The counts held in the core as a new sparse matrix (genes x cells), not
# kept; beyond 2^31 - 1 entries the core stops with an error that names the
# limit of R's sparse matrices.
.celladmix_build_held_matrix <- function(counts) {
  source <- counts$source
  if (isTRUE(source$accessor) && identical(source$kind, "run")) {
    # as fit$counts() gives it
    .celladmix_sparse_counts_from_raw(.celladmix_collect_run_counts_sparse(source$path))
  } else if (isTRUE(source$accessor) && identical(source$kind, "store")) {
    # as the count accessor of the dataset gives it
    .celladmix_sparse_counts_from_raw(.celladmix_collect_input_store_counts(source$path))
  } else {
    raw <- .Call("_cellAdmixCore_celladmix_cell_gene_counts_sparse", .celladmix_core_ptr(counts),
      PACKAGE = "cellAdmixCore")
    raw$cell_type <- rep(NA_character_, length(raw$cells))
    .celladmix_sparse_counts_from_raw(raw)
  }
}

# The counts held in the core as a new sparse matrix (genes x cells) made
# from the entries in the core themselves, cells and genes in the order of
# the counts, not kept. For the counts of a fit the matrix carries the
# stored cell types of the run as the attribute cell_type, as fit$counts()
# gives them.
.celladmix_core_matrix <- function(counts) {
  raw <- .Call("_cellAdmixCore_celladmix_cell_gene_counts_sparse", .celladmix_core_ptr(counts),
    PACKAGE = "cellAdmixCore")
  raw$cell_type <- rep(NA_character_, length(raw$cells))
  source <- counts$source
  if (isTRUE(source$accessor) && identical(source$kind, "run")) {
    table <- tryCatch(.celladmix_collect_run_cells(source$path), error = function(e) NULL)
    stored <- if (is.null(table) || is.null(table$cell_type)) NULL else
      as.character(table$cell_type)[match(raw$cells, as.character(table$cell_id))]
    raw$cell_type <- if (is.null(stored)) rep("", length(raw$cells)) else ifelse(is.na(stored), "", stored)
  }
  .celladmix_sparse_counts_from_raw(raw)
}

# The counts as a sparse matrix (genes x cells). For counts held in the
# core the matrix is built once, when a step first asks for it, and kept.
.celladmix_held_matrix <- function(counts) {
  if (!.celladmix_is_core_counts(counts)) return(counts)
  if (is.null(counts$env$matrix)) counts$env$matrix <- .celladmix_build_held_matrix(counts)
  counts$env$matrix
}

# Where the given genes lie among the entries of the given cells (both as
# positions from 1): a matrix, genes by cells, of the position of the cell's
# entry of that gene among the nonzero counts taken cell after cell (the
# position of its value in the x slot of the sparse matrix), 0 where the
# cell holds no molecule of the gene.
.celladmix_held_entry_positions <- function(counts, genes, cells, num_threads = 1L) {
  if (!.celladmix_is_core_counts(counts)) {
    position <- counts
    position@x <- as.numeric(seq_along(counts@x))
    return(matrix(as.numeric(as.matrix(position[genes, cells, drop = FALSE])), nrow = length(genes)))
  }
  .Call("_cellAdmixCore_celladmix_cell_gene_counts_entry_positions", .celladmix_core_ptr(counts),
    as.integer(genes) - 1L, .celladmix_core_positions(counts, cells), as.integer(num_threads),
    PACKAGE = "cellAdmixCore")
}

# The number of genes whose entry positions are taken at a time for
# `n_cells` cells, so that one table of positions holds at most about four
# million values (32 MB); the option cellAdmixCore.position_values sets
# another bound.
.celladmix_position_genes <- function(n_cells) {
  values <- as.numeric(getOption("cellAdmixCore.position_values", 2^22))
  as.integer(max(1, floor(values / max(n_cells, 1))))
}

# Molecules of each cell, named by cell.
.celladmix_held_totals <- function(counts) {
  if (!.celladmix_is_core_counts(counts)) return(Matrix::colSums(counts))
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_totals", .celladmix_core_ptr(counts),
    counts$num_threads, PACKAGE = "cellAdmixCore"), counts$cells)
}

# Cells are given to the sums below by name or by position: a character
# vector of cell ids, or an integer vector of positions among the cells of
# the counts (1 for the first). Positions cost no lookup; the audit keeps
# the positions of each type's cells and passes those.

# Molecules of each gene summed over the given cells (all of which the
# counts hold), named by gene.
.celladmix_held_gene_sums <- function(counts, cells) {
  if (!.celladmix_is_core_counts(counts)) return(Matrix::rowSums(counts[, cells, drop = FALSE]))
  positions <- if (is.character(cells)) {
    found <- .celladmix_core_cells(counts, cells)
    if (!found$complete) stop("cells asked for are not among the cells of the counts")
    found$positions
  } else .celladmix_core_positions(counts, cells)
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_gene_sums", .celladmix_core_ptr(counts),
    positions, counts$num_threads, PACKAGE = "cellAdmixCore"), counts$genes)
}

# The same sums for the named genes only, named by them.
.celladmix_held_gene_block_sums <- function(counts, genes, cells) {
  if (!.celladmix_is_core_counts(counts)) {
    return(Matrix::rowSums(counts[genes, cells, drop = FALSE]))
  }
  .celladmix_held_gene_sums(counts, cells)[genes]
}

# Molecules of the named genes in each of the given cells, named by cell;
# genes, and cells given by name, that the counts do not hold are left out.
.celladmix_held_set_sums <- function(counts, genes, cells) {
  if (!.celladmix_is_core_counts(counts)) {
    genes <- intersect(genes, rownames(counts))
    if (is.character(cells)) cells <- intersect(cells, colnames(counts))
    return(Matrix::colSums(counts[genes, cells, drop = FALSE]))
  }
  genes <- intersect(genes, counts$genes)
  if (is.character(cells)) {
    found <- .celladmix_core_cells(counts, cells)
  } else {
    positions <- .celladmix_core_positions(counts, cells)
    found <- list(cells = counts$cells[positions + 1L], positions = positions)
  }
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_set_sums", .celladmix_core_ptr(counts),
    match(genes, counts$genes) - 1L, found$positions, counts$num_threads,
    PACKAGE = "cellAdmixCore"), found$cells)
}

# Whether two sets of counts hold the same cells in the same order, so that
# positions among the cells of one are positions among the cells of the other.
.celladmix_same_cells <- function(a, b) {
  identical(.celladmix_held_cells(a), .celladmix_held_cells(b))
}

# The counts after a correction for the sums of an audit: held in the core
# when the audit's own counts are and the correction is stored as a run (or
# offers its counts in that form, as a function .cell_gene_counts of the
# thread count), its sparse matrix otherwise. The caller releases them when
# it is done (.celladmix_release_counts_after).
.celladmix_held_counts_after <- function(correction, own) {
  if (.celladmix_is_core_counts(own)) {
    collect <- tryCatch(correction$.cell_gene_counts, error = function(e) NULL)
    if (is.function(collect)) return(collect(own$num_threads))
    path <- tryCatch(correction$run$path, error = function(e) NULL)
    if (inherits(correction, "CellAdmixCorrection") &&
        is.character(path) && length(path) == 1L && nzchar(path)) {
      return(.celladmix_run_core_counts(path, own$num_threads))
    }
  }
  correction$counts()
}

# Free counts held in the core at once (a sparse matrix is left to R). The
# memory behind an external pointer is otherwise freed only when R's
# collector runs, and R does not see its size.
.celladmix_release_counts_after <- function(counts) {
  if (.celladmix_is_core_counts(counts)) {
    .Call("_cellAdmixCore_celladmix_cell_gene_counts_release", counts$env$ptr, PACKAGE = "cellAdmixCore")
    counts$env$released <- TRUE
  }
  invisible(NULL)
}

# --- The removal of a generative model held in the core ---
#
# The fit leaves its two removals (with the induced share retained, and
# with it removed too), 8 bytes per nonzero count each, in the core, aligned
# with the entries of the counts taken cell after cell. R holds a handle: a
# list with an environment that carries the external pointer and, when the
# model was prepared for saving, a copy of the vectors in R. The removal
# belongs to the session: in a model read back from a file the pointer is
# empty, and the removal is restored from that copy at its first use.
.celladmix_removal <- function(ptr) {
  env <- new.env(parent = emptyenv())
  env$ptr <- ptr
  structure(list(env = env), class = "celladmix_removal")
}

.celladmix_removal_ptr <- function(removal) {
  env <- removal$env
  if (.Call("_cellAdmixCore_celladmix_removal_valid", env$ptr, PACKAGE = "cellAdmixCore")) return(env$ptr)
  if (isTRUE(env$released)) stop("the removal of this generative model was released (model$release())")
  if (is.null(env$kept)) {
    stop(paste0("the removal of this generative model was held in the core of the session that fitted it and ",
      "was not stored with the model; call model$for_saving() (for the model of a collection, its for_saving()) ",
      "before saveRDS(), or fit the model again"))
  }
  env$ptr <- .Call("_cellAdmixCore_celladmix_removal_from_values", env$kept$row_pointer, env$kept$removed,
    env$kept$removed_without_retention, NULL, PACKAGE = "cellAdmixCore")
  env$ptr
}

# Whether the removal can be used: it is held in the core of this session,
# or a copy of it was stored with the model (.celladmix_removal_keep()).
.celladmix_removal_available <- function(removal) {
  env <- removal$env
  .Call("_cellAdmixCore_celladmix_removal_valid", env$ptr, PACKAGE = "cellAdmixCore") ||
    (!isTRUE(env$released) && !is.null(env$kept))
}

# One of the two removals as a numeric vector (a copy of the core's).
.celladmix_removal_values <- function(removal, retain_induced = TRUE) {
  .Call("_cellAdmixCore_celladmix_removal_values", .celladmix_removal_ptr(removal), isTRUE(retain_induced),
    PACKAGE = "cellAdmixCore")
}

# Per cell the removal summed over the cell's entries in their order.
.celladmix_removal_cell_sums <- function(removal, retain_induced = TRUE, num_threads = 1L) {
  .Call("_cellAdmixCore_celladmix_removal_cell_sums", .celladmix_removal_ptr(removal), isTRUE(retain_induced),
    as.integer(num_threads %||% 1L), PACKAGE = "cellAdmixCore")
}

# The sum of one of the two removals over all entries, in their order.
.celladmix_removal_total <- function(removal, retain_induced = TRUE) {
  .Call("_cellAdmixCore_celladmix_removal_total", .celladmix_removal_ptr(removal), isTRUE(retain_induced),
    PACKAGE = "cellAdmixCore")
}

# A removal with another vector for the retained side (the responses kept
# by retain_responses()); the removal without retention is shared.
.celladmix_removal_with <- function(removal, removed) {
  .celladmix_removal(.Call("_cellAdmixCore_celladmix_removal_from_values", NULL, as.numeric(removed), NULL,
    .celladmix_removal_ptr(removal), PACKAGE = "cellAdmixCore"))
}

# Free the removal in the core at once (a model that will not be used
# again); a copy kept in R by .celladmix_removal_keep() is dropped too.
.celladmix_removal_release <- function(removal) {
  .Call("_cellAdmixCore_celladmix_removal_release", removal$env$ptr, PACKAGE = "cellAdmixCore")
  removal$env$kept <- NULL
  removal$env$released <- TRUE
  invisible(NULL)
}

# Copy the removal into R, so that saveRDS() stores it with the model.
.celladmix_removal_keep <- function(removal) {
  ptr <- .celladmix_removal_ptr(removal)
  removal$env$kept <- list(
    row_pointer = .Call("_cellAdmixCore_celladmix_removal_row_pointer", ptr, PACKAGE = "cellAdmixCore"),
    removed = .celladmix_removal_values(removal, TRUE),
    removed_without_retention = .celladmix_removal_values(removal, FALSE))
  invisible(removal)
}

#' Read a File of Corrected Counts
#'
#' Read the Parquet file that a generative correction writes with
#' `correction$write_counts(path)`: the fractional corrected counts of every
#' nonzero cell-gene entry, written by row groups without a sparse matrix.
#'
#' @param path The file.
#' @param original Also return the counts before the correction.
#' @return The corrected counts as a sparse matrix (genes x cells), as
#'   `correction$counts()` gives it; with `original = TRUE` a list with
#'   `corrected` and `counts`, two matrices of one pattern.
#' @export
celladmix_read_corrected_counts <- function(path, original = FALSE) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The Matrix package is required to read corrected counts as a sparse matrix")
  }
  raw <- .Call("_cellAdmixCore_celladmix_read_corrected_counts", path.expand(as.character(path)[[1]]),
    PACKAGE = "cellAdmixCore")
  build <- function(x) methods::new("dgCMatrix", p = raw$p, i = raw$i, x = x,
    Dim = c(length(raw$genes), length(raw$cells)), Dimnames = list(raw$genes, raw$cells))
  corrected <- build(raw$x)
  if (!isTRUE(original)) return(corrected)
  list(corrected = corrected, counts = build(raw$counts))
}
