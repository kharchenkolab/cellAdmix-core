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

# The counts as a sparse matrix (genes x cells). For counts held in the
# core the matrix is built once and kept; beyond 2^31 - 1 entries the core
# stops with an error that names the limit of R's sparse matrices.
.celladmix_held_matrix <- function(counts) {
  if (!.celladmix_is_core_counts(counts)) return(counts)
  if (is.null(counts$env$matrix)) {
    source <- counts$source
    counts$env$matrix <- if (isTRUE(source$accessor) && identical(source$kind, "run")) {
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
  counts$env$matrix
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
