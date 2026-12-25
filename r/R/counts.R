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

# A handle to counts held in the core: the external pointer with the gene
# and cell names, the thread count for its sums, and an environment for the
# sparse matrix built on demand and the cell positions looked up last.
# matrix_source, when given, is a function that returns the sparse matrix
# as the count accessor of the fit or dataset does (with the attributes
# that accessor sets); without it the matrix is made from the counts held.
.celladmix_core_counts <- function(raw, num_threads = 1L, matrix_source = NULL) {
  structure(list(ptr = raw$ptr, genes = raw$genes, cells = raw$cells,
    cell_x = raw$cell_x, cell_y = raw$cell_y, n_entries = raw$n_entries,
    num_threads = max(1L, as.integer(num_threads)), matrix_source = matrix_source,
    env = new.env(parent = emptyenv())),
    class = "celladmix_core_counts")
}

.celladmix_run_core_counts <- function(run_path, num_threads = 1L, matrix_source = NULL) {
  .celladmix_core_counts(.Call("_cellAdmixCore_celladmix_run_cell_gene_counts",
    as.character(run_path[[1]]), as.integer(num_threads), PACKAGE = "cellAdmixCore"),
    num_threads, matrix_source)
}

.celladmix_store_core_counts <- function(store_dir, num_threads = 1L, matrix_source = NULL) {
  .celladmix_core_counts(.Call("_cellAdmixCore_celladmix_store_cell_gene_counts",
    as.character(store_dir[[1]]), PACKAGE = "cellAdmixCore"), num_threads, matrix_source)
}

.celladmix_is_core_counts <- function(counts) inherits(counts, "celladmix_core_counts")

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
    counts$env$matrix <- if (is.function(counts$matrix_source)) counts$matrix_source() else {
      raw <- .Call("_cellAdmixCore_celladmix_cell_gene_counts_sparse", counts$ptr, PACKAGE = "cellAdmixCore")
      raw$cell_type <- rep(NA_character_, length(raw$cells))
      .celladmix_sparse_counts_from_raw(raw)
    }
  }
  counts$env$matrix
}

# Molecules of each cell, named by cell.
.celladmix_held_totals <- function(counts) {
  if (!.celladmix_is_core_counts(counts)) return(Matrix::colSums(counts))
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_totals", counts$ptr,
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
  } else as.integer(cells) - 1L
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_gene_sums", counts$ptr,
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
    found <- list(cells = counts$cells[cells], positions = as.integer(cells) - 1L)
  }
  stats::setNames(.Call("_cellAdmixCore_celladmix_cell_gene_counts_set_sums", counts$ptr,
    match(genes, counts$genes) - 1L, found$positions, counts$num_threads,
    PACKAGE = "cellAdmixCore"), found$cells)
}

# Whether two sets of counts hold the same cells in the same order, so that
# positions among the cells of one are positions among the cells of the other.
.celladmix_same_cells <- function(a, b) {
  identical(.celladmix_held_cells(a), .celladmix_held_cells(b))
}

# The counts after a correction for the sums of an audit: held in the core
# when the audit's own counts are and the correction is stored as a run,
# its sparse matrix otherwise. The caller releases them when it is done
# (.celladmix_release_counts_after).
.celladmix_held_counts_after <- function(correction, own) {
  path <- tryCatch(correction$run$path, error = function(e) NULL)
  if (.celladmix_is_core_counts(own) && inherits(correction, "CellAdmixCorrection") &&
      is.character(path) && length(path) == 1L && nzchar(path)) {
    return(.celladmix_run_core_counts(path, own$num_threads))
  }
  correction$counts()
}

# Free counts held in the core at once (a sparse matrix is left to R). The
# memory behind an external pointer is otherwise freed only when R's
# collector runs, and R does not see its size.
.celladmix_release_counts_after <- function(counts) {
  if (.celladmix_is_core_counts(counts)) {
    .Call("_cellAdmixCore_celladmix_cell_gene_counts_release", counts$ptr, PACKAGE = "cellAdmixCore")
  }
  invisible(NULL)
}
