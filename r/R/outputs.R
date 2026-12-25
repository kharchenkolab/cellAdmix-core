# Corrections as SingleCellExperiment objects, and added to Seurat objects.
#
# Every correction (single sample or collection, factor-based or generative)
# is written to one layout, described in docs/outputs.md and shared with the
# Python package's AnnData output: the corrected counts (assay "corrected",
# X in AnnData) and the original counts (assay "counts"); per cell the type,
# the molecules before and after the correction, the molecules removed and
# their fraction (and the sample for a collection), with the generative
# model's main contaminating source, summed contamination fraction and
# ambient fraction; the coordinates and the model's per-cell matrices
# (contamination fraction by source, neighbors of each type; the
# factor-based correction's factor composition); per gene the removed share
# and the owning type; and the tables (pairs, induced genes, rules, the
# association test) in metadata(sce)$celladmix.

.celladmix_align_counts <- function(m, genes, cells) {
  # m reindexed to the given genes and cells; absent entries are zero
  m <- methods::as(m, "CsparseMatrix")
  gi <- match(genes, rownames(m))
  ci <- match(cells, colnames(m))
  if (!anyNA(gi) && !anyNA(ci)) return(m[gi, ci, drop = FALSE])
  t <- methods::as(m, "TsparseMatrix")
  r <- match(rownames(m), genes)[t@i + 1L]
  c <- match(colnames(m), cells)[t@j + 1L]
  ok <- !is.na(r) & !is.na(c)
  Matrix::sparseMatrix(i = r[ok], j = c[ok], x = t@x[ok], dims = c(length(genes), length(cells)),
    dimnames = list(genes, cells))
}

.celladmix_removal_columns <- function(counts, corrected) {
  before <- as.numeric(Matrix::colSums(counts))
  after <- as.numeric(Matrix::colSums(corrected))
  removed <- pmax(before - after, 0)
  g_before <- as.numeric(Matrix::rowSums(counts))
  g_after <- as.numeric(Matrix::rowSums(corrected))
  list(obs = data.frame(n_molecules = before, n_molecules_corrected = after, n_removed = removed,
      removed_fraction = ifelse(before > 0, removed / pmax(before, 1e-300), 0)),
    var = data.frame(removed_fraction = ifelse(g_before > 0, pmax(g_before - g_after, 0) / pmax(g_before, 1e-300), 0)))
}

.celladmix_generative_output_parts <- function(correction) {
  model <- correction$model
  if (is.null(model)) stop("this correction carries no model; derive it with model$correct()")
  corrected <- methods::as(correction$counts(), "CsparseMatrix")
  genes <- rownames(corrected)
  cells <- colnames(corrected)
  counts <- .celladmix_align_counts(model$counts(keep = FALSE), genes, cells)
  rem <- .celladmix_removal_columns(counts, corrected)
  summ <- correction$cell_summary()
  summ <- summ[match(cells, as.character(summ$cell_id)), , drop = FALSE]
  obs <- data.frame(cell_type = summ$cell_type, row.names = cells, stringsAsFactors = FALSE)
  if (any(summ$label != summ$cell_type, na.rm = TRUE)) obs$label <- summ$label
  obs <- cbind(obs, rem$obs)
  comp <- model$composition()
  sources <- if (nrow(comp)) sort(unique(as.character(comp$source))) else character()
  contamination <- matrix(0, nrow = length(cells), ncol = length(sources), dimnames = list(cells, sources))
  if (nrow(comp)) {
    i <- match(as.character(comp$cell_id), cells)
    j <- match(as.character(comp$source), sources)
    ok <- !is.na(i)
    agg <- stats::aggregate(list(v = comp$contamination[ok]), list(i = i[ok], j = j[ok]), sum)
    contamination[cbind(agg$i, agg$j)] <- agg$v
  }
  obs$main_source <- summ$main_source
  obs$main_source_fraction <- ifelse(is.na(summ$main_source_fraction), 0, summ$main_source_fraction)
  obs$contamination_fraction <- rowSums(contamination)
  amb <- model$ambient_fraction()
  obs$ambient_fraction <- ifelse(is.na(amb[cells]), 0, as.numeric(amb[cells]))
  coords <- model$coordinates()[cells, , drop = FALSE]
  neighbors <- model$neighbor_counts()
  neighbors <- neighbors[match(cells, rownames(neighbors)), , drop = FALSE]
  neighbors[is.na(neighbors)] <- 0
  rownames(neighbors) <- cells
  storage.mode(neighbors) <- "double"
  var <- rem$var
  rownames(var) <- genes
  owners <- if (!is.null(model$decisions)) model$decisions$owners else NULL
  var$owner <- if (length(owners)) as.character(owners[genes]) else NA_character_
  uns <- list(method = "generative", name = correction$name, retained_induced = isTRUE(correction$retained_induced),
    pairs = model$pairs, induced = model$induced)
  list(corrected = corrected, counts = counts, genes = genes, cells = cells, obs = obs, var = var,
    obsm = list(spatial = coords, celladmix_contamination = contamination, celladmix_neighbors = neighbors),
    uns = uns)
}

.celladmix_factor_output_parts <- function(correction) {
  corrected <- methods::as(correction$counts(), "CsparseMatrix")
  genes <- rownames(corrected)
  cells <- colnames(corrected)
  counts <- .celladmix_align_counts(correction$fit$counts(), genes, cells)
  rem <- .celladmix_removal_columns(counts, corrected)
  tab <- correction$cells()
  tab <- tab[match(cells, as.character(tab$cell_id)), , drop = FALSE]
  obs <- data.frame(row.names = cells)
  if ("cell_type" %in% names(tab)) obs$cell_type <- as.character(tab$cell_type)
  obs <- cbind(obs, rem$obs)
  if ("dominant_factor" %in% names(tab)) obs$dominant_factor <- tab$dominant_factor
  coords <- cbind(x = as.numeric(tab$x), y = as.numeric(tab$y))
  rownames(coords) <- cells
  obsm <- list(spatial = coords)
  fcols <- grep("^factor_[0-9]+_fraction$", names(tab), value = TRUE)
  if (length(fcols)) {
    f <- as.matrix(tab[, fcols, drop = FALSE])
    f[is.na(f)] <- 0
    dimnames(f) <- list(cells, sub("_fraction$", "", fcols))
    obsm$celladmix_factors <- f
  }
  var <- rem$var
  rownames(var) <- genes
  ens <- correction$ensemble()
  list(corrected = corrected, counts = counts, genes = genes, cells = cells, obs = obs, var = var, obsm = obsm,
    uns = list(method = "factor", name = correction$name, rules = correction$rules,
      ensemble = ens[!vapply(ens, is.null, logical(1))]))
}

.celladmix_add_responses <- function(uns, responses) {
  if (is.null(responses)) return(uns)
  uns$responses <- responses
  uns$influence_summary <- celladmix_influence_summary(responses)
  uns
}

.celladmix_single_output_parts <- function(correction) {
  if (inherits(correction, "CellAdmixGenerativeCorrection")) return(.celladmix_generative_output_parts(correction))
  if (inherits(correction, "CellAdmixCorrection")) return(.celladmix_factor_output_parts(correction))
  stop("no output layout for ", class(correction)[1])
}

.celladmix_collection_output_parts <- function(correction) {
  per <- lapply(correction$corrections, .celladmix_single_output_parts)
  genes <- per[[1]]$genes
  for (s in names(per)) {
    if (identical(per[[s]]$genes, genes)) next
    if (!setequal(per[[s]]$genes, genes)) stop("sample ", s, " has a different gene panel")
    o <- match(genes, per[[s]]$genes)
    per[[s]]$corrected <- per[[s]]$corrected[o, , drop = FALSE]
    per[[s]]$counts <- per[[s]]$counts[o, , drop = FALSE]
    per[[s]]$var <- per[[s]]$var[o, , drop = FALSE]
    per[[s]]$genes <- genes
  }
  cells <- unlist(lapply(names(per), function(s) paste0(s, "_", per[[s]]$cells)), use.names = FALSE)
  obs_cols <- unique(unlist(lapply(per, function(p) names(p$obs))))
  obs <- do.call(rbind, lapply(names(per), function(s) {
    o <- per[[s]]$obs
    for (c in setdiff(obs_cols, names(o))) o[[c]] <- NA
    cbind(data.frame(sample = s, stringsAsFactors = FALSE), o[, obs_cols, drop = FALSE])
  }))
  rownames(obs) <- cells
  obsm <- list()
  for (key in unique(unlist(lapply(per, function(p) names(p$obsm))))) {
    blocks <- lapply(per, function(p) p$obsm[[key]])
    cols <- unique(unlist(lapply(blocks, colnames)))
    obsm[[key]] <- do.call(rbind, lapply(seq_along(per), function(k) {
      b <- blocks[[k]]
      out <- matrix(if (key == "spatial") NA_real_ else 0, nrow = length(per[[k]]$cells), ncol = length(cols),
        dimnames = list(NULL, cols))
      if (!is.null(b)) out[, colnames(b)] <- b
      out
    }))
    rownames(obsm[[key]]) <- cells
  }
  totals <- sapply(per, function(p) as.numeric(Matrix::rowSums(p$counts)))
  removed <- sapply(per, function(p) p$var$removed_fraction * as.numeric(Matrix::rowSums(p$counts)))
  total <- rowSums(matrix(totals, nrow = length(genes)))
  var <- data.frame(removed_fraction = ifelse(total > 0, rowSums(matrix(removed, nrow = length(genes))) / pmax(total, 1e-300), 0),
    row.names = genes)
  for (c in setdiff(names(per[[1]]$var), "removed_fraction")) var[[c]] <- per[[1]]$var[[c]]
  first <- per[[1]]$uns
  uns <- list(method = first$method, name = first$name, samples = names(per))
  for (key in unique(unlist(lapply(per, function(p) names(p$uns))))) {
    if (key %in% names(uns)) next
    vals <- lapply(per, function(p) p$uns[[key]])
    if (any(vapply(vals, is.data.frame, logical(1)))) {
      frames <- lapply(names(vals), function(s) if (is.data.frame(vals[[s]]) && nrow(vals[[s]])) cbind(vals[[s]], sample = s) else NULL)
      frames <- Filter(Negate(is.null), frames)
      uns[[key]] <- if (length(frames)) do.call(rbind, frames) else vals[[1]]
    } else {
      uns[[key]] <- if (length(unique(lapply(vals, deparse))) > 1) vals else vals[[1]]
    }
  }
  if (is.data.frame(correction$rules)) uns$rules <- correction$rules
  list(corrected = do.call(cbind, lapply(per, `[[`, "corrected")), counts = do.call(cbind, lapply(per, `[[`, "counts")),
    genes = genes, cells = cells, obs = obs, var = var, obsm = obsm, uns = uns)
}

.celladmix_output_parts <- function(correction, responses = NULL) {
  parts <- if (!is.null(correction$corrections) && is.list(correction$corrections)) {
    .celladmix_collection_output_parts(correction)
  } else {
    .celladmix_single_output_parts(correction)
  }
  colnames(parts$corrected) <- colnames(parts$counts) <- parts$cells
  rownames(parts$corrected) <- rownames(parts$counts) <- parts$genes
  parts$uns <- .celladmix_add_responses(parts$uns, responses)
  parts
}

.celladmix_require_sce <- function() {
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("The SingleCellExperiment package is required; install it with BiocManager::install(\"SingleCellExperiment\")")
  }
}

#' A Correction as a SingleCellExperiment
#'
#' Builds a `SingleCellExperiment` in the package's output layout (see
#' `docs/outputs.md`, shared with the Python package's AnnData output): the
#' corrected counts as the assay `corrected` (the first assay) and the
#' original counts as the assay `counts`; per cell in `colData` the type, the
#' molecules before and after the correction, the molecules removed and
#' their fraction (and `sample` for a collection), with the generative
#' model's main contaminating source, summed contamination fraction and
#' ambient fraction; in `reducedDims` the coordinates (`spatial`) and the
#' model's per-cell matrices (`celladmix_contamination`, the contamination
#' fraction from each source type; `celladmix_neighbors`, each type's cells
#' among the cell's nearest neighbors; for a factor-based correction
#' `celladmix_factors`, each factor's share of the cell's molecules); per
#' gene in `rowData` the removed share and, for the generative model, the
#' type that owns the gene; and the tables in `metadata(sce)$celladmix`.
#' The same object is returned by the corrections' `$to_sce()` method.
#'
#' @param correction A correction: from a generative model's `$correct()`, a
#'   score's or fit's `$correct()`, or a collection's.
#' @param responses Optional table from `$detect_responses()` or a
#'   collection's `$responses()`, stored with its summary.
#' @param by_sample For a collection, `TRUE` returns one object per sample in
#'   a named list instead of one object with the samples bound (cells
#'   `<sample>_<cell_id>`, the sample in `colData`).
#' @return A `SingleCellExperiment`, or a named list of them.
#' @export
celladmix_as_sce <- function(correction, responses = NULL, by_sample = FALSE) {
  .celladmix_require_sce()
  if (isTRUE(by_sample)) {
    if (is.null(correction$corrections)) stop("by_sample needs a collection's correction")
    return(stats::setNames(lapply(names(correction$corrections), function(s) {
      r <- if (is.null(responses) || !("sample" %in% names(responses))) NULL else
        responses[responses$sample == s, setdiff(names(responses), "sample"), drop = FALSE]
      sce <- celladmix_as_sce(correction$corrections[[s]], r)
      SummarizedExperiment::colData(sce) <- cbind(S4Vectors::DataFrame(sample = rep(s, ncol(sce))),
        SummarizedExperiment::colData(sce))
      sce
    }), names(correction$corrections)))
  }
  p <- .celladmix_output_parts(correction, responses)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(corrected = p$corrected, counts = p$counts),
    colData = S4Vectors::DataFrame(p$obs, check.names = FALSE),
    rowData = S4Vectors::DataFrame(p$var, check.names = FALSE),
    metadata = list(celladmix = p$uns))
  SingleCellExperiment::reducedDims(sce) <- p$obsm
  sce
}

#' Add a Correction to an Existing SingleCellExperiment
#'
#' Matches cells by column name (or the `colData` column `cell_ids`) and
#' genes by row name, and adds the corrected counts as the assay `assay`, the
#' per-cell columns of the output layout to `colData` and the per-gene columns
#' to `rowData` with `prefix`, the per-cell matrices to `reducedDims` (except
#' `spatial`, which the object keeps) and the tables to
#' `metadata(sce)$celladmix`. Cells and genes the correction does not cover
#' get zeros and missing values.
#'
#' @param sce A `SingleCellExperiment`.
#' @inheritParams celladmix_as_sce
#' @param assay Name of the corrected-counts assay.
#' @param prefix Prefix of the added `colData` and `rowData` columns.
#' @param cell_ids Optional `colData` column holding the cell ids.
#' @return The updated object.
#' @export
celladmix_add_to_sce <- function(sce, correction, responses = NULL, assay = "celladmix_corrected",
                                 prefix = "celladmix_", cell_ids = NULL) {
  .celladmix_require_sce()
  p <- .celladmix_output_parts(correction, responses)
  ids <- as.character(if (is.null(cell_ids)) colnames(sce) else SummarizedExperiment::colData(sce)[[cell_ids]])
  if (!any(ids %in% p$cells)) stop("no cell of the object is in the correction; pass cell_ids = to name the column of the ids")
  genes <- rownames(sce)
  m <- .celladmix_align_counts(p$corrected, genes, ids)
  dimnames(m) <- dimnames(sce)
  SummarizedExperiment::assay(sce, assay, withDimnames = FALSE) <- m
  cd <- SummarizedExperiment::colData(sce)
  obs <- p$obs[match(ids, p$cells), , drop = FALSE]
  for (c in names(obs)) cd[[paste0(prefix, c)]] <- obs[[c]]
  SummarizedExperiment::colData(sce) <- cd
  rd <- SummarizedExperiment::rowData(sce)
  var <- p$var[match(genes, p$genes), , drop = FALSE]
  for (c in names(var)) rd[[paste0(prefix, c)]] <- var[[c]]
  SummarizedExperiment::rowData(sce) <- rd
  for (key in setdiff(names(p$obsm), "spatial")) {
    x <- p$obsm[[key]][match(ids, p$cells), , drop = FALSE]
    x[is.na(x)] <- 0
    rownames(x) <- colnames(sce)
    SingleCellExperiment::reducedDim(sce, key) <- x
  }
  S4Vectors::metadata(sce)$celladmix <- p$uns
  sce
}
