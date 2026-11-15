# The standard overview of the influences the association test detected:
# one row per neighboring type and target (and sample), and the figure
# drawn from it.

#' Condense the association test's table to one row per neighboring type
#' and target
#'
#' @param responses The table of `detect_responses()` or of a collection
#'   model's `responses()`.
#' @param z_min The z a gene's rate per neighbor must reach to count among
#'   the genes rising with the neighbor (3 by default, looser than the
#'   test's own call threshold).
#' @param gene_set The genes summed into the two amounts: `"own"`, the
#'   genes at `z_min` in that row's own test; `"union"`, the genes at
#'   `z_min` for the pair in any sample, so that every sample sums the
#'   same genes; `"auto"` (the default), `"union"` when the table has
#'   samples and `"own"` otherwise; or a character vector of genes.
#' @param min_neighbors Fewer neighbors of the type per target cell than
#'   this marks the row as `low_dose`.
#' @return A data frame with, per (sample,) target and source: `n_cells`,
#'   `exposed_fraction` and `mean_neighbors` (the dose as the test reports
#'   it); `n_genes` (genes at `z_min`), `n_called` (genes the test
#'   called), `n_set` (genes of the set in the row); `molecule_fraction`,
#'   the share of the target's molecules the test attributes to the
#'   response to the type (the response molecules over all the target's
#'   molecules; it grows with the contact frequency); `effect`, the
#'   response to one neighbor as a fraction of a target cell's molecules
#'   (the rates per neighbor summed over the set, over the mean molecules
#'   per target cell; detection depth cancels) with `effect_se` from the
#'   genes' errors added in quadrature; `testable`, `low_dose` and the
#'   `reason` a pair could not be tested.
#' @export
celladmix_influence_summary <- function(responses, z_min = 3, gene_set = "auto", min_neighbors = 0.05) {
  df <- as.data.frame(responses, stringsAsFactors = FALSE)
  has_sample <- "sample" %in% names(df)
  keys <- c(if (has_sample) "sample", "target", "source")
  untestable <- if ("reason" %in% names(df)) df[!is.na(df$reason), , drop = FALSE] else df[0, , drop = FALSE]
  if ("reason" %in% names(df)) df <- df[is.na(df$reason), , drop = FALSE]
  values <- c("n_cells", "exposed_fraction", "mean_neighbors", "n_genes", "n_called", "n_set",
    "molecule_fraction", "effect", "effect_se")
  needed <- c("gene", "observed", "contact_rate", "contact_se", "z", "response_molecules", "called",
    "n_cells", "exposed_fraction", "mean_neighbors")
  missing <- setdiff(needed, names(df))
  if (length(missing) && nrow(df)) stop("the responses table lacks the columns ", paste(missing, collapse = ", "))
  if (!nrow(df)) {
    # every pair untestable: the reasons alone
    u <- untestable[!duplicated(do.call(paste, c(untestable[keys], sep = "\r"))), c(keys, "reason"), drop = FALSE]
    for (col in values) u[[col]] <- NA_real_
    u$testable <- FALSE
    u$low_dose <- FALSE
    u <- u[c(keys, values, "testable", "low_dose", "reason")]
    u <- u[do.call(order, u[keys]), , drop = FALSE]
    rownames(u) <- NULL
    return(u)
  }
  df$gene <- as.character(df$gene)
  strong <- !is.na(df$z) & df$z >= z_min
  if (is.character(gene_set) && length(gene_set) == 1 && gene_set %in% c("auto", "own", "union")) {
    mode <- if (gene_set == "auto") (if (has_sample) "union" else "own") else gene_set
    if (mode == "union") {
      pair_gene <- paste(df$target, df$source, df$gene, sep = "\r")
      in_set <- pair_gene %in% pair_gene[strong]
    } else {
      in_set <- strong
    }
  } else if (is.character(gene_set) || is.null(gene_set)) {
    in_set <- df$gene %in% as.character(gene_set)
  } else {
    stop("gene_set must be \"auto\", \"own\", \"union\" or a character vector of genes")
  }
  se <- as.numeric(df$contact_se); se[!is.finite(se)] <- 0
  key <- do.call(paste, c(df[keys], sep = "\r"))
  first <- !duplicated(key)
  out <- df[first, keys, drop = FALSE]
  out$n_cells <- as.integer(df$n_cells[first])
  out$exposed_fraction <- as.numeric(df$exposed_fraction[first])
  out$mean_neighbors <- as.numeric(df$mean_neighbors[first])
  agg <- function(v) as.numeric(tapply(as.numeric(v), key, sum)[key[first]])
  out$n_genes <- as.integer(agg(strong))
  out$n_called <- as.integer(agg(as.logical(df$called)))
  out$n_set <- as.integer(agg(in_set))
  resp <- agg(ifelse(in_set, df$response_molecules, 0))
  rate <- agg(ifelse(in_set, df$contact_rate, 0))
  var <- agg(ifelse(in_set, se^2, 0))
  tkey <- do.call(paste, c(df[keys[-length(keys)]], sep = "\r"))
  keep <- !duplicated(paste(tkey, df$gene, sep = "\r"))
  total <- as.numeric(tapply(df$observed[keep], tkey[keep], sum)[tkey[first]])
  per_cell <- total / pmax(out$n_cells, 1)
  out$molecule_fraction <- resp / pmax(total, 1e-12)
  out$effect <- rate / pmax(per_cell, 1e-12)
  out$effect_se <- sqrt(var) / pmax(per_cell, 1e-12)
  out$testable <- TRUE
  out$low_dose <- out$mean_neighbors < min_neighbors
  out$reason <- NA_character_
  if (nrow(untestable)) {
    u <- untestable[!duplicated(do.call(paste, c(untestable[keys], sep = "\r"))), c(keys, "reason"), drop = FALSE]
    for (col in values) u[[col]] <- NA_real_
    u$testable <- FALSE
    u$low_dose <- FALSE
    out <- rbind(out, u[names(out)])
  }
  out <- out[do.call(order, out[keys]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Draw the standard overview of the detected influences
#'
#' Two panels on one grid of neighboring type (rows) by target type
#' (columns): **a**, what passed, a dot per pair sized by the number of
#' genes rising with the neighbor at `z_min` (a ring sized by the genes
#' the test called) and colored by the share of the target's molecules
#' the response accounts for; **b**, the effect size, a dot sized and
#' colored by the response to one neighbor as a percentage of a target
#' cell's molecules over the summary's gene set, filled when the estimate
#' exceeds twice its standard error and open otherwise. Hatched cells have
#' fewer than `min_neighbors` neighbors of the type per target cell, where
#' a rate rests on few contacts; their dots are open and they do not set
#' the color scale. Grey cells could not be tested, and the diagonal is
#' blank.
#'
#' @param responses The test's table or a `celladmix_influence_summary()`
#'   of it (`z_min`, `gene_set` and `min_neighbors` go to the summary when
#'   a table is given).
#' @param columns `"target"` (one pair of panels per sample, on common
#'   color scales) or `"sample"` (with a `target`, the samples form the
#'   columns, which lays the same pairs side by side).
#' @param target The target type to show; required with `columns =
#'   "sample"`, optional otherwise.
#' @param samples The samples to show, in this order (columns or panels);
#'   without it they follow the table.
#' @param z_min,gene_set,min_neighbors Passed to
#'   `celladmix_influence_summary()`.
#' @param max_fraction,max_effect The upper ends of the two color scales,
#'   in percent.
#' @return The figure as a ggplot object (the two panels side by side via
#'   cowplot), with the panels in its `panels` attribute.
#' @export
celladmix_plot_influence_overview <- function(responses, columns = c("target", "sample"), target = NULL,
                                              samples = NULL, z_min = 3, gene_set = "auto", min_neighbors = 0.05,
                                              max_fraction = NULL, max_effect = NULL) {
  .celladmix_require_ggplot2()
  if (!requireNamespace("cowplot", quietly = TRUE)) stop("The cowplot package is required for this plot")
  columns <- match.arg(columns)
  df <- as.data.frame(responses, stringsAsFactors = FALSE)
  if (!all(c("effect", "n_genes", "molecule_fraction") %in% names(df))) {
    df <- celladmix_influence_summary(df, z_min = z_min, gene_set = gene_set, min_neighbors = min_neighbors)
  }
  has_sample <- "sample" %in% names(df)
  if (!is.null(samples)) {
    if (!has_sample) stop("samples needs a table with a sample column")
    df <- df[as.character(df$sample) %in% samples, , drop = FALSE]
    df <- df[order(match(as.character(df$sample), samples)), , drop = FALSE]
  }
  if (columns == "sample") {
    if (!has_sample || is.null(target)) stop("columns = \"sample\" needs a table with samples and a target")
    df <- df[df$target == target, , drop = FALSE]
    df$col <- as.character(df$sample)
    df$panel <- ""
  } else {
    if (!is.null(target)) df <- df[df$target == target, , drop = FALSE]
    df$col <- as.character(df$target)
    df$panel <- if (has_sample) as.character(df$sample) else ""
  }
  cols <- if (columns == "sample") unique(df$col) else sort(unique(df$col))
  rows <- sort(unique(as.character(df$source)))
  panels <- unique(df$panel)
  df$x <- match(df$col, cols)
  df$y <- match(as.character(df$source), rev(rows))
  grid_df <- expand.grid(x = seq_along(cols), y = seq_along(rows), panel = panels, stringsAsFactors = FALSE)
  key <- paste(grid_df$panel, grid_df$x, grid_df$y)
  dkey <- paste(df$panel, df$x, df$y)
  grid_df$tested <- key %in% dkey[df$testable]
  grid_df$diagonal <- columns == "target" & cols[grid_df$x] == rev(rows)[grid_df$y]
  grid_df$low_dose <- key %in% dkey[df$testable & df$low_dose]
  grid_df$fill <- ifelse(grid_df$diagonal, "#e4e4e4", ifelse(grid_df$tested, "white", "#f2f2f2"))
  hatch <- grid_df[grid_df$low_dose, , drop = FALSE]
  hatch <- do.call(rbind, lapply(c(-0.5, -0.25, 0, 0.25, 0.5), function(o) {
    h <- hatch
    h$x0 <- pmax(h$x - 0.5, h$x + o - 0.5); h$y0 <- pmax(h$y - 0.5, h$y - o - 0.5)
    h$x1 <- pmin(h$x + 0.5, h$x + o + 0.5); h$y1 <- pmin(h$y + 0.5, h$y - o + 0.5)
    h
  }))
  ok <- df[df$testable, , drop = FALSE]
  dosed <- ok[!ok$low_dose, , drop = FALSE]
  v_frac <- if (is.null(max_fraction)) max(c(100 * ok$molecule_fraction, 1e-9), na.rm = TRUE) else max_fraction
  v_eff <- if (is.null(max_effect)) max(c(100 * dosed$effect, 1e-9), na.rm = TRUE) else max_effect
  base <- function() {
    p <- ggplot2::ggplot() +
      ggplot2::geom_tile(data = grid_df, ggplot2::aes(x = x, y = y), fill = grid_df$fill, color = "#dddddd",
        linewidth = 0.3)
    if (nrow(hatch)) {
      p <- p + ggplot2::geom_segment(data = hatch, ggplot2::aes(x = x0, y = y0, xend = x1, yend = y1),
        color = "#d0d0d0", linewidth = 0.3)
    }
    p <- p +
      ggplot2::scale_x_continuous(breaks = seq_along(cols), labels = cols, expand = c(0, 0)) +
      ggplot2::scale_y_continuous(breaks = seq_along(rows), labels = rev(rows), expand = c(0, 0)) +
      ggplot2::coord_fixed() +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        axis.text.y = ggplot2::element_text(size = 7),
        legend.position = "bottom", legend.title = ggplot2::element_text(size = 7),
        legend.text = ggplot2::element_text(size = 7), legend.box = "vertical",
        legend.box.just = "left", legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.title = ggplot2::element_text(size = 9), plot.caption = ggplot2::element_text(size = 7, hjust = 0))
    if (length(panels) > 1) p <- p + ggplot2::facet_wrap(~panel, ncol = 1)
    p
  }
  genes <- ok[ok$n_genes > 0, , drop = FALSE]
  called <- ok[ok$n_called > 0, , drop = FALSE]
  a <- base() +
    ggplot2::geom_point(data = genes, ggplot2::aes(x = x, y = y, size = n_genes, fill = 100 * molecule_fraction),
      shape = 21, color = "#555555", stroke = 0.3) +
    ggplot2::geom_point(data = called, ggplot2::aes(x = x, y = y, size = n_called), shape = 21, fill = NA,
      color = "#c0392b", stroke = 0.6) +
    ggplot2::scale_size_continuous(trans = "log2", range = c(1.2, 6), breaks = c(2, 10, 50),
      name = "genes rising with the neighbor (ring: genes the test called)") +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, v_frac),
      name = "% of the target's molecules in the response") +
    ggplot2::guides(size = ggplot2::guide_legend(order = 1, title.position = "top", override.aes = list(fill = "#c6dbef", color = "#555555", stroke = 0.3)),
      fill = ggplot2::guide_colorbar(order = 2, title.position = "top", barwidth = grid::unit(3.5, "cm"),
        barheight = grid::unit(0.3, "cm"))) +
    ggplot2::ggtitle("a  genes rising with the neighbor") +
    ggplot2::labs(y = "neighboring type",
      caption = sprintf("hatched: fewer than %g neighbors of the type per target cell; grey: not testable",
        min_neighbors))
  eff <- ok[ok$effect > 0, , drop = FALSE]
  eff$firm <- eff$effect >= 2 * eff$effect_se & !eff$low_dose
  eff$pct <- pmin(100 * eff$effect, v_eff)
  breaks <- pretty(c(0, v_eff), n = 4)
  breaks <- breaks[breaks > 0 & breaks <= v_eff]
  name_b <- "% of a cell's molecules per neighbor (open: below twice its error, or few contacts)"
  b <- base() +
    ggplot2::geom_point(data = eff[eff$firm, , drop = FALSE],
      ggplot2::aes(x = x, y = y, size = pct, fill = pct), shape = 21, color = "#555555", stroke = 0.3) +
    ggplot2::geom_point(data = eff[!eff$firm, , drop = FALSE], ggplot2::aes(x = x, y = y, size = pct), shape = 21,
      fill = NA, color = "#4a78a8", stroke = 0.5) +
    ggplot2::scale_size_continuous(range = c(1.2, 6), limits = c(0, v_eff), breaks = breaks, name = name_b) +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, v_eff), breaks = breaks,
      name = name_b) +
    ggplot2::guides(size = ggplot2::guide_legend(title.position = "top", override.aes = list(color = "#555555", stroke = 0.3)),
      fill = ggplot2::guide_legend(title.position = "top")) +
    ggplot2::ggtitle("b  response to one neighbor")
  p <- cowplot::plot_grid(a, b, nrow = 1, align = "h", axis = "tb")
  attr(p, "panels") <- list(genes = a, effect = b)
  p
}
