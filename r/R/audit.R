# Admixture audit: exposure-gradient estimates of leaked molecules per
# cell-type pair, and verification of corrections against them.
#
# The measure exploits the spatial structure of segmentation-driven
# admixture: contamination of a target cell by a source cell type requires
# physical adjacency, so source-marker content in target cells rises with
# the number of source-type neighbor cells, while unexposed target cells
# form an internal negative control. See docs/audit.md for the
# methodology and its validation.

.celladmix_audit_pseudobulk <- function(counts, cells, scale = 1e6) {
  # cells: ids, or positions among the cells of the counts
  if (is.character(cells)) cells <- intersect(cells, .celladmix_held_cells(counts))
  if (!length(cells)) {
    genes <- .celladmix_held_genes(counts)
    return(stats::setNames(rep(NA_real_, length(genes)), genes))
  }
  sums <- .celladmix_held_gene_sums(counts, cells)
  sums / max(sum(sums), 1) * scale
}

# A character vector of labels named by cell id, from a named character
# vector or factor (NA for cells without a label).
.celladmix_cell_labels <- function(x, what) {
  if (is.factor(x)) x <- stats::setNames(as.character(x), names(x))
  if (!is.character(x) || is.null(names(x))) {
    stop(what, " must be a character vector or factor of labels named by cell id")
  }
  x
}

.celladmix_audit_profiles <- function(counts, cell_types) {
  types <- sort(unique(cell_types[!is.na(cell_types)]))
  out <- sapply(types, function(t) {
    .celladmix_audit_pseudobulk(counts,
      names(cell_types)[!is.na(cell_types) & cell_types == t])
  })
  rownames(out) <- .celladmix_held_genes(counts)
  out
}

# Source-marker panel for an ordered pair: among genes whose top expresser is
# the source, the top n by contrast against the unexposed-target baseline.
# Rank-based: an absolute baseline cutoff would be skewed by contamination.
.celladmix_audit_marker_pool <- function(profiles, source, baseline_cpm,
                                         n_pool = 20L, min_source_cpm = 50,
                                         baseline_floor = 20) {
  top_type <- colnames(profiles)[max.col(profiles, ties.method = "first")]
  cand <- rownames(profiles)[top_type == source & profiles[, source] >= min_source_cpm]
  contrast <- profiles[cand, source] / pmax(baseline_cpm[cand], baseline_floor)
  cand[order(contrast, profiles[cand, source], decreasing = TRUE)][
    seq_len(min(n_pool, length(cand)))]
}

# A pair's estimate is reliable when at least this many of its markers are at
# least this many times higher in the source than in the target's cells with
# no source neighbor; with fewer, the excess may be the target's own response
# on genes both types express, and the coverage scaling multiplies it.
.celladmix_specific_ratio <- 3
.celladmix_min_specific_markers <- 3

.celladmix_audit_pool_strict <- function(pool, profiles, source, baseline_cpm,
                                         baseline_frac = 0.05) {
  pool[baseline_cpm[pool] < baseline_frac * profiles[pool, source]]
}

.celladmix_audit_bins <- function(exposure) {
  cut(exposure, breaks = c(-0.5, 0.5, 1.5, 2.5, Inf), labels = c("0", "1", "2", "3+"))
}

# Pooled panel counts and rates per exposure bin, with exact Poisson CIs.
.celladmix_audit_bin_rates <- function(marker_counts, totals, bins) {
  m <- tapply(marker_counts, bins, sum, default = 0)
  M <- tapply(totals, bins, sum, default = 0)
  n <- tapply(rep(1, length(bins)), bins, sum, default = 0)
  M_safe <- pmax(as.numeric(M), 1)
  data.frame(bin = names(m), markers = as.numeric(m), totals = as.numeric(M),
    n_cells = as.numeric(n),
    rate = as.numeric(m) / M_safe,
    rate_lo = stats::qgamma(0.025, pmax(as.numeric(m), 1e-9)) / M_safe,
    rate_hi = stats::qgamma(0.975, as.numeric(m) + 1) / M_safe,
    stringsAsFactors = FALSE)
}

# Estimated leakage: exceedance of exposed-bin rates over the reference rate.
.celladmix_audit_excess <- function(rates) {
  r0 <- rates$rate[rates$bin == "0"]
  exposed <- rates[rates$bin != "0", , drop = FALSE]
  if (!length(r0) || !nrow(exposed)) {
    return(list(excess = 0, p = 1))
  }
  excess <- sum(pmax(exposed$rate - r0, 0) * exposed$totals)
  expected <- r0 * sum(exposed$totals)
  m <- sum(exposed$markers)
  p <- if (expected <= 0 || m <= expected) 1 else
    stats::ppois(m - 1, expected, lower.tail = FALSE)
  list(excess = excess, p = p)
}

.celladmix_audit_power <- function(rates_before, rates_after) {
  r0b <- rates_before$rate[rates_before$bin == "0"]
  r0a <- rates_after$rate[rates_after$bin == "0"]
  eb <- pmax(rates_before$rate[rates_before$bin != "0"] - r0b, 0) *
    rates_before$totals[rates_before$bin != "0"]
  ea <- pmax(rates_after$rate[rates_after$bin != "0"] - r0a, 0) *
    rates_before$totals[rates_before$bin != "0"]
  if (sum(eb) <= 0) NA_real_ else 1 - sum(ea) / sum(eb)
}

# Molecules of the given genes in each of the given cells, from counts held
# in the core or given as a sparse matrix.
.celladmix_audit_mcount <- function(m, genes, cs) {
  .celladmix_held_set_sums(m, genes, cs)
}

# The target cells of a pair for sums on the given counts: their positions
# among the cells of the audit's counts when the counts hold the same cells
# in the same order (shared = TRUE), their ids otherwise.
.celladmix_audit_pair_cells <- function(d, shared) {
  if (isTRUE(shared) && !is.null(d$T_cols)) d$T_cols else d$T_cells
}

# Reference rate for a pair: the pooled panel rate among target cells with
# zero source-type cells among their K nearest neighbor cells, for the
# largest K (from an ascending ladder) that retains enough reference
# molecules. A cell with zero source neighbors among its 15 nearest can
# still sit inside source-rich surroundings - including source cells above
# or below the section plane - and carry their material; requiring zero
# source cells among progressively more neighbors selects cells in
# progressively source-free surroundings while spanning only a ~100 um
# lateral radius, so the comparison never leaves the local tissue
# neighborhood (target cells in distant compartments can be biologically
# different and are never used). zero_by_K is a named list of logical
# vectors over the target cells, ascending in K, whose first entry is the
# base exposure definition.
# Weighted monotone-decreasing fit (pool-adjacent violators): stabilizes
# each rung's estimate by borrowing strength from the whole ladder without
# extrapolating beyond it.
.celladmix_audit_pava_dec <- function(y, w) {
  val <- y; wt <- w; idx <- as.list(seq_along(y))
  i <- 1
  while (i < length(val)) {
    if (val[[i]] < val[[i + 1]] - 1e-15) {
      mw <- wt[[i]] + wt[[i + 1]]
      mv <- (val[[i]] * wt[[i]] + val[[i + 1]] * wt[[i + 1]]) / mw
      val[[i]] <- mv; wt[[i]] <- mw
      idx[[i]] <- c(idx[[i]], idx[[i + 1]])
      val <- val[-(i + 1)]; wt <- wt[-(i + 1)]; idx[[i + 1]] <- NULL
      i <- max(1, i - 1)
    } else i <- i + 1
  }
  out <- numeric(length(y))
  for (j in seq_along(val)) out[idx[[j]]] <- val[[j]]
  out
}

.celladmix_audit_reference_rate <- function(marker_counts, totals, zero_by_K,
                                            min_tail_totals = 2e4) {
  m_k <- vapply(zero_by_K, function(z) sum(marker_counts[z]), 0)
  M_k <- vapply(zero_by_K, function(z) sum(totals[z]), 0)
  rate_k <- m_k / pmax(M_k, 1)
  # Monotone fit across all rungs; the reference is the fitted value at the
  # deepest well-populated rung - every rung contributes, nothing beyond
  # the measured ladder is assumed.
  fitted <- .celladmix_audit_pava_dec(rate_k, pmax(M_k, 1))
  pooled <- rate_k[[1]]
  ok <- which(M_k >= min_tail_totals)
  pick <- if (length(ok)) max(ok) else 1L
  list(rate = min(fitted[[pick]], pooled), kind = names(zero_by_K)[[pick]],
    rate_unexposed = pooled, ladder_fitted = fitted)
}

# Leakage above an externally supplied reference rate: exceedance summed
# over all exposure bins, including the unexposed bin, whose content above
# the ambient reference is contamination from unobserved (out-of-section)
# neighbors.
.celladmix_audit_excess_vs_ref <- function(rates, ref_rate) {
  sum(pmax(rates$rate - ref_rate, 0) * rates$totals)
}

# Expression profile of the source cells that actually border the target
# type. Cell states are not uniform across a tissue: source cells at an
# interface can express activation genes several-fold above the source
# average, and material transferred from them carries that elevated share.
# Measuring transfer proportionality against the interface-local profile
# keeps such genes attributed to transfer; against the global profile they
# would look induced in the target. The radius widens when the near subset
# carries too few molecules to give a stable profile.
.celladmix_audit_interface_profile <- function(counts, S_cells, dist_T,
                                               radii = c(30, 100, Inf),
                                               min_molecules = 3e4) {
  # S_cells: ids, with dist_T named by cell id; or positions among the cells
  # of the counts, with dist_T aligned to them.
  if (is.character(S_cells)) {
    S_cells <- intersect(S_cells, .celladmix_held_cells(counts))
    d <- dist_T[S_cells]
  } else {
    d <- dist_T
  }
  d[is.na(d)] <- Inf
  for (r in radii) {
    sel <- S_cells[d <= r]
    if (!length(sel)) next
    cnt <- .celladmix_held_gene_sums(counts, sel)
    if (sum(cnt) >= min_molecules || !is.finite(r)) {
      return(cnt / max(sum(cnt), 1))
    }
  }
  cnt <- .celladmix_held_gene_sums(counts, S_cells)
  cnt / max(sum(cnt), 1)
}

# Panel screening for induced genes: a gene whose exposure-linked excess in
# target cells is disproportionate to the interface-local source profile is
# more likely induced by proximity than transferred, and is excluded from
# the panel (the panel is then filled from the remaining candidates in rank
# order). The proportional expectation is a regression of per-gene excess on
# the profile, each gene weighted by the variance of its count expected under
# the regression (a weight from the observed count would favor the genes that
# fall below the proportion), and the residual is standardized by counting noise
# plus a multiplicative profile-uncertainty term - without the latter, a
# small relative deviation on a large transfer channel reaches an arbitrary
# significance simply because the channel is large.
.celladmix_audit_screen_panel <- function(counts, candidates, T_cells, expo,
                                          totals, source_profile,
                                          n_pool = 20L, z_min = 8,
                                          excess_min = 50, profile_cv = 0.15) {
  empty_stats <- data.frame(gene = character(0), excess = numeric(0),
    expected = numeric(0), fold = numeric(0), z = numeric(0),
    stringsAsFactors = FALSE)
  # T_cells: ids (totals named by cell id), or positions among the cells of
  # the counts (totals in the order of those cells)
  if (is.character(T_cells)) {
    exp_cells <- intersect(T_cells[expo > 0], .celladmix_held_cells(counts))
    un_cells <- intersect(T_cells[expo == 0], .celladmix_held_cells(counts))
  } else {
    exp_cells <- T_cells[expo > 0]
    un_cells <- T_cells[expo == 0]
  }
  t_exp <- sum(totals[exp_cells]); t_un <- sum(totals[un_cells])
  genes <- intersect(candidates, .celladmix_held_genes(counts))
  if (!length(exp_cells) || !length(un_cells) || t_un <= 0 || !length(genes)) {
    return(list(pool = utils::head(candidates, n_pool),
      induced = character(0), induced_stats = empty_stats))
  }
  m_exp <- .celladmix_held_gene_block_sums(counts, genes, exp_cells)
  m_un <- .celladmix_held_gene_block_sums(counts, genes, un_cells)
  excess <- as.numeric(m_exp - m_un / t_un * t_exp)
  var_count <- as.numeric(m_exp + (t_exp / t_un)^2 * m_un + 1)
  psi <- pmax(source_profile[genes], 0)
  ratio <- t_exp / t_un
  reference <- as.numeric((ratio + ratio^2) * m_un + 1)
  slope <- max(sum(excess) / max(sum(psi), 1e-12), 0)
  for (i in seq_len(10L)) {
    w <- 1 / (reference + slope * psi)
    slope <- max(sum(w * excess * psi) / max(sum(w * psi^2), 1e-12), 0)
  }
  expected <- slope * psi
  z <- (excess - expected) / sqrt(var_count + (profile_cv * expected)^2)
  sel <- z > z_min & excess > excess_min
  flagged <- genes[sel]
  stats <- data.frame(gene = flagged, excess = excess[sel],
    expected = expected[sel], fold = excess[sel] / pmax(expected[sel], 1e-9),
    z = z[sel], stringsAsFactors = FALSE)
  list(pool = utils::head(setdiff(genes, flagged), n_pool),
    induced = flagged, induced_stats = stats)
}

#' Audit Admixture by Spatial Exposure
#'
#' Estimates, for every ordered cell-type pair, the number of molecules
#' leaked from the source type into cells of the target type, using the
#' rise of source-marker content with source-neighbor exposure and the
#' unexposed target cells as an internal negative control. The estimates
#' are conservative lower bounds and require only the annotation, cell
#' positions, and counts (no factorization).
#'
#' @param fit A `CellAdmixFit`.
#' @param annotation Optional annotation name (defaults to the fit's).
#' @param neighbor_k Number of nearest cells defining exposure.
#' @param n_pool Maximum source-marker panel size per pair.
#' @param q_thresh BH-adjusted detection threshold for calling a pair.
#' @param min_excess Minimum estimated leaked molecules for a detected pair.
#' @param min_target_cells,min_reference_cells Minimum cells required in the
#'   target type overall and in its unexposed reference bin.
#' @return A [CellAdmixAudit] object.
#' @export
celladmix_audit_admixture <- function(fit, annotation = NULL, neighbor_k = 15L,
    n_pool = 20L, q_thresh = 0.01, min_excess = 200,
    min_target_cells = 200L, min_reference_cells = 100L) {
  if (!inherits(fit, "CellAdmixFit")) {
    stop("fit must be a CellAdmixFit")
  }
  ann <- tryCatch(
    fit$dataset$annotation(annotation %||% fit$annotation_name, as_vector = TRUE),
    error = function(e) NULL)
  if (is.null(ann)) {
    stop("audit_admixture requires a cell-type annotation")
  }
  threads <- .celladmix_fit_threads(fit)
  audit <- .celladmix_audit_from_data(
    counts = .celladmix_run_core_counts(fit$run$path, threads, accessor = TRUE),
    cells = fit$cell_factors(), annotation = ann, neighbor_k = neighbor_k,
    n_pool = n_pool, q_thresh = q_thresh, min_excess = min_excess,
    min_target_cells = min_target_cells,
    min_reference_cells = min_reference_cells)
  # A fit-derived audit defaults the generative model's expression-program
  # initialization to this fit's factor-labeled molecules - the validated
  # configuration, and the one that preserves the most induced biology on
  # large panels. A dataset-derived audit defaults to "clusters".
  audit$set_default_init(fit)
  audit
}

# The audit itself, from its actual inputs: the counts of genes by cells
# (a sparse matrix, or counts held in the core, see R/counts.R), a cell
# table with positions (cell_id, x, y), and a cell-type annotation.
# No factorization is involved at any point.
.celladmix_audit_from_data <- function(counts, cells, annotation,
    neighbor_k = 15L, n_pool = 20L, q_thresh = 0.01, min_excess = 200,
    min_target_cells = 200L, min_reference_cells = 100L) {
  ann <- annotation
  # The neighbors of the cells are searched on the threads of the counts
  # (those of the dataset for an audit of a fit or a dataset).
  threads <- if (.celladmix_is_core_counts(counts)) counts$num_threads else 1L
  exposure <- .celladmix_source_exposure_counts(cells, ann, neighbor_k, num_threads = threads)
  rownames(exposure$counts) <- as.character(cells$cell_id)
  # Exposure at growing neighborhood sizes, used only to pick each pair's
  # reference cells (zero source neighbors among the K nearest).
  ladder_K <- unique(c(neighbor_k, c(30L, 60L, 120L, 240L)))
  ladder_K <- sort(ladder_K[ladder_K >= neighbor_k])
  expo_ladder <- lapply(ladder_K, function(K) {
    # (the base neighborhood was counted above)
    if (K == neighbor_k) return(exposure$counts)
    e <- .celladmix_source_exposure_counts(cells, ann, K, num_threads = threads)
    rownames(e$counts) <- as.character(cells$cell_id)
    e$counts
  })
  names(expo_ladder) <- paste0("k", ladder_K)
  cell_types <- stats::setNames(as.character(ann[as.character(cells$cell_id)]),
    as.character(cells$cell_id))
  totals <- .celladmix_held_totals(counts)
  # Distance from every cell to the nearest cell of each type, for
  # selecting the interface-local source cells of each pair's screen.
  near_dist <- .celladmix_source_nearest_distance(cells, ann, num_threads = threads)
  profiles <- .celladmix_audit_profiles(counts, cell_types)
  top_type <- colnames(profiles)[max.col(profiles, ties.method = "first")]
  native_markers <- lapply(exposure$types, function(t) {
    cand <- rownames(profiles)[top_type == t & profiles[, t] >= 200]
    others <- setdiff(exposure$types, t)
    max_other <- apply(profiles[cand, others, drop = FALSE], 1, max)
    spec <- profiles[cand, t] / pmax(profiles[cand, t] + max_other, 1e-9)
    utils::head(cand[order(spec, decreasing = TRUE)], 10)
  })
  names(native_markers) <- exposure$types

  pair_defs <- list()
  skipped <- list()
  skip <- function(source, target, reason, n_target, n_reference = NA_integer_, n_markers = NA_integer_)
    skipped[[length(skipped) + 1L]] <<- data.frame(source = source, target = target, reason = reason,
      n_target_cells = n_target, n_reference_cells = n_reference, n_markers = n_markers,
      stringsAsFactors = FALSE)
  # Per type, once for all its pairs: the cells of the type that have
  # counts, their rows in the exposure tables and their totals.
  with_counts <- intersect(rownames(exposure$counts), .celladmix_held_cells(counts))
  held_cells <- .celladmix_held_cells(counts)
  type_cells <- lapply(stats::setNames(exposure$types, exposure$types), function(t) {
    cells_t <- intersect(names(cell_types)[!is.na(cell_types) & cell_types == t], with_counts)
    list(cells = cells_t, rows = match(cells_t, rownames(exposure$counts)),
      cols = match(cells_t, held_cells), totals = totals[cells_t])
  })
  for (source in exposure$types) {
    for (target in setdiff(exposure$types, source)) {
      T_cells <- type_cells[[target]]$cells
      T_rows <- type_cells[[target]]$rows
      T_cols <- type_cells[[target]]$cols      # positions among the cells of the counts
      totals_T <- type_cells[[target]]$totals
      if (length(T_cells) < min_target_cells) {
        skip(source, target, "few target cells", length(T_cells))
        next
      }
      expo <- exposure$counts[T_rows, source]
      if (sum(expo == 0) < min_reference_cells) {
        skip(source, target, "few target cells without a source neighbor", length(T_cells), sum(expo == 0))
        next
      }
      baseline <- .celladmix_audit_pseudobulk(counts, T_cols[expo == 0])
      candidates <- .celladmix_audit_marker_pool(profiles, source, baseline,
        n_pool = 10L * n_pool)
      psi_interface <- .celladmix_audit_interface_profile(counts, type_cells[[source]]$cols,
        near_dist[type_cells[[source]]$rows, target])
      screened <- .celladmix_audit_screen_panel(counts, candidates, T_cols,
        expo, totals, psi_interface, n_pool = n_pool)
      pool <- screened$pool
      if (length(pool) < 3) {
        skip(source, target, "fewer than 3 markers", length(T_cells), sum(expo == 0), length(pool))
        next
      }
      strict <- .celladmix_audit_pool_strict(pool, profiles, source, baseline)
      bins <- .celladmix_audit_bins(expo)
      pool_counts <- .celladmix_audit_mcount(counts, pool, T_cols)
      rates <- .celladmix_audit_bin_rates(pool_counts, totals_T, bins)
      det <- .celladmix_audit_excess(rates)
      # Reference level: the ambient background measured on cells with zero
      # source neighbors among progressively larger neighborhoods (see
      # .celladmix_audit_reference_rate).
      zero_by_K <- lapply(expo_ladder, function(ec) ec[T_rows, source] == 0)
      ref <- .celladmix_audit_reference_rate(pool_counts, totals_T,
        zero_by_K)
      ref_mask <- zero_by_K[[ref$kind]]
      ref_ladder <- data.frame(
        K = as.integer(sub("^k", "", names(zero_by_K))),
        rate = vapply(zero_by_K, function(z)
          sum(pool_counts[z]) / max(sum(totals_T[z]), 1), 0),
        rate_fitted = ref$ladder_fitted,
        totals = vapply(zero_by_K, function(z) sum(totals_T[z]), 0),
        stringsAsFactors = FALSE)
      excess_ref <- .celladmix_audit_excess_vs_ref(rates, ref$rate)
      strict_counts <- if (length(strict) >= 2)
        .celladmix_audit_mcount(counts, strict, T_cols) else NULL
      rates_strict <- if (length(strict) >= 2) .celladmix_audit_bin_rates(
        strict_counts, totals_T, bins) else NULL
      det_strict <- if (!is.null(rates_strict)) .celladmix_audit_excess(rates_strict) else
        list(excess = NA_real_, p = NA_real_)
      ref_strict <- if (!is.null(rates_strict)) {
        .celladmix_audit_reference_rate(strict_counts, totals_T, zero_by_K)
      } else NULL
      pair_defs[[paste(source, target, sep = " -> ")]] <- list(
        source = source, target = target, T_cells = T_cells, T_cols = T_cols, bins = bins,
        ref_mask = ref_mask, ref_ladder = ref_ladder,
        pool = pool, strict = strict, induced = screened$induced,
        induced_stats = screened$induced_stats,
        rates = rates, rates_strict = rates_strict,
        # detection remains gradient-based (rise of exposed bins over the
        # unexposed bin); the reported leakage is measured against the
        # ambient reference and includes the structured content of
        # unexposed cells (contamination from out-of-section neighbors)
        excess = excess_ref, excess_gradient = det$excess, p = det$p,
        reference_rate = ref$rate, reference_kind = ref$kind,
        reference_rate_unexposed = ref$rate_unexposed,
        excess_strict = if (!is.null(ref_strict))
          .celladmix_audit_excess_vs_ref(rates_strict, ref_strict$rate) else
          det_strict$excess,
        # marker-pool share of the source transcriptome: the extrapolation
        # factor from pool-demonstrated leakage to total admixture
        coverage = sum(profiles[pool, source]) / max(sum(profiles[, source]), 1),
        # each marker's rate in the source over its rate in the target's
        # cells with no source neighbor (the baseline the markers were ranked against)
        marker_ratio = profiles[pool, source] / pmax(baseline[pool], 1e-9),
        target_molecules = sum(totals_T))
    }
  }
  qvals <- stats::p.adjust(vapply(pair_defs, function(d) d$p, 0), "BH")
  for (i in seq_along(pair_defs)) {
    pair_defs[[i]]$q <- qvals[[i]]
    pair_defs[[i]]$detected <- qvals[[i]] < q_thresh &&
      pair_defs[[i]]$excess_gradient >= min_excess
  }
  induced_all <- unique(unlist(lapply(pair_defs, `[[`, "induced")))
  if (length(induced_all)) {
    message(sprintf(paste0(
      "Excluded %d likely induced gene%s from marker panels (exposure-linked ",
      "excess far above the source-profile expectation): %s"),
      length(induced_all), if (length(induced_all) > 1) "s" else "",
      paste(utils::head(sort(induced_all), 8), collapse = ", ")))
  }
  CellAdmixAudit$new(cells = cells, pair_defs = pair_defs, counts = counts,
    totals = totals, cell_types = cell_types, native_markers = native_markers,
    profiles = profiles, skipped = do.call(rbind, skipped),
    params = list(neighbor_k = neighbor_k, n_pool = n_pool, q_thresh = q_thresh,
      min_excess = min_excess))
}

#' Admixture Audit Result
#'
#' Created by [celladmix_audit_admixture()] (or `fit$audit_admixture()`).
#' Holds per-cell-type-pair admixture-rate and admixed-molecule estimates
#' (extrapolated from a conservative, directly measured marker-pool
#' excess), plotting methods, and the `evaluate()` method that verifies a
#' correction against the same measurements. `exposure()` and `remaining()`
#' return the tables behind `plot_exposure()` and `plot_remaining()`; given a
#' correction, the exposure plot shades the band between the curves before
#' and after it, the admixture the correction removed at each exposure level.
#' `pairs()` lists every estimated pair, detected or not; `skipped_pairs()` the
#' pairs not estimated, with the reason (too few target cells, too few target
#' cells without a source neighbor, fewer than three markers);
#' `detection_evidence()` the counts each pair's detection rests on, which
#' several samples add up to a pooled test. `evaluate(correction, extra_pairs
#' = ...)` also evaluates the given pairs the audit estimated but did not
#' detect, reported with `detected = FALSE`, left out of the summary and shown
#' in parentheses on the admixture map.
#' @export
CellAdmixAudit <- R6::R6Class(
  "CellAdmixAudit",
  public = list(
    params = NULL,

    initialize = function(cells, pair_defs, counts, totals, cell_types,
                          native_markers, params = list(), profiles = NULL,
                          skipped = NULL) {
      self$params <- params
      private$.skipped <- skipped
      private$.default_init <- "clusters"
      private$.cells <- cells
      private$.pair_defs <- pair_defs
      private$.counts <- counts
      private$.totals <- totals
      private$.cell_types <- cell_types
      private$.native_markers <- native_markers
      private$.profiles <- if (is.null(profiles))
        .celladmix_audit_profiles(counts, cell_types) else profiles
    },

    pairs = function(detected_only = FALSE) {
      out <- do.call(rbind, lapply(private$.pair_defs, function(d) {
        exposed <- d$T_cells[d$bins != "0"]
        data.frame(source = d$source, target = d$target,
          rate = d$excess / (d$coverage * max(d$target_molecules, 1)),
          admixed_molecules = round(d$excess / d$coverage),
          excess = round(d$excess), excess_strict = round(d$excess_strict),
          coverage = d$coverage,
          q_value = d$q, detected = d$detected,
          reference_kind = d$reference_kind,
          # ratio of the pooled unexposed rate to the ambient reference:
          # values above 1 quantify contamination from out-of-section
          # neighbors present in the unexposed cells
          reference_inflation = d$reference_rate_unexposed /
            max(d$reference_rate, 1e-12),
          # fractional decline over the ladder's final step: values well
          # above 0 mean the reference had not yet flattened at the chosen
          # neighborhood, so the pair's estimate remains conservative
          reference_trend = {
            ki <- match(as.integer(sub("^k", "", d$reference_kind)),
              d$ref_ladder$K)
            if (is.na(ki) || ki < 2) NA_real_ else
              (d$ref_ladder$rate_fitted[ki - 1] - d$ref_ladder$rate_fitted[ki]) /
                max(d$ref_ladder$rate_fitted[ki - 1], 1e-12)
          },
          n_exposed = length(exposed), n_reference = sum(d$bins == "0"),
          n_markers = length(d$pool), n_strict = length(d$strict),
          n_induced = length(d$induced),
          n_specific_markers = sum(d$marker_ratio >= .celladmix_specific_ratio),
          reliable = sum(d$marker_ratio >= .celladmix_specific_ratio) >= .celladmix_min_specific_markers,
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      if (detected_only) out[out$detected, , drop = FALSE] else out
    },

    set_default_init = function(init) {
      private$.default_init <- init
      invisible(self)
    },

    fit_generative = function(init = NULL, n_programs = 4L, seed = 1L,
                              num_threads = NULL, verbose = FALSE,
                              program_types = NULL, owner_types = NULL,
                              decisions = NULL, ...) {
      # Fit the generative admixture model on the detected pairs: each
      # target cell's counts are decomposed into own expression, per-source
      # contamination, ambient background, and induced expression (see
      # docs/generative.md). program_types (a character vector or factor of
      # finer labels named by cell id, nested in the audit's types) makes
      # the audit's types the source groups (exposure, bordering cells,
      # profiles, owned genes, dose-response; the genes a group owns stay
      # with the own expression of every finer label in it) while each
      # finer label is a target with its own programs; each detected pair
      # becomes one pair per finer label of its target, and the pair
      # tables name the source by the audit's type and the target by the
      # finer label. owner_types (labels named by cell id) sets the level
      # at which genes are owned: a gene belongs to the label with its
      # highest level, and a source or target owns it when its cells carry
      # that label; the labels must nest with the sources' types in either
      # direction. init selects the expression-program
      # initialization: an NMF fit uses its factor-labeled molecules (the
      # default for a fit-derived audit - the recommended configuration),
      # "clusters" derives programs by clustering each type's cells
      # weighted toward lightly dosed ones (the default for a
      # dataset-derived audit), "pseudobulk" uses one pooled profile per
      # type, and a named list of programs-by-genes matrices (names =
      # cell types, columns = count-matrix genes) supplies explicit
      # programs. verbose = TRUE prints timestamped [INFO ...] progress
      # lines while the fit runs: its stages, and per outer round and
      # target type the dose prior, each expectation-maximization pass with
      # its iteration count, log-likelihood and relative change, and the
      # molecules attributed to contamination; within long loops at most one line every
      # progress_interval_sec seconds (default 5). decisions (the
      # decisions of other fits of the same tissue, as
      # celladmix_pool_decisions() makes them) replaces the fit's own:
      # its pairs are fitted, with their marker pools and strict genes,
      # wherever the sample has both types, the owners it names replace
      # the fit's gene ownership, the genes it grants to a pair's
      # induced term are retained like the genes the pair's own screen
      # selects, and a pair whose profile it carries is fitted with that
      # profile in place of the one measured on the sample's bordering
      # cells; the model carries the decisions it used as $decisions.
      # owner_margin (an option of the fit, 1 by default) lets a gene be
      # owned by two groups: when the group with the second-highest level
      # reaches the highest divided by the margin, the gene is contested
      # and untouchable in both. Returns a CellAdmixGenerativeModel.
      # The counts are read where the audit holds them: in the core for an
      # audit of a fit or a dataset (no sparse matrix is built), as the slots
      # of the matrix for an audit built from one.
      held <- private$.counts
      in_core <- .celladmix_is_core_counts(held)
      cells <- .celladmix_held_cells(held)
      types <- sort(unique(private$.cell_types[!is.na(private$.cell_types)]))
      type_code <- stats::setNames(seq_along(types) - 1L, types)
      cell_tbl <- private$.cells
      pos <- match(cells, as.character(cell_tbl$cell_id))
      if (anyNA(pos)) {
        stop("audit cells missing from the fit cell table")
      }
      codes <- type_code[as.character(private$.cell_types[cells])]
      codes[is.na(codes)] <- -1L
      codes <- as.integer(codes)

      source_codes <- NULL
      source_names <- NULL
      group_of <- list()
      types_of_group <- list()
      if (!is.null(program_types)) {
        # the audit's types become the source groups; the finer labels the targets
        fine_of <- .celladmix_cell_labels(program_types, "program_types")[cells]
        labels <- sort(unique(fine_of[!is.na(fine_of)]))
        if (!length(labels)) stop("program_types holds no label for the audit's cells")
        fine_code <- stats::setNames(seq_along(labels) - 1L, labels)
        source_codes <- codes
        source_names <- as.character(types)
        ok <- codes >= 0 & !is.na(fine_of)
        members <- unique(data.frame(label = fine_of[ok], group = types[codes[ok] + 1L],
          stringsAsFactors = FALSE))
        spanning <- members$label[duplicated(members$label)]
        if (length(spanning)) {
          groups <- members$group[members$label == spanning[[1]]]
          stop(sprintf(paste0("program_types label \"%s\" spans the audit types \"%s\" and \"%s\"; ",
            "the labels must nest in the audit's types"), spanning[[1]], groups[[1]], groups[[2]]))
        }
        group_of <- as.list(stats::setNames(members$group, members$label))
        types_of_group <- split(members$label, members$group)
        codes <- ifelse(ok, unname(fine_code[ifelse(is.na(fine_of), labels[[1]], fine_of)]), -1L)
        codes <- as.integer(codes)
        types <- labels
        type_code <- fine_code
      }
      owner_codes <- NULL
      if (!is.null(owner_types)) {
        own_of <- .celladmix_cell_labels(owner_types, "owner_types")[cells]
        own_labels <- sort(unique(own_of[!is.na(own_of)]))
        own_code <- stats::setNames(seq_along(own_labels) - 1L, own_labels)
        owner_codes <- ifelse(codes >= 0 & !is.na(own_of),
          unname(own_code[ifelse(is.na(own_of), own_labels[[1]], own_of)]), -1L)
        owner_codes <- as.integer(owner_codes)
        if (any(owner_codes[codes >= 0] < 0)) {
          stop("owner_types must label every cell of the audit's types")
        }
      }

      gene_names <- .celladmix_held_genes(held)
      n_genes <- length(gene_names)
      source_level <- if (is.null(program_types)) as.character(types) else source_names
      if (is.null(decisions)) {
        own_pairs <- lapply(Filter(function(d) d$detected, private$.pair_defs), function(d) {
          list(source = d$source, target = d$target, pool = d$pool, strict = d$strict)
        })
      } else {
        # the given pairs, wherever the sample has both types; genes by name
        if (!inherits(decisions, "celladmix_decisions")) {
          stop("decisions must be a celladmix_decisions object (a model's $decisions or celladmix_pool_decisions())")
        }
        own_pairs <- lapply(seq_len(nrow(decisions$pairs)), function(i) {
          list(source = decisions$pairs$source[[i]], target = decisions$pairs$target[[i]],
            pool = intersect(decisions$pairs$pool[[i]], gene_names),
            strict = intersect(decisions$pairs$strict[[i]], gene_names))
        })
      }
      given_profiles <- list()
      if (!is.null(decisions) && length(decisions$profiles)) {
        for (key in names(decisions$profiles)) {
          v <- decisions$profiles[[key]][gene_names]
          v[is.na(v)] <- 0
          given_profiles[[key]] <- as.numeric(v)
        }
      }
      grants <- list()
      if (!is.null(decisions) && nrow(decisions$induced)) {
        ok <- decisions$induced$gene %in% gene_names
        grants <- split(match(decisions$induced$gene[ok], gene_names) - 1L,
          paste(decisions$induced$source[ok], decisions$induced$target[ok], sep = "\r"))
      }
      pair_specs <- list()
      pair_names <- list()
      for (d in own_pairs) {
        if (!(d$source %in% source_level) || length(d$pool) < 1) next
        if (!is.null(program_types)) {
          src <- match(d$source, source_names) - 1L
          targets <- if (d$target %in% names(type_code)) d$target else sort(types_of_group[[d$target]])
          for (lab in targets) {
            spec <- list(
              source_type = src,
              target_type = unname(type_code[[lab]]),
              pool = match(d$pool, gene_names) - 1L,
              strict = match(d$strict, gene_names) - 1L)
            key <- paste(d$source, lab, sep = "\r")
            if (!is.null(grants[[key]])) spec$induced_grant <- sort(unique(grants[[key]]))
            pkey <- paste(d$source, lab, sep = " -> ")
            if (!is.null(given_profiles[[pkey]])) spec$profile <- given_profiles[[pkey]]
            pair_specs[[length(pair_specs) + 1]] <- spec
            pair_names[[length(pair_names) + 1]] <- c(d$source, lab)
          }
          next
        }
        if (!(d$target %in% names(type_code))) next
        spec <- list(
          source_type = unname(type_code[[d$source]]),
          target_type = unname(type_code[[d$target]]),
          pool = match(d$pool, gene_names) - 1L,
          strict = match(d$strict, gene_names) - 1L)
        key <- paste(d$source, d$target, sep = "\r")
        if (!is.null(grants[[key]])) spec$induced_grant <- sort(unique(grants[[key]]))
        pkey <- paste(d$source, d$target, sep = " -> ")
        if (!is.null(given_profiles[[pkey]])) spec$profile <- given_profiles[[pkey]]
        pair_specs[[length(pair_specs) + 1]] <- spec
        pair_names[[length(pair_names) + 1]] <- c(d$source, d$target)
      }
      if (!is.null(decisions) && !length(pair_specs)) {
        stop("none of the given pairs can be fitted on this sample: no pair has both its types here")
      }
      # the ownership level: the owner_types labels, else the sources' types
      if (!is.null(owner_types)) {
        owner_level <- own_labels
        owner_labels <- stats::setNames(ifelse(codes >= 0, own_of, NA_character_), cells)
      } else {
        owner_level <- source_level
        src_code <- if (is.null(program_types)) codes else source_codes
        owner_labels <- stats::setNames(ifelse(src_code >= 0, owner_level[pmax(src_code, 0L) + 1L], NA_character_), cells)
      }
      owner_labels <- owner_labels[!is.na(owner_labels)]
      gene_owner <- NULL
      gene_owner2 <- NULL
      if (!is.null(decisions) && length(decisions$owners)) {
        to_codes <- function(given) {
          codes <- ifelse(is.na(given), -1L, match(given, owner_level) - 1L)
          codes[is.na(codes)] <- -1L
          as.integer(codes)
        }
        gene_owner <- to_codes(decisions$owners[gene_names])
        gene_owner2 <- to_codes(if (is.null(decisions$owners2)) rep(NA_character_, length(gene_names)) else decisions$owners2[gene_names])
      }

      # Resolve the initialization.
      molecules_parquet <- ""
      cells_parquet <- ""
      programs_flat <- numeric(0)
      program_type <- integer(0)
      if (is.null(init)) init <- private$.default_init
      if (inherits(init, "CellAdmixFit")) {
        init_mode <- "factors"
        init_label <- "nmf_factors"
        molecules_parquet <- file.path(init$run_dir, "molecules.parquet")
        cells_parquet <- file.path(init$run_dir, "cells.parquet")
      } else if (is.character(init) && length(init) == 1) {
        if (!init %in% c("clusters", "pseudobulk")) {
          stop("init must be an NMF fit, \"clusters\", \"pseudobulk\", ",
            "or a named list of program matrices")
        }
        init_mode <- init
        init_label <- init
      } else if (is.list(init)) {
        init_mode <- "pseudobulk"
        init_label <- "explicit"
        for (t in names(init)) {
          if (!t %in% types) stop("unknown cell type in init: ", t)
          m <- init[[t]]
          if (is.null(dim(m))) m <- matrix(m, nrow = 1)
          if (ncol(m) != n_genes) {
            stop("init programs must have one column per gene")
          }
          for (k in seq_len(nrow(m))) {
            programs_flat <- c(programs_flat, as.numeric(m[k, ]))
            program_type <- c(program_type, unname(type_code[[t]]))
          }
        }
      } else {
        stop("init must be an NMF fit, \"clusters\", \"pseudobulk\", ",
          "or a named list of program matrices")
      }

      options <- list(...)
      if (is.null(options$neighbor_k)) {
        options$neighbor_k <- self$params$neighbor_k %||% 15L
      }
      options$init_mode <- init_mode
      options$n_programs <- as.integer(n_programs)
      options$seed <- as.integer(seed)
      options$verbose <- isTRUE(verbose)
      options$type_names <- as.character(types)
      if (!is.null(source_codes)) {
        options$source_codes <- as.integer(source_codes)
        options$n_source_types <- length(source_names)
        options$source_names <- source_names
      }
      if (!is.null(owner_codes)) {
        options$owner_codes <- as.integer(owner_codes)
        options$n_owner_types <- length(own_labels)
      }
      if (!is.null(gene_owner)) {
        options$gene_owner <- gene_owner
        options$gene_owner2 <- gene_owner2
      }
      if (!is.null(num_threads)) options$num_threads <- num_threads

      res <- .celladmix_fit_generative(
        counts_indptr = if (in_core) integer(0) else held@p,
        counts_indices = if (in_core) integer(0) else held@i,
        counts_values = if (in_core) numeric(0) else held@x,
        n_genes = n_genes,
        cell_ids = cells,
        x = cell_tbl$x[pos],
        y = cell_tbl$y[pos],
        type_codes = codes,
        n_types = length(types),
        molecules_parquet = molecules_parquet,
        cells_parquet = cells_parquet,
        pairs = pair_specs,
        factor_to_type = integer(0),
        programs_flat = programs_flat,
        program_type = program_type,
        options = options,
        counts_ptr = if (in_core) .celladmix_core_ptr(held) else NULL)

      pair_source <- vapply(pair_names, `[[`, "", 1)
      pair_target <- vapply(pair_names, `[[`, "", 2)
      composition <- do.call(rbind, lapply(seq_along(pair_specs), function(j) {
        cols <- res$pair_cells[[j]] + 1L
        if (!length(cols)) return(NULL)
        data.frame(cell_id = cells[cols],
          source = pair_source[[j]], target = pair_target[[j]],
          dose = res$pair_dose[[j]],
          contamination = res$pair_alpha[[j]],
          induced_activity = res$pair_rho[[j]],
          induced = res$pair_induced[[j]],
          ambient = res$ambient_scale[cols],
          stringsAsFactors = FALSE)
      }))
      induced <- data.frame(
        source = pair_source[res$induced$pair + 1L],
        target = pair_target[res$induced$pair + 1L],
        gene = gene_names[res$induced$gene + 1L],
        excess = res$induced$excess,
        expected = res$induced$expected,
        z = res$induced$z,
        fold = res$induced$excess / pmax(res$induced$expected, 1e-9),
        stringsAsFactors = FALSE)
      pairs_summary <- data.frame(
        source = pair_source[res$pairs$pair + 1L],
        target = pair_target[res$pairs$pair + 1L],
        estimated_dose_molecules = res$pairs$prior_molecules,
        removed_molecules_expected = res$pairs$posterior_molecules,
        induced_molecules = res$pairs$induced_molecules,
        mean_dose_exposed = res$pairs$mean_dose_exposed,
        prior_unexposed_molecules = res$pairs$prior_unexposed_molecules,
        cross_attributed_molecules = res$pairs$cross_attributed_molecules,
        prior_strength = res$pairs$prior_strength,
        nuclear_share = res$pairs$nuclear_share,
        stringsAsFactors = FALSE)

      # the fitted components, for the model's expectation per cell and gene
      programs <- list(); weights <- list(); cells_of <- list(); ambient_profile <- list()
      for (ti in seq_along(types)) {
        progs <- res$type_programs[[ti]]
        if (!length(progs)) next
        t <- types[[ti]]
        programs[[t]] <- matrix(progs, ncol = n_genes, byrow = TRUE)
        cols <- which(codes == ti - 1L)
        cells_of[[t]] <- cols
        weights[[t]] <- res$type_weights[[ti]]
        ambient_profile[[t]] <- as.numeric(res$type_ambient_profile[[ti]])
      }
      pair_profile <- list(); pair_induced_profile <- list(); pair_st <- list()
      for (j in seq_along(pair_specs)) {
        if (!length(res$pair_profile[[j]])) next
        key <- paste(pair_source[[j]], pair_target[[j]], sep = " -> ")
        pair_profile[[key]] <- as.numeric(res$pair_profile[[j]])
        pair_induced_profile[[key]] <- as.numeric(res$pair_induced_profile[[j]])
        pair_st[[key]] <- c(pair_source[[j]], pair_target[[j]])
      }
      components <- list(programs = programs, weights = weights, cells_of = cells_of,
        ambient_profile = ambient_profile, ambient_scale = as.numeric(res$ambient_scale),
        pair_profile = pair_profile, pair_induced_profile = pair_induced_profile,
        pair_st = pair_st, floor_total = options$floor_total %||% 0.002,
        neighbor_k = as.integer(options$neighbor_k), cell_table = cell_tbl,
        annotation = private$.cell_types)

      # source types with nearly the same expression profile
      src_names <- if (is.null(source_names)) as.character(types) else source_names
      close_types <- data.frame(
        type_a = src_names[res$close_types$type_a + 1L],
        type_b = src_names[res$close_types$type_b + 1L],
        tv_distance = as.numeric(res$close_types$tv_distance),
        stringsAsFactors = FALSE)
      if (nrow(close_types) > 0) {
        warning(sprintf(paste0(
          "%d pair(s) of source types have nearly the same expression profile: %s. ",
          "Either they are two labels of one cell type, which should be merged, or one of them ",
          "consists largely of the other's material; the fit treats each one's material in the ",
          "other as contamination. See $close_types."),
          nrow(close_types),
          paste(sprintf("%s and %s (%.3f)", close_types$type_a, close_types$type_b, close_types$tv_distance),
                collapse = "; ")), call. = FALSE)
      }

      # the decisions the fit used: the pairs with their gene sets, the
      # ownership the core applied, and the genes its screen selected
      used_owner <- as.integer(res$gene_owner)
      owners <- stats::setNames(ifelse(used_owner >= 0 & used_owner < length(owner_level),
        owner_level[pmax(used_owner, 0L) + 1L], NA_character_), gene_names)
      used_owner2 <- as.integer(res$gene_owner2)
      owners2 <- stats::setNames(ifelse(used_owner2 >= 0 & used_owner2 < length(owner_level),
        owner_level[pmax(used_owner2, 0L) + 1L], NA_character_), gene_names)
      used_pairs <- data.frame(source = pair_source, target = pair_target, stringsAsFactors = FALSE)
      used_pairs$pool <- lapply(pair_specs, function(sp) gene_names[sp$pool + 1L])
      used_pairs$strict <- lapply(pair_specs, function(sp) gene_names[sp$strict + 1L])
      used_pairs$samples <- replicate(nrow(used_pairs), character(0), simplify = FALSE)
      used_induced <- induced[, c("source", "target", "gene"), drop = FALSE]
      used_induced$samples <- replicate(nrow(used_induced), character(0), simplify = FALSE)
      used <- .celladmix_decisions(used_pairs, owners, used_induced, owners2 = owners2)

      CellAdmixGenerativeModel$new(
        counts = held, removal = .celladmix_removal(res$removal),
        pairs = pairs_summary, induced = induced, composition = composition,
        n_programs = stats::setNames(res$n_programs_used, types),
        whole_cell_profiles = isTRUE(res$whole_cell_profiles),
        init = init_label, cell_types = private$.cell_types,
        components = components, close_types = close_types, group_of = group_of,
        decisions = used, owner_labels = owner_labels,
        num_threads = if (is.null(num_threads)) 1L else as.integer(num_threads))
    },

    correct_generative = function(name = "generative", ...) {
      # Fit the generative model and derive its correction in one call;
      # equivalent to fit_generative(...)$correct(name), discarding the
      # fitted model's decomposition.
      self$fit_generative(...)$correct(name = name)
    },

    markers = function(source, target) {
      d <- private$.pair(source, target)
      list(pool = d$pool, strict = d$strict, induced = d$induced,
        induced_stats = d$induced_stats)
    },

    detection_evidence = function() {
      # Per estimated pair, the evidence its detection rests on: the marker
      # molecules in target cells with a source neighbor, the number
      # expected there at the rate of the cells without one, and the
      # exposure-gradient excess, with the pair's marker pool and strict
      # genes. The evidence of several samples adds up to one pooled test
      # (the collection's fit_generative(), detect_over).
      rows <- lapply(private$.pair_defs, function(d) {
        r0 <- d$rates$rate[d$rates$bin == "0"]
        exposed <- d$rates[d$rates$bin != "0", , drop = FALSE]
        out <- data.frame(source = d$source, target = d$target, detected = d$detected,
          markers = sum(exposed$markers),
          expected = if (length(r0)) r0 * sum(exposed$totals) else 0,
          excess = d$excess_gradient, stringsAsFactors = FALSE)
        out$pool <- list(d$pool)
        out$strict <- list(d$strict)
        out
      })
      if (!length(rows)) {
        out <- data.frame(source = character(), target = character(), detected = logical(),
          markers = numeric(), expected = numeric(), excess = numeric(), stringsAsFactors = FALSE)
        out$pool <- list(); out$strict <- list()
        return(out)
      }
      out <- do.call(rbind, rows)
      rownames(out) <- NULL
      out
    },

    skipped_pairs = function() {
      # The source-target pairs the audit could not estimate, with the
      # reason: too few target cells, too few target cells without a
      # source neighbor to measure the reference level, or fewer than three
      # markers left after screening.
      private$.skipped %||% data.frame(source = character(), target = character(),
        reason = character(), n_target_cells = integer(), n_reference_cells = integer(),
        n_markers = integer(), stringsAsFactors = FALSE)
    },

    plot_map = function(value = c("rate", "molecules"), detected_only = TRUE) {
      .celladmix_require_ggplot2()
      value <- match.arg(value)
      df <- self$pairs(detected_only = detected_only)
      if (is.null(df) || !nrow(df)) {
        return(.celladmix_empty_plot("No detected admixture pairs"))
      }
      .celladmix_plot_pair_maps(data.frame(source = df$source, target = df$target,
        fill = if (value == "rate") 100 * df$rate else df$admixed_molecules,
        reliable = df$reliable, stringsAsFactors = FALSE), value)
    },

    type_profiles_counts = function() {
      # The audit's count matrix (genes x cells) and each cell's type (NA
      # for the untyped), for analyses over several audits.
      counts <- .celladmix_held_matrix(private$.counts)
      ct <- private$.cell_types[colnames(counts)]
      ct[ct == "None"] <- NA_character_
      list(counts = counts, cell_types = stats::setNames(unname(ct), colnames(counts)))
    },

    type_gene_sums = function() {
      # The molecules of each gene summed over the cells of each type (a
      # list by type, each a vector named by gene) and the types' cell
      # numbers, for analyses over several audits.
      cells <- .celladmix_held_cells(private$.counts)
      ct <- unname(private$.cell_types[cells])
      ct[ct == "None"] <- NA_character_
      types <- sort(unique(ct[!is.na(ct)]))
      of_type <- lapply(stats::setNames(types, types), function(t) which(!is.na(ct) & ct == t))
      list(sums = lapply(of_type, function(positions) .celladmix_held_gene_sums(private$.counts, positions)),
        n_cells = lengths(of_type))
    },

    plot_annotation_tree = function(labels = NULL, levels = NULL, ...) {
      # The audit's cell types (or the given labels, for instance the finer
      # labels of a two-level fit) arranged by the distance between their
      # pooled expression profiles, with the sets of labels the admixture
      # model cannot tell apart; see celladmix_plot_annotation_tree().
      celladmix_plot_annotation_tree(.celladmix_held_matrix(private$.counts),
        labels %||% private$.cell_types, levels = levels, ...)
    },

    exposure = function(source = NULL, target = NULL, correction = NULL, strict = TRUE) {
      # The table drawn by plot_exposure(): per exposure bin (source-type cells
      # among the nearest neighbors), the admixture-marker rate with its 95%
      # interval, before and, given a correction, after it. Without a pair the
      # rates are each detected pair's excess over its own ambient reference,
      # pooled; for one pair they are the raw rates, with the pair's ambient
      # reference rate and kind in `reference_rate` and `reference_kind`.
      counts_after <- if (!is.null(correction))
        .celladmix_held_counts_after(correction, private$.counts) else NULL
      on.exit(.celladmix_release_counts_after(counts_after), add = TRUE)
      if (is.null(source) != is.null(target)) {
        stop("Provide both source and target, or neither for the cumulative view")
      }
      pooled <- is.null(source)
      build <- function(counts_mat, state, own = FALSE) {
        # (own: the audit's own counts, whose cells need no comparison)
        shared <- own || .celladmix_same_cells(counts_mat, private$.counts)
        if (pooled) {
          # Pool each pair's excess over its own unexposed reference. Pooling
          # the raw rates instead would mix pairs with very different
          # baselines, and the shifting pair composition across bins can then
          # produce spurious non-monotone curves (Simpson's paradox).
          bins <- c("0", "1", "2", "3+")
          excess <- stats::setNames(numeric(4), bins)
          var_tot <- stats::setNames(numeric(4), bins)
          totals <- stats::setNames(numeric(4), bins)
          n_pairs <- 0L
          for (d in private$.pair_defs) {
            if (!d$detected) next
            n_pairs <- n_pairs + 1L
            genes <- if (strict && length(d$strict) >= 2) d$strict else d$pool
            totals_T <- private$.totals[.celladmix_audit_pair_cells(d, TRUE)]
            counts_g <- .celladmix_audit_mcount(counts_mat, genes,
              .celladmix_audit_pair_cells(d, shared))
            rates <- .celladmix_audit_bin_rates(counts_g, totals_T, d$bins)
            # each pair's excess over its own ambient reference, so the
            # zero-neighbor bin shows its structured contamination too
            m_ref <- sum(counts_g[d$ref_mask])
            M_ref <- max(sum(totals_T[d$ref_mask]), 1)
            r_ref <- m_ref / M_ref
            for (b in bins) {
              row <- rates[rates$bin == b, ]
              excess[b] <- excess[b] + max(row$rate - r_ref, 0) * row$totals
              var_tot[b] <- var_tot[b] + row$markers +
                (row$totals / M_ref)^2 * m_ref
              totals[b] <- totals[b] + row$totals
            }
          }
          if (n_pairs == 0L) {
            stop("No detected pairs to pool")
          }
          sd <- sqrt(var_tot)
          data.frame(bin = bins,
            rate = excess / pmax(totals, 1),
            rate_lo = pmax(excess - 1.96 * sd, 0) / pmax(totals, 1),
            rate_hi = (excess + 1.96 * sd) / pmax(totals, 1),
            state = state, stringsAsFactors = FALSE)
        } else {
          d <- private$.pair(source, target)
          genes <- if (strict && length(d$strict) >= 2) d$strict else d$pool
          rates <- .celladmix_audit_bin_rates(
            .celladmix_audit_mcount(counts_mat, genes, .celladmix_audit_pair_cells(d, shared)),
            private$.totals[.celladmix_audit_pair_cells(d, TRUE)], d$bins)
          rates$state <- state
          rates
        }
      }
      df <- build(private$.counts, "before", own = TRUE)
      if (!is.null(counts_after)) {
        df <- rbind(df, build(counts_after, "after cleanup"))
      }
      df$state <- factor(df$state, levels = c("before", "after cleanup"))
      df$bin <- factor(df$bin, levels = c("0", "1", "2", "3+"))
      if (!pooled) {
        d <- private$.pair(source, target)
        genes <- if (strict && length(d$strict) >= 2) d$strict else d$pool
        own_cells <- .celladmix_audit_pair_cells(d, TRUE)
        counts_g <- .celladmix_audit_mcount(private$.counts, genes, own_cells)
        df$reference_rate <- sum(counts_g[d$ref_mask]) /
          max(sum(private$.totals[own_cells][d$ref_mask]), 1)
        df$reference_kind <- d$reference_kind
      }
      rownames(df) <- NULL
      df
    },

    plot_exposure = function(source = NULL, target = NULL, correction = NULL,
                             strict = TRUE) {
      .celladmix_require_ggplot2()
      .celladmix_plot_exposure(
        self$exposure(source, target, correction = correction, strict = strict),
        pooled = is.null(source), source = source, target = target)
    },

    remaining = function(corrections = list()) {
      # The table drawn by plot_remaining(): the estimated admixture of the
      # dataset, as % of all molecules before any correction, uncorrected and
      # after each given correction, with 95% intervals.
      if (length(corrections) && is.null(names(corrections))) {
        stop("corrections must be a named list, e.g. list(membrane = corr)")
      }
      state_excess <- function(counts_mat, own = FALSE) {
        tot <- 0; var_tot <- 0
        shared <- own || .celladmix_same_cells(counts_mat, private$.counts)
        for (d in private$.pair_defs) {
          if (!d$detected) next
          rates <- .celladmix_audit_bin_rates(
            .celladmix_audit_mcount(counts_mat, d$pool, .celladmix_audit_pair_cells(d, shared)),
            private$.totals[.celladmix_audit_pair_cells(d, TRUE)], d$bins)
          r0 <- rates$rate[rates$bin == "0"]
          exposed <- rates[rates$bin != "0", , drop = FALSE]
          m_ref <- rates$markers[rates$bin == "0"]
          M_ref <- max(rates$totals[rates$bin == "0"], 1)
          M_exp <- sum(exposed$totals)
          # extrapolate each pair's pool excess by its marker coverage
          tot <- tot +
            sum(pmax(exposed$rate - r0, 0) * exposed$totals) / d$coverage
          var_tot <- var_tot +
            (sum(exposed$markers) + (M_exp / M_ref)^2 * m_ref) / d$coverage^2
        }
        c(excess = tot, sd = sqrt(var_tot))
      }
      # one state at a time: the counts after a correction are released
      # before those of the next are read
      state_names <- c("uncorrected", names(corrections))
      est <- t(vapply(seq_along(state_names), function(i) {
        if (i == 1L) return(state_excess(private$.counts, own = TRUE))
        counts_after <- .celladmix_held_counts_after(corrections[[i - 1L]], private$.counts)
        on.exit(.celladmix_release_counts_after(counts_after), add = TRUE)
        state_excess(counts_after)
      }, c(excess = 0, sd = 0)))
      rownames(est) <- state_names
      # fixed denominator: all molecules before correction, so the values read
      # as the estimated admixed fraction of the dataset's molecules
      denom <- max(sum(private$.totals), 1)
      data.frame(state = rownames(est),
        estimate = 100 * est[, "excess"] / denom,
        lo = 100 * pmax(est[, "excess"] - 1.96 * est[, "sd"], 0) / denom,
        hi = 100 * (est[, "excess"] + 1.96 * est[, "sd"]) / denom,
        stringsAsFactors = FALSE, row.names = NULL)
    },

    plot_remaining = function(corrections = list()) {
      .celladmix_require_ggplot2()
      .celladmix_plot_remaining(self$remaining(corrections))
    },

    plot_reference = function(source, target) {
      .celladmix_require_ggplot2()
      d <- private$.pair(source, target)
      lad <- d$ref_ladder
      lad$chosen <- paste0("k", lad$K) == d$reference_kind
      lad$usable <- lad$totals >= 2e4
      ggplot2::ggplot(lad, ggplot2::aes(x = K, y = rate * 1e3)) +
        ggplot2::geom_line(ggplot2::aes(y = rate_fitted * 1e3), color = "grey55") +
        ggplot2::geom_point(ggplot2::aes(shape = usable, color = chosen),
          size = 2.4) +
        ggplot2::geom_hline(yintercept = d$reference_rate * 1e3,
          linetype = "dashed", color = "grey25") +
        ggplot2::scale_x_continuous(trans = "log2", breaks = lad$K) +
        ggplot2::scale_color_manual(values = c(`TRUE` = "#c0392b",
          `FALSE` = "#34495e"), guide = "none") +
        ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
          name = "enough molecules") +
        ggplot2::labs(
          x = "neighborhood size K (zero source cells among K nearest)",
          y = "admixture-marker rate in reference cells\n(per 1,000 molecules)",
          title = sprintf("%s → %s: ambient reference", source, target),
          subtitle = paste0("points: rate among cells with zero source neighbors; line: monotone fit;\n",
            "red: chosen reference (",
            d$reference_kind, "), dashed line: reference level")) +
        ggplot2::theme_classic(base_size = 10)
    },

    evaluate = function(correction, warn_uncovered = TRUE,
                        yardstick_min_molecules = 200, extra_pairs = NULL) {
      # extra_pairs (a data frame with source and target) adds pairs the
      # audit estimated but did not detect, such as the pairs a group's
      # correction fitted because other samples detected them; they are
      # reported with detected = FALSE and left out of the summary.
      counts_after <- .celladmix_held_counts_after(correction, private$.counts)
      on.exit(.celladmix_release_counts_after(counts_after), add = TRUE)
      extra <- if (is.null(extra_pairs) || !nrow(extra_pairs)) character() else
        paste(extra_pairs$source, extra_pairs$target, sep = "\r")
      rows <- list()
      shared <- .celladmix_same_cells(counts_after, private$.counts)
      for (d in private$.pair_defs) {
        if (!d$detected && !(paste(d$source, d$target, sep = "\r") %in% extra)) next
        totals_T <- private$.totals[.celladmix_audit_pair_cells(d, TRUE)]
        ref_of <- function(counts_g) {
          sum(counts_g[d$ref_mask]) / max(sum(totals_T[d$ref_mask]), 1)
        }
        power_vs_ref <- function(genes, rates_before, ref_before) {
          counts_g <- .celladmix_audit_mcount(counts_after, genes,
            .celladmix_audit_pair_cells(d, shared))
          rates_a <- .celladmix_audit_bin_rates(counts_g, totals_T, d$bins)
          eb <- .celladmix_audit_excess_vs_ref(rates_before, ref_before)
          ea <- .celladmix_audit_excess_vs_ref(rates_a,
            min(ref_of(counts_g), ref_before))
          if (eb <= 0) NA_real_ else 1 - ea / eb
        }
        sens_strict <- if (!is.null(d$rates_strict)) {
          power_vs_ref(d$strict, d$rates_strict, ref_of(
            .celladmix_audit_mcount(private$.counts, d$strict,
              .celladmix_audit_pair_cells(d, TRUE))))
        } else NA_real_
        rows[[length(rows) + 1]] <- data.frame(
          source = d$source, target = d$target,
          admixed_molecules = round(d$excess / d$coverage),
          excess = round(d$excess), excess_strict = round(d$excess_strict),
          sensitivity = power_vs_ref(d$pool, d$rates, d$reference_rate),
          sensitivity_strict = sens_strict, detected = d$detected,
          stringsAsFactors = FALSE)
      }
      pairs <- if (length(rows)) do.call(rbind, rows) else data.frame(
        source = character(), target = character(), admixed_molecules = numeric(),
        excess = numeric(), excess_strict = numeric(), sensitivity = numeric(),
        sensitivity_strict = numeric(), detected = logical(), stringsAsFactors = FALSE)
      rownames(pairs) <- NULL
      fr <- do.call(rbind, lapply(names(private$.native_markers), function(t) {
        tc <- names(private$.cell_types)[!is.na(private$.cell_types) &
          private$.cell_types == t]
        genes <- private$.native_markers[[t]]
        before <- sum(.celladmix_audit_mcount(private$.counts, genes, tc))
        after <- sum(.celladmix_audit_mcount(counts_after, genes, tc))
        data.frame(cell_type = t, own_marker_molecules = before,
          false_removal = 1 - after / max(before, 1), stringsAsFactors = FALSE)
      }))
      severe <- fr[fr$false_removal > 0.25 & fr$own_marker_molecules >=
        getOption("celladmix.own_marker_warn_min", 1000), , drop = FALSE]
      for (i in seq_len(nrow(severe))) {
        warning(sprintf(paste0(
          "Correction removed %.0f%% of %s's own-marker molecules - severe ",
          "over-removal of near-surely-genuine expression"),
          100 * severe$false_removal[[i]], severe$cell_type[[i]]), call. = FALSE)
      }
      if (warn_uncovered) {
        # Warn from the measured removal, not from the rule list: ensemble
        # members can remove molecules for pairs absent from the primary
        # rules, and rules can exist yet remove nothing.
        missed <- pairs[pairs$detected & !is.na(pairs$sensitivity) & pairs$sensitivity < 0.2 &
          pairs$excess >= self$params$min_excess * 5, , drop = FALSE]
        for (i in seq_len(nrow(missed))) {
          warning(sprintf(paste0(
            "Correction removed only %.0f%% of the estimated ~%s admixed ",
            "molecules from %s into %s"),
            100 * max(missed$sensitivity[[i]], 0),
            format(missed$admixed_molecules[[i]], big.mark = ","),
            missed$source[[i]], missed$target[[i]]), call. = FALSE)
        }
      }
      yardstick_genes <- private$.yardstick_genes(counts_after,
        yardstick_min_molecules)
      CellAdmixCleanupReport$new(audit = self, correction = correction,
        pairs = pairs, false_removal = fr,
        yardstick = .celladmix_audit_yardstick_by_type(yardstick_genes),
        yardstick_genes = yardstick_genes)
    }
  ),
  private = list(
    .cells = NULL,
    .default_init = "clusters",
    .pair_defs = NULL, .skipped = NULL, .counts = NULL, .totals = NULL,
    .cell_types = NULL, .native_markers = NULL, .profiles = NULL,
    # Per cell type and gene: the share of the gene's content in the
    # type's cells above its level in the type's reference cells for the
    # class that sheds the gene (the audited pair's reference stratum, out
    # of reach of transfer from that class), and the share the correction
    # removed. A gene's shedding class is the other type expressing it
    # most; genes whose shedding class has no audited pair into the type,
    # or with fewer than min_molecules molecules in it, are left out.
    .yardstick_genes = function(counts_after, min_molecules = 200) {
      counts <- private$.counts
      shared_after <- .celladmix_same_cells(counts_after, counts)
      profiles <- private$.profiles
      types <- colnames(profiles)
      empty <- data.frame(cell_type = character(), gene = character(),
        shedding_type = character(), molecules = numeric(),
        excess_share = numeric(), removed_share = numeric(),
        stringsAsFactors = FALSE)
      rows <- list()
      for (t in types) {
        defs <- Filter(function(d) d$target == t, private$.pair_defs)
        if (!length(defs)) next
        T_cells <- defs[[1]]$T_cells
        # (positions among the cells of the audit's counts, when the pair has them)
        own_cells <- .celladmix_audit_pair_cells(defs[[1]], TRUE)
        tot <- private$.totals[own_cells]
        total <- sum(tot)
        gene_names <- .celladmix_held_genes(counts)
        content <- .celladmix_held_gene_sums(counts, own_cells)
        kept <- stats::setNames(rep(0, length(gene_names)), gene_names)
        common_g <- intersect(gene_names, .celladmix_held_genes(counts_after))
        common_c <- if (shared_after && !is.character(own_cells)) own_cells else
          intersect(T_cells, .celladmix_held_cells(counts_after))
        kept[common_g] <- .celladmix_held_gene_block_sums(counts_after, common_g, common_c)
        others <- setdiff(types, t)
        shedding <- others[max.col(profiles[, others, drop = FALSE],
          ties.method = "first")]
        for (d in defs) {
          mask <- d$ref_mask
          far_total <- sum(tot[mask])
          genes <- which(shedding == d$source & content >= min_molecules)
          if (far_total <= 0 || !length(genes)) next
          far <- .celladmix_held_gene_sums(counts, own_cells[mask])
          expected_own <- far[genes] / far_total * total
          rows[[length(rows) + 1]] <- data.frame(cell_type = t,
            gene = gene_names[genes], shedding_type = d$source,
            molecules = as.numeric(content[genes]),
            excess_share = pmin(pmax(1 - expected_own / content[genes], 0), 1),
            removed_share = 1 - as.numeric(kept[genes]) / as.numeric(content[genes]),
            stringsAsFactors = FALSE)
        }
      }
      if (!length(rows)) return(empty)
      out <- do.call(rbind, rows)
      rownames(out) <- NULL
      out
    },
    .pair = function(source, target) {
      d <- private$.pair_defs[[paste(source, target, sep = " -> ")]]
      if (is.null(d)) {
        stop("No audited pair ", source, " -> ", target,
          " (see audit$pairs() for available pairs)")
      }
      d
    }
  )
)

# The excess yardstick per cell type: molecule-weighted excess and removed
# shares over the type's genes, the mean absolute deviation of removal from
# excess, and a row over all types.
.celladmix_audit_yardstick_by_type <- function(genes) {
  empty <- data.frame(cell_type = character(), genes = integer(),
    molecules = numeric(), excess_share = numeric(), removed_share = numeric(),
    deviation = numeric(), stringsAsFactors = FALSE)
  if (!nrow(genes)) return(empty)
  one <- function(t, d) {
    w <- d$molecules
    data.frame(cell_type = t, genes = nrow(d), molecules = sum(w),
      excess_share = sum(d$excess_share * w) / sum(w),
      removed_share = sum(d$removed_share * w) / sum(w),
      deviation = sum(abs(d$removed_share - d$excess_share) * w) / sum(w),
      stringsAsFactors = FALSE)
  }
  by_type <- lapply(split(genes, genes$cell_type), function(d) one(d$cell_type[[1]], d))
  out <- rbind(do.call(rbind, by_type), one("all", genes))
  rownames(out) <- NULL
  out
}

#' Cleanup Verification Report
#'
#' Created by `audit$evaluate(correction)`: per-pair cleanup sensitivity
#' against the audit's leakage estimates, own-marker false-removal rates
#' per cell type, and the excess yardstick (`yardstick()`, per cell type;
#' `yardstick_genes()`, gene by gene). `plot_map()` draws the audit's
#' admixture map before the correction next to the admixture that remains
#' after it, on one color scale; a pair's remaining admixture is its
#' estimate times the share of its exposure-linked excess the correction
#' left.
#' @export
CellAdmixCleanupReport <- R6::R6Class(
  "CellAdmixCleanupReport",
  public = list(
    audit = NULL,
    correction = NULL,

    initialize = function(audit, correction, pairs, false_removal,
                          yardstick = NULL, yardstick_genes = NULL) {
      self$audit <- audit
      self$correction <- correction
      private$.pairs <- pairs
      private$.false_removal <- false_removal
      private$.yardstick_genes <- if (is.null(yardstick_genes))
        data.frame() else yardstick_genes
      private$.yardstick <- if (is.null(yardstick))
        .celladmix_audit_yardstick_by_type(private$.yardstick_genes) else yardstick
    },

    pairs = function() private$.pairs,
    false_removal = function() private$.false_removal,
    # The excess yardstick per cell type and over all: for the genes shed
    # into the type by its audited sources, the molecule-weighted share of
    # their content above the level in the type's reference cells (what a
    # correction should at least remove), the share the correction removed,
    # and the mean absolute deviation between the two.
    yardstick = function() private$.yardstick,
    yardstick_genes = function() private$.yardstick_genes,

    summary = function() {
      p <- private$.pairs
      if (!is.null(p$detected)) p <- p[p$detected, , drop = FALSE]
      fr <- private$.false_removal
      y <- private$.yardstick
      y_all <- if (nrow(y)) y[y$cell_type == "all", , drop = FALSE] else y
      total <- sum(p$admixed_molecules)
      removed <- sum(p$admixed_molecules * pmax(p$sensitivity, 0), na.rm = TRUE)
      list(
        detected_pairs = nrow(p),
        estimated_admixed_molecules = total,
        leakage_removed_overall = removed / max(total, 1),
        median_pair_sensitivity = stats::median(p$sensitivity, na.rm = TRUE),
        own_marker_false_removal = sum(fr$false_removal * fr$own_marker_molecules) /
          max(sum(fr$own_marker_molecules), 1),
        worst_false_removal = fr$cell_type[which.max(fr$false_removal)],
        yardstick_excess_share = if (nrow(y_all)) y_all$excess_share[[1]] else NA_real_,
        yardstick_removed_share = if (nrow(y_all)) y_all$removed_share[[1]] else NA_real_,
        yardstick_deviation = if (nrow(y_all)) y_all$deviation[[1]] else NA_real_
      )
    },

    plot_map = function(value = c("rate", "molecules")) {
      .celladmix_require_ggplot2()
      value <- match.arg(value)
      .celladmix_plot_pair_maps(.celladmix_cleanup_map_frame(self, value), value,
        subtitle_suffix = ", before and after the correction")
    },

    plot_cleanup = function() {
      .celladmix_require_ggplot2()
      p <- private$.pairs
      p$pair <- stats::reorder(paste(p$source, "→", p$target), p$admixed_molecules)
      s <- self$summary()
      ggplot2::ggplot(p, ggplot2::aes(y = pair)) +
        ggplot2::geom_col(ggplot2::aes(x = pmax(sensitivity, 0)),
          fill = "#34495e", alpha = 0.9) +
        ggplot2::geom_point(ggplot2::aes(x = 1.06, size = admixed_molecules),
          color = "#e67e22", alpha = 0.85) +
        ggplot2::scale_size_area(max_size = 5, name = "admixed\nmolecules",
          labels = scales_comma) +
        ggplot2::coord_cartesian(xlim = c(0, 1.12)) +
        ggplot2::labs(x = "estimated cleanup sensitivity", y = NULL,
          title = "Cleanup verification by cell-type pair",
          subtitle = sprintf(
            "leakage removed overall: %.0f%%; own-marker false removal: %.2f%%",
            100 * s$leakage_removed_overall, 100 * s$own_marker_false_removal)) +
        ggplot2::theme_classic(base_size = 9)
    }
  ),
  private = list(.pairs = NULL, .false_removal = NULL, .yardstick = NULL,
    .yardstick_genes = NULL)
)

scales_comma <- function(x) format(x, big.mark = ",", scientific = FALSE)

# The exposure profile drawn by plot_exposure(): the before curve, the after
# curve when present with the band between the two (the admixture the
# correction removed), 95% error bars, and for one pair its zero-neighbor and
# ambient reference lines. A `sample` column in `df` gives one panel per sample.
.celladmix_plot_exposure <- function(df, pooled, source = NULL, target = NULL, ncol = NULL) {
  by_sample <- "sample" %in% names(df)
  keys <- if (by_sample) "sample" else character()
  has_after <- "after cleanup" %in% as.character(df$state)
  band <- NULL
  if (has_after) {
    before <- df[df$state == "before", c(keys, "bin", "rate"), drop = FALSE]
    after <- df[df$state == "after cleanup", c(keys, "bin", "rate"), drop = FALSE]
    band <- merge(before, after, by = c(keys, "bin"), suffixes = c("_before", "_after"))
    band$lower <- pmin(band$rate_before, band$rate_after)
    band$upper <- pmax(band$rate_before, band$rate_after)
  }
  lines <- NULL
  if (!pooled) {
    first <- df[df$state == "before" & df$bin == "0", , drop = FALSE]
    lines <- data.frame(first[, keys, drop = FALSE], zero_neighbor = first$rate,
      reference = first$reference_rate)
  }
  title <- if (pooled) {
    "Admixture exposure profile (pooled over detected pairs)"
  } else {
    sprintf("%s \u2192 %s", source, target)
  }
  ylab <- if (pooled) {
    "excess admixture-marker rate over pair ambient reference\n(per 1,000 molecules)"
  } else {
    "admixture-marker rate (per 1,000 molecules)"
  }
  subtitle <- if (pooled) {
    paste0("each pair's excess over its own ambient reference, pooled;\n",
      if (has_after) "shaded: admixture removed; " else "", "error bars: 95% intervals")
  } else {
    paste0("error bars: 95% Poisson intervals (often narrower than the symbols);\n",
      if (has_after) "shaded: admixture removed; " else "",
      "dotted: zero-neighbor rate; dashed: ambient reference (",
      paste(unique(df$reference_kind), collapse = "/"), ")")
  }
  cols <- c("before" = "#c0392b", "after cleanup" = "#2980b9")
  p <- ggplot2::ggplot(df, ggplot2::aes(x = bin, group = state))
  if (!is.null(band)) {
    p <- p + ggplot2::geom_ribbon(data = band,
      ggplot2::aes(x = bin, ymin = lower * 1e3, ymax = upper * 1e3, group = 1),
      fill = "#c0392b", alpha = 0.12, inherit.aes = FALSE)
  }
  if (!is.null(lines)) {
    p <- p +
      ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = zero_neighbor * 1e3),
        linetype = "dotted", color = "grey40") +
      ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = reference * 1e3),
        linetype = "dashed", color = "grey25")
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = rate_lo * 1e3, ymax = rate_hi * 1e3,
      color = state), width = 0.12, linewidth = 0.4) +
    ggplot2::geom_line(ggplot2::aes(y = rate * 1e3, color = state)) +
    ggplot2::geom_point(ggplot2::aes(y = rate * 1e3, color = state), size = 1.8) +
    ggplot2::scale_color_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "source-type cells among nearest neighbors", y = ylab,
      title = title, subtitle = subtitle) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = if (has_after) "bottom" else "none")
  if (by_sample) p <- p + ggplot2::facet_wrap(~sample, ncol = ncol)
  p
}

# Bars of the estimated admixture per state (uncorrected and after each
# correction); with a `sample` column in `df` the states are grouped by sample.
.celladmix_plot_remaining <- function(df) {
  df$state <- factor(df$state, levels = unique(df$state))
  by_sample <- "sample" %in% names(df)
  p <- if (by_sample) {
    palette <- rep(c("#95a5a6", "#34495e", "#2980b9", "#8e44ad", "#e67e22"),
      length.out = nlevels(df$state))
    dodge <- ggplot2::position_dodge(width = 0.7)
    ggplot2::ggplot(df, ggplot2::aes(x = sample, y = estimate, fill = state)) +
      ggplot2::geom_col(position = dodge, width = 0.65, alpha = 0.9) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), position = dodge,
        width = 0.2, linewidth = 0.4) +
      ggplot2::scale_fill_manual(values = stats::setNames(palette, levels(df$state)), name = NULL) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "bottom",
        axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
  } else {
    ggplot2::ggplot(df, ggplot2::aes(x = state, y = estimate)) +
      ggplot2::geom_col(fill = "#34495e", width = 0.6, alpha = 0.9) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.4) +
      ggplot2::theme_classic(base_size = 10)
  }
  p + ggplot2::labs(x = NULL, y = "estimated admixture (% of all molecules)",
    title = "Remaining admixture by correction",
    subtitle = "estimate over detected cell-type pairs;\nerror bars: 95% intervals")
}

# The before-and-after frame of a cleanup report: per evaluated pair (the
# detected pairs and any extra pairs the evaluation was given), the audit's
# estimate before the correction and what remains after it, as the admixture
# rate in percent or as molecules. A pair's remaining admixture is its
# estimate times the share of its exposure-linked excess the correction left;
# a pair whose sensitivity could not be measured is shown unchanged.
.celladmix_cleanup_map_frame <- function(report, value) {
  after <- report$pairs()
  before <- report$audit$pairs(detected_only = is.null(after$detected))
  key <- function(x) paste(x$source, x$target, sep = "\r")
  if (!is.null(before) && nrow(before)) before <- before[key(before) %in% key(after), , drop = FALSE]
  if (is.null(before) || !nrow(before)) {
    return(data.frame(source = character(), target = character(), stage = character(),
      fill = numeric(), stringsAsFactors = FALSE))
  }
  sensitivity <- after$sensitivity[match(key(before), key(after))]
  left <- 1 - pmax(sensitivity, 0)
  left[is.na(left)] <- 1
  amount <- pmax(if (identical(value, "rate")) 100 * before$rate else before$admixed_molecules, 0)
  stage <- function(name, fill) {
    data.frame(source = before$source, target = before$target, stage = rep(name, nrow(before)),
      fill = fill, reliable = before$reliable, detected = before$detected, stringsAsFactors = FALSE)
  }
  rbind(stage("before correction", amount), stage("after correction", amount * left))
}

# The notes under an admixture map: what an outline and a value in
# parentheses mean, for the marks the map uses.
.celladmix_pair_map_caption <- function(outlined, undetected) {
  notes <- c(
    if (outlined) sprintf(paste0("outlined: fewer than %d of the pair's markers are %g times ",
      "higher in the source than in the target; the estimate is unreliable"),
      .celladmix_min_specific_markers, .celladmix_specific_ratio),
    if (undetected) paste0("in parentheses: not detected in this sample, fitted because other samples ",
      "of its group detect the pair, or their pooled evidence does"))
  if (length(notes)) paste(notes, collapse = "\n") else NULL
}

# Admixture maps in the style of the audit's own map: `df` holds source,
# target, and the fill (the rate in percent or the molecule estimate), with an
# optional `sample` column that becomes the facet rows and an optional `stage`
# column that becomes the facet columns; every panel shares one color scale.
.celladmix_plot_pair_maps <- function(df, value, subtitle_suffix = "") {
  if (!nrow(df)) {
    return(.celladmix_empty_plot("No detected admixture pairs"))
  }
  if ("stage" %in% names(df)) {
    df$stage <- factor(df$stage, levels = c("before correction", "after correction"))
  }
  if (identical(value, "rate")) {
    df$label <- sprintf("%.1f", df$fill)
    legend_name <- "% of target-type\nmolecules"
    subtitle <- paste0("estimated admixture rate: molecules leaked from source,\nas % of the target type's molecules", subtitle_suffix)
  } else {
    df$label <- ifelse(df$fill >= 1000, sprintf("%.0fk", df$fill / 1000), sprintf("%.0f", df$fill))
    legend_name <- "admixed\nmolecules"
    subtitle <- paste0("cell text: estimated admixed molecules", subtitle_suffix)
  }
  # a pair the sample did not detect itself (corrected as one detected in
  # other samples of its group) shows its value in parentheses
  if (!"detected" %in% names(df)) df$detected <- TRUE
  df$detected[is.na(df$detected)] <- TRUE
  df$label <- ifelse(df$detected, df$label, paste0("(", df$label, ")"))
  # a pair whose estimate is not reliable is drawn as an outline in the
  # color of its value, in place of a filled cell
  if (!"reliable" %in% names(df)) df$reliable <- TRUE
  df$reliable[is.na(df$reliable)] <- TRUE
  limits <- range(df$fill, na.rm = TRUE)
  outlined <- df[!df$reliable, , drop = FALSE]
  p <- ggplot2::ggplot(df, ggplot2::aes(x = target, y = source)) +
    ggplot2::geom_tile(data = df[df$reliable, , drop = FALSE], ggplot2::aes(fill = fill),
      color = "white", linewidth = 0.4) +
    ggplot2::geom_tile(data = outlined, ggplot2::aes(colour = fill), fill = NA,
      width = 0.84, height = 0.84, linewidth = 1.1) +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 2.6) +
    ggplot2::scale_fill_gradient(low = "#fff5eb", high = "#d94801", name = legend_name, limits = limits) +
    ggplot2::scale_colour_gradient(low = "#fff5eb", high = "#d94801", limits = limits, guide = "none") +
    ggplot2::labs(x = "target cell type", y = "source cell type",
      title = "Estimated admixture by cell-type pair", subtitle = subtitle,
      caption = .celladmix_pair_map_caption(nrow(outlined) > 0, !all(df$detected))) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, color = "grey35", linewidth = 0.35))
  rows <- if ("sample" %in% names(df)) ggplot2::vars(sample) else NULL
  cols <- if ("stage" %in% names(df)) ggplot2::vars(stage) else NULL
  if (is.null(rows) && is.null(cols)) p else p + ggplot2::facet_grid(rows = rows, cols = cols)
}

#' Generative Admixture Model
#'
#' A fitted generative admixture model: the decomposition of every target
#' cell's counts into own expression, per-source contamination, ambient
#' background, and induced expression. Exposes the per-cell decomposition
#' (`composition()`), the retained induced genes (`induced`), per-pair
#' summaries (`pairs`), the fitted expectation per cell and gene
#' (`expectation()`), a detection of associations between neighboring
#' cell types and expression (`detect_responses()`), the pairs of source
#' types whose pooled expression profiles lie within `close_types_tv` of
#' each other (`close_types`: two labels of one cell type, to be merged,
#' or one type made largely of the other's material; the fit treats each
#' one's material in the other as contamination), how closely the
#' annotation's types are related and what the fit moved between them
#' (`related_types()`), the molecule removal per cell with its
#' distribution per type (`cell_summary()`, `plot_removed_fraction()`),
#' and derives corrections without refitting (`correct()`). Created by
#' `audit$fit_generative()`.
#' @export
CellAdmixGenerativeModel <- R6::R6Class(
  "CellAdmixGenerativeModel",
  public = list(
    pairs = NULL,
    induced = NULL,
    n_programs = NULL,
    whole_cell_profiles = NULL,
    init = NULL,
    retained_responses = NULL,
    close_types = NULL,
    decisions = NULL,

    initialize = function(counts, removal,
                          pairs, induced, composition, n_programs,
                          whole_cell_profiles, init, cell_types = NULL,
                          components = NULL, close_types = NULL, group_of = NULL,
                          decisions = NULL, owner_labels = NULL, num_threads = 1L) {
      # decisions: the pairs, gene ownership and induced grants this fit
      # used (its own, or the pooled ones it was given); owner_labels: the
      # label of every typed cell at the ownership level, for pooling
      self$decisions <- decisions
      private$.owner_labels <- owner_labels
      self$pairs <- pairs
      self$induced <- induced
      self$n_programs <- n_programs
      self$whole_cell_profiles <- whole_cell_profiles
      self$init <- init
      self$close_types <- if (is.null(close_types)) {
        data.frame(type_a = character(), type_b = character(), tv_distance = numeric())
      } else close_types
      # counts: the counts the model was fitted on, as the audit holds them
      # (in the core for an audit of a fit or a dataset, else a sparse
      # matrix); removal: the two removals held in the core
      # (.celladmix_removal), aligned with the entries of the counts taken
      # cell after cell. The model holds no matrix of its own.
      private$.counts <- counts
      private$.removal <- removal
      private$.composition <- composition
      private$.cell_types <- cell_types
      private$.components <- components
      private$.group_of <- if (is.null(group_of)) list() else group_of   # finer target label -> audit type
      private$.expectations <- list()
      private$.num_threads <- as.integer(num_threads)
    },

    counts = function(keep = TRUE) {
      # The original counts the model was fitted on, as a sparse matrix
      # (genes x cells). For counts held in the core the matrix is built
      # when first asked for and kept with the audit's counts; with
      # keep = FALSE a matrix built for this call is not kept.
      if (isTRUE(keep)) .celladmix_held_matrix(private$.counts) else private$.pattern_matrix()
    },

    genes = function() {
      # The genes of the model, in the order of the counts.
      .celladmix_held_genes(private$.counts)
    },

    cells = function() {
      # The cells of the model, in the order of the counts.
      .celladmix_held_cells(private$.counts)
    },

    removed = function(retain_induced = TRUE) {
      # The model's removal as a vector with one value per nonzero count,
      # in the order of the entries of the count matrix by cell (fractional
      # molecules); copied from the core at each call.
      .celladmix_removal_values(private$.removal, retain_induced)
    },

    release = function() {
      # Free the model's removal in the core at once, for a model that will
      # not be used again (R frees it otherwise when its collector next
      # runs, without knowing its size). The collection's fit_generative()
      # releases each sample's earlier fits this way.
      .celladmix_removal_release(private$.removal)
      invisible(NULL)
    },

    for_saving = function() {
      # Copy the two removals into the R object, so that saveRDS() stores
      # them with the model: the removal is held in the core and does not
      # outlast the session, and a model read back from a file restores it
      # from this copy at its first use. A model saved without this call
      # keeps its tables, and every method that needs the removal stops
      # with a message that names this call. Returns the model.
      .celladmix_removal_keep(private$.removal)
      invisible(self)
    },

    coordinates = function() {
      # The x and y coordinates of the model's cells, one row per cell of
      # the count matrix.
      tbl <- private$.components$cell_table
      pos <- match(self$cells(), as.character(tbl$cell_id))
      out <- cbind(x = as.numeric(tbl$x[pos]), y = as.numeric(tbl$y[pos]))
      rownames(out) <- self$cells()
      out
    },

    ambient_fraction = function() {
      # The fitted ambient fraction of each cell of the count matrix (0 for
      # cells of types no fitted pair enters).
      stats::setNames(as.numeric(private$.components$ambient_scale), self$cells())
    },

    neighbor_counts = function() {
      # Per cell of the count matrix, the number of cells of each type among
      # its nearest neighbors (the audit's neighbor_k): the exposure counts
      # the association test regresses on and the dose its table reports.
      # Rows are the cells, columns the types.
      ex <- private$.exposure()
      cells <- self$cells()
      rows <- match(cells, as.character(private$.components$cell_table$cell_id))
      out <- as.matrix(ex$counts[rows, , drop = FALSE])
      dimnames(out) <- list(cells, ex$types)
      out
    },

    exposure_summary = function(target) {
      # Per neighboring type, the fraction of the target type's cells with at
      # least one such cell among their nearest neighbors and the mean number
      # of such neighbors: the dose beside the association test's effect.
      ex <- private$.exposure()
      cells <- self$cells()
      rows <- match(cells[!is.na(private$.cell_types[cells]) & private$.cell_types[cells] == target],
        as.character(private$.components$cell_table$cell_id))
      rows <- rows[!is.na(rows)]
      counts <- ex$counts[rows, , drop = FALSE]
      data.frame(source = ex$types, exposed_fraction = colMeans(counts > 0), mean_neighbors = colMeans(counts),
        stringsAsFactors = FALSE)
    },

    programs = function() {
      # The fitted expression programs of every target type: a list named
      # by type of matrices, programs (rows, each a distribution over
      # genes) by genes (columns).
      genes <- self$genes()
      lapply(private$.components$programs, function(F) {
        F <- F / pmax(rowSums(F), .Machine$double.xmin)
        colnames(F) <- genes
        F
      })
    },

    pair_profiles = function() {
      # The fitted source profile of every pair (one share per gene, named
      # by gene), in a list named "<source> -> <target>".
      prof <- private$.components$pair_profile
      genes <- self$genes()
      lapply(prof, function(v) stats::setNames(as.numeric(v), genes))
    },

    owner_profiles = function() {
      # Molecules per gene (rows) and label of the ownership level
      # (columns) over the typed cells, the material
      # celladmix_pool_decisions() pools for the gene ownership.
      labs <- private$.owner_labels
      cols <- match(names(labs), self$cells())
      keep <- !is.na(cols)
      labs <- labs[keep]; cols <- cols[keep]
      levels <- sort(unique(labs))
      out <- sapply(levels, function(l) .celladmix_held_gene_sums(private$.counts, cols[labs == l]))
      out <- matrix(out, nrow = length(self$genes()), dimnames = list(self$genes(), levels))
      out
    },

    related_types = function(min_ratio = 0.5) {
      # How closely the annotation's types are related, and what the fit
      # moved between them: an annotation finer than the expression it can
      # resolve makes related types remove each other's markers. One row
      # per ordered pair of the audit's types (owner, other): tv_distance
      # between the two pseudobulk profiles (total variation, 0 identical
      # to 1 disjoint); n_owned, the genes the owner owns (highest counts
      # per million among the types); n_shared, those of them the other
      # type expresses at min_ratio of the owner's level or more;
      # shared_share_of_other, the share of the other type's molecules in
      # those genes; attributed_molecules and attributed_share_of_other,
      # what the fit attributed to the owner as a source in the other
      # type's cells (summed over the other's finer labels when the fit
      # used program_types). A large shared share with a small distance
      # marks a pair the annotation does not resolve.
      counts <- private$.counts
      col_type <- as.character(private$.cell_types[self$cells()])
      types <- sort(unique(col_type[!is.na(col_type)]))
      sums <- lapply(types, function(t) as.numeric(.celladmix_held_gene_sums(counts, which(col_type == t))))
      prof <- vapply(sums, function(v) v / max(sum(v), 1), numeric(length(self$genes())))
      prof <- matrix(prof, ncol = length(types))
      totals <- vapply(sums, sum, numeric(1))
      owner <- max.col(prof, ties.method = "first")
      attributed <- list()
      for (i in seq_len(nrow(self$pairs))) {
        tg <- self$pairs$target[[i]]
        grp <- private$.group_of[[tg]] %||% tg
        key <- paste(self$pairs$source[[i]], grp, sep = "\r")
        attributed[[key]] <- (attributed[[key]] %||% 0) + self$pairs$removed_molecules_expected[[i]]
      }
      rows <- list()
      for (a in seq_along(types)) {
        owned <- which(owner == a)
        for (o in seq_along(types)) {
          if (o == a) next
          shared <- owned[prof[owned, o] >= min_ratio * prof[owned, a]]
          moved <- attributed[[paste(types[[a]], types[[o]], sep = "\r")]] %||% 0
          rows[[length(rows) + 1]] <- data.frame(
            owner = types[[a]], other = types[[o]],
            tv_distance = 0.5 * sum(abs(prof[, a] - prof[, o])),
            n_owned = length(owned), n_shared = length(shared),
            shared_share_of_other = sum(prof[shared, o]),
            attributed_molecules = moved,
            attributed_share_of_other = moved / max(totals[[o]], 1),
            stringsAsFactors = FALSE)
        }
      }
      out <- do.call(rbind, rows)
      out <- out[order(-out$shared_share_of_other), , drop = FALSE]
      rownames(out) <- NULL
      out
    },

    expectation = function(target) {
      # The model's expectation per cell and gene for the cells of one
      # target type, in molecules, as dense matrices (cells x genes): own
      # (the cell's expression programs), admixed (a list by source type),
      # ambient, induced (a list by source type, only sources with induced
      # genes) and floor (the uniform floor), with cells the column
      # indices of the cells and totals their molecule counts.
      if (!is.null(private$.expectations[[target]])) {
        return(private$.expectations[[target]])
      }
      comp <- private$.components
      if (is.null(comp) || is.null(comp$programs[[target]])) {
        stop("no fitted pairs into ", target)
      }
      n_genes <- length(self$genes())
      cols <- comp$cells_of[[target]]
      totals <- private$.cell_totals(cols)
      cell_ids <- self$cells()[cols]
      own <- (comp$weights[[target]] %*% comp$programs[[target]]) * totals
      admixed <- list(); induced <- list()
      for (key in names(comp$pair_profile)) {
        st <- comp$pair_st[[key]]
        if (st[[2]] != target) next
        d <- private$.composition[private$.composition$source == st[[1]] &
          private$.composition$target == target, , drop = FALSE]
        idx <- match(cell_ids, as.character(d$cell_id))
        alpha <- d$contamination[idx]; alpha[is.na(alpha)] <- 0
        admixed[[st[[1]]]] <- outer(alpha * totals, comp$pair_profile[[key]])
        mi <- comp$pair_induced_profile[[key]]
        if (sum(mi) > 0) {
          ind <- d$induced[idx]; ind[is.na(ind)] <- 0
          induced[[st[[1]]]] <- outer(ind * totals, mi)
        }
      }
      amb <- comp$ambient_profile[[target]]
      if (is.null(amb)) amb <- rep(0, n_genes)
      ambient <- outer(comp$ambient_scale[cols] * totals, amb)
      floor <- matrix(comp$floor_total / n_genes, nrow = length(cols), ncol = n_genes) * totals
      out <- list(cells = cols, totals = totals, own = own, admixed = admixed,
        ambient = ambient, induced = induced, floor = floor)
      private$.expectations[[target]] <- out
      out
    },

    detect_responses = function(source = NULL, target = NULL, z_min = 6,
                                min_share = 0, n_iter = 200L,
                                kernels = c("contact", "both"),
                                range_um = c(20, 60), own = c("fitted", "type"),
                                flag_z = 3, cell_area = NULL,
                                num_threads = NULL, verbose = TRUE) {
      # Detect associations between the presence of neighboring cell types
      # and the expression of a target type, on the fitted expectation: for
      # each target type (or target) and gene, the target cells' counts
      # regressed, as a Poisson model with non-negative scales, on the
      # cell's own expectation, the admixed expectation of every source the
      # fit carries for the type, each with its own free per-gene scale,
      # and, for every other labeled type, the number of its cells among
      # the cell's nearest neighbors (the exposure count); the ambient
      # expectation and the floor are held fixed and the fit's induced
      # terms are left out, so the test reads the response from the counts
      # (screen_flagged says what the screen made of the gene). The free
      # admixed scales absorb an error of a source profile and a remainder
      # of admixture the fit left in the cells, which follows that source's
      # neighbors; with every type's neighbors in one regression, such a
      # remainder is not credited to another type that happens to sit near
      # the source. The fit's admixed profiles are zeroed on the genes the
      # target's group owns and on the genes contested between groups;
      # here each source's admixed expectation is extended to every gene
      # its profile leaves at zero that the source expresses on its own
      # (at least a tenth of the target's rate, measured in cells away
      # from each other), so that admixture on genes both types express,
      # which the fit never removes, is not read as a response. The free
      # scale also absorbs a response proportional to a source's dose on
      # genes that source carries. Each row is a
      # neighboring type (source), target and gene: the type's rate per
      # neighbor and its z, called when the z reaches z_min and the
      # molecules the type's terms explain make at least min_share of the
      # gene's content. joint_z tests all neighboring types together (a
      # Wald test over every neighbor term except those of the gene's
      # owner, the type with the highest rate, whose association with its
      # own gene cannot be told from admixture), as a z of equal tail
      # probability; joint_called marks a gene associated with the
      # neighborhood, including where types that co-occur share the
      # association and none reaches z_min alone. With kernels "both" each
      # type also enters with its cells between range_um[1] and
      # range_um[2] micrometers of the cell per 1000 square micrometers,
      # so that a response to cells beyond the nearest neighbors loads on
      # it; the table then carries range_rate, range_se, range_z and
      # range_share (the range term's share of the type's response), and a
      # gene is called for a type on either term's z. own chooses the
      # cell's own expectation: "fitted", the cell's expression programs
      # as the fit weighted them, which take up any expression they span,
      # an exposure-linked state included; or "type", the type's pooled
      # own profile scaled by each cell's own amount, so that only the
      # cell's size and its type's profile are accounted for and every
      # expression that follows the neighbors is left to the neighbor
      # terms. The regression runs in the C++ core on num_threads threads
      # (by default those the fit was given), gene by gene from each gene's
      # nonzero counts, with every expectation term in low-rank form (the
      # cell's program weights or admixed amount times the programs or the
      # pair profile), so that no cells-by-genes matrix is formed. Two
      # caveats say what else an association may be: n_sources counts the
      # neighboring types the gene rises with in the target at flag_z, and
      # several_sources marks three or more, where no single type accounts
      # for the association, as with a regional state or a response acting
      # beyond the nearest neighbors; source_level_ratio is the neighboring
      # type's pooled rate of the gene over the target's, and
      # source_carries_gene marks a ratio of 2 or more, where the
      # association may be admixture the fit left in the cells. The two
      # marks are set only on rows whose z reaches flag_z, and caveats
      # names them in words ("several sources", "source carries the gene").
      # cell_area, the cells' areas named by cell id (e.g. the cell_area
      # column of the dataset's controls()), adds a term proportional to
      # each cell's area, with its own free per-gene scale, beside the own
      # expectation, which follows the cell's molecule count: expression
      # that scales with the cell's area rather than with its molecules, as
      # the bundles' negative-control probes do, then loads on that term
      # (area_fit, the molecules it explains) and not on the neighbors of
      # cells whose area follows their neighborhood.
      kernels <- match.arg(kernels)
      own <- match.arg(own)
      comp <- private$.components
      if (is.null(comp)) stop("the model carries no fitted components")
      expo <- private$.exposure()
      both <- kernels == "both"
      if (both) dens <- private$.range(range_um)
      counts <- self$counts()
      pos <- match(colnames(counts), as.character(comp$cell_table$cell_id))
      genes <- rownames(counts)
      flagged <- if (nrow(self$induced)) paste(self$induced$source, self$induced$target,
        self$induced$gene) else character()
      col_type <- as.character(private$.cell_types[colnames(counts)])
      types <- expo$types
      labeled <- types[vapply(types, function(x) any(col_type == x, na.rm = TRUE), logical(1))]
      sums <- vapply(labeled, function(x) Matrix::rowSums(counts[, which(col_type == x), drop = FALSE]),
        numeric(length(genes)))
      sums <- matrix(sums, ncol = length(labeled))
      type_rates <- sweep(sums, 2, pmax(colSums(sums), 1), "/")
      colnames(type_rates) <- labeled
      owner <- labeled[max.col(type_rates, ties.method = "first")]
      threads <- if (is.null(num_threads)) private$.num_threads else as.integer(num_threads)
      gene_group <- match(owner, types) - 1L
      rows <- list()
      for (t in names(comp$cells_of)) {
        if (!is.null(target) && t != target) next
        design <- private$.association_design(t, own = own, kernels = kernels, range_um = range_um,
          cell_area = cell_area)
        cols <- design$cols; srcs <- design$sources; C <- design$covariates
        names_x <- design$names_x; names_k <- design$names_k
        if (!length(names_x)) next
        t0 <- Sys.time()
        fit <- .celladmix_fit_association_terms(design$counts, design$terms, design$fixed, C,
          covariate_group = match(names_x, types) - 1L, gene_group = gene_group, n_iter = n_iter,
          num_threads = threads)
        K <- length(design$terms)
        if (verbose) {
          message(sprintf("[detect_responses] %s: %d cells, %d admixed terms, %d neighbor terms, %.0fs",
            t, length(cols), length(srcs), ncol(C), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
        }
        b <- fit$coef[K + seq_len(ncol(C)), , drop = FALSE]
        b_se <- fit$se[K + seq_len(ncol(C)), , drop = FALSE]
        z <- ifelse(b_se > 0, b / b_se, NA_real_)
        response <- b * fit$covariate_totals
        observed <- fit$observed
        joint_stat <- fit$joint_stat; joint_df <- fit$joint_df; joint_response <- fit$joint_response
        p_joint <- ifelse(joint_df > 0, stats::pchisq(joint_stat, pmax(joint_df, 1), lower.tail = FALSE), 1)
        joint_z <- stats::qnorm(pmin(pmax(p_joint, 1e-300), 1), lower.tail = FALSE)
        joint_called <- joint_df > 0 & joint_z >= z_min & joint_response / pmax(observed, 1e-9) >= min_share
        # the neighboring types each gene rises with, on either term
        z_hit <- !is.na(z) & z >= flag_z
        n_sources <- colSums(rowsum(z_hit * 1, names_x) > 0)
        for (x in unique(names_x)) {
          if (!is.null(source) && x != source) next
          ic <- which(names_x == x & names_k == "contact")
          ir <- which(names_x == x & names_k == "range")
          k_adm <- match(x, srcs)
          exposed <- if (length(ic)) mean(C[, ic] > 0) else NA_real_
          mean_nb <- if (length(ic)) mean(C[, ic]) else NA_real_
          r_c <- if (length(ic)) response[ic, ] else rep(0, length(genes))
          r_r <- if (length(ir)) response[ir, ] else rep(0, length(genes))
          total <- r_c + r_r
          share <- total / pmax(observed, 1e-9)
          z_c <- if (length(ic)) z[ic, ] else rep(NA_real_, length(genes))
          row <- data.frame(source = x, target = t, gene = genes, observed = observed,
            own_fit = fit$coef[1, ] * fit$term_totals[1, ],
            admixed_fit = if (is.na(k_adm)) 0 else fit$coef[1 + k_adm, ] * fit$term_totals[1 + k_adm, ],
            contact_rate = if (length(ic)) b[ic, ] else 0,
            contact_se = if (length(ic)) b_se[ic, ] else NA_real_, z = z_c,
            response_molecules = total, response_share = share,
            n_cells = length(cols), exposed_fraction = exposed, mean_neighbors = mean_nb,
            screen_flagged = paste(x, t, genes) %in% flagged, stringsAsFactors = FALSE)
          if (!is.null(cell_area)) row$area_fit <- fit$coef[K, ] * fit$term_totals[K, ]
          significant <- !is.na(z_c) & z_c >= z_min
          if (both) {
            z_r <- if (length(ir)) z[ir, ] else rep(NA_real_, length(genes))
            row$range_rate <- if (length(ir)) b[ir, ] else 0
            row$range_se <- if (length(ir)) b_se[ir, ] else NA_real_
            row$range_z <- z_r
            row$range_share <- r_r / pmax(total, 1e-9)
            row$range_in_um <- range_um[[1]]; row$range_out_um <- range_um[[2]]
            significant <- significant | (!is.na(z_r) & z_r >= z_min)
          }
          row$called <- significant & share >= min_share
          row$owner <- owner
          row$joint_z <- joint_z
          row$joint_called <- joint_called
          at_flag <- !is.na(z_c) & z_c >= flag_z
          if (both) at_flag <- at_flag | (!is.na(row$range_z) & row$range_z >= flag_z)
          ratio <- if (x %in% labeled && t %in% labeled) type_rates[, x] / pmax(type_rates[, t], 1e-12) else
            rep(NA_real_, length(genes))
          several <- at_flag & n_sources >= .celladmix_several_sources
          carries <- at_flag & !is.na(ratio) & ratio >= .celladmix_source_level_ratio
          row$n_sources <- as.integer(n_sources)
          row$source_level_ratio <- ratio
          row$several_sources <- several
          row$source_carries_gene <- carries
          row$caveats <- ifelse(several & carries, "several sources; source carries the gene",
            ifelse(several, "several sources", ifelse(carries, "source carries the gene", "")))
          rows[[length(rows) + 1]] <- row
        }
      }
      out <- do.call(rbind, rows)
      rownames(out) <- NULL
      out
    },

    retain_responses = function(responses) {
      # Keep the called responses: for each called neighboring type, target
      # and gene in responses (a table from detect_responses), the response
      # molecules in every target cell - the fitted rate per neighbor times
      # the cell's count of that type among its nearest neighbors (and the
      # range term likewise) - are taken out of the cell's removal of that
      # gene, and nothing else changes. Returns a new model whose
      # corrections carry the retained responses; the removal without
      # retention is unchanged.
      called <- if ("called" %in% names(responses)) responses[responses$called, , drop = FALSE] else responses
      comp <- private$.components
      counts <- private$.counts
      removed <- self$removed(TRUE)
      genes <- self$genes()
      expo <- private$.exposure()
      pos <- match(self$cells(), as.character(comp$cell_table$cell_id))
      with_range <- "range_rate" %in% names(called)
      if (nrow(called)) {
        for (key in unique(paste(called$source, called$target, sep = " -> "))) {
          rows <- called[paste(called$source, called$target, sep = " -> ") == key, , drop = FALSE]
          s <- rows$source[[1]]; t <- rows$target[[1]]
          if (is.null(comp$cells_of[[t]]) || !(s %in% expo$types)) next
          cols <- comp$cells_of[[t]]
          contact <- as.numeric(expo$counts[pos[cols], s])
          if (with_range) {
            dens <- private$.range(c(rows$range_in_um[[1]], rows$range_out_um[[1]]))
            at_range <- as.numeric(dens$counts[pos[cols], s])
          }
          # where the genes of the called rows lie among the entries of the
          # target cells: taken for some genes at a time, so that the table
          # of positions (genes by target cells) stays small whatever the
          # number of called genes and target cells
          row_genes <- match(rows$gene, genes)
          known <- which(!is.na(row_genes))
          at_a_time <- .celladmix_position_genes(length(cols))
          for (first in seq(1L, by = at_a_time, length.out = ceiling(length(known) / at_a_time))) {
            taken <- known[first:min(first + at_a_time - 1L, length(known))]
            where <- .celladmix_held_entry_positions(counts, row_genes[taken], cols, private$.num_threads)
            for (j in seq_along(taken)) {
              i <- taken[[j]]
              response <- rows$contact_rate[[i]] * contact
              if (with_range) response <- response + rows$range_rate[[i]] * at_range
              idx <- where[j, ]
              ok <- idx > 0
              removed[idx[ok]] <- pmax(removed[idx[ok]] - response[ok], 0)
            }
          }
        }
      }
      model <- CellAdmixGenerativeModel$new(
        counts = counts, removal = .celladmix_removal_with(private$.removal, removed),
        pairs = self$pairs, induced = self$induced, composition = private$.composition,
        n_programs = self$n_programs, whole_cell_profiles = self$whole_cell_profiles,
        init = self$init, cell_types = private$.cell_types, components = comp,
        close_types = self$close_types, group_of = private$.group_of, num_threads = private$.num_threads)
      model$retained_responses <- called
      model
    },

    realize = function(fit, name = "generative", seed = 0L, retain_induced = TRUE,
                       removal_file = TRUE, num_threads = NULL) {
      # A molecule-level correction: the model's removal in every cell and
      # gene, rounded stochastically, drawn at random from the cell's
      # molecules of that gene and written as a corrected store under the
      # fit's run (corrected/<name>, the layout of the factor-based cleanup)
      # by the native writer. fit is the NMF fit the audit was built from.
      # Within one gene in one cell nothing tells a transferred molecule
      # from an own one on stacked pairs, and position adds under a point
      # of precision on lateral ones, so the draw is random: per cell and
      # gene, from a generator keyed by the seed, the cell id and the gene
      # name, the amount is rounded and the molecules are taken in the
      # order of the run's molecule file, so that the same seed gives the
      # same corrected run on any number of threads (num_threads, by
      # default those of the fit). The run is read by row groups; the
      # counts and the removal are read where the model holds them, in the
      # core. removal_file writes the corrected run's removal file as a
      # fit's $correct() does. The run's manifest names the draw
      # (run$realization_draw) and its seed.
      counts <- private$.counts
      if (!.celladmix_is_core_counts(counts)) counts <- .celladmix_matrix_core_counts(counts)
      name <- .celladmix_clean_name(name, "correction")
      out_dir <- file.path(fit$run$paths$corrected_dir, name)
      run <- .celladmix_make_run_object(
        .celladmix_realize_run(fit$run$path, out_dir, .celladmix_core_ptr(counts),
          .celladmix_removal_ptr(private$.removal), retain_induced = retain_induced, seed = seed,
          removal_file = removal_file, num_threads = num_threads %||% private$.num_threads),
        class = "celladmix_correction_run")
      CellAdmixCorrection$new(name, fit, NULL, run,
        params = list(realization = TRUE, seed = seed, retain_induced = retain_induced))
    },

    removal = function(retain_induced = TRUE) {
      # The model's removal as a genes x cells matrix (fractional
      # molecules), built at each call.
      out <- private$.pattern_matrix()
      out@x <- self$removed(retain_induced)
      out
    },

    type_totals = function(retain_induced = TRUE, removed = TRUE) {
      # Per cell type (the audit's types) the molecules and the removed
      # molecules per gene: a list with `molecules` and `removed`, genes x
      # types matrices; the material of the collection's removed shares and
      # divergence. The molecules are sums over the counts where the model
      # holds them; the removed molecules are summed over the removal as a
      # sparse matrix, built for the call. With removed = FALSE only the
      # molecules are returned, and no matrix is built.
      ct <- private$.cell_types[self$cells()]
      types <- sort(unique(ct[!is.na(ct)]))
      dn <- list(self$genes(), types)
      mol <- sapply(types, function(t) .celladmix_held_gene_sums(private$.counts, which(!is.na(ct) & ct == t)))
      molecules <- matrix(mol, nrow = length(self$genes()), dimnames = dn)
      if (!isTRUE(removed)) return(list(molecules = molecules))
      removal <- self$removal(retain_induced)
      rem <- sapply(types, function(t) Matrix::rowSums(removal[, which(!is.na(ct) & ct == t), drop = FALSE]))
      list(molecules = molecules,
        removed = matrix(rem, nrow = length(self$genes()), dimnames = dn))
    },

    cell_summary = function(retain_induced = TRUE) {
      # Molecule removal per cell: cell_id, cell_type (the audit's type),
      # label (the label the fit used as the target: the finer label when
      # the fit used program_types, else the type), n_molecules_before,
      # n_molecules_after, n_removed, fraction_removed, main_source (the
      # source type to which the fit attributed the largest share of the
      # cell's molecules) and main_source_fraction (that share). With
      # retain_induced = FALSE the removal counts the induced share too.
      # The removed fraction is the quantity to inspect for cells the
      # correction cannot be relied on: a cell most of whose molecules are
      # removed is mostly foreign material, whether it is labeled wrongly
      # or is a correctly labeled cell overrun by its neighbors, and the
      # fit cannot tell the two apart. Such cells make a second mode at
      # the high end of a type's distribution (plot_removed_fraction())
      # and are better excluded from downstream comparisons than relabeled.
      private$.cell_summary(retain_induced)
    },

    plot_removed_fraction = function(retain_induced = TRUE, ...) {
      # The distribution of the fraction of molecules removed per cell, one
      # density per cell type (by = "label" for the fit's finer labels)
      # with its median and mean; see celladmix_plot_removed_fraction().
      celladmix_plot_removed_fraction(self$cell_summary(retain_induced), ...)
    },

    composition = function(source = NULL, target = NULL) {
      d <- private$.composition
      if (!is.null(source)) d <- d[d$source == source, , drop = FALSE]
      if (!is.null(target)) d <- d[d$target == target, , drop = FALSE]
      rownames(d) <- NULL
      d
    },

    correct = function(name = "generative", retain_induced = TRUE) {
      # Derive a correction from the fitted model, without refitting. With
      # retain_induced = FALSE the induced share of each count is removed
      # along with the contamination and ambient shares.
      # The correction holds the model and builds no matrix: its
      # cell_summary() is taken from sums in the core, and its counts()
      # builds the matrix of corrected counts when asked.
      CellAdmixGenerativeCorrection$new(name = name,
        rules = data.frame(source_cell_type = self$pairs$source,
          target_cell_type = self$pairs$target, stringsAsFactors = FALSE),
        retained_induced = retain_induced,
        cell_types = private$.cell_types,
        cell_summary = private$.cell_summary(retain_induced), model = self)
    },

    write_corrected_counts = function(path, retain_induced = TRUE, rows_per_group = 2^20) {
      # Write the corrected counts to one Parquet file, row group by row
      # group, without building their matrix: one row per nonzero count,
      # cell after cell, with cell_idx and gene_idx (positions among the
      # cells and genes, from 0), cell_id, count (before the correction)
      # and corrected; a cell without counts has one row with empty
      # gene_idx, count and corrected. The gene names are stored in the
      # footer of the file. celladmix_read_corrected_counts() reads it
      # back. Returns the path.
      counts <- private$.counts
      in_core <- .celladmix_is_core_counts(counts)
      .Call("_cellAdmixCore_celladmix_write_corrected_counts", .celladmix_removal_ptr(private$.removal),
        isTRUE(retain_induced), path.expand(as.character(path)[[1]]), as.numeric(rows_per_group),
        if (in_core) .celladmix_core_ptr(counts) else NULL,
        if (in_core) integer(0) else counts@p, if (in_core) integer(0) else counts@i,
        if (in_core) numeric(0) else counts@x,
        if (in_core) character(0) else rownames(counts), if (in_core) character(0) else colnames(counts),
        PACKAGE = "cellAdmixCore")
      invisible(path)
    },

    corrected_counts = function(retain_induced = TRUE) {
      # The corrected counts as a new sparse matrix (genes x cells): in
      # every cell and gene the count less the removal, never below zero.
      corrected <- private$.pattern_matrix()
      corrected@x <- pmax(corrected@x - self$removed(retain_induced), 0)
      corrected
    },

    print = function(...) {
      cat("cellAdmix generative model\n")
      cat("  pairs:", nrow(self$pairs), "\n")
      cat("  induced genes retained:", nrow(self$induced), "\n")
      # (a model read from a file without its removal, or a released one, says so here and stops at the
      # first use of the removal)
      cat("  removed molecules (expected):",
        if (.celladmix_removal_available(private$.removal)) {
          format(round(.celladmix_removal_total(private$.removal, TRUE)), big.mark = ",")
        } else if (isTRUE(private$.removal$env$released)) {
          "released with model$release()"
        } else {
          "not stored with this model (model$for_saving() before saveRDS() stores the removal)"
        }, "\n")
      cat("  initialization:", self$init, "\n")
      invisible(self)
    }
  ),
  private = list(.counts = NULL, .removal = NULL,
    .composition = NULL, .cell_types = NULL, .components = NULL, .group_of = NULL,
    .expectations = NULL, .exposure_cache = NULL, .range_cache = NULL, .owner_labels = NULL,
    .num_threads = 1L,
    # The counts as a sparse matrix whose slots a removal or a correction
    # replaces: the matrix kept with the counts when one was built, else a
    # matrix built for this use and not kept.
    .pattern_matrix = function() {
      counts <- private$.counts
      if (!.celladmix_is_core_counts(counts)) return(counts)
      # The removal is aligned with the entries of the counts in the core,
      # cell after cell: the matrix kept with the counts serves when it
      # holds the same cells and genes in the same order, and otherwise the
      # matrix is made from the entries in the core themselves (without
      # reading the run again).
      m <- counts$env$matrix
      if (!is.null(m) && identical(colnames(m), counts$cells) && identical(rownames(m), counts$genes) &&
          length(m@x) == counts$n_entries) {
        return(m)
      }
      .celladmix_core_matrix(counts)
    },
    # Molecules of each of the given cells (positions among the cells).
    .cell_totals = function(cols) {
      counts <- private$.counts
      if (!.celladmix_is_core_counts(counts)) {
        return(as.numeric(Matrix::colSums(counts[, cols, drop = FALSE])))
      }
      as.numeric(.celladmix_held_totals(counts)[cols])
    },
    # The inputs of the association test for one target type: the target
    # cells' columns and counts (genes x cells), the expectation terms in
    # low-rank form as list(cell_factors, gene_loadings) with the own term
    # first and one admixed term per source, the fixed background (ambient
    # and floor) in the same form, the sources, and the neighbor covariates
    # with their types and kinds. Multiplied out, the terms equal
    # expectation()'s matrices, the admixed ones extended to every gene the
    # pair profile leaves at zero that the source expresses.
    .association_design = function(t, own = "fitted", kernels = "contact", range_um = c(20, 60),
                                   cell_area = NULL) {
      comp <- private$.components
      expo <- private$.exposure()
      both <- kernels == "both"
      if (both) dens <- private$.range(range_um)
      counts <- self$counts()
      pos <- match(colnames(counts), as.character(comp$cell_table$cell_id))
      col_type <- as.character(private$.cell_types[colnames(counts)])
      types <- expo$types
      rate <- function(cols) {
        x <- Matrix::rowSums(counts[, cols, drop = FALSE])
        x / max(sum(x), 1)
      }
      cols <- comp$cells_of[[t]]
      p <- pos[cols]
      sub <- counts[, cols, drop = FALSE]
      totals <- as.numeric(Matrix::colSums(sub))
      cell_ids <- colnames(counts)[cols]
      W <- comp$weights[[t]] * totals
      F <- comp$programs[[t]]
      terms <- if (own == "fitted") {
        list(list(cell_factors = W, gene_loadings = F))
      } else {
        col <- as.numeric(colSums(W) %*% F)
        list(list(cell_factors = matrix(as.numeric(W %*% rowSums(F)), ncol = 1),
          gene_loadings = matrix(col / max(sum(col), 1e-12), nrow = 1)))
      }
      t_group <- private$.group_of[[t]] %||% t    # the audit type the target's cells belong to
      srcs <- character()
      for (key in names(comp$pair_profile)) {
        st <- comp$pair_st[[key]]
        if (st[[2]] != t) next
        s <- st[[1]]
        srcs <- c(srcs, s)
        psi <- comp$pair_profile[[key]]
        d <- private$.composition[private$.composition$source == s & private$.composition$target == t, , drop = FALSE]
        alpha <- d$contamination[match(cell_ids, as.character(d$cell_id))]
        alpha[is.na(alpha)] <- 0
        loading <- psi
        s_cols <- which(col_type == s)
        s_far <- s_cols[expo$counts[pos[s_cols], t_group] == 0]
        t_far <- cols[expo$counts[p, s] == 0]
        if (length(s_far) >= 50 && length(t_far) >= 50 && sum(psi) > 0) {
          r_s <- rate(s_far); r_t <- rate(t_far)
          shared <- psi <= 0 & r_s > 0 & r_s >= .celladmix_shared_min * r_t
          if (any(shared)) loading[shared] <- r_s[shared]
        }
        terms[[length(terms) + 1]] <- list(cell_factors = matrix(alpha * totals, ncol = 1),
          gene_loadings = matrix(loading, nrow = 1))
      }
      if (!is.null(cell_area)) {
        # the cell's area times the gene's molecules per unit of area
        area <- as.numeric(cell_area[cell_ids])
        if (any(!is.finite(area))) stop(sprintf("cell_area lacks %d of the %s cells", sum(!is.finite(area)), t))
        terms[[length(terms) + 1]] <- list(cell_factors = matrix(area, ncol = 1),
          gene_loadings = matrix(as.numeric(Matrix::rowSums(sub)) / max(sum(area), 1e-12), nrow = 1))
      }
      n_genes <- nrow(counts)
      amb <- comp$ambient_profile[[t]]
      if (is.null(amb)) amb <- rep(0, n_genes)
      fixed <- list(cell_factors = cbind(comp$ambient_scale[cols] * totals, totals),
        gene_loadings = rbind(amb, rep(comp$floor_total / n_genes, n_genes)))
      names_x <- character(); names_k <- character(); C <- list()
      for (x in setdiff(types, t)) {
        vals <- list(contact = as.numeric(expo$counts[p, x]))
        if (both) vals$range <- as.numeric(dens$counts[p, x])
        for (kind in names(vals)) {
          if (sum(vals[[kind]]) > 0) {
            names_x <- c(names_x, x); names_k <- c(names_k, kind)
            C[[length(C) + 1]] <- vals[[kind]]
          }
        }
      }
      C <- if (length(C)) do.call(cbind, C) else matrix(0, length(cols), 0)
      list(cols = cols, counts = sub, terms = terms, fixed = fixed, sources = srcs,
        names_x = names_x, names_k = names_k, covariates = C)
    },

    # the per-cell removal summary for one of the two removals
    .cell_summary = function(retain_induced = TRUE) {
      counts <- private$.counts
      cells <- .celladmix_held_cells(counts)
      n_cells <- length(cells)
      # per cell the molecules before, and the removal summed over the
      # cell's entries in their order (in the core, on the fit's threads)
      before <- as.numeric(.celladmix_held_totals(counts))
      taken <- .celladmix_removal_cell_sums(private$.removal, retain_induced, private$.num_threads)
      taken <- pmin(pmax(taken, 0), before)
      cell_type <- as.character(private$.cell_types[cells])
      label <- cell_type
      main_source <- rep(NA_character_, n_cells)
      main_fraction <- rep(NA_real_, n_cells)
      comp <- private$.composition
      if (!is.null(comp) && nrow(comp)) {
        comp_cells <- as.character(comp$cell_id)
        first <- !duplicated(comp_cells)
        idx <- match(comp_cells[first], cells)
        ok <- !is.na(idx)
        label[idx[ok]] <- as.character(comp$target[first][ok])
        ord <- order(comp$contamination, decreasing = TRUE)
        top <- ord[!duplicated(comp_cells[ord])]
        idx <- match(comp_cells[top], cells)
        ok <- !is.na(idx)
        main_source[idx[ok]] <- as.character(comp$source[top][ok])
        main_fraction[idx[ok]] <- as.numeric(comp$contamination[top][ok])
      }
      data.frame(cell_id = cells, cell_type = cell_type, label = label,
        n_molecules_before = before, n_molecules_after = before - taken,
        n_removed = taken,
        fraction_removed = ifelse(before > 0, taken / pmax(before, 1e-12), 0),
        main_source = main_source, main_source_fraction = main_fraction,
        stringsAsFactors = FALSE)
    },
    # the exposure counts (source cells among the nearest neighbors) per
    # cell of the cell table, cached
    .exposure = function() {
      if (is.null(private$.exposure_cache)) {
        comp <- private$.components
        private$.exposure_cache <- .celladmix_source_exposure_counts(
          comp$cell_table, comp$annotation, comp$neighbor_k)
      }
      private$.exposure_cache
    },
    # source cells between range_um[1] and range_um[2] micrometers per 1000
    # square micrometers, per cell of the cell table, cached per range
    .range = function(range_um) {
      key <- paste(range_um, collapse = "-")
      if (is.null(private$.range_cache[[key]])) {
        comp <- private$.components
        if (is.null(private$.range_cache)) private$.range_cache <- list()
        private$.range_cache[[key]] <- .celladmix_source_range_density(
          comp$cell_table, comp$annotation, range_um[[1]], range_um[[2]])
      }
      private$.range_cache[[key]]
    })
)

# Per (cell, gene) removal amounts as a list of cell_ids, genes and amounts
# from a fitted generative model or a list with a genes x cells matrix
# `removed` (dimnames: genes, cells).
.celladmix_removal_amounts <- function(source, retain_induced = TRUE) {
  m <- if (inherits(source, "CellAdmixGenerativeModel")) {
    source$removal(retain_induced = retain_induced)
  } else if (is.list(source) && !is.null(source$removed)) {
    source$removed
  } else {
    stop("cap must be a fitted generative model or a list with a matrix `removed`")
  }
  m <- methods::as(m, "TsparseMatrix")
  ok <- m@x > 0
  list(cell_ids = colnames(m)[m@j[ok] + 1L], genes = rownames(m)[m@i[ok] + 1L],
    amounts = as.numeric(m@x[ok]))
}

# Target-owned genes enter a source's admixed expectation in detection when
# the source expresses them at least at this fraction of the target's rate.
.celladmix_shared_min <- 0.1

# The caveats of the association test, checked on simulated sections with
# planted contact, range and regional responses: a gene rising with this
# many neighboring types or more, and a neighboring type carrying the gene
# at this multiple of the target's rate or more.
.celladmix_several_sources <- 3
.celladmix_source_level_ratio <- 2

#' Generative Admixture Correction
#'
#' Corrected counts derived from a fitted generative model by
#' `model$correct()`; accepted by `audit$evaluate()`.
#' @export
CellAdmixGenerativeCorrection <- R6::R6Class(
  "CellAdmixGenerativeCorrection",
  public = list(
    name = NULL,
    rules = NULL,
    retained_induced = NULL,
    # the model that made the correction, for its outputs
    model = NULL,

    initialize = function(name, rules, retained_induced,
                          cell_types = NULL, cell_summary = NULL, model = NULL) {
      # The correction holds the model and no matrix of its own: the
      # corrected counts are the model's counts less its removal, built
      # when counts() asks for them.
      self$name <- name
      self$rules <- rules
      self$retained_induced <- retained_induced
      self$model <- model
      private$.cell_types <- cell_types
      private$.cell_summary <- cell_summary
    },

    counts = function() {
      # The corrected counts as a sparse matrix (genes x cells, fractional
      # values), built at each call and not kept by the correction.
      self$model$corrected_counts(self$retained_induced)
    },

    write_counts = function(path, rows_per_group = 2^20) {
      # Write the corrected counts to one Parquet file by row groups,
      # without building their matrix (see the model's
      # write_corrected_counts()); celladmix_read_corrected_counts() reads
      # the file back. Returns the path.
      self$model$write_corrected_counts(path, retain_induced = self$retained_induced,
        rows_per_group = rows_per_group)
    },

    cell_summary = function() {
      # Molecule removal per cell, as the model's cell_summary() gives it
      # for the removal this correction applied.
      private$.cell_summary
    },

    to_sce = function(responses = NULL) {
      # The correction with the model's per-cell and per-gene results as a
      # SingleCellExperiment; responses (a table from detect_responses()) is
      # stored with its summary. See celladmix_as_sce().
      celladmix_as_sce(self, responses)
    },

    plot_removed_fraction = function(...) {
      # The fraction of molecules this correction removed per cell, as the
      # model's plot_removed_fraction() draws it.
      celladmix_plot_removed_fraction(private$.cell_summary, ...)
    },

    cell_state_umap = function(annotation = NULL, cells_max = 5000L,
                               min_molecules = 10L, min_genes = 5L,
                               n_variable_genes = 1000L, pca_dims = 30L,
                               graph_k = 15L, umap_neighbors = 15L,
                               umap_epochs = 200L,
                               normalization_scale = 5000, seed = 1L,
                               num_threads = 1L) {
      # Cell-state embedding of the corrected counts, matching the other
      # corrections' cell_state_umap.
      m <- self$counts()
      result <- .celladmix_cluster_counts_matrix(
        p = m@p, i = m@i, x = m@x,
        genes = rownames(m), cells = colnames(m),
        min_molecules = min_molecules, min_genes = min_genes,
        cells_max = if (is.null(cells_max)) NA_integer_ else
          as.integer(cells_max),
        n_variable_genes = n_variable_genes, pca_dims = pca_dims,
        graph_k = graph_k, umap_neighbors = umap_neighbors,
        umap_epochs = umap_epochs, num_threads = num_threads,
        normalization_scale = normalization_scale, seed = seed)
      labels <- annotation %||% private$.cell_types
      .celladmix_clustering_frame(result, annotation = labels)
    },

    print = function(...) {
      cat("cellAdmix generative correction\n")
      cat("  pairs:", nrow(self$rules), "\n")
      cat("  induced expression retained:", self$retained_induced, "\n")
      invisible(self)
    }
  ),
  private = list(.cell_types = NULL, .cell_summary = NULL)
)
