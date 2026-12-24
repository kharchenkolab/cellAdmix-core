test_that("audit metric internals behave on planted contamination", {
  genes <- c(paste0("smk", 1:4), paste0("tmk", 1:4), "shared1")
  n_T <- 200; n_S <- 100
  cells <- c(paste0("T", seq_len(n_T)), paste0("S", seq_len(n_S)))
  types <- setNames(c(rep("T", n_T), rep("S", n_S)), cells)
  exposure <- setNames(c(rep(0:4, length.out = n_T), rep(0, n_S)), cells)
  counts <- Matrix::Matrix(0, length(genes), length(cells), sparse = TRUE,
    dimnames = list(genes, cells))
  counts[paste0("tmk", 1:4), types == "T"] <- c(50, 40, 30, 20)
  counts[paste0("smk", 1:4), types == "T"] <- 2
  counts["shared1", ] <- 30
  counts[paste0("smk", 1:4), types == "S"] <- 60
  planted <- counts * 0
  for (g in paste0("smk", 1:4)) {
    planted[g, types == "T"] <- 8 * exposure[types == "T"]
  }
  before <- counts + planted

  T_cells <- names(types)[types == "T"]
  totals <- Matrix::colSums(before)
  bins <- cellAdmixCore:::.celladmix_audit_bins(exposure[T_cells])
  profiles <- cellAdmixCore:::.celladmix_audit_profiles(before, types)
  baseline <- cellAdmixCore:::.celladmix_audit_pseudobulk(before,
    T_cells[exposure[T_cells] == 0])

  pool <- cellAdmixCore:::.celladmix_audit_marker_pool(profiles, "S", baseline,
    n_pool = 4)
  expect_setequal(pool, paste0("smk", 1:4))
  strict <- cellAdmixCore:::.celladmix_audit_pool_strict(
    c(pool, "shared1"), profiles, "S", baseline)
  expect_false("shared1" %in% strict)

  mcount <- cellAdmixCore:::.celladmix_audit_mcount
  rb <- cellAdmixCore:::.celladmix_audit_bin_rates(
    mcount(before, pool, T_cells), totals[T_cells], bins)
  expect_true(all(rb$rate_lo <= rb$rate & rb$rate <= rb$rate_hi))
  det <- cellAdmixCore:::.celladmix_audit_excess(rb)
  expect_lt(det$p, 1e-10)
  expect_equal(det$excess, sum(planted), tolerance = 0.15)

  for (case in list(list(before - planted, 1), list(before, 0),
                    list(before - planted / 2, 0.5))) {
    ra <- cellAdmixCore:::.celladmix_audit_bin_rates(
      mcount(case[[1]], pool, T_cells), totals[T_cells], bins)
    expect_equal(cellAdmixCore:::.celladmix_audit_power(rb, ra), case[[2]],
      tolerance = 0.06)
  }
})

test_that("audit end-to-end detects planted admixture on a grid dataset", {
  set.seed(11)
  n_side <- 18
  spacing <- 30
  cells <- expand.grid(ix = seq_len(n_side), iy = seq_len(n_side))
  cells$cell_id <- sprintf("c%03d", seq_len(nrow(cells)))
  cells$cell_type <- ifelse(cells$ix <= n_side / 2, "A", "B")
  cells$x <- cells$ix * spacing
  cells$y <- cells$iy * spacing

  genes_a <- paste0("a", 1:3); genes_b <- paste0("b", 1:3)
  tx <- list()
  for (i in seq_len(nrow(cells))) {
    ci <- cells[i, ]
    own <- if (ci$cell_type == "A") genes_a else genes_b
    n_own <- 60L
    g <- c(sample(own, n_own, replace = TRUE), rep("h1", 10L))
    # plant A-marker admixture into B cells by proximity to the boundary
    if (ci$cell_type == "B") {
      dist_cols <- ci$ix - n_side / 2
      n_adm <- max(0L, 12L - 6L * (as.integer(dist_cols) - 1L))
      if (n_adm > 0) g <- c(g, sample(genes_a, n_adm, replace = TRUE))
    }
    tx[[i]] <- data.frame(gene = g,
      x = ci$x + stats::runif(length(g), -10, 10),
      y = ci$y + stats::runif(length(g), -10, 10),
      z = 0, cell_id = ci$cell_id, cell_type = ci$cell_type,
      stringsAsFactors = FALSE)
  }
  tx <- do.call(rbind, tx)
  csv_path <- tempfile("audit_grid_", fileext = ".csv")
  utils::write.csv(tx, csv_path, row.names = FALSE)

  ds <- cellAdmix(csv_path, output_dir = tempfile("audit_grid_out_"),
    schema = celladmix_schema(x = "x", y = "y", z = "z", gene = "gene",
      cell = "cell_id", cell_type = "cell_type"),
    annotation = stats::setNames(cells$cell_type, cells$cell_id),
    annotation_name = "manual")
  fit <- ds$fit(rank = 2L, run_id = "audit_grid", ncv_k = 6L, graph_k = 4L,
    nmf_iterations = 20L, nmf_n_runs = 1L, nmf_train_max_rows = 200L,
    num_threads = 2L, seed = 11L)
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  pairs <- audit$pairs()
  expect_true(all(c("source", "target", "excess", "q_value", "detected")
    %in% names(pairs)))
  ab <- pairs[pairs$source == "A" & pairs$target == "B", ]
  expect_equal(nrow(ab), 1L)
  expect_true(ab$detected)
  planted <- sum(tx$cell_type == "B" & tx$gene %in% genes_a)
  expect_gt(ab$excess, 0.5 * planted)
  # every ordered pair of types is either estimated or skipped with a reason
  skipped <- audit$skipped_pairs()
  expect_setequal(c(paste(pairs$source, pairs$target), paste(skipped$source, skipped$target)),
    c("A B", "B A"))
  few <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 1000L)
  expect_equal(NROW(few$pairs()), 0L)
  expect_equal(sort(paste(few$skipped_pairs()$source, few$skipped_pairs()$reason)),
    c("A few target cells", "B few target cells"))
})

test_that("the reference rate uses the largest sufficiently populated neighborhood", {
  set.seed(5)
  n <- 4000
  totals <- rep(100, n)
  # Cells that pass the base zero-neighbor definition can still sit in
  # source-rich surroundings and carry contamination; requiring zero source
  # cells among progressively more neighbors isolates the clean ones.
  z15 <- rep(TRUE, n)
  z60 <- seq_len(n) > 1000
  z240 <- seq_len(n) > 3000
  rate <- ifelse(seq_len(n) <= 1000, 0.03,
    ifelse(seq_len(n) <= 3000, 0.012, 0.005))
  markers <- rpois(n, rate * totals)
  ref <- cellAdmixCore:::.celladmix_audit_reference_rate(markers, totals,
    list(k15 = z15, k60 = z60, k240 = z240))
  expect_identical(ref$kind, "k240")
  expect_lt(ref$rate, 0.008)
  expect_gt(ref$rate_unexposed, ref$rate)

  # Deepest neighborhood underpopulated: fall back to the next level.
  ref2 <- cellAdmixCore:::.celladmix_audit_reference_rate(markers, totals,
    list(k15 = z15, k60 = z60, k240 = seq_len(n) > 3990))
  expect_identical(ref2$kind, "k60")

  # Flat contamination-free profile: reference matches the base rate.
  markers_flat <- rpois(n, 0.01 * totals)
  ref_flat <- cellAdmixCore:::.celladmix_audit_reference_rate(
    markers_flat, totals, list(k15 = z15, k60 = z60, k240 = z240))
  expect_equal(ref_flat$rate, ref_flat$rate_unexposed, tolerance = 0.15)
})

test_that("panel screening excludes disproportionate induced genes", {
  set.seed(7)
  smk <- paste0("smk", 1:10)
  genes <- c(smk, "induced1", "bigch")
  n_T <- 400
  cells <- paste0("T", seq_len(n_T))
  expo <- rep(0:3, length.out = n_T)
  counts <- Matrix::Matrix(0, length(genes), n_T, sparse = TRUE,
    dimnames = list(genes, cells))
  # Transferred material: proportional to the source profile across genes.
  psi <- setNames(c(seq(600, 150, by = -50), 30, 5000), genes)
  for (g in smk) {
    counts[g, ] <- rpois(n_T, 0.02 * psi[[g]] * expo + 1)
  }
  # Induced gene: large exposure-linked excess despite a tiny profile share.
  counts["induced1", ] <- rpois(n_T, 40 * expo + 1)
  # Dominant transfer channel deviating ~30% from the other genes' proportion:
  # within profile uncertainty once it carries the regression, although its
  # counting-noise significance is large.
  counts["bigch", ] <- rpois(n_T, 0.02 * 5000 * expo * 1.3 + 5)
  totals <- Matrix::colSums(counts) + 500
  screen <- function(...) cellAdmixCore:::.celladmix_audit_screen_panel(
    counts, candidates = c("bigch", "induced1", smk),
    T_cells = cells, expo = expo, totals = setNames(totals, cells),
    source_profile = psi, n_pool = 11L, ...)
  screened <- screen()
  expect_true("induced1" %in% screened$induced)
  expect_false("induced1" %in% screened$pool)
  expect_false("bigch" %in% screened$induced)
  expect_setequal(screened$pool, c("bigch", smk))
  st <- screened$induced_stats
  expect_gt(st$fold[st$gene == "induced1"], 4)
  # Without the profile-uncertainty term the large channel's small relative
  # deviation becomes formally significant; the term is what prevents that.
  expect_true("bigch" %in% screen(profile_cv = 0)$induced)
})

test_that("genes below the proportion do not pull the screen's slope down", {
  # Three large channels and many small genes the profile overstates five-fold:
  # a fit weighted by the observed counts would take the small genes' level as
  # the proportion and call the large channels induced.
  set.seed(3)
  n_small <- 100L
  genes <- c(paste0("big", 1:3), paste0("small", seq_len(n_small)))
  psi <- setNames(c(rep(0.2, 3), rep(0.004, n_small)), genes)
  n_cells <- 2000L
  cells <- paste0("c", seq_len(n_cells))
  expo <- setNames(as.numeric(seq_len(n_cells) <= n_cells / 2), cells)
  scale <- 2 * 50000 / n_cells
  rows <- lapply(seq_along(genes), function(g) {
    rpois(n_cells, scale * psi[[g]] * expo * (if (g <= 3) 1 else 0.1) + 0.01)
  })
  counts <- Matrix::Matrix(do.call(rbind, rows), sparse = TRUE,
    dimnames = list(genes, cells))
  totals <- Matrix::colSums(counts) + 100
  screened <- cellAdmixCore:::.celladmix_audit_screen_panel(
    counts, candidates = genes, T_cells = cells, expo = expo,
    totals = setNames(totals, cells), source_profile = psi, n_pool = 20L)
  expect_length(intersect(screened$induced, paste0("big", 1:3)), 0)
})

test_that("the interface profile reflects the bordering source cells", {
  counts <- Matrix::Matrix(c(30000, 10000, 0, 40000), 2, 2, sparse = TRUE,
    dimnames = list(c("g1", "g2"), c("s_near", "s_far")))
  dist_T <- c(s_near = 10, s_far = 500)
  prof <- cellAdmixCore:::.celladmix_audit_interface_profile(
    counts, c("s_near", "s_far"), dist_T)
  expect_equal(prof[["g1"]], 0.75)
  # A sparse near subset widens until enough molecules are available.
  counts2 <- Matrix::Matrix(c(75, 25, 0, 40000), 2, 2, sparse = TRUE,
    dimnames = list(c("g1", "g2"), c("s_near", "s_far")))
  prof2 <- cellAdmixCore:::.celladmix_audit_interface_profile(
    counts2, c("s_near", "s_far"), dist_T)
  expect_lt(prof2[["g1"]], 0.01)
})

# A split grid, A left and B right, with A material planted into B cells
# near the boundary. With shared both types express s0 (half of A's
# molecules, a little more of B's) and twice the A material is planted,
# carrying s0 at A's rate; with response the B cells of the two columns next
# to A express r0, which neither type expresses otherwise.
make_audit_fit <- function(seed = 11L, shared = FALSE, response = FALSE,
                           split_source = FALSE, n_side = 18, induced = FALSE,
                           dataset = FALSE) {
  # induced: the B cells of the two columns next to A carry extra a3 beyond
  # the planted material (16 and 8 molecules), an exposure-linked excess of a
  # source-owned gene out of proportion to A's profile, which the
  # induced-expression screen selects; dataset: return the fitted dataset
  # rather than the fit
  set.seed(seed)
  spacing <- 30
  cells <- expand.grid(ix = seq_len(n_side), iy = seq_len(n_side))
  cells$cell_id <- sprintf("c%03d", seq_len(nrow(cells)))
  cells$cell_type <- ifelse(cells$ix <= n_side / 2, "A", "B")
  cells$x <- cells$ix * spacing; cells$y <- cells$iy * spacing
  genes_a <- paste0("a", 1:3); genes_b <- paste0("b", 1:3)
  tx <- list()
  for (i in seq_len(nrow(cells))) {
    ci <- cells[i, ]
    own <- if (ci$cell_type == "A") genes_a else genes_b
    if (shared) {
      own_p <- if (ci$cell_type == "A") c(rep(0.5 / 3, 3), 0.5) else c(rep(0.15, 3), 0.55)
      g <- c(sample(c(own, "s0"), 60L, replace = TRUE, prob = own_p), rep("h1", 10L))
    } else {
      g <- c(sample(own, 60L, replace = TRUE), rep("h1", 10L))
    }
    if (ci$cell_type == "B") {
      d <- as.integer(ci$ix - n_side / 2) - 1L
      n_adm <- max(0L, 12L - 6L * d)
      if (n_adm > 0) {
        g <- c(g, if (shared) sample(c(genes_a, "s0"), 2L * n_adm, replace = TRUE,
          prob = c(rep(0.5 / 3, 3), 0.5)) else sample(genes_a, n_adm, replace = TRUE))
      }
      if (response) g <- c(g, rep("r0", max(0L, 8L - 4L * d)))
      if (induced) g <- c(g, rep("a3", max(0L, 16L - 8L * d)))
    }
    tx[[i]] <- data.frame(gene = g,
      x = ci$x + stats::runif(length(g), -10, 10),
      y = ci$y + stats::runif(length(g), -10, 10),
      z = 0, cell_id = ci$cell_id, cell_type = ci$cell_type,
      stringsAsFactors = FALSE)
  }
  tx <- do.call(rbind, tx)
  csv_path <- tempfile("audit_fx_", fileext = ".csv")
  utils::write.csv(tx, csv_path, row.names = FALSE)
  labels <- cells$cell_type
  if (split_source) {
    # two labels for the A cells, assigned at random: two source types with the same expression
    is_a <- cells$cell_type == "A"
    labels[is_a] <- ifelse(stats::runif(sum(is_a)) < 0.5, "A 1", "A 2")
  }
  ds <- cellAdmix(csv_path, output_dir = tempfile("audit_fx_out_"),
    schema = celladmix_schema(x = "x", y = "y", z = "z", gene = "gene",
      cell = "cell_id", cell_type = "cell_type"),
    annotation = stats::setNames(labels, cells$cell_id),
    annotation_name = "manual")
  fit <- ds$fit(rank = 2L, run_id = "audit_fx", ncv_k = 6L, graph_k = 4L,
    nmf_iterations = 20L, nmf_n_runs = 1L, nmf_train_max_rows = 200L,
    num_threads = 2L, seed = seed)
  if (isTRUE(dataset)) ds else fit
}

test_that("evaluate warns from measured removal, not the rule list", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 5)
  p <- audit$pairs()
  expect_true(all(c("reference_kind", "reference_inflation", "reference_trend", "n_induced")
    %in% names(p)))
  mk <- audit$markers(p$source[[1]], p$target[[1]])
  expect_true(all(c("pool", "strict", "induced") %in% names(mk)))
  if (any(p$detected)) {
    # A correction that removes nothing must trigger the low-removal
    # warning for every sufficiently large detected pair, regardless of
    # what its rule list claims.
    identity_correction <- list(counts = function() fit$counts(),
      rules = data.frame(source_cell_type = p$source[p$detected][[1]],
        target_cell_type = p$target[p$detected][[1]]))
    class(identity_correction) <- "list"
    big <- p[p$detected & p$excess >= audit$params$min_excess * 5, ,
      drop = FALSE]
    if (nrow(big)) {
      expect_warning(audit$evaluate(identity_correction),
        "Correction removed only")
    }
  }
})

test_that("the generative correction removes planted admixture", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  correction <- audit$correct_generative(num_threads = 2L)
  before <- fit$counts()
  after <- correction$counts()
  genes_a <- paste0("a", 1:3); genes_b <- paste0("b", 1:3)
  ann <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
  b_cells <- colnames(before)[!is.na(ann[colnames(before)]) &
    ann[colnames(before)] == "B"]
  planted <- sum(before[genes_a, b_cells])
  removed_a <- sum(before[genes_a, b_cells]) - sum(after[genes_a, b_cells])
  removed_b <- sum(before[genes_b, b_cells]) - sum(after[genes_b, b_cells])
  expect_gt(removed_a, 0.4 * planted)
  # target-owned genes are structurally untouchable
  expect_equal(removed_b, 0, tolerance = 1e-9)
  model <- audit$fit_generative(num_threads = 2L)
  comp <- model$composition(source = "A", target = "B")
  expect_gt(max(comp$contamination), 0)
  # the fitted expectation adds up to the cells' molecules, and the planted
  # A molecules in B cells are admixture on the admixed expectation, not a
  # response on the contact term
  E <- model$expectation("B")
  expect_equal(dim(E$own), c(length(E$cells), nrow(before)))
  total <- E$own + E$ambient + E$floor + Reduce(`+`, E$admixed)
  for (I in E$induced) total <- total + I
  expect_lt(abs(sum(total) - sum(E$totals)) / sum(E$totals), 0.2)
  expect_error(model$expectation("no such type"), "no fitted pairs")
  det <- model$detect_responses(source = "A", target = "B", verbose = FALSE)
  expect_equal(nrow(det), nrow(before))
  expect_true(all(c("owner", "joint_z", "joint_called") %in% names(det)))
  a_rows <- det[det$gene %in% genes_a, ]
  expect_gt(sum(a_rows$admixed_fit), 0)
  expect_false(any(a_rows$called))
  # the joint test leaves out the owner's terms: A's genes are not tested against A
  expect_true(all(a_rows$owner == "A"))
  expect_false(any(a_rows$joint_called))
  det2 <- model$detect_responses(source = "A", target = "B", kernels = "both",
    range_um = c(20, 60), verbose = FALSE)
  expect_true(all(c("range_rate", "range_z", "range_share") %in% names(det2)))
  # retention of what was called changes nothing here; a response declared
  # on a1 reduces a1's removal in B cells and nothing else
  same <- model$retain_responses(det)
  expect_equal(sum(abs(same$correct()$counts() - after)), 0, tolerance = 1e-9)
  forced <- det[det$gene == "a1", ]
  forced$called <- TRUE; forced$contact_rate <- 0.5
  kept <- model$retain_responses(forced)
  after_kept <- kept$correct()$counts()
  expect_lt(sum(before["a1", b_cells] - after_kept["a1", b_cells]),
    sum(before["a1", b_cells] - after["a1", b_cells]))
  other <- setdiff(rownames(before), "a1")
  expect_equal(sum(abs(after_kept[other, ] - after[other, ])), 0, tolerance = 1e-9)
  c2 <- model$correct()
  expect_equal(sum(abs(c2$counts() - after)), 0, tolerance = 1e-6)
  removed_default <- sum(before) - sum(after)
  for (ini in c("pseudobulk", "clusters")) {
    mi <- audit$fit_generative(init = ini, num_threads = 2L)$correct()$counts()
    removed_i <- sum(before) - sum(mi)
    expect_gt(removed_i, 0.5 * removed_default)
    expect_lt(removed_i, 2 * removed_default)
  }
  report <- audit$evaluate(correction, yardstick_min_molecules = 50)
  p <- report$pairs()
  ab <- p[p$source == "A" & p$target == "B", ]
  expect_gt(ab$sensitivity, 0.5)
  # a pair's markers are specific when the target lacks them: A's markers in B cells
  pa <- audit$pairs(detected_only = TRUE)
  expect_true(all(c("n_specific_markers", "reliable") %in% names(pa)))
  expect_gte(pa[pa$source == "A" & pa$target == "B", ]$n_specific_markers, 3)
  expect_true(pa[pa$source == "A" & pa$target == "B", ]$reliable)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(report$plot_map(), "ggplot")
    expect_s3_class(report$plot_map(value = "molecules"), "ggplot")
    # an unreliable pair keeps its estimate and is drawn as an outline
    m <- cellAdmixCore:::.celladmix_plot_pair_maps(data.frame(source = c("A", "B"), target = c("B", "A"),
      fill = c(5, 2), reliable = c(TRUE, FALSE), stringsAsFactors = FALSE), "rate")
    built <- ggplot2::ggplot_build(m)
    expect_equal(nrow(built$data[[1]]), 1L)
    expect_equal(nrow(built$data[[2]]), 1L)
    expect_match(m$labels$caption, "outlined")
    expect_s3_class(audit$plot_exposure(correction = correction), "ggplot")
    expect_s3_class(audit$plot_exposure("A", "B", correction = correction), "ggplot")
    expect_s3_class(audit$plot_remaining(list(corrected = correction)), "ggplot")
  }
  remaining <- audit$remaining(list(corrected = correction))
  expect_equal(remaining$state, c("uncorrected", "corrected"))
  expect_lt(remaining$estimate[[2]], remaining$estimate[[1]])
  exposure <- audit$exposure(correction = correction)
  expect_setequal(as.character(unique(exposure$state)), c("before", "after cleanup"))
  expect_true(all(c("bin", "rate", "rate_lo", "rate_hi") %in% names(exposure)))
  pair <- audit$exposure("A", "B", correction = correction)
  expect_true(all(c("reference_rate", "reference_kind") %in% names(pair)))
  # the excess yardstick: the A-marker molecules planted into B cells near
  # the boundary lie entirely above their level in B cells far from A, and
  # the correction removes most of them
  yg <- report$yardstick_genes()
  a_in_b <- yg[yg$cell_type == "B" & yg$gene %in% genes_a, ]
  expect_equal(nrow(a_in_b), 3)
  expect_true(all(a_in_b$shedding_type == "A"))
  expect_true(all(a_in_b$excess_share > 0.5))
  expect_true(all(a_in_b$removed_share > 0.5))
  y <- report$yardstick()
  expect_true("all" %in% y$cell_type)
  s <- report$summary()
  expect_true(all(c("yardstick_excess_share", "yardstick_removed_share",
    "yardstick_deviation") %in% names(s)))
  identity_correction <- list(counts = function() before)
  y0 <- audit$evaluate(identity_correction, warn_uncovered = FALSE,
    yardstick_min_molecules = 50)$yardstick()
  expect_equal(y0$removed_share[y0$cell_type == "all"], 0, tolerance = 1e-9)
})

test_that("detection calls a response and not admixture on a gene both types express", {
  fit <- make_audit_fit(shared = TRUE, response = TRUE)
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  model <- audit$fit_generative(num_threads = 2L)
  det <- model$detect_responses(target = "B", verbose = FALSE)
  r0 <- det[det$source == "A" & det$gene == "r0", ]
  expect_true(r0$called)
  expect_true(r0$joint_called)
  expect_gt(r0$response_share, 0.5)
  # s0 is B's gene, carried into B cells by A's material: the admixed term
  # extended to genes both types express takes it, so it is no response
  s0 <- det[det$source == "A" & det$gene == "s0", ]
  expect_equal(s0$owner, "B")
  expect_gt(s0$admixed_fit, 0)
  expect_false(s0$called)
  expect_false(s0$joint_called)
  # with the type's pooled own profile as the own term the response is still
  # called, the shared gene still goes to the admixed term, and the table has
  # the same rows and columns
  typed <- model$detect_responses(target = "B", own = "type", verbose = FALSE)
  expect_equal(names(typed), names(det))
  expect_equal(nrow(typed), nrow(det))
  t0 <- typed[typed$source == "A" & typed$gene == "r0", ]
  expect_true(t0$called)
  expect_gt(t0$contact_rate, 0)
  expect_false(typed[typed$source == "A" & typed$gene == "s0", ]$called)
  expect_error(model$detect_responses(target = "B", own = "cells", verbose = FALSE), "arg")
  # the caveats: r0 rises with A alone, and A carries it at less than twice
  # B's rate; A's own gene a1 is carried at many times B's rate; rows below
  # flag_z carry no mark
  expect_true(all(c("n_sources", "source_level_ratio", "several_sources", "source_carries_gene", "caveats") %in% names(det)))
  expect_equal(r0$n_sources, 1L)
  expect_false(r0$several_sources || r0$source_carries_gene)
  expect_equal(r0$caveats, "")
  expect_lt(r0$source_level_ratio, 2)
  expect_gt(det[det$source == "A" & det$gene == "a1", ]$source_level_ratio, 2)
  below <- det[is.na(det$z) | det$z < 3, ]
  expect_false(any(below$several_sources) || any(below$source_carries_gene))
  expect_true(all(below$caveats == ""))
  marked <- det[det$source_carries_gene, ]
  expect_true(all(grepl("source carries the gene", marked$caveats)))
  expect_true(all(marked$z >= 3 & marked$source_level_ratio >= 2))
  strict <- model$detect_responses(target = "B", flag_z = 1e9, verbose = FALSE)
  expect_true(all(strict$caveats == ""))
  # the dose travels with the test, and the summary condenses the table per
  # neighboring type with r0 in its own gene set and a firm effect
  expect_true(all(c("n_cells", "exposed_fraction", "mean_neighbors") %in% names(det)))
  # the dose in the table is the mean of the model's per-cell neighbor counts
  nc <- model$neighbor_counts()
  cs <- model$cell_summary()
  b_cells <- as.character(cs$cell_id[cs$cell_type == "B"])
  expect_equal(unname(mean(nc[b_cells, "A"])), det$mean_neighbors[[1]], tolerance = 1e-9)
  # the area term: an area unrelated to the neighbors leaves the response to
  # A; an area in proportion to the A neighbors explains it as well as they
  # do, and the two terms share it
  all_cells <- as.character(cs$cell_id)
  set.seed(3)
  free <- stats::setNames(stats::runif(length(all_cells), 40, 60), all_cells)
  fa <- model$detect_responses(target = "B", source = "A", cell_area = free, verbose = FALSE)
  expect_true("area_fit" %in% names(fa))
  expect_true(fa[fa$gene == "r0", ]$called)
  na <- nc[all_cells, "A"]; na[is.na(na)] <- 0
  tied <- stats::setNames(0.01 + 30 * na, all_cells)
  ta <- model$detect_responses(target = "B", source = "A", cell_area = tied, verbose = FALSE)
  expect_lt(ta[ta$gene == "r0", ]$z, 0.5 * r0$z)
  expect_gt(ta[ta$gene == "r0", ]$area_fit, 0)
  expect_error(model$detect_responses(target = "B", cell_area = free[1:10], verbose = FALSE), "cell_area lacks")
  summ <- celladmix_influence_summary(det)
  row <- summ[summ$target == "B" & summ$source == "A", ]
  expect_equal(nrow(row), 1L)
  expect_equal(row$n_cells, det$n_cells[[1]])
  expect_true(row$exposed_fraction > 0 && row$exposed_fraction < 1 && row$mean_neighbors > 0)
  expect_true(row$n_genes >= 1 && row$n_set == row$n_genes)
  expect_true(row$molecule_fraction > 0 && row$molecule_fraction < 1)
  expect_true(row$effect > 2 * row$effect_se)
  expect_true(row$testable && !row$low_dose)
  one <- celladmix_influence_summary(det, gene_set = "r0")
  expect_equal(one$n_set[one$source == "A"], 1L)
  expect_true(one$effect[one$source == "A"] <= row$effect + 1e-12)
  expect_error(celladmix_influence_summary(det, gene_set = 3), "gene_set")
  expect_error(celladmix_influence_summary(det[, setdiff(names(det), "n_cells")]), "n_cells")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("cowplot")
  p <- celladmix_plot_influence_overview(det)
  expect_s3_class(p, "ggplot")
  expect_s3_class(attr(p, "panels")$effect, "ggplot")
  expect_s3_class(celladmix_plot_influence_overview(summ, target = "B"), "ggplot")
})

test_that("the joint test finds an association shared by co-occurring terms", {
  set.seed(3)
  n <- 4000
  region <- stats::runif(n)
  c1 <- stats::rpois(n, 3 * region); c2 <- stats::rpois(n, 3 * region)
  y <- Matrix::Matrix(matrix(as.numeric(stats::rpois(n, 2 + 0.15 * (c1 + c2))), 1, n), sparse = TRUE)
  fit <- cellAdmixCore:::.celladmix_fit_association_terms(y,
    list(list(cell_factors = matrix(2, n, 1), gene_loadings = matrix(1, 1, 1))),
    list(cell_factors = matrix(0, n, 1), gene_loadings = matrix(0, 1, 1)),
    cbind(c1, c2), covariate_group = c(0L, 1L), gene_group = -1L, num_threads = 2L)
  b <- fit$coef[2:3, 1]
  z <- b / fit$se[2:3, 1]
  expect_equal(fit$joint_df, 2L)
  expect_gt(stats::qnorm(stats::pchisq(fit$joint_stat, 2, lower.tail = FALSE), lower.tail = FALSE), max(z) + 1)
  expect_equal(sum(b), 0.3, tolerance = 0.08 / 0.3)
})

test_that("the core regression matches the dense estimator on the model's terms", {
  fit <- make_audit_fit(shared = TRUE, response = TRUE)
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  model <- audit$fit_generative(num_threads = 2L)
  priv <- model$.__enclos_env__$private
  E <- model$expectation("B")
  for (own in c("fitted", "type")) {
    design <- priv$.association_design("B", own = own)
    dense <- lapply(design$terms, function(t) t$cell_factors %*% t$gene_loadings)
    if (own == "fitted") expect_equal(unname(dense[[1]]), unname(E$own), tolerance = 1e-10)
    comp <- priv$.components
    for (k in seq_along(design$sources)) {
      kept <- comp$pair_profile[[paste(design$sources[[k]], "B", sep = " -> ")]] > 0
      expect_equal(unname(dense[[1 + k]][, kept]), unname(E$admixed[[design$sources[[k]]]][, kept]), tolerance = 1e-10)
    }
    fixed <- design$fixed$cell_factors %*% design$fixed$gene_loadings
    expect_equal(unname(fixed), unname(E$ambient + E$floor), tolerance = 1e-10)
    Y <- as.matrix(Matrix::t(design$counts))
    ref <- .dense_poisson_terms(Y, fixed, dense, design$covariates)
    G <- ncol(Y)
    core <- cellAdmixCore:::.celladmix_fit_association_terms(design$counts, design$terms, design$fixed,
      design$covariates, covariate_group = rep(0L, ncol(design$covariates)), gene_group = rep(-1L, G),
      num_threads = 2L)
    expect_equal(core$coef, ref$coef, tolerance = 1e-7)
    free <- core$coef > 1e-6
    expect_equal(core$se[free], ref$se[free], tolerance = 1e-5)
  }
})

test_that("the generative fit reports progress only when verbose", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  quiet <- capture.output(audit$fit_generative(num_threads = 2L))
  expect_false(any(grepl("[INFO", quiet, fixed = TRUE)))
  log <- capture.output(m <- audit$fit_generative(num_threads = 2L,
    verbose = TRUE))
  info <- grep("^\\[INFO ", log, value = TRUE)
  expect_match(info[[1]], "Generative fit: .*2 types")
  expect_true(any(grepl("Fitting round 1/2, target B (1/2)", info,
    fixed = TRUE)))
  expect_true(any(grepl("expectation-maximization: .*log-likelihood", info)))
  expect_match(info[[length(info)]], "Generative fit finished")
  every <- capture.output(audit$fit_generative(num_threads = 2L,
    verbose = TRUE, progress_interval_sec = 0))
  expect_true(any(grepl("expectation-maximization: iteration 2/", every,
    fixed = TRUE)))
})

test_that("the generative correction as a SingleCellExperiment carries the model and the test", {
  skip_if_not_installed("SingleCellExperiment")
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  model <- audit$fit_generative(num_threads = 2L)
  correction <- model$correct()
  det <- model$detect_responses(verbose = FALSE)
  sce <- correction$to_sce(det)
  .check_output_layout(sce, "generative")
  expect_equal(colnames(sce), colnames(correction$counts()))
  expect_equal(sum(abs(SummarizedExperiment::assay(sce, "corrected") - correction$counts())), 0, tolerance = 1e-9)
  # the contamination fractions by source and their sum
  contamination <- SingleCellExperiment::reducedDim(sce, "celladmix_contamination")
  expect_true("A" %in% colnames(contamination))
  cd <- SummarizedExperiment::colData(sce)
  expect_equal(unname(rowSums(contamination)), cd$contamination_fraction, tolerance = 1e-12)
  comp <- model$composition("A", "B")
  expect_equal(unname(contamination[as.character(comp$cell_id), "A"]), comp$contamination, tolerance = 1e-12)
  expect_equal(colnames(SingleCellExperiment::reducedDim(sce, "celladmix_neighbors")), colnames(model$neighbor_counts()))
  expect_true("owner" %in% names(SummarizedExperiment::rowData(sce)))
  meta <- S4Vectors::metadata(sce)$celladmix
  expect_true(all(c("pairs", "induced", "responses", "influence_summary") %in% names(meta)))
  expect_equal(nrow(meta$responses), nrow(det))
  # added to an existing object whose cells come in another order, with one
  # cell the correction does not hold
  before <- fit$counts()
  set.seed(1)
  order <- sample(ncol(before))
  extra <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(nrow(before), 1L),
    dimnames = list(rownames(before), "extra"))
  own <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = cbind(before[, order], extra)))
  own <- celladmix_add_to_sce(own, correction)
  ref <- SummarizedExperiment::assay(sce, "corrected")[, colnames(own)[-ncol(own)]]
  added <- SummarizedExperiment::assay(own, "celladmix_corrected")
  expect_equal(sum(abs(added[, -ncol(own)] - ref)), 0, tolerance = 1e-9)
  expect_equal(sum(added[, ncol(own)]), 0)
  own_cd <- SummarizedExperiment::colData(own)
  expect_equal(own_cd$celladmix_n_removed[-ncol(own)], cd[colnames(ref), "n_removed"], tolerance = 1e-9)
  expect_true(is.na(own_cd$celladmix_n_removed[ncol(own)]))
  expect_true("celladmix_contamination" %in% SingleCellExperiment::reducedDimNames(own))
  # and to a Seurat object
  skip_if_not_installed("SeuratObject")
  seu <- SeuratObject::CreateSeuratObject(counts = before)
  seu <- celladmix_add_to_seurat(seu, correction = correction, responses = det)
  expect_true("cellAdmix" %in% SeuratObject::Assays(seu))
  md <- seu[[]]
  expect_equal(md[colnames(sce), "celladmix_n_removed"], cd$n_removed, tolerance = 1e-9)
  expect_true("celladmix_contamination_A" %in% names(md))
  outputs <- methods::slot(seu, "misc")$cellAdmix$outputs
  expect_true(all(c("pairs", "responses", "genes", "celladmix_neighbors") %in% names(outputs)))
})

test_that("dose options run and the covariate control collapses", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  before <- fit$counts()
  ann <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
  b_cells <- colnames(before)[!is.na(ann[colnames(before)]) &
    ann[colnames(before)] == "B"]
  genes_a <- paste0("a", 1:3)
  removed_a <- function(model) {
    after <- model$correct()$counts()
    sum(before[genes_a, b_cells]) - sum(after[genes_a, b_cells])
  }
  plain <- audit$fit_generative(num_threads = 2L)
  joint <- audit$fit_generative(num_threads = 2L, dose_mode = "joint",
    dose_ladder = c(12L, 24L), dose_reference_min_molecules = 500)
  expect_true(all(c("prior_unexposed_molecules", "cross_attributed_molecules")
    %in% names(joint$pairs)))
  expect_gt(removed_a(joint), 0.5 * removed_a(plain))
  control <- audit$fit_generative(num_threads = 2L, dose_mode = "joint",
    dose_ladder = c(12L, 24L), dose_reference_min_molecules = 500,
    use_ambient = FALSE, permute_covariates_seed = 3L)
  expect_lt(removed_a(control), 0.1 * removed_a(plain))
  expect_error(audit$fit_generative(num_threads = 2L, dose_mode = "bogus"))
})

test_that("the dataset-level audit matches the fit-level audit and runs NMF-free", {
  fit <- make_audit_fit()
  audit_fit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  ds <- fit$dataset
  audit_ds <- ds$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  pf <- audit_fit$pairs()
  pd <- audit_ds$pairs()
  expect_equal(nrow(pd), nrow(pf))
  key <- function(p) paste(p$source, p$target)
  pd <- pd[match(key(pf), key(pd)), ]
  expect_equal(pd$excess, pf$excess, tolerance = 1e-6)
  expect_equal(pd$detected, pf$detected)

  # The full NMF-free path: dataset -> audit -> generative model ->
  # correction -> evaluation, with no factorization involved anywhere.
  model <- audit_ds$fit_generative(num_threads = 2L)
  expect_identical(model$init, "clusters")
  correction <- model$correct()
  report <- audit_ds$evaluate(correction)
  p <- report$pairs()
  ab <- p[p$source == "A" & p$target == "B", ]
  expect_gt(ab$sensitivity, 0.5)
})

test_that("the molecule-level realization and the cap follow the count-level removal", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  model <- audit$fit_generative(num_threads = 2L)
  before <- fit$counts()
  expected <- model$correct()$counts()
  # realization: per cell and gene the realized removal is the expected one
  # up to the rounding of a fraction
  realized <- model$realize(fit, name = "generative_molecules", seed = 3L)
  got <- realized$counts()
  got <- got[rownames(before), colnames(before)]
  diff <- abs(as.matrix(before - got) - as.matrix(before - expected))
  expect_lte(max(diff), 1 + 1e-9)
  removed_expected <- sum(before - expected)
  expect_lt(abs(sum(before - got) - removed_expected), 0.1 * removed_expected + 5)
  expect_equal(realized$run$n_removed, sum(before - got))
  expect_true(!is.null(realized$run$realization))
  # The realized run carries its removal file, and the switch leaves it out.
  realized_file <- file.path(realized$run$path, "correction_removal.parquet")
  expect_true(realized$run$removal_file_written)
  expect_true(file.exists(realized_file))
  realized_rows <- realized$removed_source_rows()
  expect_identical(realized_rows$origin, "file")
  expect_equal(realized_rows$n_removed, realized$run$n_removed)
  realized_off <- model$realize(fit, name = "generative_molecules", seed = 3L, removal_file = FALSE)
  expect_false(file.exists(realized_file))
  expect_identical(realized_off$run$removal_file_reason, "not requested")
  realized_off_rows <- realized_off$removed_source_rows()
  expect_identical(realized_off_rows$origin, "runs")
  expect_identical(realized_off_rows$state_digest, realized_rows$state_digest)
  # the cap: both factors removed from B cells empties them without it;
  # with it the removal per cell and gene stays within the amount + 1
  rules <- data.frame(factor = c(1L, 2L), target_cell_type = c("B", "B"),
    stringsAsFactors = FALSE)
  uncapped <- celladmix_correct(fit$run, rules, out_dir = tempfile("cap_none_"))
  amounts <- cellAdmixCore:::.celladmix_removal_amounts(model)
  capped <- celladmix_correct(fit$run, rules, out_dir = tempfile("cap_model_"),
    limit = c(amounts, list(scale = 1, seed = 0)))
  removed_capped <- as.matrix(before - celladmix_collect_counts_sparse(capped)[rownames(before), colnames(before)])
  removed_uncapped <- as.matrix(before - celladmix_collect_counts_sparse(uncapped)[rownames(before), colnames(before)])
  amount <- as.matrix(model$removal())[rownames(before), colnames(before)]
  expect_true(all(removed_capped <= floor(amount) + 1 + 1e-9))
  expect_true(all(removed_capped <= removed_uncapped + 1e-9))
  expect_gt(sum(removed_uncapped), sum(removed_capped))
  expect_gt(sum(removed_capped), 0)
  expect_true(!is.null(capped$cap))
  expect_equal(capped$cap$restored, uncapped$n_removed - capped$n_removed)
  # a cap above every removal reproduces the uncapped correction
  huge <- list(removed = Matrix::Matrix(1e6, nrow(before), ncol(before),
    dimnames = dimnames(before), sparse = TRUE))
  same <- celladmix_correct(fit$run, rules, out_dir = tempfile("cap_huge_"),
    limit = c(cellAdmixCore:::.celladmix_removal_amounts(huge), list(scale = 1, seed = 0)))
  expect_equal(same$n_removed, uncapped$n_removed)
  expect_equal(same$cap$restored, 0)
})

test_that("the prior strength of the per-cell fraction can be estimated per pair", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  est <- audit$fit_generative(num_threads = 2L, alpha_prior_strength = 0)
  expect_true("prior_strength" %in% names(est$pairs))
  expect_true(all(est$pairs$prior_strength >= 5 & est$pairs$prior_strength <= 1000))
  fixed <- audit$fit_generative(num_threads = 2L, alpha_prior_strength = 300)
  expect_true(all(fixed$pairs$prior_strength == 300))
  default <- audit$fit_generative(num_threads = 2L)
  expect_equal(default$pairs$prior_strength, est$pairs$prior_strength)
  expect_error(audit$fit_generative(num_threads = 2L, alpha_prior_strength = -1))
})

test_that("a finer target annotation under the audit's types keeps the correction", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  before <- fit$counts()
  ann <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
  cells <- colnames(before)
  is_b <- !is.na(ann[cells]) & ann[cells] == "B"
  set.seed(0)
  fine <- stats::setNames(ifelse(is_b, ifelse(stats::runif(length(cells)) < 0.5, "B 1", "B 2"), "A"), cells)
  plain <- audit$fit_generative(num_threads = 2L)
  split <- audit$fit_generative(num_threads = 2L, program_types = fine)
  expect_equal(sort(unique(split$pairs$target)), c("B 1", "B 2"))
  expect_equal(unique(split$pairs$source), "A")
  genes_a <- paste0("a", 1:3); genes_b <- paste0("b", 1:3)
  removed <- function(model, genes) {
    after <- model$correct()$counts()
    sum(before[genes, is_b]) - sum(after[genes, is_b])
  }
  expect_equal(removed(split, genes_a), removed(plain, genes_a), tolerance = 0.1)
  expect_equal(removed(split, genes_b), 0, tolerance = 1e-6)
  expect_equal(sort(names(split$n_programs)), c("A", "B 1", "B 2"))
  related <- split$related_types()
  expect_equal(sort(paste(related$owner, related$other)), c("A B", "B A"))
  ab <- related[related$owner == "A" & related$other == "B", ]
  expect_gt(ab$tv_distance, 0.3)           # A and B express different genes
  expect_gt(ab$attributed_molecules, 0)    # A's material in B, summed over B 1 and B 2
  expect_lte(ab$n_shared, 1)               # at most the gene both types express
  # per-cluster response selections instead of the shared ones (the default): the same
  # correction here, where no response is planted; an unknown setting is refused
  per_cluster <- audit$fit_generative(num_threads = 2L, program_types = fine, induced_share = "cluster")
  expect_equal(removed(per_cluster, genes_a), removed(split, genes_a), tolerance = 0.1)
  expect_error(audit$fit_generative(num_threads = 2L, program_types = fine, induced_share = "all"))
  # a label that spans two audit types is refused
  bad <- fine
  bad[!is_b] <- "B 1"
  expect_error(audit$fit_generative(num_threads = 2L, program_types = bad), "spans the audit types")
  # the per-cell removal summary: the removal per cell adds up to the model's, the
  # main source of every B cell is A, and the label column carries the finer labels
  s <- split$cell_summary()
  expect_equal(s$cell_id, cells)
  expect_equal(sum(s$n_removed), sum(before) - sum(split$correct()$counts()), tolerance = 1e-6)
  expect_true(all(s$fraction_removed >= 0 & s$fraction_removed <= 1))
  expect_equal(s$n_molecules_before - s$n_removed, s$n_molecules_after)
  expect_true(all(s$n_removed[!is_b] == 0))
  expect_true(all(s$main_source[is_b] == "A"))
  expect_true(all(is.na(s$main_source[!is_b])))
  expect_equal(unname(s$label[is_b]), unname(fine[is_b]))
  expect_equal(unique(s$cell_type[is_b]), "B")
  expect_equal(split$correct()$cell_summary()$n_removed, s$n_removed)
  skip_if_not_installed("ggplot2")
  expect_s3_class(split$plot_removed_fraction(by = "label", threshold = 0.5), "ggplot")
  expect_s3_class(celladmix_plot_removed_fraction(s), "ggplot")
})

test_that("close source types are reported, and genes owned at the merged level are left to both labels", {
  fit <- make_audit_fit(split_source = TRUE, n_side = 36)
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  before <- fit$counts()
  cells <- colnames(before)
  ann <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
  expect_warning(model <- audit$fit_generative(num_threads = 2L), "nearly the same expression profile")
  expect_equal(nrow(model$close_types), 1)
  expect_setequal(c(model$close_types$type_a, model$close_types$type_b), c("A 1", "A 2"))
  expect_lt(model$close_types$tv_distance, 0.1)
  off <- expect_warning(audit$fit_generative(num_threads = 2L, close_types_tv = 0), NA)
  expect_equal(nrow(off$close_types), 0)
  # with the two A labels owning genes separately, each label's share of the a genes in the
  # other's cells may be removed; owned at the merged level, the a genes are never removed
  # from A cells
  merged <- stats::setNames(ifelse(!is.na(ann[cells]) & ann[cells] %in% c("A 1", "A 2"), "A", "B"), cells)
  is_a <- merged == "A"
  genes_a <- paste0("a", 1:3)
  suppressWarnings(merged_owner <- audit$fit_generative(num_threads = 2L, owner_types = merged))
  after <- merged_owner$correct()$counts()
  expect_equal(sum(before[genes_a, is_a]) - sum(after[genes_a, is_a]), 0, tolerance = 1e-6)
  expect_error(audit$fit_generative(num_threads = 2L, owner_types = merged[1:10]), "every cell")
  # the annotation tree puts the two A labels in one set, B apart
  skip_if_not_installed("ggplot2")
  p <- celladmix_plot_annotation_tree(before, ann, levels = list(merged = merged))
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "3 labels; 1 set")
  expect_match(audit$plot_annotation_tree()$labels$title, "1 set")
  expect_error(celladmix_plot_annotation_tree(before, merged[is_a]), "at least two labels")
})

test_that("the decisions of two samples pool and every sample is fitted alike", {
  # a wider grid, so that two exposed columns hold the 50 cells the screen
  # needs; the fit's neighbor count widened accordingly and the screen's
  # threshold lowered, since three source genes leave its proportional fit
  # little to lean on
  datasets <- list(
    s1 = make_audit_fit(seed = 11L, induced = TRUE, n_side = 26, dataset = TRUE),
    s2 = make_audit_fit(seed = 12L, induced = FALSE, n_side = 26, dataset = TRUE))
  collection <- cellAdmixCollection(datasets)
  for (s in names(datasets)) collection$fits[[s]] <- datasets[[s]]$get_fit("audit_fx")
  audits <- collection$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  expect_s3_class(audits, "CellAdmixCollectionAudit")
  removed_from_b <- function(sample, model, prefix) {
    after <- model$correct()$counts()
    before <- collection$fits[[sample]]$counts()
    ann <- datasets[[sample]]$annotation(as_vector = TRUE)
    b_cells <- intersect(names(ann)[ann == "B"], colnames(before))
    rows <- grep(paste0("^", prefix), rownames(before), value = TRUE)
    sum(before[rows, b_cells]) - sum(after[rows, b_cells])
  }
  own <- lapply(audits$audits, function(a) a$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4))
  for (m in own) {
    expect_s3_class(m$decisions, "celladmix_decisions")
    expect_equal(unname(m$decisions$owners[["a1"]]), "A")
    expect_equal(unname(m$decisions$owners[["b1"]]), "B")
    expect_true(any(m$decisions$pairs$source == "A" & m$decisions$pairs$target == "B"))
  }
  expect_true("a3" %in% own$s1$decisions$induced$gene)
  expect_false("a3" %in% own$s2$decisions$induced$gene)
  pooled <- celladmix_pool_decisions(own)
  expect_s3_class(pooled, "celladmix_decisions")
  expect_output(print(pooled), "celladmix_decisions")
  expect_equal(summary(pooled)$decision, c("pairs", "owned genes", "contested genes", "induced grants"))
  grant <- pooled$induced[pooled$induced$gene == "a3", ]
  expect_equal(nrow(grant), 1L)
  expect_equal(grant$samples[[1]], "s1")
  expect_equal(unname(pooled$owners[["a1"]]), "A")
  refit <- lapply(audits$audits, function(a) a$fit_generative(num_threads = 2L, neighbor_k = 24L,
    induced_z = 4, decisions = pooled))
  for (s in names(refit)) {
    m <- refit[[s]]
    expect_setequal(paste(m$decisions$pairs$source, m$decisions$pairs$target),
      paste(pooled$pairs$source, pooled$pairs$target))
    named <- pooled$owners[!is.na(pooled$owners)]
    expect_equal(unname(m$decisions$owners[names(named)]), unname(named))
    expect_gt(removed_from_b(s, m, "a"), 0.4 * 468)
    expect_equal(removed_from_b(s, m, "b"), 0, tolerance = 1e-6)
  }
  # the granted gene keeps its excess in the sample that has it, and the grant
  # retains nothing where there is none
  expect_true("a3" %in% refit$s1$induced$gene)
  without <- removed_from_b("s2", own$s2, "a3")
  with_grant <- removed_from_b("s2", refit$s2, "a3")
  expect_lte(with_grant, without + 1e-6)
  expect_gt(with_grant, 0.5 * without)
  # the pooled profile lies between the samples' own and is the one a refit uses,
  # zeroed on the target-owned genes
  with_prof <- celladmix_pool_decisions(own, profiles = TRUE)
  expect_true("A -> B" %in% names(with_prof$profiles))
  prof <- with_prof$profiles[["A -> B"]]
  expect_equal(sum(prof), 1, tolerance = 1e-6)
  for (g in c("a1", "a2", "a3")) {
    shares <- vapply(own, function(m) m$pair_profiles()[["A -> B"]][[g]], numeric(1))
    expect_gte(prof[[g]] + 1e-9, min(shares))
    expect_lte(prof[[g]] - 1e-9, max(shares))
  }
  m <- audits$audits$s2$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, decisions = with_prof)
  used <- m$pair_profiles()[["A -> B"]]
  expected <- prof[names(used)]; expected[is.na(expected)] <- 0
  expected[grepl("^b", names(used))] <- 0
  expect_equal(unname(used), unname(expected), tolerance = 1e-9)
  expect_gt(removed_from_b("s2", m, "a"), 0.4 * 468)
  # h1 sits at the same level in both types: one owner without a margin, two
  # with one, and then untouchable in B cells; pooled with the margin, the
  # contested gene is carried and respected by a refit
  expect_equal(nrow(celladmix_contested_genes(own$s1$decisions)), 0L)
  both <- audits$audits$s1$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, owner_margin = 1.5)
  contested <- celladmix_contested_genes(both$decisions)
  expect_true("h1" %in% contested$gene)
  expect_setequal(unlist(contested[contested$gene == "h1", c("owner", "co_owner")]), c("A", "B"))
  expect_false("a1" %in% contested$gene)
  # the admixture left in the contested gene follows A's neighbors; the test's
  # admixed term, extended to the genes the profile leaves at zero, takes it
  det_h <- both$detect_responses(target = "B", verbose = FALSE)
  h1 <- det_h[det_h$source == "A" & det_h$gene == "h1", ]
  expect_gt(h1$admixed_fit, 0)
  expect_false(h1$called)
  expect_equal(removed_from_b("s1", both, "h1"), 0, tolerance = 1e-6)
  own_m <- lapply(audits$audits, function(a) a$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, owner_margin = 1.5))
  pooled_m <- celladmix_pool_decisions(own_m, owner_margin = 1.5)
  expect_true("h1" %in% celladmix_contested_genes(pooled_m)$gene)
  expect_equal(summary(pooled_m)$n[summary(pooled_m)$decision == "contested genes"], nrow(celladmix_contested_genes(pooled_m)))
  refit_m <- audits$audits$s2$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, decisions = pooled_m)
  expect_true("h1" %in% celladmix_contested_genes(refit_m$decisions)$gene)
  expect_equal(removed_from_b("s2", refit_m, "h1"), 0, tolerance = 1e-6)
  # the collection fits every sample alike
  model <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4)
  expect_s3_class(model, "CellAdmixCollectionGenerativeModel")
  expect_equal(model$samples(), c("s1", "s2"))
  expect_false(is.null(model$decisions))
  support <- model$decision_support()
  expect_true("pair" %in% support$decision)
  expect_equal(support$n_samples[support$decision == "induced grant" & support$gene == "a3"], 1L)
  expect_setequal(unique(model$pairs()$sample), c("s1", "s2"))
  correction <- model$correct()
  expect_s3_class(correction, "CellAdmixCollectionGenerativeCorrection")
  counts <- correction$counts()
  expect_true(all(grepl("^s[12]_", colnames(counts))))
  expect_false(any(grepl("^s1_", colnames(correction$counts(sample = "s1")))))
  sm <- correction$summary()
  expect_setequal(unique(sm$sample), c("s1", "s2"))
  expect_true(all(sm$removed_fraction <= 1))
  report <- audits$evaluate(correction)
  expect_setequal(report$samples(), c("s1", "s2"))
  alone <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, decisions_over = "sample",
    programs_over = "sample")
  expect_null(alone$decisions)
  # the measures of how far the independent fits diverge
  shares <- alone$removed_shares(min_molecules = 10)
  expect_setequal(names(shares), c("cell_type", "gene", "molecules_s1", "share_s1", "molecules_s2", "share_s2"))
  b_a <- shares[shares$cell_type == "B" & shares$gene %in% c("a1", "a2"), ]
  expect_true(all(b_a$share_s1 > 0.9) && all(b_a$share_s2 > 0.9))
  a3 <- shares[shares$cell_type == "B" & shares$gene == "a3", ]
  expect_lt(a3$share_s1, 0.5); expect_gt(a3$share_s2, 0.9)
  div <- alone$divergence(min_molecules = 10)
  expect_equal(unique(div$sample_a), "s1")
  expect_true(all(div$share_difference >= 0) && all(div$tv_after >= 0))
  agreement <- alone$decision_agreement()
  expect_equal(agreement$decision, c("pairs", "gene ownership", "screened genes"))
  expect_gte(agreement$in_every_sample[[1]], 1L)
  same <- model$decision_agreement()
  expect_equal(same$in_some_samples[same$decision == "gene ownership"], 0L)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- audits$plot_annotation_tree()
    expect_s3_class(p, "ggplot")
    expect_match(p$labels$title, "4 labels")
  }
  dist <- audits$sample_distances()
  expect_equal(nrow(dist), 1L)
  expect_equal(dist$types, 2L)
  expect_equal(dist$types_within_close, 2L)
  expect_equal(dist$types_nearer_to_another_type, 0L)
  agree <- audits$annotation_agreement(groups = c(s1 = "p", s2 = "p"))
  expect_equal(nrow(agree), 4L)
  expect_true(all(!is.na(agree$within_group_distance)) && all(is.na(agree$between_group_distance)))
  expect_false(any(agree$nearer_to_another_type))
  # the replicates are fitted with one set of programs per type
  expect_setequal(names(model$shared_programs), "all")
  p1 <- model$models$s1$programs(); p2 <- model$models$s2$programs()
  expect_setequal(names(p1), names(p2))
  for (t in names(p1)) {
    genes <- intersect(colnames(p1[[t]]), colnames(p2[[t]]))
    expect_equal(nrow(p1[[t]]), nrow(model$shared_programs$all[[t]]))
    expect_equal(p1[[t]][, genes], p2[[t]][, genes], tolerance = 1e-6)
    expect_equal(unname(rowSums(p1[[t]])), rep(1, nrow(p1[[t]])), tolerance = 1e-6)
  }
  # each sample's own programs on request; the shared set is their union,
  # merged down to max_programs
  own_p <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, programs_over = "sample")
  expect_length(own_p$shared_programs, 0L)
  union <- celladmix_share_programs(own_p$models)
  for (t in names(union)) {
    expect_equal(nrow(union[[t]]), sum(vapply(own_p$models, function(m) nrow(m$programs()[[t]]), integer(1))))
  }
  one <- celladmix_share_programs(own_p$models, max_programs = 1L)
  for (P in one) {
    expect_equal(nrow(P), 1L)
    expect_equal(sum(P), 1, tolerance = 1e-6)
  }
  expect_error(audits$fit_generative(num_threads = 2L, programs_over = "pooled"))
  expect_error(audits$fit_generative(num_threads = 2L, decisions_over = "patient"))
  # groups: two groups of one sample keep their own decisions and programs; one group pools
  separate <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, groups = c(s1 = "p1", s2 = "p2"))
  expect_true(is.list(separate$decisions) && !inherits(separate$decisions, "celladmix_decisions"))
  expect_setequal(names(separate$decisions), c("p1", "p2"))
  expect_setequal(unique(separate$decision_support()$group), c("p1", "p2"))
  expect_length(separate$shared_programs, 0L)
  # or one set over the whole collection, the decisions still each group's own
  mixed <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, groups = c(s1 = "p1", s2 = "p2"),
    programs_over = "collection")
  expect_setequal(names(mixed$shared_programs), "all")
  expect_setequal(names(mixed$decisions), c("p1", "p2"))
  m1 <- mixed$models$s1$programs(); m2 <- mixed$models$s2$programs()
  for (t in names(m1)) {
    genes <- intersect(colnames(m1[[t]]), colnames(m2[[t]]))
    expect_equal(m1[[t]][, genes], m2[[t]][, genes], tolerance = 1e-6)
  }
  # the decisions scoped the same way: over the collection across groups, or each sample's own
  across <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, groups = c(s1 = "p1", s2 = "p2"),
    decisions_over = "collection")
  expect_s3_class(across$decisions, "celladmix_decisions")
  expect_length(across$shared_programs, 0L)
  own_d <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, decisions_over = "sample")
  expect_null(own_d$decisions)
  expect_setequal(names(own_d$shared_programs), "all")
  d1 <- own_d$models$s1$programs(); d2 <- own_d$models$s2$programs()
  for (t in names(d1)) {
    genes <- intersect(colnames(d1[[t]]), colnames(d2[[t]]))
    expect_equal(d1[[t]][, genes], d2[[t]][, genes], tolerance = 1e-6)
  }
  expect_error(audits$fit_generative(num_threads = 2L, groups = c(s1 = "p1")), "every sample")
  together <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, groups = c(s1 = "p", s2 = "p"))
  expect_s3_class(together$decisions, "celladmix_decisions")
  # the association test over both samples under one design
  resp <- together$responses(targets = "B", z_min = 4)
  # the test runs with the type's own profile by default; the fitted own term
  # is a choice, with the same rows
  fitted <- together$responses(targets = "B", z_min = 4, own = "fitted")
  expect_equal(nrow(fitted), nrow(resp))
  expect_equal(names(fitted), names(resp))
  expect_setequal(unique(resp$sample), c("s1", "s2"))
  expect_true(all(c("contact_rate", "contact_se", "z", "exposed_fraction", "mean_neighbors", "removed_fraction",
    "pair_fitted", "reason") %in% names(resp)))
  rows <- resp[resp$source == "A" & resp$gene == "a1", ]
  expect_equal(nrow(rows), 2L)
  expect_true(all(rows$pair_fitted) && all(rows$removed_fraction > 0))
  expect_true(all(rows$exposed_fraction > 0 & rows$exposed_fraction < 1))
  expect_true(all(is.na(rows$reason)))
  wide <- celladmix_influence_table(resp)
  expect_setequal(setdiff(names(wide), c("target", "source", "gene")), c("s1", "s2"))
  # the corrections of both samples and the test as one SingleCellExperiment
  if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    sce <- together$correct()$to_sce(resp)
    back <- .check_output_layout(sce, "generative")
    cd <- SummarizedExperiment::colData(sce)
    expect_equal(unique(cd$sample), c("s1", "s2"))
    expect_true(all(startsWith(colnames(sce), "s1_") | startsWith(colnames(sce), "s2_")))
    meta <- S4Vectors::metadata(back)$celladmix
    expect_setequal(unique(meta$pairs$sample), c("s1", "s2"))
    expect_equal(nrow(meta$responses), nrow(resp))
    per <- together$correct()$to_sce(resp, by_sample = TRUE)
    expect_setequal(names(per), c("s1", "s2"))
    expect_equal(nrow(S4Vectors::metadata(per$s1)$celladmix$responses), sum(resp$sample == "s1"))
  }
  tiny <- together$responses(targets = "B", min_cells = 1e6)
  expect_true(all(grepl("^fewer than", tiny$reason)))
  # the summary sums one gene set across the samples, and the overview draws it
  summ <- celladmix_influence_summary(resp)
  s1 <- summ[summ$sample == "s1" & summ$target == "B" & summ$source == "A", ]
  s2 <- summ[summ$sample == "s2" & summ$target == "B" & summ$source == "A", ]
  expect_equal(s1$n_set, s2$n_set)
  expect_true(all(summ$testable) && all(summ$effect >= 0) && all(summ$n_cells > 0))
  own_set <- celladmix_influence_summary(resp, gene_set = "own")
  expect_true(all(own_set$n_set == own_set$n_genes))
  small <- celladmix_influence_summary(tiny)
  expect_false(any(small$testable))
  expect_true(all(grepl("^fewer than", small$reason)))
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("cowplot")
  expect_s3_class(celladmix_plot_influence_overview(resp, columns = "sample", target = "B"), "ggplot")
  expect_s3_class(celladmix_plot_influence_overview(resp, columns = "sample", target = "B", samples = c("s2", "s1")), "ggplot")
  expect_s3_class(celladmix_plot_influence_overview(resp), "ggplot")
  expect_error(celladmix_plot_influence_overview(resp, columns = "sample"), "target")
  shared <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, profiles = TRUE)
  expect_true("A -> B" %in% names(shared$decisions$profiles))
  margin <- audits$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, owner_margin = 1.5)
  expect_true("h1" %in% celladmix_contested_genes(margin$decisions)$gene)
  # contested by disagreement (the default of the collection): the samples' own
  # fits name different owners
  expect_equal(nrow(celladmix_contested_genes(model$decisions)), 0L)
  own$s2$decisions$owners[["h1"]] <- if (own$s2$decisions$owners[["h1"]] == "A") "B" else "A"
  disagreed <- celladmix_pool_decisions(own, owner_margin = "samples")
  expect_equal(celladmix_contested_genes(disagreed)$gene, "h1")
  expect_setequal(c(disagreed$owners[["h1"]], disagreed$owners2[["h1"]]), c("A", "B"))
})

test_that("a pair evaluated without its detection is reported and drawn in parentheses", {
  fit <- make_audit_fit()
  audit <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  correction <- audit$correct_generative(num_threads = 2L)
  # an audit that detects nothing evaluates the pairs it is given as extra
  quiet <- fit$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 1e9)
  estimated <- quiet$pairs()[, c("source", "target")]
  expect_false(any(quiet$pairs()$detected))
  report <- quiet$evaluate(correction, extra_pairs = estimated)
  expect_equal(nrow(report$pairs()), nrow(estimated))
  expect_false(any(report$pairs()$detected))
  expect_equal(report$summary()$detected_pairs, 0L)
  built <- ggplot2::ggplot_build(report$plot_map())
  labels <- unlist(lapply(built$data, function(d) d$label))
  expect_true(length(labels) > 0 && all(startsWith(labels, "(")))
  # without extra pairs only the detected ones are evaluated
  expect_equal(nrow(audit$evaluate(correction)$pairs()), sum(audit$pairs()$detected))
})

test_that("a pair no sample detects is found on the pooled evidence and fitted in every sample", {
  datasets <- list(
    s1 = make_audit_fit(seed = 11L, induced = TRUE, n_side = 26, dataset = TRUE),
    s2 = make_audit_fit(seed = 12L, induced = FALSE, n_side = 26, dataset = TRUE))
  collection <- cellAdmixCollection(datasets)
  for (s in names(datasets)) collection$fits[[s]] <- datasets[[s]]$get_fit("audit_fx")
  audits <- collection$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  excess <- vapply(audits$audits, function(a) {
    e <- a$detection_evidence()
    e$excess[e$source == "A" & e$target == "B"]
  }, 0)
  # a minimum excess above each sample's own and below their sum
  quiet <- collection$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = (max(excess) + sum(excess)) / 2)
  for (a in quiet$audits) {
    p <- a$pairs()
    expect_false(p$detected[p$source == "A" & p$target == "B"])
  }
  model <- quiet$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4)
  pairs <- model$decisions$pairs
  ab <- which(pairs$source == "A" & pairs$target == "B")
  expect_length(ab, 1L)
  expect_setequal(pairs$samples[[ab]], c("s1", "s2"))
  for (m in model$models) {
    expect_true(any(m$decisions$pairs$source == "A" & m$decisions$pairs$target == "B"))
  }
  report <- quiet$evaluate(model$correct())
  for (s in c("s1", "s2")) {
    r <- report$reports[[s]]$pairs()
    r <- r[r$source == "A" & r$target == "B", ]
    expect_false(r$detected)
    expect_gt(r$sensitivity, 0.5)
  }
  # each sample's own detection on request: no pair is left to fit
  expect_error(quiet$fit_generative(num_threads = 2L, neighbor_k = 24L, induced_z = 4, detect_over = "sample"),
    "no pair")
})

test_that("a label nearer to another type than to its counterparts is marked", {
  stub <- function(profiles) {
    # one cell per type with the given counts over genes g1..g3
    m <- Matrix::Matrix(do.call(cbind, profiles), sparse = TRUE)
    dimnames(m) <- list(c("g1", "g2", "g3"), paste0("c", seq_along(profiles)))
    list(type_profiles_counts = function() list(counts = m, cell_types = names(profiles)))
  }
  audits <- list(p1a = stub(list(A = c(90, 5, 5), B = c(5, 90, 5))),
    p1b = stub(list(A = c(85, 10, 5), B = c(10, 85, 5))),
    # patient 2 assigns A to cells with B's expression
    p2 = stub(list(A = c(10, 80, 10), B = c(5, 90, 5))))
  agree <- CellAdmixCollectionAudit$new(NULL, audits)$annotation_agreement(
    groups = c(p1a = "p1", p1b = "p1", p2 = "p2"))
  rownames(agree) <- paste(agree$sample, agree$type)
  expect_equal(sum(agree$nearer_to_another_type), 1L)
  expect_true(agree["p2 A", "nearer_to_another_type"])
  expect_equal(agree["p2 A", "nearest_type"], "B")
  expect_true(is.na(agree["p2 A", "within_group_distance"]))
  expect_equal(agree["p1a A", "nearest_in_group"], "p1b")
  expect_equal(agree["p1a A", "within_group_distance"], 0.05)
  expect_false(agree["p1a A", "nearer_to_another_type"])
})
