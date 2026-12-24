# The fitted grid dataset with planted admixture that the audit tests share.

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
