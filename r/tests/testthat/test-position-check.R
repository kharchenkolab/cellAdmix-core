# The position check on removal rules: statistics, vetoes, ensemble members.

position_genes <- list(
  A = paste0("GA", 0:4),
  B = paste0("GB", 0:4),
  N = paste0("GN", 0:4)
)

# A block of A cells next to a block of B cells. A cells carry A genes and
# B cells B genes, spread over the cell. The A cells next to the B block also
# carry B genes at their edge facing the B block (admixture) and genes of a
# nuclear program N near their centroid; B cells carry N near their centroid
# as well. Molecules within 3 um of the centroid are flagged over the nucleus.
write_position_bundle <- function(td, seed = 5L) {
  set.seed(seed)
  dir.create(td, recursive = TRUE, showWarnings = FALSE)
  writeLines(c("{", '  "run_name": "Mock Xenium",', '  "pixel_size": 0.2125,',
    '  "z_step_size": 3.0', "}"), file.path(td, "experiment.xenium"))
  cells <- list()
  mol <- list()
  disk <- function(radius, n) {
    r <- radius * sqrt(stats::runif(n))
    a <- stats::runif(n, 0, 2 * pi)
    list(x = r * cos(a), y = r * sin(a))
  }
  idx <- 0L
  for (gx in 0:15) {
    for (gy in 0:5) {
      type <- if (gx < 10) "A" else "B"
      id <- paste0("c", idx)
      idx <- idx + 1L
      cx <- gx * 20 + 10
      cy <- gy * 20 + 10
      cells[[length(cells) + 1L]] <- data.frame(cell_id = id, x_centroid = cx,
        y_centroid = cy, z_centroid = 0, cell_type = type)
      d <- disk(8, 40)
      parts <- list(data.frame(gene = rep(position_genes[[type]], 8),
        x = cx + d$x, y = cy + d$y))
      if (type == "B" || gx >= 8) {
        d <- disk(1.5, 12)
        parts[[length(parts) + 1L]] <- data.frame(
          gene = position_genes$N[(0:11 %% 5) + 1L], x = cx + d$x, y = cy + d$y)
      }
      if (type == "A" && gx >= 8) {
        parts[[length(parts) + 1L]] <- data.frame(
          gene = position_genes$B[(0:11 %% 5) + 1L],
          x = cx + stats::runif(12, 7, 8), y = cy + stats::runif(12, -3, 3))
      }
      block <- do.call(rbind, parts)
      block$cell_id <- id
      block$overlaps_nucleus <- as.integer(sqrt((block$x - cx)^2 + (block$y - cy)^2) < 3)
      mol[[length(mol) + 1L]] <- block
    }
  }
  mol <- do.call(rbind, mol)
  tx <- data.frame(transcript_id = paste0("t", seq_len(nrow(mol)) - 1L),
    cell_id = mol$cell_id, overlaps_nucleus = mol$overlaps_nucleus,
    feature_name = mol$gene, x_location = mol$x, y_location = mol$y,
    z_location = stats::runif(nrow(mol), 0, 2), qv = 30)
  utils::write.csv(tx, gzfile(file.path(td, "transcripts.csv.gz")), row.names = FALSE)
  cells <- do.call(rbind, cells)
  utils::write.csv(cells, gzfile(file.path(td, "cells.csv.gz")), row.names = FALSE)
  cells[, c("cell_id", "cell_type")]
}

position_profiles <- function(order) {
  genes <- unlist(position_genes, use.names = FALSE)
  h <- matrix(0, nrow = length(order), ncol = length(genes), dimnames = list(NULL, genes))
  for (k in seq_along(order)) h[k, position_genes[[order[[k]]]]] <- 1
  h
}

# Member 0 (selected): factors A, B, N; member 1: A, N, B.
make_position_fit <- function() {
  td <- tempfile("xenium_position_")
  annotation <- write_position_bundle(td)
  ds <- cellAdmix(td, output_dir = tempfile("celladmix_position_out_"),
    annotation = annotation, annotation_name = "cell_type",
    annotation_col = "cell_type", cell_id_col = "cell_id")
  fit <- ds$fit(annotation = "cell_type", run_id = "position", overwrite = TRUE,
    nmf_fixed_h = position_profiles(c("A", "B", "N")),
    nmf_fixed_h_members = list(position_profiles(c("A", "N", "B"))),
    nmf_n_runs = 1L, ncv_k = 8L, graph_k = 6L, seed = 3L)
  expect_equal(cellAdmixCore:::.celladmix_ensemble_prepare(fit$run$path, 2L), 2L)
  fit
}

# A score calling factors 2 and 3 as admixture from B into A.
position_score <- function(fit) {
  summary <- data.frame(target_cell_type = "A", source_cell_type = "B",
    factor = c(2L, 3L), p_value = 0.001, neg_log10_p = 3, stringsAsFactors = FALSE)
  result <- structure(list(summary = summary), class = "celladmix_bridge_result")
  annotation <- fit$dataset$annotation("cell_type", as_vector = TRUE)
  CellAdmixScore$new("position_score", "bridge", fit, result,
    annotation = list(name = "cell_type", hash = "position", labels = annotation))
}

test_that("position statistics follow the molecule positions per labeling", {
  fit <- make_position_fit()
  annotation <- fit$dataset$annotation("cell_type", as_vector = TRUE)
  stats <- cellAdmixCore:::.celladmix_position_stats(fit, annotation)
  expect_true(isTRUE(attr(stats, "has_overlaps_nucleus")))
  edge <- stats[stats$cell_type == "A" & stats$factor == 2L, ]
  nuclear <- stats[stats$cell_type == "A" & stats$factor == 3L, ]
  expect_gt(edge$relative_distance, 1.2)
  expect_lt(edge$nuclear_fraction, 0.05)
  expect_lt(nuclear$relative_distance, 0.5)
  expect_gt(nuclear$nuclear_fraction, 0.9)
  member <- cellAdmixCore:::.celladmix_position_stats(fit, annotation, member = 1L)
  m_edge <- member[member$cell_type == "A" & member$factor == 3L, ]
  m_nuclear <- member[member$cell_type == "A" & member$factor == 2L, ]
  for (col in c("n_molecules", "nuclear_fraction", "relative_distance")) {
    expect_equal(m_edge[[col]], edge[[col]])
    expect_equal(m_nuclear[[col]], nuclear[[col]])
  }
  expect_true(file.exists(file.path(fit$run$path, "scores", "position_stats_m1.parquet")))
})

test_that("the position check vetoes the nuclear rule and keeps the edge rule", {
  fit <- make_position_fit()
  score <- position_score(fit)

  # Off by default: no change to the rules or the correction.
  default <- score$rules()
  expect_identical(default, score$rules(position_check = FALSE))
  expect_false(any(startsWith(names(default), "position_")))
  a <- score$correct(name = "off_default", ensemble = 1L)
  b <- score$correct(name = "off_explicit", ensemble = 1L, position_check = FALSE)
  expect_identical(a$run$n_removed, b$run$n_removed)

  rules <- score$rules(position_check = TRUE, position_min_molecules = 10L)
  r2 <- rules[rules$factor == 2L, ]
  r3 <- rules[rules$factor == 3L, ]
  expect_identical(c(r2$native_check, r3$native_check), c("pass", "pass"))
  expect_identical(r2$position_check, "pass")
  expect_true(r2$keep)
  expect_identical(r3$position_check, "over_nucleus")
  expect_false(r3$keep)
  expect_gt(r3$position_nuclear_ratio, 0.9)
  expect_gt(r2$position_relative_distance, 1)

  loose <- score$rules(position_check = TRUE, position_min_molecules = 10L,
    position_max_nuclear_ratio = 1e6)
  expect_identical(loose$position_check[loose$factor == 3L], "not_at_edge")
  expect_identical(loose$position_check[loose$factor == 2L], "pass")

  few <- score$rules(position_check = TRUE)
  expect_true(all(few$position_check == "too_few_molecules"))
  expect_false(any(few$keep))

  alone <- score$rules(native_check = FALSE, position_check = TRUE,
    position_min_molecules = 10L)
  expect_false("native_check" %in% names(alone))
  expect_identical(alone$keep[order(alone$factor)], c(TRUE, FALSE))
})

test_that("the ensemble correction applies the position check per member", {
  fit <- make_position_fit()
  # Every member is scored with the same summary: factors 2 and 3 are
  # called in both, but are B genes in one member and N genes in the other.
  member_result <- position_score(fit)$result
  testthat::local_mocked_bindings(
    .celladmix_score_member = function(fit, score_obj, member) member_result,
    .package = "cellAdmixCore")

  position <- list(max_nuclear_ratio = 0.9, min_relative_distance = 1,
    min_molecules = 10L)
  score <- position_score(fit)
  primary <- score$rules(position_check = TRUE, position_min_molecules = 10L)
  member_rules <- cellAdmixCore:::.celladmix_ensemble_member_rules(
    fit, score, members = c(0L, 1L), selected = 0L,
    primary_rules = primary[primary$keep, , drop = FALSE], position = position)
  kept <- split(member_rules$rules$factor, member_rules$member)
  # Member 0 keeps factor 2 (B genes); member 1 keeps factor 3 (B genes).
  expect_identical(kept, list(`0` = 2L, `1` = 3L))

  checked <- position_score(fit)$correct(name = "ens_checked", ensemble = 2L,
    vote = 0.5, position_check = TRUE, position_min_molecules = 10L)
  unchecked <- position_score(fit)$correct(name = "ens_unchecked", ensemble = 2L,
    vote = 0.5)
  expect_gt(unchecked$run$n_removed, checked$run$n_removed)

  gene_counts <- function(molecules) {
    table(factor(as.character(molecules$gene), levels = fit$run$genes))
  }
  before <- gene_counts(fit$molecules())
  removed_genes <- function(correction) {
    after <- gene_counts(correction$molecules())
    names(before)[before > after]
  }
  checked_genes <- removed_genes(checked)
  expect_gt(length(checked_genes), 0L)
  expect_true(all(startsWith(checked_genes, "GB")))
  expect_true(any(startsWith(removed_genes(unchecked), "GN")))
})
