# The bundle of the position-check tests, shared with the tests of the
# block-wise passes.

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
