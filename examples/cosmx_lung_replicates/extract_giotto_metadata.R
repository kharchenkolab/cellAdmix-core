# The cell metadata of every section in the published Giotto object of the CosMx lung
# dataset, as one CSV (no Giotto package needed).
# Usage: Rscript extract_giotto_metadata.R <SMI_Giotto_Object.RData> <out csv.gz>
args <- commandArgs(trailingOnly = TRUE)
env <- new.env(parent = emptyenv())
load(args[[1]], envir = env)
a <- attributes(get("gem", envir = env))
meta <- as.data.frame(a$cell_metadata$rna)
locs <- as.data.frame(a$spatial_locs$raw)
meta$sdimx <- locs$sdimx
meta$sdimy <- locs$sdimy
out <- gzfile(args[[2]], "w")
write.csv(meta, out, row.names = FALSE)
close(out)
cat("sections:", paste(names(table(meta$Run_Tissue_name)), collapse = ", "), "\n")
