# Write data/base_identity_r.tsv: the digests of the files of the scenario of
# threads_test_base_outputs (helper-thread-identity.R) on one thread, with the
# cellAdmixCore package found first on the library path (for the fixture of
# the repository: the build before the threads).
#
# usage (from this directory): Rscript make_base_identity.R [output file] [description of the package]

args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args) >= 1L) args[[1]] else file.path("data", "base_identity_r.tsv")
package <- if (length(args) >= 2L) args[[2]] else "the installed package"
suppressPackageStartupMessages(library(cellAdmixCore))
source("helper-mock.R")
source("helper-thread-identity.R")
td <- tempfile("xenium_base_identity_")
annotation <- threads_test_bundle(td)
out <- tempfile("celladmix_base_identity_")
digests <- threads_test_base_outputs(td, annotation, out, 1L)
store <- file.path(out, "input_store", "molecules.parquet")
size <- file.info(store)$size
con <- file(store, "rb")
seek(con, max(0, size - 4096))
footer <- readBin(con, "raw", 4096)
close(con)
text <- rawToChar(footer[footer != as.raw(0)])
created_by <- regmatches(text, regexpr("parquet-cpp-arrow version [0-9.]+", text, useBytes = TRUE))
digests <- digests[order(names(digests))]
writeLines(c(
  "# Digests of the outputs of threads_test_base_outputs (helper-thread-identity.R) on one thread",
  paste("# written by make_base_identity.R with", package),
  paste0("created_by\t", created_by),
  paste0(names(digests), "\t", digests)
), target)
cat(length(digests), "digests written to", target, "\n")
unlink(c(td, out), recursive = TRUE)
