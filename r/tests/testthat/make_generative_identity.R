# Write data/generative_identity_r.tsv: the digests of the scenario of
# generative_identity_outputs (helper-generative-identity.R) on one thread,
# with the cellAdmixCore package found first on the library path (for the
# fixture of the repository: the build that read the whole molecule table
# into memory and fitted from a sparse matrix held in R).
#
# usage (from this directory): Rscript make_generative_identity.R [output file] [description of the package]

args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args) >= 1L) args[[1]] else file.path("data", "generative_identity_r.tsv")
package <- if (length(args) >= 2L) args[[2]] else "the installed package"
suppressPackageStartupMessages(library(cellAdmixCore))
source("helper-mock.R")
source("helper-audit.R")
source("helper-thread-identity.R")
source("helper-generative-identity.R")
digests <- generative_identity_outputs(generative_identity_audits(), 1L)
digests <- digests[order(names(digests))]
writeLines(c(
  "# Digests of the outputs of generative_identity_outputs (helper-generative-identity.R) on one thread",
  paste("# written by make_generative_identity.R with", package),
  paste0("platform\t", generative_identity_platform()),
  paste0(names(digests), "\t", digests)
), target)
cat(length(digests), "digests written to", target, "\n")
