# Helpers of test-generative-identity.R and of make_generative_identity.R:
# the scenario whose outputs are compared with those of the package that
# read the whole molecule table into memory and fitted the generative model
# from a sparse matrix held in R, and the digests of those outputs.

# The digest of the bytes of some vectors and tables: numbers as doubles,
# text joined, the columns of a table one after another.
generative_identity_digest <- function(...) {
  path <- tempfile("generative_identity_")
  on.exit(unlink(path))
  con <- file(path, "wb")
  write_one <- function(x) {
    if (is.data.frame(x)) {
      write_one(names(x))
      for (column in x) write_one(column)
    } else if (is.list(x)) {
      write_one(vapply(x, function(v) paste(as.character(v), collapse = "; "), ""))
    } else if (is.character(x) || is.factor(x)) {
      x <- as.character(x)
      writeBin(charToRaw(paste(ifelse(is.na(x), "", x), collapse = "\x1f")), con)
    } else {
      writeBin(as.numeric(x), con)
    }
  }
  for (x in list(...)) write_one(x)
  close(con)
  unname(tools::md5sum(path))
}

# The removal of a model as a vector aligned with the nonzero counts.
generative_identity_removed <- function(model, retain_induced) {
  if (is.function(model$removed)) return(model$removed(retain_induced = retain_induced))
  model$removal(retain_induced = retain_induced)@x
}

# Digests of a fitted model, its two corrections and the audit's evaluation
# of the first.
generative_identity_model <- function(prefix, audit, model) {
  out <- list()
  out$removed <- generative_identity_digest(generative_identity_removed(model, TRUE))
  out$removed_without_retention <- generative_identity_digest(generative_identity_removed(model, FALSE))
  out$pairs <- generative_identity_digest(model$pairs)
  out$induced <- generative_identity_digest(model$induced)
  out$composition <- generative_identity_digest(model$composition())
  out$close_types <- generative_identity_digest(model$close_types)
  comp <- model$.__enclos_env__$private$.components
  by_name <- function(x) do.call(generative_identity_digest, unname(x[sort(names(x))]))
  out$programs <- by_name(comp$programs)
  out$weights <- by_name(comp$weights)
  out$cells_of <- by_name(comp$cells_of)
  out$pair_profile <- by_name(comp$pair_profile)
  out$pair_induced_profile <- by_name(comp$pair_induced_profile)
  out$ambient_profile <- by_name(comp$ambient_profile)
  out$ambient_scale <- generative_identity_digest(model$ambient_fraction())
  out$n_programs <- generative_identity_digest(names(model$n_programs), model$n_programs)
  dec <- model$decisions
  out$decisions <- generative_identity_digest(dec$pairs, dec$induced, names(dec$owners), dec$owners, dec$owners2)
  out$cell_summary <- generative_identity_digest(model$cell_summary())
  out$cell_summary_without_retention <- generative_identity_digest(model$cell_summary(retain_induced = FALSE))
  for (retain in c(TRUE, FALSE)) {
    name <- if (retain) "corrected" else "corrected_without_retention"
    correction <- model$correct(retain_induced = retain)
    counts <- correction$counts()
    out[[name]] <- generative_identity_digest(counts@x, counts@i, counts@p, rownames(counts), colnames(counts))
    out[[paste0(name, "_cell_summary")]] <- generative_identity_digest(correction$cell_summary())
    if (retain) {
      report <- suppressWarnings(audit$evaluate(correction, warn_uncovered = FALSE))
      out$evaluation_pairs <- generative_identity_digest(report$pairs())
      out$evaluation_false_removal <- generative_identity_digest(report$false_removal())
      out$evaluation_yardstick <- generative_identity_digest(report$yardstick())
      out$evaluation_yardstick_genes <- generative_identity_digest(report$yardstick_genes())
    }
  }
  stats::setNames(unlist(out), paste(prefix, names(out), sep = "/"))
}

# The audits of the scenario by name, each with the arguments of its fit.
# The first data set is a tabular one without a nucleus flag, with an
# exposure-linked excess that the induced-expression screen selects (under
# the screen's settings of the audit tests); the second a Xenium bundle
# whose molecules carry the nucleus flag, so that the source profile mixes
# the molecules inside and outside nuclei.
generative_identity_audits <- function() {
  params <- list(neighbor_k = 6L, min_target_cells = 50L, min_reference_cells = 20L, min_excess = 50)
  screen <- list(neighbor_k = 24L, induced_z = 4)
  ds <- make_audit_fit(induced = TRUE, n_side = 26, dataset = TRUE)
  fit <- ds$get_fit("audit_fx")
  audits <- list()
  audits$fit <- list(audit = do.call(fit$audit_admixture, params), args = screen)
  audits$dataset <- list(audit = do.call(ds$audit_admixture, params), args = screen)
  from_matrix <- suppressMessages(do.call(cellAdmixCore:::.celladmix_audit_from_data, c(list(
    counts = fit$counts(), cells = fit$cell_factors(),
    annotation = ds$annotation(as_vector = TRUE)), params)))
  audits$matrix <- list(audit = from_matrix, args = c(screen, list(init = fit)))
  audits$matrix_pseudobulk <- list(audit = from_matrix, args = c(screen, list(init = "pseudobulk")))
  td <- tempfile("generative_identity_xenium_")
  sim <- threads_test_simulation()
  write_mock_xenium_bundle(td, sim)
  flagged <- cellAdmix(td, output_dir = tempfile("generative_identity_out_"),
    annotation = stats::setNames(sim$cells$cell_type, sim$cells$cell_id), annotation_name = "manual",
    num_threads = 2L)
  flagged_fit <- flagged$fit(rank = 2L, run_id = "identity", ncv_k = 6L, graph_k = 4L, nmf_iterations = 20L,
    nmf_n_runs = 1L, nmf_train_max_rows = 200L, num_threads = 2L, seed = 11L)
  flagged_audit <- do.call(flagged_fit$audit_admixture, params)
  audits$compartments <- list(audit = flagged_audit, args = list())
  audits$compartments_outside <- list(audit = flagged_audit, args = list(profile_compartment = "outside"))
  audits$compartments_kept_counts <- list(audit = flagged_audit,
    args = list(profile_update = "kept_counts", owned_gene_profile = "unexposed", outer_rounds = 3L))
  audits
}

generative_identity_fit <- function(entry, threads) {
  suppressWarnings(suppressMessages(do.call(entry$audit$fit_generative,
    c(list(num_threads = threads, verbose = FALSE), entry$args))))
}

generative_identity_outputs <- function(audits, threads) {
  unlist(unname(lapply(names(audits), function(name) {
    generative_identity_model(name, audits[[name]]$audit, generative_identity_fit(audits[[name]], threads))
  })))
}

# The machine and C library the digests depend on: the fits use the
# library's exp and log, whose last digits another library may round
# differently.
generative_identity_platform <- function() {
  libc <- tryCatch(suppressWarnings(system2("getconf", "GNU_LIBC_VERSION", stdout = TRUE, stderr = FALSE)),
    error = function(e) character())
  paste(R.version$arch, if (length(libc) == 1L && nzchar(libc)) libc else "another C library")
}

# The stored digests by name, with the platform they were made on as the
# attribute "platform".
generative_identity_stored <- function(path = file.path("data", "generative_identity_r.tsv")) {
  lines <- readLines(path)
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  parts <- strsplit(lines, "\t", fixed = TRUE)
  stored <- stats::setNames(vapply(parts, `[[`, "", 2), vapply(parts, `[[`, "", 1))
  made_on <- if ("platform" %in% names(stored)) stored[["platform"]] else ""
  structure(stored[names(stored) != "platform"], platform = made_on)
}

# Compare the outputs on several numbers of threads with each other, and
# those on one thread with the stored digests where the platform is the one
# the digests were made on (otherwise the comparison is skipped).
expect_stored_identity <- function(results, stored) {
  first <- results[[1]]
  for (i in seq_along(results)[-1]) {
    testthat::expect_identical(names(first)[results[[i]][names(first)] != first], character(0),
      info = paste(names(results)[[i]], "threads against", names(results)[[1]]))
  }
  testthat::expect_setequal(names(first), names(stored))
  made_on <- attr(stored, "platform")
  testthat::skip_if(!identical(made_on, generative_identity_platform()),
    sprintf("the stored digests were made on '%s', this is '%s': the last digits of the library's exp and log may differ",
      made_on, generative_identity_platform()))
  testthat::expect_identical(names(stored)[first[names(stored)] != stored], character(0))
}
