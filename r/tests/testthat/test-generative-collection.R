# The generative model on several samples: what the collection holds and the
# comparison of its samples' removals.

generative_collection_model <- function() {
  # the first sample's B cells next to A express r0, a gene the second sample does not hold
  datasets <- list(
    s1 = make_audit_fit(seed = 11L, response = TRUE, n_side = 26, dataset = TRUE),
    s2 = make_audit_fit(seed = 12L, n_side = 26, dataset = TRUE))
  collection <- cellAdmixCollection(datasets)
  for (s in names(datasets)) collection$fits[[s]] <- datasets[[s]]$get_fit("audit_fx")
  audits <- collection$audit_admixture(neighbor_k = 6L, min_target_cells = 50L,
    min_reference_cells = 20L, min_excess = 50)
  model <- suppressWarnings(suppressMessages(audits$fit_generative(num_threads = 2L, neighbor_k = 24L,
    induced_z = 4, verbose = FALSE)))
  list(audits = audits, model = model)
}

test_that("the removals of samples with different gene lists are compared, a gene a sample lacks counting as absent", {
  fitted <- generative_collection_model()
  model <- fitted$model
  expect_true("r0" %in% model$models$s1$genes())
  expect_false("r0" %in% model$models$s2$genes())
  shares <- model$removed_shares(min_molecules = 10)
  r0 <- shares[shares$gene == "r0", , drop = FALSE]
  expect_gt(nrow(r0), 0)
  expect_true(all(is.na(r0$share_s2)))
  expect_true(all(!is.na(r0$molecules_s1)))
  div <- model$divergence(min_molecules = 10)
  expect_setequal(div$cell_type, c("A", "B"))
  expect_true(all(is.finite(div$tv_before)) && all(is.finite(div$tv_after)) && all(is.finite(div$share_difference)))
  expect_true(all(div$genes > 0))
  expect_gt(div$tv_before[div$cell_type == "B"], 0)
})

test_that("a collection model prepared for saving carries its removals, and one saved without them says so", {
  fitted <- generative_collection_model()
  model <- fitted$model
  summary <- model$cell_summary()
  removed <- lapply(model$models, function(m) m$removed())
  corrected <- model$correct()$cell_summary()

  bare <- tempfile(fileext = ".rds")
  saveRDS(model, bare)
  back <- readRDS(bare)
  expect_error(back$cell_summary(), "for_saving")
  expect_error(back$correct(), "for_saving")
  expect_error(back$removed_shares(min_molecules = 10), "for_saving")
  expect_identical(back$pairs(), model$pairs())

  kept <- tempfile(fileext = ".rds")
  expect_identical(model$for_saving(), model)
  saveRDS(model, kept)
  back <- readRDS(kept)
  expect_identical(back$cell_summary(), summary)
  expect_identical(lapply(back$models, function(m) m$removed()), removed)
  expect_identical(back$correct()$cell_summary(), corrected)
  expect_identical(back$removed_shares(min_molecules = 10), model$removed_shares(min_molecules = 10))
  unlink(c(bare, kept))
})

test_that("the fits and tables of the collection leave no count matrix with the samples' audits", {
  fitted <- generative_collection_model()
  model <- fitted$model
  invisible(model$pairs()); invisible(model$induced()); invisible(model$cell_summary())
  invisible(model$decision_support()); invisible(model$removed_shares(min_molecules = 10))
  invisible(model$divergence(min_molecules = 10))
  correction <- model$correct()
  invisible(correction$cell_summary()); invisible(correction$summary())
  held <- lapply(fitted$audits$audits, function(a) a$.__enclos_env__$private$.counts)
  for (s in names(held)) expect_null(held[[s]]$env$matrix, info = s)
  expect_gt(length(model$shared_programs), 0)
  report <- suppressWarnings(fitted$audits$evaluate(correction, warn_uncovered = FALSE))
  expect_setequal(report$summary()$sample, c("s1", "s2"))
  for (s in names(held)) expect_null(held[[s]]$env$matrix, info = s)
  # a model that has been released says so when its removal is asked for
  first <- model$models$s1
  first$release()
  expect_error(first$removed(), "released")
})
