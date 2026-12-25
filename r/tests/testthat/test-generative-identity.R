# The generative model of two small fitted data sets against the results
# stored from the package that read the whole molecule table into memory and
# fitted from a sparse matrix held in R (data/generative_identity_r.tsv,
# written by make_generative_identity.R with that package): the two
# removals, the pair, induced and composition tables, the programs, cell
# weights, profiles and ambient fractions, the count-level corrections with
# their cell summaries and the audit's evaluation, each through a digest of
# its bytes, for an audit of a fit, of the dataset and of a matrix, with and
# without a nucleus flag on the molecules, on one, three and eight threads.

test_that("the generative route reproduces the stored results on one, three and eight threads", {
  audits <- generative_identity_audits()
  stored <- generative_identity_stored()
  for (threads in c(1L, 3L, 8L)) {
    got <- generative_identity_outputs(audits, threads)
    expect_setequal(names(got), names(stored))
    expect_identical(names(stored)[got[names(stored)] != stored], character(0), info = paste(threads, "threads"))
  }

  # the scenario exercises the model: the screen selects the planted excess, whose share one removal keeps and the
  # other takes; and the source profile of the flagged bundle is taken apart by compartment
  model <- generative_identity_fit(audits$fit, 2L)
  expect_gt(nrow(model$induced), 0)
  expect_true(isTRUE(model$whole_cell_profiles))
  removed <- sum(generative_identity_removed(model, TRUE))
  expect_gt(removed, 100)
  expect_gt(sum(generative_identity_removed(model, FALSE)), removed + 1)
  flagged <- generative_identity_fit(audits$compartments, 2L)
  expect_false(isTRUE(flagged$whole_cell_profiles))
  outside <- generative_identity_fit(audits$compartments_outside, 2L)
  expect_gt(sum(generative_identity_removed(flagged, TRUE)), 10)
  expect_gt(sum(generative_identity_removed(outside, TRUE)), 10)
})
