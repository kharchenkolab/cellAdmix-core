library(cellAdmixCore)

test_that("a copied bundle and output directory reuse the input store", {
  td <- tempfile("store_relocation_")
  sim <- celladmix_simulate_nsclc(transcripts_per_cell = 20L, admixture_per_target_cell = 4L, seed = 17L)
  write_mock_xenium_bundle(file.path(td, "a", "bundle"), sim)
  prep <- celladmix_prepare_xenium(file.path(td, "a", "bundle"), output_dir = file.path(td, "a", "out"))
  store <- celladmix_store(prep, store_mode = "full")
  expect_true(nzchar(jsonlite::read_json(file.path(store$path, "store.json"))$source_signature))

  # Copies get new modification times, as on another machine.
  dir.create(file.path(td, "b"))
  file.copy(file.path(td, "a", c("bundle", "out")), file.path(td, "b"), recursive = TRUE)
  copied <- celladmix_prepare_xenium(file.path(td, "b", "bundle"), output_dir = file.path(td, "b", "out"))
  molecules <- file.path(td, "b", "out", "input_store", "molecules.parquet")
  written <- file.info(molecules)$mtime
  expect_message(reused <- celladmix_store(copied, store_mode = "full"), "recorded content")
  expect_equal(file.info(molecules)$mtime, written)
  expect_true(startsWith(reused$source_path, normalizePath(file.path(td, "b"))))

  # Manifest content changed at equal size: rebuilt, with the reason.
  manifest <- file.path(td, "b", "bundle", "experiment.xenium")
  size <- file.info(manifest)$size
  writeLines(sub("0.2125", "0.2126", readLines(manifest), fixed = TRUE), manifest)
  expect_equal(file.info(manifest)$size, size)
  expect_message(celladmix_store(copied, store_mode = "full"), "experiment.xenium")
})
