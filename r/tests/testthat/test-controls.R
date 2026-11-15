# Control features of a Xenium-layout bundle: counted per cell, never in the
# gene matrix. The parquet bundle is written by the Python package's test
# fixture, so the test runs where CELLADMIX_PYTHON names a Python with pandas.

controls_test_python <- function() {
  python <- Sys.getenv("CELLADMIX_PYTHON", "")
  if (!nzchar(python)) return("")
  ok <- suppressWarnings(system2(python, c("-c", shQuote("import pandas, pyarrow")),
    stdout = FALSE, stderr = FALSE))
  if (identical(as.integer(ok), 0L)) python else ""
}

test_that("control features are counted per cell by class and left out of the genes", {
  python <- controls_test_python()
  skip_if(!nzchar(python), "CELLADMIX_PYTHON with pandas and pyarrow is not configured")
  fixture <- normalizePath(file.path(testthat::test_path(), "..", "..", "..", "python", "tests"),
    mustWork = FALSE)
  skip_if(!file.exists(file.path(fixture, "test_controls.py")), "the Python test fixture is not available")
  td <- tempfile("controls_")
  dir.create(td)
  bundle <- file.path(td, "bundle")
  status <- system2(python, c("-c", shQuote(paste0(
    "import sys; sys.path.insert(0, '", fixture, "'); from pathlib import Path; ",
    "from test_controls import make_bundle; make_bundle(Path('", bundle, "'), categories=True)"))))
  expect_equal(as.integer(status), 0L)
  ds <- cellAdmix(bundle, output_dir = file.path(td, "out"))
  expect_setequal(rownames(ds$counts()), c("GA", "GB"))
  c <- ds$controls()
  expect_equal(c$cell_id, paste0("c", 0:3))
  expect_setequal(names(c), c("cell_id", "control_negative_control_codeword", "control_negative_control_probe",
    "control_unassigned_codeword", "cell_area", "nucleus_area"))
  expect_equal(c$control_negative_control_probe, c(2L, 0L, 0L, 0L))
  expect_equal(c$control_unassigned_codeword, c(1L, 0L, 0L, 0L))
  expect_equal(c$control_negative_control_codeword, c(0L, 1L, 0L, 0L))
  expect_equal(c$cell_area, c(40, 50, 60, 70))
  strict <- cellAdmix(bundle, output_dir = file.path(td, "out_qv"), min_qv = 20)
  expect_equal(strict$controls()$control_negative_control_probe[[1]], 1L)
})

test_that("the gene panel and the user's classes decide which features are controls", {
  python <- controls_test_python()
  skip_if(!nzchar(python), "CELLADMIX_PYTHON with pandas and pyarrow is not configured")
  fixture <- normalizePath(file.path(testthat::test_path(), "..", "..", "..", "python", "tests"),
    mustWork = FALSE)
  skip_if(!file.exists(file.path(fixture, "test_controls.py")), "the Python test fixture is not available")
  td <- tempfile("panel_")
  dir.create(td)
  bundle <- file.path(td, "bundle")
  status <- system2(python, c("-c", shQuote(paste0(
    "import sys; sys.path.insert(0, '", fixture, "'); from pathlib import Path; ",
    "from test_controls import make_bundle; make_bundle(Path('", bundle, "'), categories=False, panel=True)"))))
  expect_equal(as.integer(status), 0L)
  expect_message(ds <- cellAdmix(bundle, output_dir = file.path(td, "out")), "antisense_GX")
  expect_setequal(rownames(ds$counts()), c("GA", "GB"))
  expect_equal(ds$controls()$control_negative_control_probe, c(2L, 0L, 2L, 0L))
  f <- ds$features()
  rownames(f) <- f$feature
  expect_equal(f["antisense_GX", "class"], "negative_control_probe")
  expect_equal(f["antisense_GX", "source"], "gene panel")
  expect_equal(f["antisense_GX", "molecules"], 2)
  expect_equal(f["GA", "molecules"], 12)
  expect_equal(f$class[1:2], c("gene", "gene"))
  user <- cellAdmix(bundle, output_dir = file.path(td, "out_user"),
    feature_classes = c(antisense_GX = "gene", GB = "my_control"))
  expect_setequal(rownames(user$counts()), c("GA", "antisense_GX"))
  expect_equal(user$controls()$control_my_control, c(3L, 3L, 3L, 3L))
  f <- user$features()
  rownames(f) <- f$feature
  expect_equal(f["GB", "source"], "user")
  expect_equal(f["antisense_GX", "class"], "gene")
})
