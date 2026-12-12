# Atera output bundles carry an `experiment.spatial` manifest and zipped Zarr
# stores. The store builder reads the Xenium layout, so an Atera bundle is read
# through Xenium-layout Parquet tables that the Python module celladmix.atera
# writes once under <output_dir>/atera_xenium. The conversion is not duplicated
# in R or C++: R reuses an existing conversion whose recorded source files are
# unchanged, and otherwise runs the Python command.

.celladmix_atera_stores <- c("transcripts.zarr.zip", "cells.zarr.zip", "cell_feature_matrix.zarr.zip")
.celladmix_atera_tables <- c(
  "transcripts.parquet", "cells.parquet",
  "cell_boundaries.parquet", "nucleus_boundaries.parquet"
)

# Bundle directory for an Atera output directory or its experiment.spatial;
# NULL for anything else, including directories that also have experiment.xenium.
.celladmix_atera_bundle_dir <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    return(NULL)
  }
  if (!dir.exists(path) && file.exists(path) && identical(basename(path), "experiment.spatial")) {
    path <- dirname(path)
  }
  if (dir.exists(path) && file.exists(file.path(path, "experiment.spatial")) &&
      !file.exists(file.path(path, "experiment.xenium"))) {
    return(normalizePath(path, winslash = "/", mustWork = TRUE))
  }
  NULL
}

# Central directory of a zip archive (one entry per member with its name,
# sizes and CRC-32), located through the end record or, for archives over the
# 32-bit limits, the zip64 end record. NULL when it cannot be read.
.celladmix_zip_central_directory <- function(path) {
  size <- file.info(path)$size
  if (is.na(size) || size < 22) {
    return(NULL)
  }
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  u32 <- function(bytes, at) {
    sum(as.numeric(as.integer(bytes[at + 0:3])) * 256^(0:3))
  }
  u64 <- function(bytes, at) {
    u32(bytes, at) + u32(bytes, at + 4) * 2^32
  }
  tail_length <- min(size, 22 + 65535)
  seek(con, size - tail_length)
  tail <- readBin(con, "raw", n = tail_length)
  signature <- as.raw(c(0x50, 0x4b, 0x05, 0x06))
  starts <- which(tail[seq_len(length(tail) - 3)] == signature[1])
  starts <- rev(starts[vapply(starts, function(i) identical(tail[i + 0:3], signature), logical(1))])
  if (!length(starts) || starts[1] + 19 > length(tail)) {
    return(NULL)
  }
  position <- starts[1]
  cd_size <- u32(tail, position + 12)
  cd_offset <- u32(tail, position + 16)
  if (cd_size == 4294967295 || cd_offset == 4294967295) {
    locator <- size - tail_length + position - 1 - 20
    if (locator < 0) {
      return(NULL)
    }
    seek(con, locator)
    block <- readBin(con, "raw", n = 20)
    if (length(block) != 20 || !identical(block[1:4], as.raw(c(0x50, 0x4b, 0x06, 0x07)))) {
      return(NULL)
    }
    seek(con, u64(block, 9))
    record <- readBin(con, "raw", n = 56)
    if (length(record) != 56 || !identical(record[1:4], as.raw(c(0x50, 0x4b, 0x06, 0x06)))) {
      return(NULL)
    }
    cd_size <- u64(record, 41)
    cd_offset <- u64(record, 49)
  }
  seek(con, cd_offset)
  directory <- readBin(con, "raw", n = cd_size)
  if (length(directory) != cd_size) {
    return(NULL)
  }
  directory
}

# Content signature of a bundle file, as the Python conversion records it:
# MD5 of a Zarr zip archive's central directory, or of the whole file for the
# manifest (and for an archive whose directory cannot be read).
.celladmix_atera_signature <- function(path) {
  if (!identical(basename(path), "experiment.spatial")) {
    directory <- .celladmix_zip_central_directory(path)
    if (!is.null(directory)) {
      scratch <- tempfile()
      on.exit(unlink(scratch), add = TRUE)
      writeBin(directory, scratch)
      return(unname(tools::md5sum(scratch)))
    }
  }
  unname(tools::md5sum(path))
}

# Whether `cache_dir` holds a complete conversion of the current bundle files.
# A file matches its entry in atera_source.json when its size and modification
# time are the recorded ones, or else when its size and content signature
# are (a moved or copied bundle); a record without signatures is accepted on
# equal file names and sizes. When the match needed the signatures, the
# record is updated with the present times and signatures.
.celladmix_atera_tables_current <- function(bundle_dir, cache_dir) {
  record_path <- file.path(cache_dir, "atera_source.json")
  needed <- file.path(cache_dir, c(.celladmix_atera_tables, "experiment.xenium"))
  if (!file.exists(record_path) || !all(file.exists(needed))) {
    return(FALSE)
  }
  record <- tryCatch(jsonlite::read_json(record_path), error = function(e) NULL)
  if (is.null(record) || is.null(record$files)) {
    return(FALSE)
  }
  names_checked <- c("experiment.spatial", .celladmix_atera_stores)
  rewrite <- FALSE
  unsigned <- FALSE
  for (name in names_checked) {
    path <- file.path(bundle_dir, name)
    info <- file.info(path)
    recorded <- record$files[[name]]
    if (is.na(info$size) || is.null(recorded) || !isTRUE(as.numeric(recorded$size) == info$size)) {
      return(FALSE)
    }
    if (isTRUE(as.numeric(recorded$mtime) == floor(as.numeric(info$mtime)))) {
      next
    }
    if (is.null(recorded$md5)) {
      unsigned <- TRUE
    } else if (!identical(.celladmix_atera_signature(path), recorded$md5)) {
      return(FALSE)
    }
    rewrite <- TRUE
  }
  if (rewrite) {
    for (name in names_checked) {
      path <- file.path(bundle_dir, name)
      record$files[[name]] <- list(
        size = unname(file.info(path)$size),
        mtime = floor(as.numeric(file.info(path)$mtime)),
        md5 = .celladmix_atera_signature(path)
      )
    }
    record$source_dir <- normalizePath(bundle_dir, winslash = "/", mustWork = TRUE)
    scratch <- paste0(record_path, ".tmp")
    written <- tryCatch({
      jsonlite::write_json(record, scratch, auto_unbox = TRUE, pretty = TRUE, digits = NA)
      file.rename(scratch, record_path)
    }, error = function(e) FALSE)
    if (!isTRUE(written)) {
      unlink(scratch)
    }
    message(
      if (unsigned) {
        paste0("Conversion record in ", cache_dir, " has no content signatures; the bundle files have ",
          "the recorded names and sizes, reusing the tables and recording the signatures")
      } else {
        paste0("Bundle files match the conversion in ", cache_dir, " by content; reusing the tables")
      }
    )
  }
  TRUE
}

# Python interpreter used for the conversion: option cellAdmix.python, then the
# CELLADMIX_PYTHON environment variable, then python3 on the PATH.
.celladmix_atera_python <- function() {
  python <- getOption("cellAdmix.python", Sys.getenv("CELLADMIX_PYTHON", ""))
  if (!nzchar(python)) {
    python <- Sys.which("python3")
  }
  unname(python)
}

# Return the Xenium-layout directory for an Atera bundle, converting when the
# cached tables are missing or were written from different source files.
.celladmix_atera_xenium_dir <- function(bundle_dir, output_dir, force = FALSE) {
  cache_dir <- file.path(output_dir, "atera_xenium")
  if (!isTRUE(force) && .celladmix_atera_tables_current(bundle_dir, cache_dir)) {
    return(normalizePath(cache_dir, winslash = "/", mustWork = TRUE))
  }
  args <- c("-m", "celladmix.atera", if (isTRUE(force)) "--force", shQuote(bundle_dir), shQuote(cache_dir))
  python <- .celladmix_atera_python()
  command <- paste(c(if (nzchar(python)) shQuote(python) else "python3", args), collapse = " ")
  status <- if (nzchar(python) && nzchar(Sys.which(python))) {
    tryCatch(suppressWarnings(system2(python, args)), error = function(e) 127L)
  } else {
    127L
  }
  if (!identical(as.integer(status), 0L) || !.celladmix_atera_tables_current(bundle_dir, cache_dir)) {
    stop(
      "Reading the Atera bundle ", bundle_dir, " needs its Zarr stores written as ",
      "Xenium-layout tables, which the Python package celladmix (with zarr >= 3) does. ",
      "The conversion command failed or no Python interpreter was found:\n  ", command, "\n",
      "Install celladmix for that interpreter, or set options(cellAdmix.python = ...) ",
      "or CELLADMIX_PYTHON to one that has it, or run the command yourself and retry; ",
      "the tables in ", cache_dir, " are then reused.",
      call. = FALSE
    )
  }
  normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
}
