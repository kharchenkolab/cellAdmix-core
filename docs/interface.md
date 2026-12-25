# The interface for other tools

Other tools can build on cellAdmix in two ways: through the R and Python
packages, or by linking the C++ core. This page names the part of the C++
core that other tools may rely on, and the matching functions of the two
packages. Everything listed here is declared in one header,
`include/celladmix/interface.hpp`; the other headers of the core are
internal to cellAdmix and may change with any version.

## Versions

Two numbers describe what a tool links against:

- The package version, `CELLADMIX_VERSION` (`0.1.0`), defined in
  `include/celladmix/version.hpp`. It is also the version of the R and
  Python packages and of the installed CMake package.
- The interface version, `CELLADMIX_INTERFACE_VERSION` (`2`), defined in
  `interface.hpp`. It increases with every change of the list on this page,
  whether a function or type changes its name, its arguments or its meaning
  or a declaration is added, so the number names one exact set of
  declarations.

The header gives both as macros and as constants (`kCelladmixVersion`,
`kCelladmixInterfaceVersion`); the linked library reports its own through
`celladmix::version()` and `celladmix::interface_version()`. A tool can
compare the two pairs to check that headers and library belong together, and
check the interface version it was written for:

```cpp
#include <celladmix/interface.hpp>

static_assert(CELLADMIX_INTERFACE_VERSION == 2, "written for interface version 2");
// at run time: std::strcmp(celladmix::version(), CELLADMIX_VERSION) == 0
```

The installed package is found with `find_package(celladmix 0.1 CONFIG)` and
linked as `celladmix::core`; [install.md](install.md#using-the-c-core-from-another-project)
describes the installation. The R and Python packages report the same
version (`celladmix_core_version()`, `celladmix.__version__`).

## The input store manifest

`read_input_store_manifest(store_dir)` reads `store.json` of an input store
(the encoded copy of a dataset's molecules that cellAdmix builds before any
analysis, see [inputs.md](inputs.md)) into an `InputStoreManifest`: the
format version, the source type and path, the source signature and
fingerprint, the signature of the row filters, the numbers of molecules,
cells and genes, and flags for the stored files and columns (`has_z`,
`has_qv`, `has_overlaps_nucleus`, `has_nucleus_distance`, `has_cell_type`
and others). For the file that holds the molecule rows of the source (the
transcript file of a Xenium bundle, the molecule table of a tabular source)
the manifest gives the path at the time the store was built
(`molecule_source_file`), the size in bytes (`molecule_source_size`), the
content signature (`molecule_source_signature`), the number of rows
(`n_source_rows`), and whether the store records which of these rows it
holds (`has_source_rows`). A tool that reads a store, or that keeps its own
data next to one, uses the manifest to check which data the store was built
from.

## The content signature of an input file

`input_file_content_signature(path)` returns a signature of one file that
does not depend on the file's location or times: `full:<hash>` for files
under 1 MiB (a hash of the whole file), `parquet-footer:<hash>` for larger
Parquet files (a hash of the footer, which holds the file metadata with the
row-group offsets and column statistics), and `head-tail:<hash>` for other
large files (a hash of the first and last 4 MiB). The hash is the 64-bit
FNV-1a hash. The store records this signature, with the file size, for every
source file, and reuses a store whose source files carry the same
signatures; a tool that records the same signature for the files it reads
can tell whether it and a store were built from the same data.

## Rows of the source file that a store holds

The molecules of a store are the rows of the source molecule file that
passed the store's filters. A Xenium store drops control features, molecules
outside the crops, molecules below `min_qv`, unassigned molecules (unless
`keep_unassigned`), and molecules removed by the cell and gene filters. A
molecule's position in the input is its zero-based rank among the rows that
remain, in file order. A row of the source file is counted from zero: the
rows of a Parquet file in file order; the records of a delimited text file
after the header, empty lines not counted.

`read_input_store_source_rows(store_dir, options)` returns, as an
`InputStoreSourceRows`, one flag per row of the source file (`in_store`) that
tells whether the store holds the row as a molecule; the molecule at
position p of the input is the p-th row that is marked. The result names the
molecule file (`source_file`, `source_name`) with its size, content
signature and number of rows, and the number of molecules. With
`options.rows = false` only this description is returned, as far as the
store records it.

The flags come from one of two places, named in `origin`:

- `"stored"`: the store's file `source_rows.parquet` (one boolean column
  `in_store`, one row per row of the source file). A store records it when
  it is built in one pass over the molecule file: from the transcript file
  of a Xenium bundle (Parquet, or delimited text when the bundle has no
  Parquet file), and from a tabular molecule file in Parquet or delimited
  text. The source file is not needed to read it.
- `"replayed"`: for a store of a Xenium Parquet transcript file that does
  not hold `source_rows.parquet`, the rows are derived from the transcript
  file. The row filters that the store's filter signature records (crops,
  `min_qv`, `keep_unassigned`, the cell filter) are applied in file order,
  and a row passes the feature filters when its feature is in the store's
  gene list (`genes.parquet`), which is the recorded result of the feature
  classification and the gene filter. The transcript file is read at the
  path the store recorded, or at `options.source_file` when the bundle was
  moved; its size, and its content signature when the store recorded one,
  must be the recorded ones. `options.num_threads` threads read the row
  groups.

Derived rows are accepted only when they reproduce the store. The number of
rows that pass must equal the store's number of molecules. In addition, the
sum over the passing rows of a 64-bit mark of the row's gene and cell,
multiplied by the row's rank plus one, must equal the same sum over the
store's molecules with their positions in the input; this holds only when
the same gene and cell stand at every position. The reader stops with an
error when either check fails, when the transcript file is not found or is
not the recorded one, and when a store without `source_rows.parquet` was
built from anything other than a Xenium Parquet transcript file.

## The Xenium feature classification

A Xenium bundle lists genes together with control features (negative
control probes and codewords, unassigned and blank codewords, genomic
controls). The input store keeps only the genes. Four declarations let a
tool classify features exactly as the store does:

- `XeniumLoadOptions`: `feature_classes` assigns classes to named features
  before the bundle's own information ("gene" keeps a feature, any other
  value sets it aside as a control of that class); `panel_feature_classes`
  holds the controls that the bundle's `gene_panel.json` lists; and
  `keep_non_gene` keeps every feature. The same structure carries the row
  filters of the store (`crops`, `cell_filter`, `gene_filter`, `min_qv`,
  `keep_unassigned`).
- `with_xenium_panel_controls(options, bundle_dir)` returns the options with
  `panel_feature_classes` filled from the bundle.
- `xenium_keeps_feature(options, name, codeword_category, is_gene)` tells
  whether a feature enters the gene matrix, given its name and, when the
  transcript table has them, its `codeword_category` and `is_gene` values.
- `xenium_parse_bool(value, default)` reads a Xenium text column such as
  `is_gene` as a boolean.

## Molecules removed by a stored correction

A factor-based correction (`correct()` of a fit or a score), a capped
correction, and a generative correction realized on the molecules
(`realize()`) are stored as a corrected run: a run directory that holds the
molecules the correction kept. Two readers tell, for every molecule,
whether the correction kept it, removed it, or did not see it, so that a
tool can read the cleaned molecules without a rewritten copy of the data:
`read_correction_removal` by position in the input, for a tool that takes
its molecules from the input store, and `read_correction_source_rows` by
row of the source molecule file, for a tool that reads that file itself. A
generative correction that is not realized removes expected amounts from
the counts, not molecules, and has no corrected run to read.

### By position in the input

`read_correction_removal(corrected_run, options)` follows identifiers that
the runs already store; nothing is recomputed. The `obs_id` column of a
corrected run's `molecules.parquet` holds, for each kept molecule, its row
in the `molecules.parquet` of the run the correction was derived from. The
`obs_id` column of a fit run holds the molecule's row in the input store's
`molecules.parquet`, and the store's own `obs_id` column holds the
molecule's position in the input. The reader walks from the corrected run to
the fit run (through further corrected runs when a correction was applied to
a corrected run) and on to the store, reading only these columns, row group
by row group, on `options.num_threads` threads.

The result, a `CorrectionRemoval`, holds one state per molecule of the input
store: 1 when the correction kept the molecule, 0 when it removed it, and -1
when the molecule was not part of the fit run (for example, outside the
fit's analysis crop). With the default order (`order = "input"`) the states
follow the positions in the input; with `order = "store"` they follow the
rows of the store's `molecules.parquet`, where molecules are grouped by
cell. The result also gives the counts of the three states, the number of
runs from the corrected run to the fit run, and the directories it used.

The runs and the store are found as follows, and each can be given
explicitly in `CorrectionRemovalOptions` instead:

- the run a correction was derived from: the parent recorded in the
  corrected run's `run.json`; when that directory no longer exists (the
  output directory was moved), the directory two levels up, where the
  standard layout `<run>/corrected/<name>` places it;
- the input store of the fit run: the store recorded among the fit run's
  source files; when that directory no longer exists, the `input_store`
  directory of the output directory that holds the fit run in its `runs`
  directory.

The reader stops with an error when the run is not a corrected run, when a
run or the store cannot be found, or when the identifiers are inconsistent:
a repeated row, or a row beyond the parent run or the store.

### By row of the source file

`read_correction_source_rows(path, options)` returns a
`CorrectionSourceRows` with one state per row of the source molecule file: 1
when the correction kept the molecule of that row, 0 when it removed it, and
-1 when it did not see the row, because the row is not a molecule of the
input store or the molecule was not part of the fit run. For a corrected
run, the states by position in the input are placed on the rows that the
store holds ([above](#rows-of-the-source-file-that-a-store-holds)); the
options `parent_run`, `input_store`, `source_file` and `num_threads` are
those of the two readers it combines. `path` is the directory of a corrected
run or a removal file (below); for the directory of a corrected run the
reader answers from the run's own removal file when that file matches the
run ([below](#the-removal-file-of-a-corrected-run)).

Besides the states the result holds

- the counts of the three states (`n_kept`, `n_removed`, `n_not_seen`) and
  `state_digest`, the 64-bit FNV-1a hash (16 hexadecimal digits) of the
  states as bytes (`0x01`, `0x00`, `0xFF`) in row order;
- the source file: `source_file` (the path the store recorded, or the given
  file), `source_name`, `source_size` (bytes), `source_signature` (its
  [content signature](#the-content-signature-of-an-input-file)) and
  `n_source_rows`. A tool that reads the file itself compares the number of
  rows, the size and the signature with those of the file it reads before it
  applies the states;
- the correction: `correction_id`, `correction_name` (the directory name of
  the corrected run), the directories of the corrected run, the fit run and
  the store, and `chain_length`. `correction_id` is the 64-bit FNV-1a hash
  (16 hexadecimal digits) over the sizes and content signatures of the
  `molecules.parquet` of every run from the corrected run to the fit run and
  of the input store. It does not depend on where the runs are, and it is
  known without reading any states;
- where the result came from: `origin` (`"runs"` or `"file"`), `path`, and
  `source_rows_origin` (`"stored"` or `"replayed"`).

With `options.states = false` the reader returns this description without
reading states. The counts and the digest are then known only for a removal
file, and the number of rows of the source file only when the removal file
or the store records it.

### The removal file

`write_correction_removal_file(rows, path)` writes a `CorrectionSourceRows`
as one Parquet file that `read_correction_source_rows` reads without the
corrected run, the fit run and the input store. It serves where those are
not at hand: the file is written on the machine that holds the runs and
carried to the machine that holds the bundle. The file has

- one column `state` (int8, compressed), with one row per row of the source
  file, in row groups of 2^24 rows;
- under the key `celladmix_removal` of the file's key-value metadata, a JSON
  object with `format` (`"celladmix_removal/1"`), `celladmix_version`, and
  every field of the result listed above except `origin` and `path`. The
  counts and the digest written are computed from the states written.

A section with 1.2 billion transcript rows gives a file of about 165 MB.
Any Parquet reader can read the file. `read_correction_source_rows` checks
that the states it reads have the recorded counts and digest, and stops with
an error for a file without the `celladmix_removal` record or with another
format.

### The removal file of a corrected run

Every correction writes the removal file of its corrected run into the run's
directory as `correction_removal.parquet`, after the run itself: the
factor-based correction, the capped correction and a generative correction
realized on the molecules alike, whether called from R, Python or the batch
scripts. The file is written when the input store records the rows of its
source file (`source_rows.parquet`). For a store that does not, the rows
would have to be derived from the source file, which the correction does not
do, and no file is written. Writing the file never makes the correction
fail: when the fit run or the input store cannot be found, or a step of
writing fails, the corrected run is kept without the file and without a
temporary file. Whenever no file is written, a file of that name already in
the directory is removed, so that the file never describes a correction
other than the run's.

The corrected run's `run.json` records the outcome in `removal_file_written`
(`true` or `false`) and `removal_file_reason`: empty when the file was
written, otherwise the reason (`"not requested"` when the correction was
asked not to write it, a statement that the store does not record the rows
of its source file, or, when an error stopped the writing, the words
`error while making the removal file:` followed by the error; when memory
ran out, the statement names the number of threads the states were read
on). An error is also reported as it happens: a line starting with
`[WARNING]` on the standard error, and a warning of the R or Python
correction. A `run.json` without these fields reads as not written, with
an empty reason.

Given the directory of a corrected run and none of the options
`parent_run`, `input_store` and `source_file`, `read_correction_source_rows`
answers from this file (`origin` `"file"`, `path` the file) when the file
records as many kept molecules (`n_kept`) as the run's `molecules.parquet`
holds and, when the runs and the store can be found, the same
`correction_id` as they give. Otherwise it reads the runs. A corrected run
copied without its fit run and store thus still gives its states, and any of
the three options makes the reader use the runs. `write_correction_removal_file`
writes the same file to any other path.

### In R and Python

```python
removal = correction.removed_molecules()               # or celladmix.read_correction_removal(path)
cleaned = removal["state"] == 1                         # one entry per molecule of the input

rows = correction.removed_source_rows()                # or celladmix.read_correction_source_rows(path)
keep = rows["state"] == 1                               # one entry per row of the source file
correction.write_removal_file("sample.removal.parquet")   # or celladmix.write_correction_removal_file(run, path)
rows = celladmix.read_correction_source_rows("sample.removal.parquet")

held = celladmix.read_input_store_source_rows(ds.store_dir)   # rows of the source file the store holds
held["in_store"], ds.ensure_store()["has_source_rows"]
```

```r
removal <- correction$removed_molecules()              # or celladmix_read_correction_removal(path)
cleaned <- removal$state == 1L

rows <- correction$removed_source_rows()               # or celladmix_read_correction_source_rows(path)
keep <- rows$state == 1L
correction$write_removal_file("sample.removal.parquet")   # or celladmix_write_correction_removal_file(run, path)
rows <- celladmix_read_correction_source_rows("sample.removal.parquet")

held <- celladmix_read_input_store_source_rows(ds$store())   # rows of the source file the store holds
held$in_store; ds$store()$has_source_rows
```

The functions accept the options of the C++ readers by name (`order`,
`parent_run`, `input_store`, `source_file`, `states`, `rows`,
`num_threads`). The store manifest that `ds.ensure_store()` (Python) and
`ds$store()` (R) return carries the fields of the manifest described
[above](#the-input-store-manifest) that name the molecule file
(`molecule_source_file`, `molecule_source_size`,
`molecule_source_signature`, `n_source_rows`, `has_source_rows`), and
`read_input_store_source_rows` (`celladmix_read_input_store_source_rows`
in R) returns the flags `in_store` of the
[rows the store holds](#rows-of-the-source-file-that-a-store-holds). The
corrections that write a corrected run (`correct()` of a fit or a score,
`realize()` of a generative model) take `removal_file` (`TRUE` in R, `True`
in Python) and leave the run's removal file out when it is false. The batch
scripts leave it out with `--no-removal-file`, and otherwise log the path of
the file in the corrected run and record it as `removal_file` in
`batch_summary.json`.
