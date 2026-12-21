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
- The interface version, `CELLADMIX_INTERFACE_VERSION` (`1`), defined in
  `interface.hpp`. It changes when a function or type listed on this page
  changes its name, its arguments or its meaning. Additions that leave every
  existing call valid do not change it.

The header gives both as macros and as constants (`kCelladmixVersion`,
`kCelladmixInterfaceVersion`); the linked library reports its own through
`celladmix::version()` and `celladmix::interface_version()`. A tool can
compare the two pairs to check that headers and library belong together, and
check the interface version it was written for:

```cpp
#include <celladmix/interface.hpp>

static_assert(CELLADMIX_INTERFACE_VERSION == 1, "written for interface version 1");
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
and others). A tool that reads a store, or that keeps its own data next to
one, uses the manifest to check which data the store was built from.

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
molecules the correction kept. `read_correction_removal(corrected_run,
options)` tells, for every molecule of the input, whether the correction
kept it, removed it, or did not see it, so that a tool attached to the same
run can read the cleaned molecules without a rewritten copy of the data.
A generative correction that is not realized removes expected amounts from
the counts, not molecules, and has no corrected run to read.

The reader follows identifiers that the runs already store; nothing is
recomputed. The `obs_id` column of a corrected run's `molecules.parquet`
holds, for each kept molecule, its row in the `molecules.parquet` of the run
the correction was derived from. The `obs_id` column of a fit run holds the
molecule's row in the input store's `molecules.parquet`, and the store's own
`obs_id` column holds the molecule's position in the input: its zero-based
rank among the rows of the source file that the store kept, in file order.
The reader walks from the corrected run to the fit run (through further
corrected runs when a correction was applied to a corrected run) and on to
the store, reading only these columns, one row group at a time.

The result, a `CorrectionRemoval`, holds one state per molecule of the input
store: 1 when the correction kept the molecule, 0 when it removed it, and -1
when the molecule was not part of the fit run (for example, outside the
fit's analysis crop). With the default order (`order = "input"`) the states
follow the positions in the input defined above; with `order = "store"`
they follow the rows of the store's `molecules.parquet`, where molecules are
grouped by cell. The result also gives the counts of the three states, the
number of runs from the corrected run to the fit run, and the directories it
used.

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

The positions in the input count the rows that the store kept. A Xenium
store drops control features, molecules outside the crops, molecules below
`min_qv`, unassigned molecules (unless `keep_unassigned`), and molecules
removed by the cell and gene filters. A tool that reads the bundle's
transcript file itself reaches the same positions by applying the same
filters in file order; the feature classification above provides the
feature part of them.

The R and Python packages give the same reader:

```python
removal = correction.removed_molecules()               # or celladmix.read_correction_removal(path)
cleaned = removal["state"] == 1                         # one entry per molecule of the input
```

```r
removal <- correction$removed_molecules()              # or celladmix_read_correction_removal(path)
cleaned <- removal$state == 1L
```

Both accept `order`, `parent_run` and `input_store` with the meanings above.
