# Python Bindings

The Python package exposes the same C++ analysis store and persisted run
artifacts used by the R package. The current implementation is focused on
10x Xenium and Atera bundles and the scverse ecosystem; tabular and other input
adapters can reuse the same store abstraction later.

## Install

From the repository root:

```bash
python -m pip install -e python
```

SpatialData integration requires a Python 3.11 or newer environment because
current `spatialdata`, `spatialdata-io`, and `spatialdata-plot` releases
require Python `>=3.11`. The core Python bindings themselves currently support
Python 3.8+.

See [install.md](install.md) for C++ system dependencies, optional extras, and
verification commands.

## Standalone Xenium API

```python
import celladmix as ca

ds = ca.CellAdmix("data", output_dir="out", annotation=cell_annotation)
fit = ds.fit()
score = fit.score_membrane()
rules = score.rules()
correction = score.correct(rules=rules)
counts, genes, cells = correction.counts()
```

`CellAdmix()` validates configuration and owns an on-disk output/cache
directory. The full molecule table is not loaded into Python memory. Fitting,
scoring, and correction call the C++ core through pybind11. The core reads
the molecules of a run in blocks: scoring loads the molecules of the cells
it samples, and the ensemble correction labels, scores and votes without a
table of all molecules, so a whole section goes through the same calls as a
small region (see
[Memory Use and Run Size](scoring_methods.md#memory-use-and-run-size) for
what each step holds and for the calls that still need all molecules).

An Atera output directory is passed in place of the Xenium bundle. Its Zarr
stores are written once as Xenium-layout tables under `out/atera_xenium`
(`ds.xenium_source()` returns that directory); the conversion needs the
`atera` extra (see [inputs.md](inputs.md#atera)).

Fitted runs are cached on disk by run id and reused only when the requested
parameters match the cached run: `fit()` compares the requested parameters
(and the annotation content) against the run manifest, reuses on a match with
a `Reusing cached run ...` message, and refits automatically when anything
differs, listing the changes. Omitted auto-resolved values (`ncv_k`,
`nmf_n_runs`) match whatever the cached run recorded; `overwrite=True` forces
a refit. Scores and corrections recompute on every call and never go stale.

`score.rules()` applies a native-factor false-positive check by default:
rules whose factor persists in target cells that have no source-type cells
among their nearest neighbors are flagged `keep=False` with the reason in the
`native_check` column, and `correct()` skips them. Pass `native_check=False`
to disable, or tune `native_median_thresh` and related thresholds. See the
Native-Factor Check section in
[docs/scoring_methods.md](scoring_methods.md). The veto carries through
the downstream views: `score.plot_heatmap()` marks a removal call `(*)`
instead of `*` when every one of its rules is rejected, and
`score.examples()` does not present vetoed factor/target combinations
as admixture examples.

On samples with rich intracellular structure, such as whole-transcriptome
panels, factors of intracellular compartments (for example transcripts
retained in the nucleus) can be called as admixture. `position_check=True`
in `score.rules()` and `score.correct()` adds a second veto based on where
the factor's molecules lie in the target cells: a rule is flagged
`keep=False` when they are over the nucleus at `position_max_nuclear_ratio`
(default 0.9) times the rate of all molecules of the type or more, when
their mean distance from the cell centroid relative to the cell's other
molecules is at most `position_min_relative_distance` (default 1.0), or
when fewer than `position_min_molecules` (default 2000) are available. The
reason is in the `position_check` column, next to the supporting values;
in the ensemble correction every member is vetted with its own labels. See
the Position Check section in [docs/scoring_methods.md](scoring_methods.md).

```python
rules = score.rules(position_check=True)
rules[["factor", "target_cell_type", "keep", "native_check", "position_check",
       "position_nuclear_ratio", "position_relative_distance"]]
correction = score.correct(position_check=True)
```

`score.correct()` applies the correction as a molecule-vote ensemble by
default: up to `ensemble` (default 10) of the fit's NMF restarts are scored
and vetted independently (each with its own native-factor check and, with
`position_check=True`, its own position check), and a
molecule is removed when at least `vote` (default 0.3) of the members remove
it. The
vote stabilizes the seed-dependence of single-fit corrections and acts as a
sensitivity/specificity dial (see [audit.md](audit.md)). Pass
`ensemble=1` for a single-fit correction from the selected restart;
`correction.ensemble()` reports the member count, minimum votes, and vote
histogram, and the returned `correction.rules` carry a `support` column with
the fraction of members keeping each source→target pair. The first ensemble
correction computes and caches per-member molecule labelings in the run
directory; runs fitted with `nmf_n_runs=1` (or cached runs whose stores lack
a restart member pool) fall back to the single-fit correction with a message.

The vote removes whole factors' molecules from a cell type, so where a
factor carries part of the type's own expression it removes own
molecules too. `score.correct(..., cap=model)` limits the removal in every
cell and gene to the amount a fitted generative model
(`audit.fit_generative()`, see [generative.md](generative.md)) attributes
to admixture there, times `cap_scale` (default 1), rounded stochastically
(`cap_seed`): the vote still chooses which molecules go, and where it
removes more of a gene from a cell than that amount the surplus is
restored, the molecules with the fewest votes first. `cap` also accepts a
`(removed_matrix, genes, cell_ids)` triple in genes × cells orientation
for any other count-level removal. The cap is applied in the core before
the corrected store is written (the R bindings take the same `cap`
argument in `fit$correct()`), and `correction.manifest["cap"]` records
the amount, the rounded cap and the number of molecules restored. The cap
trades recall for specificity: on a simulated pancreas section with a
known origin per molecule the ten-member vote recalls 0.79 of the
admixed molecules at 9.9% own-molecule loss and 3.3% own-marker removal,
and capped at the generative amount 0.73 at 3.5% and none, the precision
of the removal rising from 0.82 to 0.92 (the own-marker removal stays at
none at a larger `cap_scale` too, since the model's profiles are zero on
the genes a target type owns); the vote and the model place their removal in
different cells, and a strict cap only ever cuts.

`correct()` warns when a rule set removes more than 60% of a cell type's
molecules — usually a sign that the factorization has no native factor for
that type; the minimum-molecule gate for the warning is
`celladmix.fit.OVERREMOVAL_MIN_MOLECULES`.

Default behavior mirrors the R API:

- NMF method: `ls_nmf`.
- Molecule node potentials: gene-loading based scoring.
- Rank: `ceil(1.2 * number_of_annotation_labels)`, capped at 30.
- Xenium control/codeword/non-gene features are excluded during input-store
  construction. `ds.features()` lists each feature's class and the rule that
  set it, `feature_classes={"feature": "class"}` overrides the class of named
  features, and `ds.controls()` counts the controls per cell and class, with
  each cell's area and nucleus area, under the dataset's cell filter and
  minimum QV ([inputs.md](inputs.md)); `keep_non_gene=True` would instead put
  them into the gene matrix.
- NMF restarts: at least 10 by default (more on higher thread counts), with
  every restart's loadings kept as the ensemble member pool.

### Adjusting the Removal Calls by Hand

The rule table is an ordinary data frame and `correct()` applies the table it
is given, so the calls of a scoring method can be inspected and changed before
any molecule is removed. A factor that a score calls as admixture may be a
program of the target cells themselves, for example transcripts of one
subcellular compartment; its leading genes usually show this.

```python
score = fit.score_membrane()
rules = score.rules()
rules[["factor", "source_cell_type", "target_cell_type", "p_value", "keep", "native_check"]]

# what a called factor consists of
fit.factor_loadings()["F7"].nlargest(15)

# drop every call that rests on one factor
rules = rules[rules.factor != 7]
# drop one source and target pair
rules = rules[~((rules.source_cell_type == "T cell") & (rules.target_cell_type == "Tumor"))]
# restore a call that the native-factor check rejected
rules.loc[(rules.factor == 3) & (rules.target_cell_type == "Fibroblast"), "keep"] = True

correction = score.correct(rules=rules, ensemble=1)
audit.evaluate(correction).summary()
```

With `ensemble=1` the edited table is applied exactly, rule by rule, to the
labels of the selected restart; a rule can also be added by hand as a row with
`factor`, `source_cell_type` and `target_cell_type`. In the ensemble
correction the selected restart uses the edited table, and every other member
derives and checks its own rules, because factors are not numbered alike
across restarts; of those, only the rules for source and target pairs present
in the table are applied. Removing a pair from the table therefore removes it
from every member, while removing one of several factors of a pair, or
restoring a rejected call, changes the vote of the selected restart only.
The audit shows what an edited table removed and what it left.

### Loading Existing Runs

Persisted runs can be reattached without refitting or manually globbing the
private run directory layout:

```python
fit = ca.CellAdmixFit.load("out/runs/fit_rank8_ls_nmf",
                          source="data",
                          annotation=cell_annotation)
```

or, when working from an output directory:

```python
ds = ca.CellAdmix.attach_existing("out", source="data", annotation=cell_annotation)
fit = ds.load_fit("fit_rank8_ls_nmf")
```

The `source` argument is optional: without it, the source path and the filter
settings recorded in the input-store manifest are used. The output directory
may have been moved or copied, with or without its bundle: the input store is
reused when the source files match it by content, and used as it is when the
source is not available, so `fit()` and `counts()` work on it (see
[inputs.md](inputs.md#the-input-store)). A source is required for methods that
need original bundle-side files, such as membrane image discovery,
`controls()` or cell-boundary plotting.

### Factor Indexing

The Python public API uses one-based factors throughout:

- integer factor ids are in `1..K` and are stored in a `factor` column;
- display labels are strings such as `F1`, `F2`, ... in `factor_label`;
- cell-level columns remain `factor_1_fraction`, `factor_2_fraction`, ...
  and `dominant_factor` is one-based.

The on-disk `molecules.parquet` file stores the implementation label as a
zero-based integer. This is an internal detail. Use `fit.molecules(raw=True)`
only when debugging the persisted parquet representation directly.

### Scoring Additional Molecules

Small same-fit or synthetic molecule tables can be scored against the learned
factor loadings without refitting:

```python
scored = fit.score_molecules(
    new_molecules,              # columns include at least "gene"
    return_scores=True,
)
```

The returned table includes `factor`, `factor_label`, and `factor_margin`.
With `return_scores=True`, it also includes pre-smoothing soft scores in
columns `F1..FK`. These scores are the gene-loading molecule potentials used by
the default pipeline.

This helper only scores the molecule rows supplied by the caller. Molecules
removed during input-store construction, for example by a strict QV threshold
or by excluding unassigned molecules, are not recoverable from a completed run
unless they are supplied separately or the store was built with permissive
filters.

To also apply the same within-cell hard smoothing used by the fit pipeline:

```python
scored = fit.score_molecules(new_molecules, smooth=True)
```

`smooth=True` requires `cell_id`, `x`, and `y` columns. The smoothing step is
iterative hard-label ICM, not marginal-probability CRF inference, so the
`F1..FK` columns, when requested, remain the pre-smoothing soft potentials.

Cell-level `factor_K_fraction` values are fractions of molecules assigned to
each hard factor label after smoothing. They are not soft cell probabilities.

### Auditing Admixture and Verifying Cleanup

Independently of factorization and scoring, admixture can be estimated
from the dataset's spatial structure: source-marker content in target
cells rises with source-type neighbor exposure, while unexposed target
cells provide an internal negative control (see
[audit.md](audit.md) for the methodology). Because a section
shows only a slab of the tissue, cells with zero observed source-type
neighbors can still carry material from source cells above or below the
section plane; the audit therefore takes its reference level from target
cells with zero source-type cells among a progressively larger set of
nearest neighbors (up to 240, spanning only a ~100 um radius, so the
comparison stays within the local tissue neighborhood), using the largest
neighborhood that retains enough reference molecules. The `reference_kind`
and `reference_inflation` columns of `pairs()` record the neighborhood used
and how much contamination this removed from the comparison group. Marker panels are screened for likely
induced genes — exposure-linked excess disproportionate to the source
expression profile indicates a transcriptional response to proximity
rather than transferred material. The comparison profile is measured from
the source cells bordering the target type (source cells at an interface
can genuinely express activation genes above the source average, and
material transferred from them carries that share), and the test allows
for both counting noise and profile uncertainty, so small relative
deviations on large transfer channels are not flagged. Flagged genes are
excluded, replaced by the next-ranked source-specific genes, and listed
with their measured disproportionality in `markers()["induced"]` and
`markers()["induced_stats"]`. The audit measures every ordered cell-type pair
and verifies corrections against the same measurements:

```python
audit = fit.audit_admixture()
audit.pairs()                       # per-pair admixture rates and molecule estimates
audit.plot_map()                    # admixture-rate map (% of target-type molecules)
audit.plot_exposure()               # pooled excess-exposure profile, 95% intervals
audit.plot_remaining({"membrane": correction})
audit.exposure(correction=correction)   # per-bin table behind plot_exposure()
audit.remaining({"membrane": correction})  # table behind plot_remaining()

report = audit.evaluate(correction) # per-pair sensitivity, false removal,
report.summary()                    # the excess yardstick; warnings for
report.yardstick()                  # pairs left largely uncorrected and
report.plot_cleanup()               # for severe own-marker over-removal
report.plot_map()                   # admixture maps before and after the correction
```

The audit can also correct the admixture it measures, through the
generative model described in [generative.md](generative.md): each target
cell's counts are decomposed into the cell's own expression, contamination
from each detected source type, ambient background, and
neighborhood-induced expression; the contamination and ambient shares are
removed while the induced ones are retained. The fit runs in the C++ core
(seconds to a few minutes on panels of a few hundred to 5,000 genes, hours on
larger panels and whole-transcriptome datasets) and returns a
correction object that `evaluate()` accepts, together with the model's
per-cell decomposition:

```python
model = audit.fit_generative(init=nmf_fit, num_threads=8)
model.pairs                        # per-pair removed and induced molecule totals
model.induced                      # retained induced genes with disproportionality
model.composition("Exocrine epithelial", "Ductal/tumor epithelial")
                                   # per-cell dose, contamination, induced activity
correction = model.correct()       # corrected counts, induced expression kept
model.correct(retain_induced=False)  # ... or removed along with contamination
audit.evaluate(correction)         # verified like any other correction
model.realize(nmf_fit)             # a molecule-level corrected store: the
                                   # removal drawn at random per cell and gene
model.expectation("Ductal/tumor epithelial")  # the fitted components per cell and gene
model.detect_responses()           # neighbor-type associations, per type and gene
model.retain_responses(responses)  # ... kept in the correction
model.genes(), model.cells()       # the model's genes and cells, in the order of the counts
model.removed()                    # the removal per nonzero count (retain_induced=False: strict)
model.corrected_counts()           # the corrected counts as a sparse matrix (genes x cells)
model.write_corrected_counts("corrected.parquet")  # ... or as a Parquet file, by row groups
```

The `init` argument selects the expression-program initialization: an
NMF fit's factor-labeled molecules (the recommended configuration, and
the default for a fit-derived audit), `"clusters"` (the default for a
dataset-derived audit), `"pseudobulk"`, or a dict of explicit profile
matrices. With `verbose=True` (the default) the fit prints timestamped
`[INFO ...]` progress lines to standard output: its stages, and per target
type the dose prior, each expectation-maximization pass with its
log-likelihood, and the molecules attributed to contamination
([generative.md](generative.md) lists them); `verbose=False` silences them.
`audit.correct_generative()` remains as the one-call convenience.

Neither the audit nor the generative model requires a factorization:
`ds.audit_admixture()` computes the same audit straight from the
dataset's input store, so the whole chain — measure, fit the model,
correct, verify — runs without an NMF fit:

```python
audit = ds.audit_admixture()
correction = audit.fit_generative().correct()
audit.evaluate(correction)
```

`evaluate()` warns from the corrected counts themselves — a pair is
flagged when its molecules were measurably not removed, regardless of what
the correction's rule list claims. The reported rates and molecule counts
include the contamination present in zero-neighbor cells above the ambient
reference, and extrapolate the marker-panel measurement to the full
transcriptome by the markers' share of the source expression profile, kept
as the `coverage` column of `audit.pairs()`. Pair detection itself remains
based on the rise of exposed cells over unexposed ones, which no reference
choice can inflate.

## Saving the Corrected Data

Every correction, factor-based or generative, single-sample or collection,
becomes one AnnData object with `to_anndata()` (or
`celladmix.to_anndata(correction)`): the corrected counts in `X` and the
original counts in `layers["counts"]`, the removal per cell in `obs`, the
coordinates and per-cell matrices in `obsm`, the removed share per gene in
`var`, and the correction's tables in `uns["celladmix"]`. The layout is the
one the R package writes to a SingleCellExperiment, described in
[outputs.md](outputs.md). `celladmix.add_to_anndata()` adds the same content
to an object you already have, matching cells by name.

```python
adata = correction.to_anndata()
adata.write_h5ad("corrected.h5ad")
ca.add_to_anndata(existing, correction)       # layer "celladmix_corrected" and obs columns
```

A correction that removes molecules (the factor-based correction, or a
generative correction realized with `model.realize(fit)`) is stored as a
corrected run. `correction.removed_molecules()` (or
`ca.read_correction_removal(path)`) reads which molecules of the input it
removed, from the identifiers the runs store: an int8 array `state` with
one entry per molecule of the input store, in the order of the input, that
is 1 for kept, 0 for removed and -1 for molecules outside the fit, with the
counts of each. `order="store"` follows the rows of the input store
instead. `correction.removed_source_rows()` (or
`ca.read_correction_source_rows(path)`) gives the states by row of the
source molecule file (the bundle's transcript file), where -1 also marks
the rows that are not molecules of the input store, together with the size,
content signature and number of rows of that file;
`ca.read_input_store_source_rows(ds.store_dir)` gives, for every row of
that file, whether the input store holds it (`in_store`).
The correction writes these states into its run's directory as a removal
file, `correction_removal.parquet`: one Parquet file that
`ca.read_correction_source_rows` reads without the runs and the input store.
It is written when the input store records the rows of its source file, as
stores built from a transcript file do; `correction.manifest` records
whether it was written (`removal_file_written`) and, if not, why
(`removal_file_reason`), and `correct(..., removal_file=False)` (or
`model.realize(fit, removal_file=False)`) leaves it out. Given the directory
of a corrected run, `ca.read_correction_source_rows` reads the states from
this file when it matches the run, so a corrected run copied without its fit
run and store still gives them. `correction.write_removal_file(path)` (or
`ca.write_correction_removal_file(run_path, path)`) writes the same file to
another path. This lets another tool read the cleaned molecules from the
bundle, also on a machine that holds only the bundle and the removal file;
[interface.md](interface.md) gives the definitions.

```python
removal = correction.removed_molecules()
removal["n_removed"], removal["n_kept"]
cleaned = removal["state"] == 1
```

## Multi-Sample Processing

Samples that share one annotation scheme can be processed with one shared
factor space and one pooled rule set, so that replicates are treated by the
same procedure:

```python
collection = ca.CellAdmixCollection({"rep1": ds1, "rep2": ds2})
consensus = collection.fit_consensus()
score = consensus.score_bridge()
rules = score.rules()             # pooled evidence, sample_support per rule
correction = score.correct(rules=rules)
counts, genes, cells = correction.counts(sample="rep1")
score.correct(rules=rules, apply_rules="where_present")  # cohorts: skip rules on programs a sample lacks
score.correct(position_check=True)  # pooled position check on the rules and on every member
```

The consensus factorization pools the factors of every restart of every
sample, clusters them into programs, takes the per-gene median
of each program as its shared profile, and projects every sample onto the
shared profiles; scoring pools the per-sample evidence into one rule set
with per-sample support, vetted by the native-factor check and, with
`position_check=True`, by the position check on the molecules of all
samples together (`score.position_stats()` gives the pooled statistics);
correction votes with one ensemble of restarts
shared by all samples, applying every rule in every sample unless
`apply_rules="where_present"` confines each rule to the samples whose own
restarts carry its program; the audit runs per sample. Per-factor recurrence and stability
tables and a loss-gap table show how well the shared space represents each
sample. A single
dataset can be fitted against given profiles with
`ds.fit(nmf_fixed_h=profiles, nmf_fixed_h_members=members)`, where
`profiles` is a factor-by-gene frame with gene columns. See
[multisample.md](multisample.md) for the method and the diagnostics, and
the [two-replicate example](../examples/xenium_breast_replicates/breast_replicates_multisample.md)
for a rendered walkthrough with every diagnostic explained.

The generative model ([generative.md](generative.md)) runs across the
collection by the same principle: each sample is fitted on its own, the
decisions of those fits (the source and target pairs with their gene sets,
the gene ownership, the genes the induced-expression screen selected) are
pooled, and each sample is fitted again with the pooled decisions and
once more with one set of expression programs per type held fixed
(`model.shared_programs`), while the amounts, the
source profiles and every cell's admixed fraction stay the sample's own. A
gene the samples' fits assign to different owners is contested and left
untouched in both types. `groups` marks groups of replicates (the sections
of one patient), within which the decisions and programs are shared and
across which they are not, for a cohort whose same-type profiles differ
between patients; `decisions_over` and `programs_over` set each to be
shared within the groups (`"group"`, the default), over the whole
collection (`"collection"`) or not at all (`"sample"`); `detect_over`, with
the same choices, sets the samples whose summed evidence is tested for the
pairs none of them detects alone, a pair found so being fitted in all of
them.

```python
collection.fit()                                     # one factorization per sample
audits = collection.audit_admixture()                # one audit per sample
audits.plot_annotation_tree()                        # which samples' types are alike
audits.annotation_agreement(groups=patient)          # per sample and type: counterparts vs nearest other type
audits.sample_distances()                            # same-type profile distance per pair of samples
model = audits.fit_generative(groups={"rep1": "patient A", "rep2": "patient A", "s3": "patient B"})
model.decisions.summary()                            # pooled pairs, owners, screened genes
model.decision_support()                             # the samples supporting each decision
model.decisions.contested()                          # genes owned by two groups
model.divergence()                                   # distance between samples' corrected profiles
correction = model.correct()                         # per-sample corrections under the pooled decisions
correction.summary()                                 # removal per cell type per sample
counts, genes, cells = correction.counts(sample="rep1")
report = audits.evaluate(correction)                 # per-sample cleanup verification
resp = model.responses(targets=["malignant"])        # the association test alike in every sample
model.influence_table(resp)                          # the rate per neighbor, samples as columns
ca.influence_summary(resp)                           # per sample and neighboring type: genes, molecule fraction, effect
ca.plot_influence_overview(resp, columns="sample", target="malignant")   # the standard overview
```

`responses()` runs the association test of `detect_responses()` in every
sample under one design, with the type's pooled own profile as each
cell's own expectation (`own="type"`), and returns per sample, target
type, neighboring type and gene the rate per neighbor with its standard
error and z, the dose and the removal; `influence_table()` aligns one of
these values by sample, `influence_summary()` condenses the table to one
row per sample, target and neighboring type (the genes that passed, the
molecule fraction and the effect size over one gene set across the
samples) and `plot_influence_overview()` draws it, as for a single sample
([generative.md](generative.md)). See [multisample.md](multisample.md) for what a
comparison across patients needs, and the
[CosMx lung example](../examples/cosmx_lung_replicates/generative_multisample.ipynb)
for a rendered walkthrough on three serial sections.

## SpatialData API

SpatialData integration keeps SpatialData as the Python-side source of
cell-level state while cellAdmix continues to stream molecules and stains from
the original Xenium bundle:

```python
import spatialdata_io as sd_io
import celladmix as ca

sdata = sd_io.xenium("data")
ds = ca.from_spatialdata(
    sdata,
    xenium_dir="data",
    output_dir="out_spatialdata",
    annotation="cell_type",
)
fit = ds.fit()
ca.add_fit_to_spatialdata(sdata, fit)

score = fit.score_membrane()
correction = score.correct()
ca.add_corrected_counts_to_spatialdata(
    sdata,
    correction,
    layer="celladmix_corrected_counts",
)
```

The explicit `xenium_dir` argument is intentional. SpatialData objects do not
reliably preserve enough original-bundle path information to support optimized
streaming reads and membrane-image discovery.

## Examples

- [Standalone Xenium pancreas workflow](../examples/xenium_pancreas_membrane_377_full/pancreas_python_standalone.ipynb) -
  loads a Xenium bundle through the Python API, fits factors, scores membrane
  admixture, applies correction, and shows standard diagnostics.
- [SpatialData Xenium pancreas integration](../examples/xenium_pancreas_membrane_377_full/pancreas_spatialdata_integration.ipynb) -
  reads the same dataset as a `SpatialData` object, adds cellAdmix factors and
  corrected counts back into the SpatialData table, and illustrates Scanpy /
  SpatialData plotting on the outputs.
- [Standalone Xenium breast 5K workflow](../examples/xenium_breast_membrane_5k_full/breast_5k_python_standalone.ipynb) -
  the same core workflow on a full 5K-panel dataset (82.1M molecules,
  688K cells after QC).
- [Generative correction on CosMx NSCLC](../examples/cosmx_nsclc_giotto/nsclc_generative.ipynb) -
  fits the generative admixture model, maps the admixture between cell
  types, and compares the volcano of neighborhood-associated expression
  changes before and after correction; the Python counterpart of the R page
  [nsclc_generative.md](../examples/cosmx_nsclc_giotto/nsclc_generative.md).
  It attaches to the input store the R page builds from the CosMx molecule
  table.
- [Generative correction on Xenium breast 5K](../examples/xenium_breast_membrane_5k_full/breast_5k_generative.ipynb) -
  the same characterization on the 5K-panel dataset.

These notebooks are intended as starting templates. The SpatialData notebook
needs a Python 3.11+ environment with `spatialdata`, `spatialdata-io`, and
`spatialdata-plot`.

## Batch Processing

The Python package also includes a CLI wrapper for reproducible batch runs:

```bash
python scripts/celladmix_batch.py --input data --output out \
  --annotation annotations/annotation.csv.gz \
  --annotation-col merged_annotation \
  --score auto --report --threads 10
```

The script writes factor top genes, score summaries, correction rules,
correction summaries, a JSON/CSV batch summary, and optionally a compact
self-contained HTML report. See [python-batch.md](python-batch.md) for the
option list and current limitations.
