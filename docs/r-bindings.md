# R Bindings

The R package `cellAdmixCore` exposes the C++ cellAdmix implementation through
an R6 workflow. The public interface is centered on the `cellAdmix()`
constructor, which records the input source, creates an output/cache directory,
and returns a dataset object.

The R layer keeps small cell-level state in memory, such as annotations and
metadata. Large molecule tables and fitted run artifacts are handled by the C++
core through file-backed stores. The core reads the molecules of a run in
blocks: scoring loads the molecules of the cells it samples, and the
ensemble correction labels, scores and votes without a table of all
molecules, so a whole section goes through the same calls as a small region
(see [Memory Use and Run Size](scoring_methods.md#memory-use-and-run-size)
for what each step holds and for the calls that still need all molecules).

See [install.md](install.md) for R package installation and system
dependencies.

## Basic Workflow

```r
library(cellAdmixCore)

ds <- cellAdmix("data", output_dir = "out", annotation = cell_annotation)
fit <- ds$fit()
score <- fit$score_membrane()
rules <- score$rules()
correction <- score$correct(rules = rules)
corrected_counts <- correction$counts()
```

The main objects are:

| Object | Purpose |
|---|---|
| `CellAdmixDataset` | Input source, output directory, annotations, clustering results, and fitted runs. |
| `CellAdmixFit` | NMF factors, molecule assignments, smoothed labels, cell-level factor fractions, and plotting helpers. |
| `CellAdmixScore` | Source/target/factor admixture evidence from bridge, membrane, or coherence scoring. |
| `CellAdmixCorrection` | Rule-based molecule removal results and corrected sparse counts. |
| `CellAdmixCollection` | Several per-sample datasets processed as one analysis; see [multisample.md](multisample.md). |

## Input Sources

### Xenium Bundles

```r
ds <- cellAdmix("data", output_dir = "out", annotation = cell_annotation)
```

Xenium is the primary high-performance path. The C++ backend reads the Xenium
bundle and stores encoded molecules, cells, genes, and reusable intermediate
artifacts in `output_dir`.

By default, Xenium control/codeword/non-gene features are excluded while
building the input store. `ds$features()` lists each feature's class and the
rule that set it, `feature_classes = c(feature = "class")` overrides the
class of named features, and `ds$controls()` counts the controls per cell and
class, with each cell's area and nucleus area, under the dataset's crops, cell
filter and minimum QV ([inputs.md](inputs.md)); `keep_non_gene = TRUE` would
instead put them into the gene matrix.

10x Atera output directories (with `experiment.spatial` and zipped Zarr
stores) are passed the same way. Their stores are written once as
Xenium-layout tables under `output_dir/atera_xenium` by the Python command
`python -m celladmix.atera`, which R runs with the interpreter set by
`options(cellAdmix.python = ...)` or `CELLADMIX_PYTHON`.

See [inputs.md](inputs.md) for supported Xenium and Atera files, stain-image
discovery, and cropping/filtering options.

### Tabular Molecule Tables

```r
schema <- celladmix_schema(cell_metadata = "prepared/cell_metadata.csv.gz",
  cell_metadata_cell = "cell", cell_metadata_cell_type = "cell_type")

ds <- cellAdmix("prepared/molecules.csv.gz", output_dir = "out",
  format = "tabular", schema = schema)
```

Tabular inputs support CSV, gzip-compressed CSV, TSV, gzip-compressed TSV, and
Parquet molecule tables.

### Seurat Objects

```r
seu <- LoadXenium("data", molecule.coordinates = FALSE)
seu$cell_type <- ...

ds <- cellAdmix(seu, xenium_dir = "data", output_dir = "out",
  annotation = "cell_type")
fit <- ds$fit()
score <- fit$score_membrane()
correction <- score$correct(rules = score$rules())

seu <- celladmix_add_to_seurat(seu, fit = fit, score = score,
  correction = correction, corrected_assay = "cellAdmix")
```

The Seurat object supplies the active cells, features, annotations, and
downstream storage target. The Xenium bundle supplies the full transcript table
needed by the molecule-level cellAdmix workflow.

## Fitting

```r
fit <- ds$fit()
```

`fit()` builds molecule-centered neighborhood composition vectors, fits NMF
factors, assigns molecules to factors, applies spatial smoothing, and summarizes
factor fractions at cell level.

The default rank is derived from the active annotation. The default NMF method
is `ls_nmf`, the weighted least-squares formulation of the original cellAdmix:
across datasets it recovers cell-type-native factors far more reproducibly
than the KL variants (gene-ownership correlation 0.92 versus 0.48 between
restarts; see [audit.md](audit.md), Figure 2a), and the
factor decomposition it aims for — native factors per cell type or state,
with admixture read from their minor contributions in non-native cells —
matches the scoring model directly. In cleanup benchmarks
([audit.md](audit.md)) the most effective variant follows the
scoring method: `invsqrt_kl` paired with membrane scoring on stained data,
`ls_nmf` paired with bridge scoring — the pancreas quickstart follows this
pairing.

The NCV neighborhood size `ncv_k` is resolved automatically from the data:
it grows with the square root of the panel size (a ~400-gene panel keeps the
historical value of 20; a 5,000-gene panel resolves to ~70) and is capped at
half the median cell's molecule count to preserve sub-cellular locality. The
resolved value is logged during the fit and recorded in the run manifest.
Passing an explicit `ncv_k` overrides resolution; a warning is raised when an
explicit value leaves fewer than one neighborhood draw per 100 panel genes,
since such neighborhoods carry too little gene co-occurrence signal for
reproducible factors.

Supported `nmf_variant` values:

| `nmf_variant` | Description |
|---|---|
| `ls_nmf` | Default weighted least-squares NMF (original cellAdmix formulation). |
| `invsqrt_kl` | Sparse KL-NMF with inverse-square-root gene-prevalence weighting. |
| `kl` | Sparse KL-NMF without gene weighting. |
| `sqrt_kl` | Sparse KL-NMF after square-root transformation of NCV counts. |

Fitted runs are cached on disk by run id and reused **only when the requested
parameters match the cached run**: on each `fit()` call the requested
parameters (and the annotation content) are compared against the values
recorded in the run manifest. A match reuses the run with a
`Reusing cached run ...` message; any difference triggers an automatic refit
with the changed parameters spelled out
(`Parameters changed for run ... (ncv_k: 20 -> 71); refitting`).
Automatically resolved values (an omitted `ncv_k` or `nmf_n_runs`) match
whatever the cached run recorded. `overwrite = TRUE` forces a refit even when
parameters match — useful after package upgrades, which are reported in the
reuse message but do not trigger refits on their own. Scores and corrections
are recomputed on every call and never go stale.

A fit can also be made against given gene profiles instead of a
factorization: `ds$fit(nmf_fixed_h = profiles)` labels every molecule
against the supplied factor-by-gene matrix (gene names as column names) in
its given order, and `nmf_fixed_h_members` supplies a list of matrices of
the same shape as the run's ensemble member pool. This is the projection
step of the multi-sample consensus factorization
([multisample.md](multisample.md)).

Useful fit diagnostics:

```r
fit$plot_loadings()
fit$plot_stability()
fit$cell_factors()
```

With `nmf_n_runs > 1` (default: at least 10 restarts, one per thread above
that), the fit records a per-factor restart stability diagnostic. Factors
below the stability threshold (0.3) are seed-dependent rather than
reproducible structure and should be interpreted with caution — the default
ensemble correction votes across the restarts rather than trusting any
single one; the number of stable factors is also the primary rank signal. See
[NMF restart stability](nmf_stability.md) for the definition, the restart
initialization recipe, and interpretation guidance.

## Scoring

Scoring interprets NMF factors as potential source/target admixture patterns.

```r
membrane_score <- fit$score_membrane()
bridge_score <- fit$score_bridge()
coherence_score <- fit$score_coherence()
```

Common score operations:

```r
score$plot_heatmap()
score$plot_pairs()
rules <- score$rules(p_thresh = 0.1)
```

Rules pass a native-factor false-positive check by default: each rule is
tested against target cells that have no source-type cells among their
nearest neighbors, and rules whose factor persists in those source-distant
cells are flagged `keep = FALSE` with the reason in the `native_check` column
(supporting evidence columns included). Correction skips flagged rules; pass
`native_check = FALSE` to disable, or adjust `native_median_thresh` and
related thresholds. See the Native-Factor Check section in
[scoring_methods.md](scoring_methods.md).

The check's outcome is carried through the downstream views so they show
what the correction will actually apply: on `score$plot_heatmap()`, a
removal call whose every rule the check rejects is marked `(*)` instead of
`*` (with a caption line noting the veto), and `score$examples()` does not
present a vetoed factor/target combination as an admixture example.
Explicitly requested example cells are unaffected.

On samples with rich intracellular structure, such as whole-transcriptome
panels, factors of intracellular compartments (for example transcripts
retained in the nucleus) can be called as admixture. `position_check = TRUE`
in `score$rules()` and `score$correct()` adds a second veto based on where
the factor's molecules lie in the target cells: a rule is flagged
`keep = FALSE` when they are over the nucleus at `position_max_nuclear_ratio`
(default 0.9) times the rate of all molecules of the type or more, when
their mean distance from the cell centroid relative to the cell's other
molecules is at most `position_min_relative_distance` (default 1.0), or when
fewer than `position_min_molecules` (default 2000) are available. The reason
is in the `position_check` column, next to the supporting values; in the
ensemble correction every member is vetted with its own labels. See the
Position Check section in [scoring_methods.md](scoring_methods.md).

```r
rules <- score$rules(position_check = TRUE)
rules[, c("factor", "target_cell_type", "keep", "native_check", "position_check",
  "position_nuclear_ratio", "position_relative_distance")]
correction <- score$correct(position_check = TRUE)
```

### Adjusting the removal calls by hand

The rule table is an ordinary data frame and `score$correct()` applies the
table it is given, so the calls of a scoring method can be inspected and
changed before any molecule is removed. A factor that a score calls as
admixture may be a program of the target cells themselves, for example
transcripts of one subcellular compartment; `fit$plot_loadings()` shows the
leading genes of every factor.

```r
score <- fit$score_membrane()
rules <- score$rules()
rules[, c("factor", "source_cell_type", "target_cell_type", "p_value", "keep", "native_check")]

# drop every call that rests on one factor
rules <- rules[rules$factor != 7, ]
# drop one source and target pair
rules <- rules[!(rules$source_cell_type == "T cell" & rules$target_cell_type == "Tumor"), ]
# restore a call that the native-factor check rejected
rules$keep[rules$factor == 3 & rules$target_cell_type == "Fibroblast"] <- TRUE

correction <- score$correct(rules = rules, ensemble = 1)
audit$evaluate(correction)$summary()
```

With `ensemble = 1` the edited table is applied exactly, rule by rule, to the
labels of the selected restart; a rule can also be added by hand as a row with
`factor`, `source_cell_type` and `target_cell_type`. In the ensemble
correction the selected restart uses the edited table, and every other member
derives and checks its own rules, because factors are not numbered alike
across restarts; of those, only the rules for source and target pairs present
in the table are applied. Removing a pair from the table therefore removes it
from every member, while removing one of several factors of a pair, or
restoring a rejected call, changes the vote of the selected restart only.
The audit shows what an edited table removed and what it left.

## Auditing Admixture and Verifying Cleanup

Independently of factorization and scoring, the amount of admixture in a
dataset can be estimated from its spatial structure: source-marker content
in target cells rises with the number of source-type neighbor cells, while
unexposed target cells provide an internal negative control (see
[audit.md](audit.md) for the methodology). Because a tissue
section shows only a slab of the tissue, cells with zero observed
source-type neighbors can still be contaminated by source cells just above
or below the section plane; the audit therefore takes its reference level
from target cells with zero source-type cells among a progressively larger
set of nearest neighbors (up to 240, spanning only a ~100 um radius, so the
comparison stays within the local tissue neighborhood), using the largest
neighborhood that retains enough reference molecules. The `reference_kind`
and `reference_inflation` columns of `pairs()` record the neighborhood used
and how much contamination this removed from the comparison group. Marker panels are also screened for likely induced
genes — genes whose exposure-linked excess is disproportionate to the
source expression profile reflect a transcriptional response to proximity
rather than transferred material. The comparison profile is measured from
the source cells bordering the target type (source cells at an interface
can genuinely express activation genes above the source average, and
material transferred from them carries that share), and the test allows
for both counting noise and profile uncertainty, so small relative
deviations on large transfer channels are not flagged. Flagged genes are
excluded from the panels, replaced by the next-ranked source-specific
genes, and listed with their measured disproportionality in
`markers()$induced` and `markers()$induced_stats`. The audit measures every ordered cell-type
pair:

```r
audit <- fit$audit_admixture()
audit$pairs()                      # per-pair admixture rates and molecule estimates
audit$plot_map()                   # admixture-rate map (% of target-type molecules)
audit$plot_exposure()              # pooled excess-exposure profile, 95% intervals
audit$plot_exposure("Exocrine epithelial", "Endothelial", correction = correction)
audit$plot_remaining(list(membrane = correction))  # admixture left per correction
audit$exposure(correction = correction)            # per-bin table behind plot_exposure()
audit$remaining(list(membrane = correction))       # table behind plot_remaining()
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

```r
model <- audit$fit_generative(init = nmf_fit, num_threads = 8)
model$pairs                        # per-pair removed and induced molecule totals
model$induced                      # retained induced genes with disproportionality
model$composition("Exocrine epithelial", "Ductal/tumor epithelial")
                                   # per-cell dose, contamination, induced activity
correction <- model$correct()      # corrected counts, induced expression kept
model$correct(retain_induced = FALSE)  # ... or removed along with contamination
audit$evaluate(correction)         # verified like any other correction
model$expectation("Ductal/tumor epithelial")  # the fitted components per cell and gene
model$detect_responses()           # neighbor-type associations, per type and gene
model$retain_responses(responses)  # ... kept in the correction
celladmix_influence_summary(responses)        # one row per neighboring type and target
celladmix_plot_influence_overview(responses)  # the standard overview, two panels
model$realize(nmf_fit)             # a molecule-level corrected store: the
                                   # removal drawn at random per cell and gene
```

The factor-based cleanup takes the model's removal as a limit per cell
and gene, `nmf_fit$correct(score, cap = model)`: the vote still chooses
which molecules go, and where it removes more of a gene from a cell than
`cap_scale` times the model's amount the surplus is restored, the
molecules with the fewest votes first (see
[python-bindings.md](python-bindings.md) for the measured trade-off).

The `init` argument selects the expression-program initialization: an
NMF fit's factor-labeled molecules (the recommended configuration, and
the default for a fit-derived audit), `"clusters"` (the default for a
dataset-derived audit), `"pseudobulk"`, or a named list of explicit
profile matrices. `verbose = TRUE` prints timestamped `[INFO ...]`
progress lines while the fit runs — its stages, and per target type the
dose prior, each expectation-maximization pass with its log-likelihood,
and the molecules attributed to contamination — which is useful for
long fits on large datasets.
`audit$correct_generative()` remains as the one-call convenience.

Neither the audit nor the generative model requires a factorization:
`ds$audit_admixture()` computes the same audit straight from the
dataset's input store, so the whole chain — measure, fit the model,
correct, verify — runs without an NMF fit:

```r
audit <- ds$audit_admixture()
correction <- audit$fit_generative()$correct()
audit$evaluate(correction)
```

The model takes each label's pooled expression profile as what its
cells express, so two labels whose profiles are nearly the same are
one type to it. `ds$plot_annotation_tree()` draws the labels of the
active annotation (`audit$plot_annotation_tree(labels)` any labeling of
the audit's cells) arranged by the total-variation distance between
their profiles, every branch under 0.15 colored as a set the model
cannot tell apart, with coarser annotation levels as strips beside the
labels (`levels = list(L1 = ..., L2 = ...)`, from the coarsest to the
finest) and the sampling noise of a distance as a gray band. A set is
either two names for one population, to be given one label or one
source type, or a population made largely of another's material, which
keeps its label; a set whose strip shows two values of the level used
as the fit's types is a population the grouping splits.

`audit$evaluate(correction)` verifies a correction against the same
measurements: per-pair cleanup sensitivity, the own-marker false-removal
rate per cell type (removal of near-surely-genuine molecules), the excess
yardstick (per cell type, the share of the shed genes' content above the
level in the type's reference cells against the share removed; see
[audit.md](audit.md)), a warning
for any detected pair whose molecules the correction measurably failed to
remove (based on the corrected counts themselves, since ensemble members
can remove molecules for pairs absent from the primary rule list and rules
can exist yet remove nothing), and a severe-over-removal warning when a
type loses more than 25% of its own-marker molecules.

```r
report <- audit$evaluate(correction)
report$summary()
report$yardstick()
report$plot_cleanup()
report$plot_map()                  # admixture maps before and after the correction
```

The reported rates and molecule counts include the contamination present
in zero-neighbor cells above the ambient reference, and extrapolate the
marker-panel measurement to the full transcriptome by the markers' share
of the source expression profile, kept as the `coverage` column of
`audit$pairs()`. Pair detection itself remains based on the rise of
exposed cells over unexposed ones, which no reference choice can inflate.

Example-cell overlays show molecule-level evidence around selected target
cells. For Xenium-backed fits, the DAPI/membrane stain background, cell
boundaries, and cell-type contour coloring are discovered automatically:

```r
score$plot_examples()                              # auto-selected cells
score$plot_examples(cells = c("cell-1", "cell-2")) # specific cells
score$plot_example("cell-1", stains = NULL)        # one cell, no background
```

Pass `color_cell_types = FALSE` to drop the cell-type contours, or explicit
`stains` / `boundaries` / `cell_types` arguments to override discovery.

See [scoring_methods.md](scoring_methods.md) for method definitions and tradeoffs.

## Correction

```r
correction <- score$correct(rules = rules, name = "clean")
corrected_counts <- correction$counts()
correction$summary()
correction$plot_removed_molecules()
correction$ensemble()   # member count, vote threshold, vote histogram
```

Correction removes molecules assigned to rule-supported admixture factors in
their target cell types and returns sparse corrected counts.

By default the correction is a molecule-vote ensemble over the fit's NMF
restarts: each restart's factorization labels every molecule, is scored with
the same method and parameters, and is vetted by its own native-factor
check (and, with `position_check = TRUE`, its own position check); a molecule is removed when at least `vote` (default 0.3) of the
members remove it. Single-fit corrections are highly seed-dependent, and the
vote both stabilizes them and consistently reaches the upper range of the
individual restarts on the cleanup benchmark (see
[audit.md](audit.md)), with the threshold acting as a
sensitivity/specificity dial:

```r
score$correct()               # ensemble over up to 10 restarts, vote = 0.3
score$correct(vote = 0.5)     # stricter: majority vote, higher specificity
score$correct(ensemble = 1)   # single-fit correction from the selected restart
```

The first ensemble correction computes and caches per-member molecule
labelings in the run directory (one projection and smoothing pass per
member); re-voting at a different threshold reuses the cached member rules.
When `rules` is passed explicitly, its source→target pairs restrict every
member, so vetoed pairs stay vetoed across the ensemble; the returned
correction's `rules` carry a `support` column giving the fraction of members
that independently kept each pair. Runs fitted with `nmf_n_runs = 1` (or
cached runs whose stores lack a restart member pool) fall back to the
single-fit correction with a message.

`correct()` warns when a rule set removes more than 60% of a cell type's
molecules — usually a sign that the factorization has no native factor for
that type; the minimum-molecule gate for the warning is
`options(celladmix.overremoval_min_molecules = )`.

The corrected run stores the molecules the correction kept.
`correction$removed_molecules()` (or
`celladmix_read_correction_removal(path)`) reads which molecules of the
input were removed, from the identifiers the runs store: an integer vector
`state` with one entry per molecule of the input store, in the order of the
input, that is 1 for kept, 0 for removed and -1 for molecules outside the
fit, with the counts of each; `order = "store"` follows the rows of the
input store instead. `correction$removed_source_rows()` (or
`celladmix_read_correction_source_rows(path)`) gives the states by row of
the source molecule file (the bundle's transcript file), where -1 also marks
the rows that are not molecules of the input store, together with the size,
content signature and number of rows of that file;
`celladmix_read_input_store_source_rows(ds$store())` gives, for every row
of that file, whether the input store holds it (`in_store`).
The correction writes these states into its run's directory as a removal
file, `correction_removal.parquet`: one Parquet file that
`celladmix_read_correction_source_rows()` reads without the runs and the
input store. It is written when the input store records the rows of its
source file, as stores built from a transcript or molecule file do;
`correction$run$removal_file_written` and
`correction$run$removal_file_reason` tell whether it was written and, if
not, why, and `correct(removal_file = FALSE)` leaves it out. Given the
directory of a corrected run, `celladmix_read_correction_source_rows()`
reads the states from this file when it matches the run, so a corrected run
copied without its fit run and store still gives them.
`correction$write_removal_file(path)` (or
`celladmix_write_correction_removal_file(run, path)`) writes the same file
to another path. The same holds for a generative correction realized on the
molecules with `model$realize(fit)`. Another tool can use these readers to
read the cleaned molecules from the bundle, also on a machine that holds
only the bundle and the removal file; [interface.md](interface.md) gives the
definitions.

```r
removal <- correction$removed_molecules()
removal$n_removed
cleaned <- removal$state == 1L
```

### Saving the corrected data

Every correction, factor-based or generative, single-sample or
collection, becomes one `SingleCellExperiment` with `$to_sce()` (or
`celladmix_as_sce(correction)`): the corrected counts as the assay
`corrected` and the original counts as `counts`, the removal per cell in
`colData`, the coordinates and per-cell matrices in `reducedDims`, the
removed share per gene in `rowData`, and the correction's tables in
`metadata(sce)$celladmix`. The layout is the one the Python package
writes to AnnData, described in [outputs.md](outputs.md).
`celladmix_add_to_sce()` and `celladmix_add_to_seurat()` add the same
content to an object you already have, matching cells by name.

```r
sce <- correction$to_sce()
saveRDS(sce, "corrected.rds")
seu <- celladmix_add_to_seurat(seu, correction = correction)   # assay "cellAdmix" and metadata
```

## Multi-Sample Processing

Samples that share one annotation scheme can be processed with one shared
factor space and one pooled rule set, so that replicates are treated by the
same procedure:

```r
collection <- cellAdmixCollection(list(rep1 = ds1, rep2 = ds2))
consensus <- collection$fit_consensus()
score <- consensus$score_bridge()
rules <- score$rules()            # pooled evidence, sample_support per rule
correction <- score$correct(rules = rules)
correction$counts(sample = "rep1")
score$correct(rules = rules, apply_rules = "where_present")  # cohorts: skip rules on programs a sample lacks
score$correct(position_check = TRUE)  # pooled position check on the rules and on every member
```

The consensus factorization pools the factors of every restart of every
sample, clusters them into programs, takes the per-gene median
of each program as its shared profile, and projects every sample onto the
shared profiles; scoring pools the per-sample evidence into one rule set
with per-sample support, vetted by the native-factor check and, with
`position_check = TRUE`, by the position check on the molecules of all
samples together (`score$position_stats()` gives the pooled statistics);
correction votes with one ensemble of restarts
shared by all samples, applying every rule in every sample unless
`apply_rules = "where_present"` confines each rule to the samples whose
own restarts carry its program; the audit runs per sample. Per-factor recurrence and stability
tables and a loss-gap table show how well the shared space represents each
sample. The generative model is fitted on every sample alike through the
collection's audit: `audits <- collection$audit_admixture()` makes one
audit per sample, `audits$fit_generative()` fits each sample on its own,
pools the decisions of those fits (the pairs with their gene sets, the
gene ownership with the genes the samples' own fits assign to different
owners contested and untouchable in both, the genes the screens
selected; `model$decisions`, `summary(model$decisions)`,
`celladmix_contested_genes(model$decisions)`, `model$decision_support()`)
and fits each
sample again with them, and once more with one set of expression programs
per type held fixed (`model$shared_programs`), and
`model$correct()` returns the per-sample corrections
(`counts(sample = "rep1")`, `summary()`); the amounts stay each sample's
own, the source profiles included unless `profiles = TRUE` asks for one
profile per pair averaged over the samples. `groups` marks groups of
replicates, within which the decisions and programs are shared;
`decisions_over` and `programs_over` set each to be shared within the
groups (`"group"`, the default), over the whole collection
(`"collection"`) or not at all (`"sample"`); `detect_over`, with the same
choices, sets the samples whose summed evidence is tested for the pairs
none of them detects alone, a pair found so being fitted in all of them.
`celladmix_pool_decisions(models)` makes the pooled set from any models,
`celladmix_share_programs(models)` the shared programs, and
`audit$fit_generative(decisions = ...)` fits one sample with them. See
[multisample.md](multisample.md) for the method and the diagnostics, and
the [two-replicate example](../examples/xenium_breast_replicates/breast_replicates_multisample.md)
for a rendered walkthrough with every diagnostic explained, and the
[CosMx replicate example](../examples/cosmx_lung_replicates/generative_multisample.md)
for the generative model on three serial sections of one patient, and
the [CosMx cohort example](../examples/cosmx_lung_cohort/generative_cohort.md)
for eight sections of five patients grouped by patient, with the
overview of influences and a comparison between patients.

## Clustering and Annotation

If no annotation is supplied, cellAdmix can generate provisional clustering
labels:

```r
clust <- ds$cluster(name = "cluster", active = TRUE)
plot(clust)
```

These clusters are intended as quick labels for testing or exploratory runs.
Curated or externally derived annotations should be preferred for biological
analysis.

## Batch Processing

For CLI-style processing:

```bash
Rscript scripts/celladmix_batch.R --input data --output out \
  --annotation annotations/annotation.csv.gz \
  --annotation-col merged_annotation \
  --score auto \
  --report \
  --threads 10
```

`--score auto` uses membrane scoring when a membrane stain is discovered and
falls back to bridge scoring otherwise. If no annotation is supplied, the script
stops unless `--auto-annotate` is passed. The correction's removal file is
written into its corrected run as `correction_removal.parquet`; the script
logs its path and records it as `removal_file` in `batch_summary.json`, and
`--no-removal-file` leaves it out.

Run:

```bash
Rscript scripts/celladmix_batch.R --help
```

for the full option list.

## Example Notebooks

- [Pancreas quickstart](../examples/xenium_pancreas_membrane_377_full/pancreas_quickstart.md): the recommended workflow in its shortest form - fit, audit, correct, verify.
- [Minimal CosMx NSCLC tutorial](../examples/cosmx_nsclc_giotto/celladmix_cosmx_minimal.md): a compact tabular example mirroring the original cellAdmix [NSCLC tutorial](https://github.com/kharchenkolab/cellAdmix/blob/main/vignettes/NSCLC_tutorial_fulldata.ipynb).
- [Detailed Xenium pancreas tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_membrane_scoring_clean.md): the full walkthrough on a membrane-stained Xenium bundle - audit, membrane and bridge scoring on their recommended factorizations, and the variant comparison behind that pairing.
- [Seurat Xenium integration tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_seurat_integration.md): the same pancreas dataset, using Seurat for cell-level state and cellAdmix for molecule-complete fitting, scoring, and correction.
- [Xenium breast 5K membrane scoring tutorial](../examples/xenium_breast_membrane_5k_full/breast_5k_membrane_scoring.md): the same workflow at full 5K-panel scale.
- [Generative correction in brief](../examples/xenium_pancreas_membrane_377_full/pancreas_generative_minimal.md): the generative admixture model in four calls.
- [Generative correction on Xenium pancreas](../examples/xenium_pancreas_membrane_377_full/pancreas_generative.md): the admixture pattern between cell types and the induced expression the model preserves, characterized and visualized.
- [Generative correction on CosMx NSCLC](../examples/cosmx_nsclc_giotto/nsclc_generative.md): the same characterization on a CosMx dataset.

## Detailed Pages

- [Inputs](inputs.md)
- [Installation](install.md)
- [Scoring methods](scoring_methods.md)
- [NMF restart stability](nmf_stability.md)
- [Admixture audit](audit.md)
- [Documentation index](README.md)
