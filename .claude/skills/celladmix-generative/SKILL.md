---
name: celladmix-generative
description: The generative admixture model of cellAdmix - how a target cell's counts are decomposed into own expression, per-source contamination, ambient background, and neighborhood-induced expression; how to fit it from the audit, derive a correction that retains induced genes, read its outputs, and test which genes rise with each neighboring cell type (the association test, its influence overview, and keeping called responses). Use when a correction must preserve interface biology, when working with audit$fit_generative(), or when inferring the impact of neighboring cell types on expression.
---

Use this skill when a cleanup should remove transferred molecules but keep expression that the target cell itself induces at a tissue interface, when you call `audit$fit_generative()` / `audit.fit_generative()` or `correct_generative()`, or when you need to interpret the model's per-cell decomposition and its list of induced genes. The authoritative page is `docs/generative.md`; the implementation is `src/generative.cpp` with `include/celladmix/generative.hpp`, wrapped by `r/R/audit.R` (`CellAdmixGenerativeModel`, `CellAdmixGenerativeCorrection`) and `python/src/celladmix/generative.py` (`GenerativeModel`, `GenerativeCorrection`). The audit vocabulary (exposure, marker pools, reference) is in `celladmix-audit-and-stability`.

## Why a model

Exposure-linked excess of source genes in target cells has two causes: material physically transferred from neighbors (spilled fragments, out-of-plane material, ambient background) and the target cell's own transcription responding to its neighborhood (an activation program at an interface). A rule-based correction removes both. The generative model separates them so that induced expression can be retained while transferred material is removed, and it does so without any factorization: the NMF enters only as an optional initializer of the expression programs.

## The model

For each annotated target type, the count of cell c at gene g is Poisson with mean equal to the cell's total molecule count times the sum of:

- **Own expression**: the type's expression programs (gene profiles with per-cell weights), re-estimated during fitting mostly from lightly contaminated cells.
- **Contamination**, one term per detected source type: the cytoplasmic profile of the source cells bordering the target type (within 30 um, widening when sparse), zeroed on target-owned genes (a gene is owned by the type where it makes up the largest share of the transcriptome), so removal of the target's own markers is structurally impossible. The per-cell fraction has a prior from a monotone dose-response of marker content on source-neighbor count and a bounded posterior update (at most five-fold, zero where the prior is zero), which keeps removal anchored to the spatial signal.
- **Ambient background** on the strict genes (essentially absent from the target natively), with level measured on target cells far from any source.
- **Induced expression**: a sparse term on genes selected by the proportionality screen (below), with a per-cell activity that concentrates the induced content in the responding cells. This content is retained; the genes' proportional transferred share is still removed.
- A uniform floor of 0.2% of cell content.

Each observed count is split among the components in proportion to their fitted rates; the removed mass is the contamination plus ambient share.

## The induced-expression screen

Transferred material samples the source transcriptome, so a gene's exposure-linked excess in target cells should be proportional to its share of the interface-local source profile. Per pair, the per-gene excess is regressed on that profile and the residual standardized by counting noise plus a 15% multiplicative profile-uncertainty allowance; genes whose excess exceeds the expectation beyond the threshold are flagged as induced (real flagged genes deviate 2.3- to 22-fold; a 1.08-fold deviation on a large transfer channel is not flagged). The screen examines only source-owned genes, the ones whose excess could be mistaken for transfer. The comparison profile comes from the bordering source cells because interface source cells can genuinely express activation genes above the source average; against a global profile such genes would be misread as induced. The same screen cleans the audit's marker panels (`markers()$induced`).

Identifiability limit: induction is preserved when it is disproportionate to the local source profile (retention turns on at about three-fold the transfer expectation and is essentially complete beyond ten-fold); induction proportionate to a source's own top markers is indistinguishable from admixture at count level and is removed.

## Usage

```r
ds <- cellAdmix(source, output_dir = "out", annotation = annotation)
audit <- ds$audit_admixture()            # measurement: counts, positions, annotation
nmf_fit <- ds$fit()                      # optional: initializes the expression programs
model <- audit$fit_generative(init = nmf_fit, n_programs = 4L, seed = 1L, num_threads = 8)
model$pairs                              # per pair: removed and induced molecule totals
model$induced                            # retained induced genes with their disproportionality
model$composition("Exocrine epithelial", "Ductal/tumor epithelial")
                                         # per target cell: dose, contamination fraction, induced activity
correction <- model$correct()            # corrected counts; induced expression kept
alt <- model$correct(retain_induced = FALSE)   # induced share removed along with contamination
audit$evaluate(correction)$summary()     # verified like any other correction
correction$counts()                      # sparse gene x cell counts
sce <- correction$to_sce()               # one SingleCellExperiment in the shared layout (docs/outputs.md)
```

```python
audit = ds.audit_admixture()
model = audit.fit_generative(init=nmf_fit, num_threads=8)
model.pairs; model.induced; model.composition("Exocrine epithelial", "Ductal/tumor epithelial")
correction = model.correct()             # or model.correct(retain_induced=False)
audit.evaluate(correction).summary()
adata = correction.to_anndata()          # one AnnData object in the shared layout (docs/outputs.md)
```

- `init` selects the expression-program initialization: an NMF fit (its factor-labeled molecules; the recommended configuration and the default for an audit made from a fit via `fit$audit_admixture()`), `"clusters"` (clustering each type's cells weighted toward lightly dosed ones; the default for an audit made from a dataset), `"pseudobulk"` (one profile per type), or a named list (R) / dict (Python) of programs-by-genes matrices per cell type for explicit programs, for example from an external reference. The initialization matters little for removal (agreement 0.91-1.00 across datasets) and more for retention on large panels (on breast 5K the factor initialization flags 180 induced genes and keeps 78% of their excess versus 129 genes and 62% otherwise).
- `n_programs` (4) is the number of expression programs per type; further keyword arguments override the constants of `GenerativeOptions` in `include/celladmix/generative.hpp` (contamination prior strength and update cap, ambient settings, screen threshold and profile-uncertainty allowance, interface radius, dose weighting, EM schedule, exposure neighbor count, component switches).
- `audit$correct_generative(name = "generative", ...)` / `audit.correct_generative(**kwargs)` is the one-call form; it discards the fitted model's decomposition.
- The fit runs in the C++ core: about 20 s on the pancreas dataset, under a minute on CosMx NSCLC, about a minute on 8 threads for a CosMx lung section of 100,000 to 140,000 cells, a few minutes on breast 5K. R and Python marshal the same inputs to one implementation and give identical results, and the result does not depend on the thread count.
- Memory: the fit reads the counts the audit holds in the core (8 bytes per nonzero cell-gene entry) in place and builds no sparse matrix in R or Python; its two removals (16 bytes per entry) stay in the core behind a handle (`model$removed()` copies a vector out in R, `model.removed()` reads the core's memory in Python without a copy; `cell_summary()` takes its sums there); the molecule table of an NMF-initialized fit is read by row groups into per-cell tallies (8 bytes per tallied entry, released before the rounds). `model$correct()` builds nothing (the correction holds the model); `correction$counts()` builds the matrix of corrected counts at each call, `correction$write_counts(path)` (or `model$write_corrected_counts(path, retain_induced)`) writes them to a Parquet file by row groups without a matrix (`celladmix_read_corrected_counts()` / `celladmix.read_corrected_counts()` read it), `evaluate()` builds the matrix for the time of the evaluation; `realize()` reads the run by row groups with the counts and removal in the core (the draw is per cell and gene, keyed by seed, cell id and gene name, `count_removal.hpp`; the corrected run's manifest names it as `realization_draw`); the association test builds the count matrix on request and keeps it with the audit's counts. `genes()`, `cells()`, `removed(retain_induced)` and `corrected_counts(retain_induced)` are model methods in both languages. A Python model pickles with its removals; an R model needs `model$for_saving()` before `saveRDS()`. See `docs/generative.md`, "Memory and run size".

The returned correction (`CellAdmixGenerativeCorrection` / `GenerativeCorrection`) exposes `counts()`, `rules` (the pairs it acted on), `retained_induced`, and `cell_state_umap()`; it is accepted by `audit$evaluate()`.

Storing a model: `saveRDS(model$for_saving(), file)` in R (the collection model has `for_saving()` too; a model saved without it keeps its tables and stops at the first use of its removal with a message that names the call), `pickle` in Python for a model, a correction or a collection model.

## Reading the outputs

- `model$pairs`: per source -> target pair, the molecules removed as contamination plus ambient and the molecules retained as induced.
- `model$induced`: the flagged genes per pair with excess, transfer expectation, fold disproportionality, and retained share; inspect these before trusting a retention decision, since material from a source with no detected pair (an unannotated or rare type) has no term to load onto and could be misread as induced if its arrival tracks a modeled source.
- `model$composition(source, target)`: per target cell, the dose (source neighbor count), the prior and fitted contamination fraction, and the induced activity; stratifying by dose shows how the attributed composition changes with exposure.
- `audit$evaluate(correction)`: sensitivity per pair and own-marker false removal as for any correction; the model's design makes own-marker removal zero by construction, so compare it to the rule-based ensemble on sensitivity and on how much induced excess survives (`docs/generative.md`, Validation).

## Inferring the impact of neighbors: the association test

After the fit, `model$detect_responses()` / `model.detect_responses()` asks, per target type and gene, whether the counts rise with the number of neighbors of each other type beyond what own expression, admixture and background explain. One non-negative Poisson regression per target type and gene holds the own term, every source's admixed term with a free per-gene scale (extended to genes the source expresses that its profile leaves at zero), the fixed ambient and floor terms, and every neighboring type's neighbor counts (`model$neighbor_counts()`, the per-cell table it regresses on) as covariates. The default call tests every target type against every neighboring type (one to two minutes on 8 threads for a CosMx lung section); `target =` / `source =` restrict it. `cell_area =` (areas by cell id, e.g. from `ds$controls()`) adds a term proportional to the cell's area with a free per-gene scale (`area_fit` column), for expression that follows the area rather than the molecules (COL9A2 on CosMx lung); on Lung5_Rep1 it removes 56 of 412 calls and adds none; collection `responses(cell_area = <per-sample list>)`.

```r
det <- model$detect_responses()                 # all targets x all neighboring types
det <- model$detect_responses(target = "malignant", kernels = "both")   # contact plus 20-60 um range term
summ <- celladmix_influence_summary(det)       # one row per neighboring type and target
celladmix_plot_influence_overview(det)         # the standard two-panel overview
kept <- model$retain_responses(det)            # model whose corrections keep the called responses
sce <- model$correct()$to_sce(det)             # the correction with the test's table stored
```

```python
det = model.detect_responses()
summ = ca.influence_summary(det)
fig = ca.plot_influence_overview(det)
kept = model.retain_responses(det)
```

- Rows: `source` (neighboring type), `target`, `gene`, `contact_rate` (molecules per neighbor) with `contact_se` and `z`, `response_molecules`, `response_share`, `called` (z >= `z_min`, default 6, and `min_share`), `owner`, `joint_z`/`joint_called` (all neighbor terms together, excluding the gene owner's), and the dose columns `n_cells`, `exposed_fraction`, `mean_neighbors`; with `kernels = "both"` also `range_rate`, `range_se`, `range_z`, `range_share`. Caveat columns: `n_sources` (neighboring types the gene rises with at z >= `flag_z` = 3), `source_level_ratio` (the neighbor's pooled rate of the gene over the target's), `several_sources` (>= 3), `source_carries_gene` (ratio >= 2), both set only on rows at `flag_z`, and `caveats` naming them in words.
- `own`: `"fitted"` (default of `detect_responses`; the cell's program weights times the programs) or `"type"` (the type's pooled own profile scaled by the cell's own amount; the default of the collection's `responses()`, because fitted programs can absorb an exposure-linked state in one sample and not another).
- The overview: panel a sizes a dot by `n_genes` (genes at z 3) with a ring for `n_called`, colored by `molecule_fraction` (share of the target's molecules in the response); panel b is the effect size, `effect` (the response to one neighbor as a share of a cell's molecules over a gene set fixed across the samples compared, `gene_set = "auto"`) with `effect_se`; hatched where `low_dose` (under 0.05 neighbors per target cell), grey where not testable. Effect sizes, not gene counts, are what to compare between samples.
- Read a call as an association under a short-range assumption, not proof of a contact-mediated cause; regional co-variation is the deferred attribution problem. The caveats mark the rows where it is most likely (several sources: regional states and responses at range; source carries the gene: admixture left in the cells). A gene with no cell-type specificity that scales with cell area like the negative probes (COL9A2 on CosMx lung) is not a response, and the caveats alone do not flag it. Genes a source carries in its own profile are only partly testable (the free admixed scale absorbs a response proportional to the dose on them).
- Method details: `docs/generative.md` (Testing associations with neighboring cell types) and `docs/induction_model.md` (Step 6).

## Collections of samples

`collection$audit_admixture()$fit_generative(groups = ...)` fits every sample with decisions pooled and expression programs shared within groups of replicates (for example the sections of one patient); `model$correct()`, `model$responses()` (the test in every sample alike, `own = "type"`) serve the comparison. See `celladmix-multisample`.

## Validation record

Held-out-gene generalization 0.974 on pancreas (ensemble 0.961 at 7.5% own-marker false removal; model 0.000), replication on NSCLC (0.964) and breast 5K (0.863, with strict-tier leakage removed completely and the shortfall on genes shared between source and target), a spike-in test, and an exposure-permutation control (removal collapses to 0.018) are described in `docs/generative.md`; the evaluation scripts live outside the repository, in the research workspace. Figure helpers for the examples: `examples/generative_plots/`. Worked examples: `examples/xenium_pancreas_membrane_377_full/pancreas_generative_minimal.md`, `pancreas_generative.md`, `examples/cosmx_nsclc_giotto/nsclc_generative.md`, `examples/xenium_breast_membrane_5k_full/breast_5k_generative.ipynb`.
