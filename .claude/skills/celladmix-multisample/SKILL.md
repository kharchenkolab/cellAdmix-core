---
name: celladmix-multisample
description: The multi-sample collection API of cellAdmix - processing several samples that share one annotation scheme, by the factorization route (one shared factor space, pooled rules with per-sample support, a shared ensemble correction) or the generative route (the generative model fitted per sample with pooled decisions, grouped by patient), per-sample audits, the association test across samples and the comparison of patients, and the diagnostics. Use when a task involves replicates or a cohort of sections.
---

Use this skill when several samples (replicate sections, a cohort) must be corrected by the same procedure so that they do not diverge for pipeline reasons, when you meet the `CellAdmixCollection` family of objects, or when combined outputs carry sample-prefixed cell ids. `docs/multisample.md` is the authoritative description; this skill stays at the level of that page and does not describe internals (`r/R/collection.R`, `python/src/celladmix/collection.py`). A rendered worked example with every diagnostic explained and a reporting checklist for pilot runs: `examples/xenium_breast_replicates/breast_replicates_multisample.md` (R) and `breast_replicates_multisample_python.ipynb` (Python) in the same folder; `breast_replicates_diagnostics.md` there draws the per-sample diagnostic panels (each sample's factorization, scoring evidence, correction and audit against the consensus).

## Aim

Every sample is treated by the same procedure: one shared factor space, one set of removal rules derived from the evidence of all samples, one ensemble vote threshold, while every spatial computation (neighborhoods, candidate pairs, exposure, stain lookups) stays inside its sample and the number of molecules removed from each sample follows that sample's data. Uniform rules, not uniform removal. Samples processed separately would each arrive at their own factors, rules, and seed-dependent molecule labels, and replicates would diverge after correction for reasons unrelated to biology.

The implementation is a collection layer over ordinary per-sample datasets: each sample keeps its own input store, bundle assets, and output directory; the collection coordinates the fits and pools what has to be pooled. The samples must share one gene panel and one annotation scheme.

## Constructor

```r
datasets <- list(
  rep1 = cellAdmix("data/rep1", output_dir = "out/rep1", annotation = annotation_rep1),
  rep2 = cellAdmix("data/rep2", output_dir = "out/rep2", annotation = annotation_rep2))
collection <- cellAdmixCollection(datasets, sample_allocation = "proportional")
```

```python
collection = ca.CellAdmixCollection({"rep1": ds1, "rep2": ds2}, sample_allocation="proportional")
```

Each dataset must have an active annotation. `sample_allocation` (`"proportional"` to molecule counts, the default, or `"equal"`) controls how quantities defined per dataset (profile averaging weights, scoring candidate caps) are split across samples.

## Shared factor space

- `collection$fit(...)` / `collection.fit(**kwargs)` runs the ordinary per-sample fits (cached like any fit).
- `collection$fit_consensus(..., match_min = 0.3, min_restarts = 2L, min_stability = 0, name = "consensus", num_threads = NULL)` / `collection.fit_consensus(*, match_min=0.3, min_restarts=2, min_stability=0.0, name="consensus", num_threads=None, **fit_kwargs)` builds the consensus factorization: the factors of every restart of every sample are pooled and clustered by average linkage on gene-ownership correlation (merging while the mean correlation between clusters stays at or above `match_min`, and never merging two clusters that hold factors of the same restart); a cluster whose components come from at least `min_restarts` distinct restarts, of any samples, becomes a shared factor (`min_stability`, default 0, optionally requires some one sample to find the program in at least that share of its restarts; 0.5 keeps only the majority solutions and loses the subtler programs several samples find at low restart share); the shared profile is the weighted per-gene median of the cluster's unit-sum components, rescaled to the usual profile scale; the rest are reported as unreproduced; every sample is then refitted against the fixed shared profiles with one shared ensemble member pool (the aligned restarts of all samples, interleaved). Samples and restarts enter symmetrically, so no reference sample or merge order is involved. Returns a `CellAdmixConsensusFit`.
- `collection$fit_profiles(profiles, members = NULL, name = "profiles", match_min = 0.3, num_threads = NULL, ...)` / `collection.fit_profiles(profiles, *, members=None, ...)` projects every sample onto given profiles (a factor-by-gene matrix with gene names as columns), such as one sample's own profiles or profiles fitted elsewhere, with an optional member pool, so alternative factor spaces run through the same scoring, rules, and diagnostics.

The same fixed-profile projection is available on a single dataset: `ds$fit(nmf_fixed_h = profiles, nmf_fixed_h_members = members)` / `ds.fit(nmf_fixed_h=..., nmf_fixed_h_members=...)`.

## Consensus fit object

`CellAdmixConsensusFit` fields: `fits` (one fixed-profile fit per sample), `own_fits` (the per-sample factorizations), `profiles` (the shared factor-by-gene matrix; also `loadings()`), `factors`, `components`, `unreproduced`, `matching`, `loss`, `params`. Methods: `samples()`, `factor_stability()`, `diagnostics()`, `stability()`, `sample_usage()`, `usage_divergence(by_sample = FALSE)`, `cells()`, `counts(sample = NULL)`, `audit_admixture(...)`, `score(method = c("bridge","membrane"), name, ...)`, `score_bridge(name = "bridge", ...)`, `score_membrane(name = "membrane", ...)`, `correct(score, rules = NULL, ...)`. Coherence scoring is not available at the collection level.

## Pooled scoring and rules

```r
score <- consensus$score_bridge()      # per-sample scores with each sample's own assets; pooled summary
rules <- score$rules()                 # pooled rules with sample_support and samples_significant
```

Scoring runs per sample (membrane scoring discovers each sample's own stain image), with the scorer's candidate caps (`candidate_pairs_per_type_pair`, `max_cells_per_type_pair`) split across samples by `sample_allocation`. The pooled summary combines the per-sample summaries per target type, source type, and factor (pair counts summed, mean scores pair-weighted, one-sided p-values combined by Stouffer's method weighted by the square root of each sample's pair count), and rules are derived from it exactly as from a single-sample summary. `CellAdmixCollectionScore`: `sample_summaries()`, `pairs()`, `summary()`, `annotation(p_thresh, adjust_p)`, `rules(p_thresh = 0.1, adjust_p = FALSE, targets = NULL, native_check = TRUE, native_median_thresh = 0.1, native_expr_thresh = 0.05, native_outlier_min_frac = 0.1, neighbor_k = 15L, position_check = FALSE, position_max_nuclear_ratio = 0.9, position_min_relative_distance = 1.0, position_min_molecules = 2000L)`, `position_stats(member = -1L)`, `correct(...)`.

Each rule carries `sample_support`, the fraction of samples whose own summary reaches the p-value threshold for that factor and target type, with the supporting samples listed in `samples_significant`. This is a report, not a gate: a rule resting on one sample's evidence is applied everywhere, and the column says so. The native-factor check runs on the pooled rules with source exposure computed within each sample and the per-cell statistics stacked, so neighborhoods never cross samples. The optional position check (`position_check`, with the single-sample thresholds; `celladmix-scoring-and-correction`) is pooled likewise: per target type and factor the molecule counts of the samples are summed, the shares over the nucleus are taken over the summed molecules of the samples with nucleus-overlap flags, and the relative distance is averaged over the factor's molecules of all samples (`position_stats()`), so one decision holds in every sample and the minimum molecule count is reached over the collection.

## Shared ensemble correction

```r
correction <- score$correct(rules = rules)   # ensemble = NULL (10), vote = 0.3, num_threads = NULL
correction$summary()                         # removal per cell type per sample (by_sample = TRUE)
correction$counts()                          # combined; columns "<sample>_<cell_id>"
correction$counts(sample = "rep1")           # one sample, original cell ids
correction$ensemble()                        # per-sample vote details
```

The molecule-vote ensemble is identical across samples: every member of the shared pool is scored in every sample with the primary method and parameters, its summaries pooled like the primary ones, its rule set derived once (vetted by the pooled native-factor check and, with `position_check` on `correct()`, by the pooled position check on the member's own labels, and restricted to the primary rules' source/target pairs), and that one member rule set votes in every sample. The vote threshold is the same as for a single sample; returned rules carry `support` and `samples_without_program` (samples none of whose restarts carry the rule's program). `apply_rules = "everywhere"` (default) applies every rule in every sample; `"where_present"` applies a rule in a sample only when at least one of its own restarts carries the program (for regional sections or cohorts; replicates are unaffected); the skipped rules show up in `diagnostics()` as `rules_on_absent_programs`. On eight regional breast tiles the confined mode lowered own-marker false removal (4.1% to 2.7%) but also leakage removed, pair sensitivity, and the concordance between replicates (0.991 to 0.938, below uncorrected), so uniform application stays the default and the confined mode is for cohorts of non-replicate samples. The per-sample steps (member labeling of each sample's molecules, scoring every member in every sample, the vote in each sample) run concurrently in forked worker processes, as many at a time as a thread budget divided by the threads one job uses (the dataset's `num_threads` for labeling and scoring, one for the vote); `num_threads` on `correct()` sets the budget, defaulting to `CELLADMIX_NUM_THREADS` or the available cores. `CellAdmixCollectionCorrection`: `samples()`, `diagnostics(report = NULL)`, `summary(by_sample = TRUE)`, `ensemble()`, `cells()`, `counts(sample = NULL)`.

## Audit

```r
audit <- consensus$audit_admixture()
audit$pairs(by_sample = FALSE, detected_only = FALSE)   # pooled per-pair table, or per sample
audit$evaluate(correction)$summary()                    # per-sample cleanup verification
```

`CellAdmixCollectionAudit` runs the audit per sample and pools the per-pair estimates; `plot_map()` draws each sample's pre-correction admixture map, one row per sample, on one color scale. `evaluate()` returns a `CellAdmixCollectionCleanupReport` with `samples()`, `summary()`, `pairs()`, `plot_map()` (each sample's map before the correction next to the admixture remaining after it), `plot_remaining()` (estimated admixture per sample before and after, grouped bars) and `plot_exposure()` (exposure profiles before and after, one panel per sample); each takes `samples` to draw a subset. `CellAdmixCollectionScore$plot_heatmap()` draws the pooled scoring matrix like a single sample's, with removal calls and native-check vetoes marked.

## Diagnostics

Reported with every consensus fit (all are reports, none gate anything):

- `loss`: per sample, the loss of its training rows under the consensus profiles relative to its own profiles, in the run's objective, next to the spread of its restart objectives; a consensus within that spread fits the sample as well as one of its own restarts would.
- `factors`: one row per shared factor with the number and fraction of samples contributing to its cluster (`samples`, `recurrence`), the restarts carrying it (`restarts`; one component per restart at most), the largest share of any one sample's restarts carrying it (`stability`), and the mean within-cluster ownership correlation (`agreement`). `factor_stability()`: per factor and sample, how many of the sample's restarts carry the program and the share. `unreproduced`: components whose cluster did not reach `min_restarts`. `components`: every pooled component with its cluster.
- `matching`: each sample's primary factors with the shared factor their cluster became (or none), the ownership correlation with that shared profile, their within-cluster agreement, and their restart stability within the sample (`own_stability`).
- `stability()`: within-sample restart stability next to the agreement of each sample's aligned restarts with the consensus profiles.
- `sample_usage()`, `usage_divergence(by_sample = FALSE)`: the share of each cell type's molecules labeled with each factor per sample, and per type half the L1 distance between a sample's usage and the pooled usage, maximized over samples (or per type and sample). A factor used by one sample only, or a type whose usage differs between samples, points to a sample effect in the factorization.
- `diagnostics()` on the consensus fit: one row per sample with the loss gap and restart spread (`representation_flag` when the gap exceeds the spread), the number and fraction of the sample's primary factors in the shared space (`shared_factors_flag` below one half), stability against consensus agreement, and the largest usage divergence of any cell type with its name.
- `diagnostics(report = NULL)` on the correction: per sample, the applied rules that lack evidence from that sample (absent from `samples_significant`) and the fraction of its removed molecules they account for, and the applied rules whose program none of the sample's restarts carries and the fraction of its removed molecules they account for (a removed molecule is attributed to the rule of its cell's type and primary factor label); given the audit's cleanup report, leakage removed, median pair sensitivity, and own-marker false removal per sample with `false_removal_flag` above twice the median across samples. All flags are reports.

## The generative route

The generative model (`celladmix-generative`) is fitted on every sample with one set of decisions: the pairs fitted with their marker pools, gene ownership, and the genes granted to induced terms. Each sample is first fitted on its own; the decisions are pooled (`pool_decisions()` / `celladmix_pool_decisions()`) and every sample is refitted with them, then once more with one set of expression programs per type held fixed (`share_programs()` / `celladmix_share_programs()`), so that a gene a type does not own is split between own expression and admixture alike in every sample. `groups` marks groups of replicates (the sections of one patient); `decisions_over` and `programs_over` set what each is shared over: `"group"` (default, within each group, never across), `"collection"` (all samples) or `"sample"` (each sample its own). `detect_over` (same choices, default `"group"`) pools the audits' detection evidence: a pair no sample of the set detects alone is tested on the summed evidence (`audit.detection_evidence()`) and, if found, fitted in every sample of the set; all three `"sample"` gives the independent fits. A collection's `evaluate()` also evaluates in each sample the pairs its model fitted without the sample detecting them (`detected` false in the report, left out of the summary, values in parentheses on the map); `audit.skipped_pairs()` lists pairs the audit could not estimate, with the reason. Without `groups` all samples form one group. Replicates should agree after correction (check the per-type correlation between sections before and after); patients need not, but the correction should not add variation between them. `programs_over = "collection"` shares the programs over the whole cohort while the decisions stay per patient: on a simulated cohort it halves the variation the per-patient programs add to types the patients share, at the cost of some admixture of a patient-specific state kept in the others. `decisions_over = "collection"` across patients makes a gene of one patient's state contested and untouchable in all.

```r
collection$fit()
audits <- collection$audit_admixture()
audits$annotation_agreement(groups = patient)   # per sample and type: distance to counterparts vs nearest other type
audits$plot_annotation_tree()            # each type should sit with its counterparts
model <- audits$fit_generative(groups = patient, num_threads = 8)   # decisions and programs shared within each patient
model$shared_programs                    # per group: type -> programs by genes
model$decisions                          # per group: pairs, owners, contested genes, grants
correction <- model$correct()            # per-sample corrections; counts(sample = ...)
audits$evaluate(correction)$summary()
resp <- model$responses()                # the association test in every sample, own = "type"
summ <- celladmix_influence_summary(resp)            # union gene set across samples
sce <- correction$to_sce(resp)           # every sample in one SingleCellExperiment (docs/outputs.md)
celladmix_plot_influence_overview(summ, columns = "sample", target = "malignant")
model$models[["Lung5_Rep1"]]$neighbor_counts()       # one sample's model
```

```python
collection.fit()
audits = collection.audit_admixture()
model = audits.fit_generative(groups=patient, num_threads=8)
correction = model.correct()
resp = model.responses()
fig = ca.plot_influence_overview(ca.influence_summary(resp), columns="sample", target="malignant")
tab = model.influence_table(resp)        # target x source x gene rows, samples as columns (R: celladmix_influence_table(resp))
adata = correction.to_anndata(resp)      # every sample in one object (R: correction$to_sce(resp))
```

Other collection-model methods in R: `pairs()`, `induced()`, `close_types()`, `cell_summary()`, `decision_sets()`, `decision_support()`, `decision_agreement()`, `removed_shares()`, `divergence()` (how far the samples' removal differs per type and gene), `for_saving()` (copies every sample's removals into the R object before `saveRDS()`; a Python collection model pickles with them); Python has `removed_shares()`, `divergence()` and `decision_agreement()` with the same meaning. Memory: each sample's model holds its counts in the core (with its audit) and its two removals, 24 bytes per nonzero cell-gene entry together; the collection's `fit_generative()` releases a sample's earlier fit before fitting it again (in R through `model$release()`), and the tables take the molecules per type and gene from sums in the core, building only each sample's removal as a sparse matrix for `removed_shares()` and `divergence()` (which count a gene one sample lacks as absent there).

- **Replicates:** pool over all samples (no `groups`); check the annotation tree first.
- **Heterogeneous cohorts:** `groups` pools within comparable samples (one patient's sections); gene ownership is contested where sections disagree (`owner_margin = "samples"`), and contested genes stay protected from removal in both types.
- `responses(targets = NULL, min_cells = 50, own = "type", ...)`: every (sample, target, neighboring type, gene) of the design has a row; rows a sample cannot estimate carry NA and a `reason` ("target absent", "fewer than 50 target cells", "no fitted pair into the target", "neighboring type absent"). It adds `removed_fraction` and `pair_fitted`.
- **Comparing patients:** compare the rate relative to the gene's molecules per cell, on genes both patients express at 0.05 molecules per cell or more, with a patient's error from the spread between its sections (at least two sections per patient), and calibrate against the false-split floor: the differences found when one patient's sections are split into two groups. The worked example is `examples/cosmx_lung_cohort/generative_cohort.md` (R) and `.ipynb` (Python); the replicate example is `examples/cosmx_lung_replicates/`.

## Cell id namespacing

Combined outputs (`cells()`, `counts()` without `sample`) prefix cell ids with the sample name and an underscore, `<sample>_<cell_id>`, the convention of Seurat's `merge()`; per-sample accessors (`counts(sample = "rep1")`) return the original ids.

## Python equivalents

```python
collection = ca.CellAdmixCollection({"rep1": ds1, "rep2": ds2})
consensus = collection.fit_consensus()
score = consensus.score_bridge(); rules = score.rules()
correction = score.correct(rules=rules)
counts, genes, cells = correction.counts()          # cells "<sample>_<cell_id>"
audit = consensus.audit_admixture(); audit.evaluate(correction).summary()
```

The Python classes `CellAdmixCollection`, `CellAdmixConsensusFit`, `CellAdmixCollectionScore`, `CellAdmixCollectionCorrection`, `CellAdmixCollectionAudit`, and `CellAdmixCollectionCleanupReport` mirror the R methods with keyword arguments.
