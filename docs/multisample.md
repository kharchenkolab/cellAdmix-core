# Multi-sample processing

Several samples that share one cell-type annotation scheme, such as
replicate sections or the sections of a cohort, can be processed as one
analysis. Every sample is then treated by the same procedure: one shared
factor space, one set of removal rules derived from the evidence of all
samples, and one ensemble vote threshold. Every spatial computation stays
inside its sample, and the number of molecules removed from each sample
follows that sample's data. The rules are uniform across samples; the
amount removed is not. Samples processed separately would each arrive at
their own factors, their own rule set, and their own seed-dependent
molecule labels, and replicates would diverge after correction for
reasons unrelated to their biology.

A collection is built over ordinary per-sample datasets. Each sample keeps
its own input store, bundle assets, and output directory; the collection
coordinates the fits and pools what has to be pooled. The samples must
share one gene panel.

Two correction routes are available for a collection. The factorization
route builds a consensus of the samples' NMF factorizations, pools the
scoring evidence into one rule set, and corrects every sample with one
molecule-vote ensemble. The generative route fits the generative model to
every sample with pooled decisions and shared expression programs. Both
are described below,
followed by the association test across samples and the comparison of
patients.

## Recommended practice

**Replicates** (serial or replicate sections of one tissue):

- Check the annotation tree over all samples before any fit
  (`plot_annotation_tree()`, see
  [The generative model across samples](#the-generative-model-across-samples)):
  each type should sit with its counterpart in the other samples.
- In the factorization route, apply every rule in every sample, which is
  the default (`apply_rules = "everywhere"`).
- In the generative route, pool the decisions and share the expression
  programs over all samples, which is the default of `fit_generative()`.
- Read the per-sample diagnostics and the divergence tables to see how far
  the samples' corrections differ.

**Heterogeneous collections** (regional sections, a cohort of patients):

- Check the annotation tree and `annotation_agreement(groups)`, which lists
  the labels that do not match their counterparts in the other samples.
- In the factorization route, `apply_rules = "where_present"` confines the
  rules on a program to the samples whose own restarts find it.
- In the generative route, treat the sections of one patient as a group
  of replicates with `fit_generative(groups = ...)`: the decisions and the
  expression programs are shared within each patient and not across
  patients. See [Grouping samples](#grouping-samples-into-groups-of-replicates)
  for sharing either over the whole cohort instead.
- Compare patients with the association test applied alike to every
  sample (`responses()`), and give each patient at least two sections so
  that the spread between a patient's sections can be estimated. See
  [Several patients](#several-patients-and-what-a-comparison-across-them-needs).

## Consensus factorization

The shared factor space of the factorization route is a consensus of the
per-sample factorizations, built from every restart of every sample.

1. **Per-sample fits.** Every sample is fitted as usual, with its NMF
   restarts. Cached runs are reused.
2. **Pooled clustering.** The factors of every restart of every sample
   are pooled. Each factor is described by its gene-ownership profile:
   each gene's loading rescaled to sum to one across the factors of its
   own restart, the representation used by the restart-stability
   diagnostic. The pooled factors are clustered by average linkage on the
   correlation of these profiles. Clusters are merged while the mean
   correlation between them stays at or above `match_min` (default 0.3),
   and two clusters that both hold a factor of the same restart are never
   merged. Since one restart finds a program once, a cluster is the
   one-to-one correspondence of a program across restarts and samples,
   and two distinct programs that one restart finds side by side stay
   separate however similar they are. Samples and restarts enter
   symmetrically, so the result depends neither on a reference sample nor
   on a merge order, and samples fitted at different ranks pose no
   difficulty.
3. **Consensus profiles.** A cluster becomes a shared factor when its
   members come from at least `min_restarts` distinct restarts (default
   2) of any samples. A program found by a single random start is not
   reproducible; one that two restarts agree on is, whether the two
   restarts belong to one sample or to different ones. Every reproduced
   program enters, including the alternative decompositions that
   different restarts make of the same signal. These sit side by side as
   near-duplicate factors: the ensemble correction averages over the
   restarts' splits, and keeping the decompositions distinct preserves
   what the samples' restarts found.

   `min_stability` (default 0) optionally requires in addition that some
   one sample finds the program in at least that share of its restarts.
   At 0.5 only the programs that are the majority solution of some sample
   enter. This keeps the shared space near the per-sample rank, at the
   price of the subtler programs that several samples find at a low
   restart share. The excluded components are reported rather than used.

   The shared profile is the per-gene median of the cluster's components,
   each normalized to unit sum and weighted by its sample's weight
   (molecule count, or equal, set by `sample_allocation`). A program found
   by more of a sample's restarts therefore carries more of that sample's
   evidence. The median profile is renormalized to unit sum and rescaled
   to the weighted mean of the original row sums, so that molecule
   labeling sees profiles on the usual scale. The median, unlike the mean,
   keeps the profile of a loosely agreeing cluster from blurring, which
   matters when a sample's restarts disagree among themselves. Factors
   are ordered by the number of samples they cover, then by the number of
   restarts.

   Profiles are compared in raw gene space. The inverse-square-root KL
   variant fits in a feature space where every gene is scaled by a weight
   recorded in the run, and its profiles are divided by that weight before
   pooling.
4. **Fixed-profile projection.** Every sample is refitted with the
   consensus profiles fixed: no factorization is run, and every molecule
   is labeled against the shared profiles in their given order. The
   restart profiles of all samples, aligned to the consensus factor
   order, form one ensemble member pool that every sample's run carries.
   The consensus itself is member 0, so the primary labeling and the vote
   share one factor index. A cached projection is reused only for the
   consensus and member pool that produced it.

The same projection can be applied to profiles from any other source
through `fit_profiles()`: the profiles of one sample (reference-sample
projection) or profiles fitted elsewhere, with an optional member pool.
This puts alternative factor spaces on an equal footing for comparison.
On a single dataset,
`ds$fit(nmf_fixed_h = profiles, nmf_fixed_h_members = members)` labels the dataset against the given factor-by-gene matrix in
its given order, with an optional list of profile matrices of the same
shape as the ensemble member pool.

## Pooled scoring and rules

Scoring runs per sample with that sample's own assets, so membrane scoring
discovers each sample's stain image. The scorer's candidate limits
(`candidate_pairs_per_type_pair`, `max_cells_per_type_pair`) are those of
one single-sample analysis per sample, split across samples by
`sample_allocation`. The pooled summary combines the per-sample summaries
per target type, source type, and factor. Pair counts are summed, mean
scores are weighted by pair count, and the one-sided p-values are combined
by Stouffer's method with weights proportional to the square root of each
sample's pair count. Removal rules are derived from the pooled summary
exactly as from a single-sample summary.

Each rule carries `sample_support`, the fraction of samples whose own
summary reaches the p-value threshold for the rule's factor and target
type, with the supporting samples listed in `samples_significant`. This
column is a report, not a filter: a rule resting on one sample's evidence
is applied everywhere, and the column says so. The native-factor check
runs on the pooled rules. Source exposure is computed within each sample
and the per-cell statistics are stacked, so neighborhoods never cross
samples.

The position check (`position_check = TRUE` in `rules()` and `correct()`,
off by default; see [scoring_methods.md](scoring_methods.md#position-check))
is pooled in the same way, so that a rule is kept or vetoed alike in every
sample. Its statistics are those of all samples together: for the
molecules of a factor in the cells of a target type, the molecule counts
of the samples are summed, the share over the nucleus is taken over the
summed molecules of the samples that carry nucleus-overlap flags (for the
factor and for all molecules of the type), and the relative distance from
the cell centroid is averaged over the factor's molecules of all samples.
Distances stay within each sample: a molecule is compared with the other
molecules of its own cell. The thresholds are those of a single sample
(`position_max_nuclear_ratio`, `position_min_relative_distance`,
`position_min_molecules`), with the minimum number of molecules counted
over all samples, so a factor too sparse to verify in one section can be
verified on the collection. `score$position_stats(member = -1)` returns
the pooled table for the runs' own labels or for one member of the shared
pool.

### Rules on programs a sample lacks

Every molecule of every sample is labeled with the shared program that
fits it best. A program absent from a sample therefore still receives
labels there, and those labels mark the cells' own molecules rather than
the program. A rule on such a program, derived from the samples that do
have it, removes native expression in the samples that do not. Each rule
lists in `samples_without_program` the samples in which none of the
sample's own NMF restarts carries the rule's program.

By default every rule is applied in every sample
(`apply_rules = "everywhere"` on `correct()`). This treats replicates identically and is
right when every program is present in every sample. With
`apply_rules = "where_present"`, a rule is applied in a sample only when at least one of
that sample's own restarts carries the program, so a sample is not cleaned
of a program its own data never finds. With true replicates nothing
changes; with regional sections or a cohort, the rules on regional
programs are confined to the samples that have them. The condition rests
on the sample's factorization, not on the correction outcome, and the
skipped rules are counted per sample in the correction diagnostics.

The option trades cleanup for conservatism. A program too weak for any
restart of a sample to find may still contribute admixture there, which
is then left in place, and samples that happen to carry different
programs are cleaned differently. On eight regional tiles cut from two
breast replicates, confining the rules lowered own-marker false removal
from 4.1% to 2.7%, but it also lowered the leakage removed (0.69 to 0.65)
and the median pair sensitivity (0.91 to 0.83). The concordance between
the replicates fell from 0.991 to 0.938, below the uncorrected 0.987,
because corresponding regions of the two replicates were no longer
cleaned alike. Uniform application is therefore the default; the option
suits cohorts whose samples are not replicates of one another and whose
composition differences are real.

### The shared ensemble correction

The molecule-vote ensemble is kept identical across samples. Member-level
scoring is the most seed-dependent step of the pipeline, and pooling only
the primary rules would leave it to vary by sample. Every member of the
shared pool is therefore scored in every sample with the primary method
and parameters, and its summaries are pooled exactly like the primary
ones. Its rule set is derived once, vetted by the pooled native-factor
check on the member's own cell factor fractions (and, with
`position_check = TRUE`, by the pooled position check on the member's own
labels), and restricted to the primary rules' source → target pairs; that
one member rule set votes in every sample. The vote threshold is the same as for a single sample, and
the returned rules carry `support`, the fraction of members keeping each
pair.

The per-sample steps of the correction run concurrently: labeling each
sample's molecules with every member of the pool (once per run, then
reused), scoring every member in every sample, and the vote in each
sample. `num_threads` on `correct()` sets the total number of threads
these steps use; by default it is the `CELLADMIX_NUM_THREADS` environment
variable, or else the number of available cores. No step holds a
sample's molecule table: labeling reads the molecules in blocks, scoring
reads the molecules of the cells it samples, and the vote keeps one bit
per molecule, so the memory in use grows with the number of concurrent
jobs rather than with the size of the samples, and a smaller value also
bounds it. The audit runs per sample, with a pooled per-pair table and
per-sample cleanup verification.

## Diagnostics

A consensus fit reports how well the shared factor space represents each
sample:

- **Loss gap** (`loss`): the loss of each sample's training rows under
  the consensus profiles relative to its own profiles, in the run's own
  objective, alongside the relative spread of the sample's restart
  objectives. A consensus within that spread fits the sample as well as
  one of its own restarts would.
- **Factors** (`factors`): one row per shared factor. `samples` and
  `recurrence` give the number and fraction of samples contributing to
  its cluster; `restarts` gives the number of restarts carrying it, equal
  to the number of components since each restart contributes at most
  one; `stability` gives the largest share of any one sample's restarts
  carrying it; and `agreement` gives the mean within-cluster ownership
  correlation. A factor whose recurrence equals one sample's share is
  carried by that sample alone. A factor with low stability is one that
  no sample's restarts settle on, such as one of several ways the
  restarts split a signal.
- **Stability per sample** (`factor_stability()`): per factor and sample,
  the number of that sample's restarts containing the program and the
  share of its restarts. Zero marks a sample that does not carry the
  factor.
- **Unreproduced components** (`unreproduced`): the pooled components
  whose cluster did not reach `min_restarts`, with their sample, restart,
  factor index, and whether they belong to the sample's primary restart.
- **Matching** (`matching`): each sample's primary factors with the
  shared factor their cluster became (or none), the ownership correlation
  with that shared profile, their within-cluster agreement, and their
  restart stability within the sample (`own_stability`).
- **Stability** (`stability()`): each sample's within-sample restart
  stability next to the agreement of its aligned restarts with the
  consensus profiles.
- **Factor usage** (`sample_usage()`, `usage_divergence()`): the share of
  each cell type's molecules labeled with each factor, per sample. The
  divergence is, per type, half the L1 distance between a sample's usage
  and the pooled usage, maximized over samples, or reported per type and
  sample with `by_sample = TRUE`. A factor used by one sample only, or a
  type whose usage differs between samples, points to a sample effect in
  the factorization.

Two per-sample summaries gather these into one row per sample. Their
flags report; they do not filter anything.

- **Consensus fit** (`diagnostics()`): the loss gap and restart spread,
  with `representation_flag` when the gap exceeds the spread, meaning the
  shared profiles reconstruct the sample's neighborhood compositions worse
  than one of its own restarts would. It also gives the number and
  fraction of the sample's primary factors that entered the shared space,
  with `shared_factors_flag` when the fraction is below one half;
  within-sample stability next to consensus agreement; and the largest
  usage divergence of any cell type, with that type's name. The
  representation flag describes reconstruction, not cleanup. A compact
  shared space of reproducible programs can reconstruct an unstable
  variant's neighborhoods poorly and still remove admixture well, so the
  per-sample audit of the correction remains the measure of cleanup.
- **Correction** (`diagnostics(report)`): the number of rules applied in
  the sample (`rules_applied`), and two subsets of them, each with the
  fraction of the sample's removed molecules attributable to it. A
  removed molecule is attributed to the rule of its cell's type and
  primary factor label.
  - Rules that lack evidence from the sample itself, that is, the sample
    is absent from the rule's `samples_significant`. A high fraction here
    means the sample's cleanup rests on other samples' evidence. This is
    the intended uniform treatment of replicates, but a point to examine
    when the samples are not replicates.
  - Rules whose program none of the sample's own restarts carries (zero
    stability in that sample). These are applied under
    `apply_rules = "everywhere"` and skipped under `"where_present"`. A high fraction
    here means the sample is being cleaned of a program it does not have,
    whose labels in that sample are nearest-factor artifacts. This
    happens when samples differ in composition, as regional sections and
    cohorts do, and is what `apply_rules = "where_present"` prevents.

  Given the audit's cleanup report, the audit's leakage removed, median
  pair sensitivity, and own-marker false removal are added per sample,
  with `false_removal_flag` when a sample's false removal exceeds twice
  the median across samples.

A sample that trips the shared-factor flag has many primary factors that
no other restart reproduces. This happens when its own restarts disagree
among themselves, which shows as low within-sample stability. The shared
space then holds fewer programs than the sample's own fit, and admixture
programs among the lost ones are not cleaned. The unreproduced table
names them, and more restarts give each of them more chances to be found
twice. With a KL variant much of the disagreement is the sampling noise of
the sparse neighborhood rows fitted by the spare rank, and a larger
neighborhood (`ncv_k`) removes most of it; `ls_nmf` is unaffected. An
unstable fit also fills the shared space with the alternative
decompositions its restarts make. The audit's own-marker false removal per
sample shows what they cost, and raising `min_stability` prunes the shared
space to the programs some sample's restarts agree on, at the price of
sensitivity to the programs they do not. On the breast replicates,
`ls_nmf` with bridge scoring cleaned better on every audit measure than
`invsqrt_kl` with membrane scoring at any `min_stability` threshold. The
remaining options are to project every sample onto one coherent
decomposition through `fit_profiles()`, or a joint factorization.

## Running the factorization route

R:

```r
datasets <- list(
  rep1 = cellAdmix("data/rep1", output_dir = "out/rep1", annotation = annotation_rep1),
  rep2 = cellAdmix("data/rep2", output_dir = "out/rep2", annotation = annotation_rep2))
collection <- cellAdmixCollection(datasets)          # sample_allocation = "proportional"
consensus <- collection$fit_consensus()              # per-sample fits, matching, projection
consensus$loss                                       # loss gap per sample
consensus$factors                                    # recurrence across samples and stability per shared factor
consensus$factor_stability()                         # share of each sample's restarts per factor
consensus$matching                                   # each sample's primary factors in the shared space
score <- consensus$score_bridge()                    # per-sample scores, pooled summary
rules <- score$rules()                               # pooled rules with sample_support
score$plot_heatmap()                                 # pooled scoring matrix with calls and vetoes
correction <- score$correct(rules = rules)           # per-sample ensemble corrections
score$correct(rules = rules, apply_rules = "where_present")  # skip rules on programs a sample lacks
correction$summary()                                 # removal per cell type per sample
correction$counts()                                  # combined; columns "<sample>_<cell_id>"
correction$counts(sample = "rep1")                   # one sample, original cell ids
audit <- consensus$audit_admixture()
audit$plot_map()                                     # admixture map per sample, before correction
report <- audit$evaluate(correction)
report$summary()                                     # per-sample cleanup verification
report$plot_map()                                    # before and after maps, one row per sample
report$plot_remaining()                              # admixture left per sample, grouped bars
report$plot_exposure()                               # exposure profiles before and after, one panel per sample
consensus$diagnostics()                              # per-sample representation flags
correction$diagnostics(report)                       # rules without local evidence, audit per sample
```

Python:

```python
collection = ca.CellAdmixCollection({"rep1": ds1, "rep2": ds2})  # sample_allocation="proportional"
consensus = collection.fit_consensus()              # per-sample fits, matching, projection
consensus.loss                                      # loss gap per sample
consensus.factors                                   # recurrence across samples and stability per shared factor
consensus.factor_stability()                        # share of each sample's restarts per factor
consensus.matching                                  # each sample's primary factors in the shared space
score = consensus.score_bridge()                    # per-sample scores, pooled summary
rules = score.rules()                               # pooled rules with sample_support
score.plot_heatmap()                                # pooled scoring matrix with calls and vetoes
correction = score.correct(rules=rules)             # per-sample ensemble corrections
score.correct(rules=rules, apply_rules="where_present")  # skip rules on programs a sample lacks
correction.summary()                                # removal per cell type per sample
counts, genes, cells = correction.counts()          # combined; cells "<sample>_<cell_id>"
counts, genes, cells = correction.counts(sample="rep1")  # one sample, original cell ids
audit = consensus.audit_admixture()
audit.plot_map()                                    # admixture map per sample, before correction
report = audit.evaluate(correction)
report.summary()                                    # per-sample cleanup verification
report.plot_map()                                   # before and after maps, one row per sample
report.plot_remaining()                             # admixture left per sample, grouped bars
report.plot_exposure()                              # exposure profiles before and after, one panel per sample
consensus.diagnostics()                             # per-sample representation flags
correction.diagnostics(report)                      # rules without local evidence, audit per sample
```

Cell ids of combined outputs are prefixed with the sample name and an
underscore, the convention of Seurat's `merge()`; per-sample accessors
return the original ids. A collection's correction, from either route,
is saved as one object holding every sample, with the sample as a
per-cell column: `correction$to_sce()` in R and `correction.to_anndata()`
in Python, or one object per sample with `by_sample = TRUE`; for the
generative route, passing the table of `responses()` stores the
association test with it (see [outputs.md](outputs.md)).

## The generative model across samples

The generative model (`fit_generative()`, [generative.md](generative.md))
has no restart vote and no molecule labels. Its sample-to-sample
divergence therefore comes not from seed dependence but from thresholds:
the decisions a fit makes from its own counts before the iterations.

- A source–target pair is detected in one sample and not in another.
- A gene is owned by one type in one sample and by another type in the
  next, which decides where it may be removed at all.
- A gene passes the induced-expression screen in one sample only, so its
  excess is retained there and removed elsewhere.
- A cell type's own expression is described by programs of each sample's
  own, which decide how much of a gene the type does not own is the
  cell's own expression and how much is admixture.

Each such difference changes the treatment of whole genes in whole types
between samples. On the pancreas section cut into a checkerboard of two
pseudo-replicates with no batch effect, independent fits differ in the
owner of 56 of 377 genes and in 7 screened genes. These decisions carry
two fifths of the difference between the two removals, 47 genes are
removed in one half only, and the correction moves the halves' corrected
profiles apart. One fit of the whole section, split afterwards, brings
them closer in every type.

The generative route therefore makes these decisions once for all
samples (the pairs, the gene ownership, and the screened genes) and
describes each type's own expression with one set of programs. The
source profiles, the dose priors, and every per-cell fraction stay each
sample's own, so that a sample with more admixture is cleaned of more.

### Pooled decisions

`audit$fit_generative()` on the collection's audit fits every sample on
its own, pools the decisions of those fits, and fits every sample again
with the pooled decisions. The collection's audit
(`collection$audit_admixture()`) holds one audit per sample, of each
sample's fit or, without a factorization, of the dataset. The pooled
decisions are:

- **Pairs.** The union of the pairs the samples' audits detected. Each
  pair is fitted wherever a sample has both types, with the union of the
  samples' marker pools and the strict genes common to the samples that
  have the pair. The pooled pairs carry the samples supporting each.
- **Gene ownership.** The fit's own rule, by which a gene belongs to the
  ownership group in which it makes up the largest share of the
  transcriptome, applied to the samples' profiles pooled, so a gene is
  protected from removal in the same type everywhere. A gene that the
  samples' own fits assign to different owners is *contested*: it is
  owned by both groups and protected in both. This requires the
  disagreeing samples to hold at least a quorum of the gene's molecules
  (`quorum`, 0.2), with each sample's vote weighted by its molecules of
  the gene, so that one small sample does not contest a gene on its own.
  On the two breast replicates the pooled profiles assign ERBB2 to the
  invasive tumor, whereas replicate 1's own profiles assign it to DCIS_2.
  A single pooled owner would remove 21% of ERBB2 from that replicate's
  DCIS_2 cells; contested, the gene is left alone in both. A numeric
  `owner_margin` above 1 instead contests every gene whose levels in two
  groups lie within that margin. On a 313-gene panel this marks half the
  genes at 1.5 and costs the correction. `decisions.contested()` /
  `celladmix_contested_genes()` list the contested genes.
- **Induced grants.** The union of the genes the samples' screens
  selected. A gene selected in any sample is granted to the pair in every
  sample, where it keeps the part of its excess the transfer profile does
  not explain. This parallels `induced_share = "group"`, under which a
  gene selected in one finer label is granted to the others of its group.
  A grant retains nothing where there is no excess, so the amplitude stays
  each sample's own.

Two parts of the fit stay per sample. The dose-prior guard zeroes a
pair's prior when the exposed cells' marker content does not rise above
the unexposed cells'; it prevents a monotone fit where a sample has no
signal, so it is evaluated in each sample. The source profiles are also
per sample by default. `profiles = TRUE` adds to the pooled set each
pair's fitted profile averaged over the samples, weighted by each sample's
molecule count, and every sample is then fitted with that one profile in
place of the one measured on its own bordering cells. The pooled profile
is farther from the true composition of the material each section
received than the section's own measured profile, both on synthetic
sections from one truth and on the breast replicates. The material a
section receives has a composition of its own, set by which cells shed
and how much; the bordering-cell profile tracks it and the average does
not. With a gene-wise efficiency difference between sections the average
is wrong for both sections by construction. The removal tolerates a
slightly wrong profile, because the error enters scaled by the admixed
fraction, but the screen does not and selects more genes against a
profile that is not the sample's own. The option is meant for samples
whose bordering cells hold too few molecules for a profile of their own.

### Shared expression programs

The pooled decisions settle which genes may be removed where, but each
sample's fit still describes a cell type's own expression with programs of
its own, started from the sample's factorization and updated on the
sample's cells. For a gene the type does not own, the programs decide how
much of its molecules the cell keeps as its own expression and how much is
taken as admixture. On three serial CosMx sections of one lung tumor,
epithelial cells hold LYZ at similar levels in every section, and the fits
keep 61%, 48% and 0% of it as own expression, because only two sections'
epithelial programs contain the gene; HLA class II genes, C1Q genes and
TIMP1 behave the same way in other types. Corrected with pooled decisions
alone, the sections then agree on a type's expression less than before the
correction. Programs started alike drift apart in the same way when each is
updated on its own sample's cells.

Every sample is therefore fitted
once more with one set of programs per type, held fixed: the union of the
programs the samples' fits with the pooled decisions ended with
(`share_programs()` / `celladmix_share_programs()`). Each cell still
weights the programs its own way, so a sample whose cells hold a state the
others lack keeps describing it as own expression. The union grows with the
number of samples; beyond `max_programs` (24) the two closest programs are
repeatedly replaced by their mean. `model$shared_programs` /
`model.shared_programs` holds the sets.

| Setting | Measure | Before correction | Own programs | Shared programs |
|---|---|---|---|---|
| Three CosMx sections of one tumor | agreement between sections | 0.990 | 0.971 (11 of 14 types lower) | 0.992 (none lower) |
| | leakage removed (audit) | | 0.89 to 0.92 | 0.86 to 0.90 |
| Three simulated sections, one truth (true own agreement 0.988) | agreement between sections | 0.989 | 0.974 | 0.994 |
| | admixed molecules removed | | 0.771 | 0.772 |
| | own molecules lost | | 0.065 | 0.065 |

Agreement is, per type, the correlation of the log of one plus one
section's pooled counts with those of the other sections, averaged over the
sections and types. The audit's leakage estimate has no truth behind it and
counts the own expression the shared programs keep as leakage left; on the
simulated sections, where every molecule's origin is known, the shared
programs remove as much admixture and lose as little own expression as the
samples' own. When one simulated section carries a cell state the others
lack, the state is kept where it is (2% to 3% of its molecules lost), and
the state's programs keep 2 to 4 points more of the admixture on its genes
in the other sections.

### Outputs and divergence measures

The returned object holds the per-sample models, the pooled decisions and
their support (`decision_support()`: per pair and grant, the samples whose
own fit made it). `correct()` gives the per-sample corrections, bound with
the collection's cell-id convention. Three tables measure how far the
samples' corrections diverge, for pooled and for independent fits alike:

- `removed_shares()`: per cell type and gene, the share of the gene's
  molecules removed in every sample, which sets one sample's removal
  against another's.
- `divergence()`: per cell type and pair of samples, the mean absolute
  difference of the removed share per gene, weighted by the gene's
  molecules; the correlation of the removed share across genes; the genes
  removed in one sample only; and the distance between the two samples'
  profiles of the type before and after the correction (a gene that one
  of the two samples lacks counts as absent there). The correction of
  replicates should not increase that distance.
- `decision_agreement()`: per kind of decision, the number the samples'
  own fits made alike and the number made in some samples only.

Before any fit, `audits$plot_annotation_tree()` draws the annotation tree
over every sample at once, with each label split by sample. A type should
sit with its own counterpart in the other samples. A type nearer to
another type than to its counterpart indicates a label mismatch, or a
difference between samples larger than the difference between types, and
should be resolved first. On the published breast replicate annotations
the two DCIS labels are swapped between the replicates, and the tree
shows it. `annotation_agreement(groups)` gives the same in a table: per
sample and type, the total-variation distance of the type's pooled profile
to the same type in the other samples of its group and in the other
groups, the nearest other type of the same sample, and
`nearer_to_another_type` for a label whose nearest other type lies closer
than every counterpart. `sample_distances()` summarizes the distances per
pair of samples. In a cohort, a label that does not match its counterparts
in another patient need not stop the fit, since decisions are pooled only
within a group, but its influences should not be compared between patients
as those of one population.

The collection holds what each sample's model holds
([generative.md](generative.md), "Memory and run size"): the sample's
counts in the core, with its audit, and its two removals, 24 bytes per
nonzero cell-gene entry together, summed over the samples, and the
working set of the one sample being fitted. A sample is fitted up to three
times (on its own, with the pooled decisions, with the shared programs);
its earlier fit is released before the next one starts, so that only the
final models remain. The tables above take the molecules per type and gene
from sums over the counts in the core and build no count matrix;
`removed_shares()` and `divergence()` build each sample's removal as a
sparse matrix for the time of the call. A collection model is stored as a
single model is: with `pickle` in Python, and in R with
`saveRDS(model$for_saving(), file)`, which copies the removals of every
sample into the R object first ([generative.md](generative.md), "Memory
and run size").

The decisions are also a plain object. Every fitted model carries the
ones it used (`model$decisions`, `model.decisions`).
`celladmix_pool_decisions()` / `pool_decisions()` make one set from
several models, and `fit_generative(decisions = ...)` fits a single sample
with it. A new section is processed in this way like a cohort already
analyzed.

### Measured effect of pooling

The divergence between two fits of one tissue is measured as the mean
absolute difference of the removed share per gene and type, weighted by
the gene's molecules.

- Two halves of the pancreas section's molecules drawn at random, with
  every cell and neighbor in both, differ by counting noise alone.
  Independent fits diverge by 0.013 with 40 genes removed in one half
  only; pooled decisions diverge by 0.008 with 5.
- On the two breast replicates, true replicates with a run effect,
  independent fits diverge by 0.056 with 97 genes removed in one
  replicate only, and pooled decisions by 0.022 with 7. The correlation
  of the removed share across genes rises from 0.89 to 0.98, own-marker
  false removal stays at zero, and withheld-marker removal is 0.942 and
  0.902 against 0.933 and 0.946 for the independent fits.
- On synthetic sections from one truth (the simulator on the pancreas
  outlines, with different admixture strengths, a gene-wise efficiency
  difference, and a planted response in one section only), pooled
  decisions leave recall and own loss within 0.003 of the independent
  fits. They retain 0.01% of the removal through grants in the section
  without the response, and bring the corrected profiles closer to the
  true own distance where the sections differ in strength or efficiency.

A pair detected in one replicate only, such as the two DCIS labels that
lie at the close-types threshold, is fitted in both. Whether to keep such
labels apart is a decision about the annotation (the annotation tree,
[induction_model.md](induction_model.md)) rather than about the pooling.
Pairs between labels of one close-type set are where pooled fits of many
small samples lose withheld-marker removal, since nearly every marker of
one such label is contested by the other. Grouping the set before the fit
avoids this.

A pair can also be too small to pass the audit's detection in any one
replicate while the replicates together show it. Detection is therefore
pooled within each group (`detect_over = "group"`, the default). A pair that
no sample of the group detects is tested once on the group's summed
evidence: the source's marker molecules in exposed target cells against the
number expected at the unexposed cells' rate, and the exposure-linked excess
against the audit's minimum. A pair detected this way is fitted in every
sample of the group, each with its own amounts. `detect_over = "sample"`
keeps each sample's own detection, and `"collection"` pools over all
samples. On three simulated sections of one truth, with the minimum excess
raised so that pairs fall below it in single sections (1,000 and 3,000
molecules), the pooled test added 2 and 8 pairs, all of them true. Fitting
them removed 65% to 91% of their admixture, against 0% to 45% without them.
Over all pairs, recall rose by 0.001 and 0.011 and own-molecule loss by
0.0001 and 0.005, the loss that fitting these pairs costs at any threshold.
On the three serial CosMx lung sections of one patient the pooled test adds
13 pairs to the 168 detected in some section, among them malignant cells
into B cells and into CD4+ and CD8+ T cells, none estimated above 1.7% of
the target type's molecules in any section.

The evaluation of a collection's correction covers, in each sample, every
pair its model fitted, including the pairs the sample did not detect
itself. The cleanup report lists those with `detected` false and leaves
them out of its summary. The admixture map shows their values in
parentheses, so a pair borrowed from the other replicates is seen to be
corrected.

```r
audits <- collection$audit_admixture()       # one audit per sample
audits$plot_annotation_tree()                # every label split by sample: do counterparts sit together?
model <- audits$fit_generative()             # every sample fitted alike
model$divergence()                           # per type and pair of samples, how far the corrections differ
model$removed_shares()                       # the removed share per gene in every sample
model$decision_agreement()                   # the samples' own decisions made alike or not
model$decisions                              # the pooled pairs, owners and grants
summary(model$decisions)
model$decision_support()                     # which samples made each decision
model$pairs(); model$induced()               # per-sample tables with a sample column
correction <- model$correct()
correction$counts(sample = "rep1")
correction$summary()                         # molecules removed per sample and label
audits$evaluate(correction)$summary()        # per-sample cleanup verification
audits$fit_generative(decisions_over = "sample", programs_over = "sample",
  detect_over = "sample")                    # the independent fits
audits$fit_generative(detect_over = "sample")   # each sample's own detection only
audits$fit_generative(profiles = TRUE)       # one source profile per pair for every sample
audits$fit_generative(programs_over = "sample")   # each sample's own expression programs
model$shared_programs                        # the programs the samples share, by group and type
celladmix_contested_genes(model$decisions)   # genes owned by two groups, untouchable in both
new_audit$fit_generative(decisions = model$decisions)   # a new sample, fitted like the others
```

```python
audits = collection.audit_admixture()
audits.plot_annotation_tree()
model = audits.fit_generative()
model.divergence(); model.removed_shares(); model.decision_agreement()
model.decisions; model.decisions.summary(); model.decision_support()
model.pairs; model.induced
correction = model.correct()
counts, genes, cells = correction.counts(sample="rep1")
correction.summary()
audits.evaluate(correction).summary()
audits.fit_generative(decisions_over="sample", programs_over="sample", detect_over="sample")
audits.fit_generative(detect_over="sample")
audits.fit_generative(profiles=True)
audits.fit_generative(programs_over="sample")
model.shared_programs
model.decisions.contested()
new_audit.fit_generative(decisions=model.decisions)
```

## Several patients, and what a comparison across them needs

### Grouping samples into groups of replicates

Across patients the same label is seldom the same expression population.
On the published CosMx lung sections, the same cell type's profile lies
0.08 to 0.10 apart between serial sections of one patient and 0.22 to
0.40 apart between patients, farther than from other types within one
section. Decisions pooled across a cohort then contest most of the panel,
and the correction is weakened. `fit_generative(groups = ...)` marks
groups of replicates, such as the sections of one patient. Two arguments
set what is shared over which samples, `decisions_over` for the decisions
and `programs_over` for the expression programs, and a third,
`detect_over`, sets the samples whose evidence is pooled for pairs none of
them detects alone: `"group"`, the default, within each group and not
across groups; `"collection"`, over all samples; `"sample"`, not at all.
Without `groups` all samples form one group, so the default shares all
three over the whole collection.

| Samples | Call |
|---|---|
| Replicates of one tissue | `fit_generative()` |
| Patients, each with its own decisions and programs | `fit_generative(groups = patient)` |
| Patients with their own decisions, programs shared over the cohort | `fit_generative(groups = patient, programs_over = "collection")` |
| One set of decisions over the cohort | `fit_generative(groups = patient, decisions_over = "collection")` |
| Independent fits | `fit_generative(decisions_over = "sample", programs_over = "sample", detect_over = "sample")` |

Replicates should agree after the correction. Patients need not, since
their differences are what a cohort is compared on, but the correction
should not add to them. The designs were compared on a simulated cohort of
three patients with three sections each, made from one expression truth:
one patient's Ductal cells and fibroblasts carry an added cell state that
raises genes owned by a neighboring type, and another patient's Ductal,
fibroblast and immune cells use one program more. The distance between
patients is the total-variation distance of a type's expression pooled
over each patient's sections, after the correction against the true own
expression; the types the patients have in common are those without a
planted difference.

| Design (decisions, programs shared over) | Admixed removed | Agreement within a patient (true 0.988) | Distance between patients minus true: types in common | Types that differ | Admixture on the state's genes removed in the other patients |
|---|---|---|---|---|---|
| Independent fits (`"sample"`, `"sample"`) | 0.783 | 0.941 | +0.011 | +0.006 | 0.63 |
| All sections as one group (`"collection"`, `"collection"`) | 0.765 | 0.994 | +0.002 | -0.013 | 0.37 |
| Patients as groups (`"group"`, `"group"`) | 0.780 | 0.994 | +0.012 | +0.005 | 0.62 |
| Patients as groups, programs over the cohort (`"group"`, `"collection"`) | 0.775 | 0.994 | +0.006 | -0.002 | 0.54 |

Treating a cohort as one group of replicates makes the patients more alike
than they are: the true differences shrink, and the genes of one patient's
state become contested and protected in every patient, so their admixture
stays in the others. Grouping by patient keeps the differences and the
accuracy, and the sections of each patient agree; but each patient's
programs carry the variation of its own fit, so the types the patients
have in common come out as far apart as with independent fits.
`programs_over = "collection"` keeps the decisions per patient and shares
the programs over the cohort, which halves that added distance while the
differences that are there stay. Its cost is that a state in one
patient's programs explains some admixture in the others as own
expression. The default, programs shared within each patient, suits a
cohort whose patients may hold states of their own; the cohort-wide
programs suit one whose types are expected to be largely the same.

### The association test across samples

A comparison of influences between groups of patients is a downstream
analysis, but its inputs come from here. The effect size is the
association test's rate per neighbor (`detect_responses`, step 6 of
[induction_model.md](induction_model.md)): the number of molecules of a
gene per neighboring cell of a type. It is a within-sample contrast of
exposed against unexposed cells in units of neighbors, so a sample's gene
efficiencies do not enter it. The fit's induced term, by contrast, scales
with the admixed dose and is not comparable across samples.

Across samples the test uses the type's pooled own profile as each cell's
own expectation (`own = "type"`) rather than the programs of the sample's
own fit. A factorization can isolate an exposure-linked state as a factor
in one sample and not in another; with the fitted programs as the null
model, the same response is then read at different rates in the two. On
synthetic sections from one truth the type-based term reads a planted
response alike in every section, and on serial sections of one lung
patient the two terms agree. `cell_area` (a list or dict from sample to the
cells' areas by cell id) adds the area term of the test in every sample
([generative.md](generative.md)).

The test reads the response that the own and admixed terms leave
unexplained. A response in a gene that the neighboring type itself
carries is taken up by that type's admixed term and is not reported, and
the recovered rate is a fraction of the true one: 60-70% of a planted
response on synthetic sections, with the rest following the dose. A
comparison across samples therefore rests on the same test applied alike
to every sample, not on the rate as a calibrated amount.

`responses()` on the collection's model runs the test in every sample
under one design, with every neighboring type and gene taken over all
samples, and returns one table. Per sample, target type, neighboring type
and gene, it gives the rate, its standard error and z. Beside them it
gives the dose (the fraction of the target's cells with such a neighbor,
and the mean number of such neighbors), the removal (the share of the
target's molecules removed as that type's admixture), and whether the
pair was fitted. Every combination a sample cannot estimate has a row
with a reason. `influence_table()` / `celladmix_influence_table()` align
one value by sample. The dose and the removal are reported with the
effect because a group with more contacts is not a group with a stronger
response per contact, and because segmentation differs by section and may
differ by group.

Between serial sections of one lung patient, strong effects (z above 3)
keep their sign in 99% of cases but differ in size beyond the
regression's error in two thirds. The uncertainty a comparison of
patients needs is therefore the spread across a patient's sections, not
the per-sample error. A patient needs at least two sections, or a
between-section variance borrowed from the patients that have them.

### The influence overview

The overview of the influences ([generative.md](generative.md);
`plot_influence_overview()`, `celladmix_plot_influence_overview()`)
summarizes this table per neighboring type and target. With several
samples it draws one pair of panels per sample on common color scales,
or, for one target, the samples as columns, so that the same pairs stand
side by side. Its effect size is the response to one neighbor as a share
of a cell's molecules, summed over one gene set for every sample: the
union of the genes rising with the neighbor in any of them. Using one gene
set makes the samples comparable (`influence_summary()`,
`celladmix_influence_summary()`).

```r
model <- audits$fit_generative(groups = c(rep1 = "patient A", rep2 = "patient A", s3 = "patient B"))
audits$fit_generative(groups = patient, programs_over = "collection")   # programs shared over the cohort
audits$annotation_agreement(groups = patient) # labels that do not match their counterparts
resp <- model$responses(targets = "malignant")
celladmix_influence_table(resp)              # the rate per neighbor, samples as columns
celladmix_influence_summary(resp)            # per sample and neighboring type: genes, molecule fraction, effect
celladmix_plot_influence_overview(resp, columns = "sample", target = "malignant")
```

```python
model = audits.fit_generative(groups={"rep1": "patient A", "rep2": "patient A", "s3": "patient B"})
audits.fit_generative(groups=patient, programs_over="collection")
audits.annotation_agreement(groups=patient)
resp = model.responses(targets=["malignant"])
model.influence_table(resp)
ca.influence_summary(resp)
ca.plot_influence_overview(resp, columns="sample", target="malignant")
```

## Worked examples

- **Three serial CosMx lung sections, generative model.** From the
  published flat files to the corrected expression profiles of every cell
  type per section, with the cell states of every section before and
  after the correction:
  [generative_multisample.md](../examples/cosmx_lung_replicates/generative_multisample.md)
  (R) and
  [generative_multisample.ipynb](../examples/cosmx_lung_replicates/generative_multisample.ipynb)
  (Python).
- **CosMx lung cohort, eight sections of five patients.** Grouped by
  patient from the sample distances, corrected per patient, tested alike
  and compared, with the overview of influences, the spread between
  serial sections of one patient, and one influence checked against the
  raw counts:
  [generative_cohort.md](../examples/cosmx_lung_cohort/generative_cohort.md)
  (R) and
  [generative_cohort.ipynb](../examples/cosmx_lung_cohort/generative_cohort.ipynb)
  (Python).
- **Two Xenium breast replicates.** Every diagnostic
  table explained, with a checklist for reporting on a pilot run:
  [breast_replicates_multisample.md](../examples/xenium_breast_replicates/breast_replicates_multisample.md)
  (R) and
  [breast_replicates_multisample_python.ipynb](../examples/xenium_breast_replicates/breast_replicates_multisample_python.ipynb)
  (Python). The companion page
  [breast_replicates_diagnostics.md](../examples/xenium_breast_replicates/breast_replicates_diagnostics.md)
  draws the diagnostic panels that set each sample's own factorization,
  scoring evidence, correction and audit against the consensus, with the
  samples on one axis so the figures read the same with many samples.
