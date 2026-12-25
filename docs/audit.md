# The admixture audit

Admixture correction removes individual molecules from cells, yet no ground
truth marks which molecules leaked between cells. Without a measurement, both
the amount of admixture in a dataset and the quality of a correction are
matters of judgment. The admixture audit measures them from the spatial
structure of admixture itself. A target cell can only be contaminated by a
cell type it physically borders, so the content of source-specific genes in
target cells must rise with the number of source-type neighbors, while target
cells without such neighbors provide an internal negative control. Comparing
exposed cells against that control gives, for every ordered cell-type pair
(source → target), an estimate of the pair's admixture rate and of its number
of admixed molecules. Repeating the measurement on corrected counts scores how
much of the admixture a correction removed, in terms of estimated sensitivity
and specificity.

This page describes the measurement, shows how to run it and read its output,
and then applies it to cellAdmix itself. The comparisons across factorization
variants, scoring methods and three datasets (pancreas, a breast crop and
NSCLC) show that single-fit corrections depend strongly on the random seed,
and they motivate the package's default: an ensemble correction whose vote
threshold sets the balance between sensitivity and specificity.

## The neighbor-exposure measurement

### Exposure and source markers

For an ordered pair of cell types, a *source* S and a *target* T, each cell of
type T has an *exposure*: the number of type-S cells among its 15 nearest
cells. This is the adjacency principle of Mitchel et al. (2025), also used by
the pipeline's native-factor check. The cells of T are stratified into
exposure bins (0, 1, 2, 3+), and the zero-exposure bin is the internal
reference.

For each cell-type pair the audit selects up to 20 *source markers*: genes
whose top expresser is S, ranked by their expression in S relative to
zero-exposure cells of T. The ranking is rank-based because an absolute
baseline cutoff would itself be skewed by contamination. These markers form
the pair's *pool* of genes.

Candidate genes are screened for transcription induced by proximity.
Transferred material samples the source transcriptome, so a gene's
exposure-linked excess should be proportional to its share of the source
expression profile. That share is measured from the source cells that
actually border the target type, and the comparison allows for uncertainty in
the profile as well as for counting noise. A gene with disproportionate excess
reflects the target's own transcriptional response to source proximity. It is
excluded from the pool, replaced by the next-ranked candidate, and reported
with its measured disproportionality. The design of this screen and the
evidence behind it are described in [generative.md](generative.md).

The *strict tier* of the pool holds genes essentially absent from reference
cells of T, with a baseline under 5% of the source level. Their excess in
exposed cells can only be leaked material.

### Estimating the admixture rate

The estimation target for each pair is the admixture rate $r_{S \to T}$: the
fraction of all molecules in cells of type T that leaked in from S. Writing
$M_T$ for the total molecule count of the cells of T, the corresponding
leaked-molecule count is $A_{S \to T} = r_{S \to T} \cdot M_T$. The estimator
reaches $\hat r_{S \to T}$ in three steps. All quantities in the steps refer
to the one pair under consideration; the pair subscript is written where a
variable is defined and dropped elsewhere.

*Step 1: measure the dose-response on the pool.* Let $m_B$ be the number of
pool-gene molecules in the type-T cells of exposure bin $B$, and $M_B$ the
total number of molecules (all genes) in those same cells. Each bin gets one
free rate under $m_B \sim \mathrm{Poisson}(\rho_B M_B)$, estimated as
$\hat\rho_B = m_B / M_B$, the share of those cells' molecules that come from
pool genes. No form is assumed for the dependence on exposure, which is often
non-linear (Figure 1a). The zero-exposure rate $\hat\rho_0$ is the internal
control: native expression plus ambient background.

*Step 2: count the demonstrated leakage.* The excess $\hat\rho_B -
\hat\rho_0$ of an exposed bin is the admixture rate visible on the pool.
Multiplying it by the bin total $M_B$ converts it into molecules, and summing
over exposed bins gives the pool leakage $L_{S \to T}$:

$$L = \sum_{B>0} \max(\hat\rho_B - \hat\rho_0, 0) \cdot M_B$$

$L$ is the number of leaked pool-gene molecules directly observed in the data:
the gap between the observed curve and the dotted baseline in Figure 1a,
weighted by the bin totals. It is the part of the target count $A_{S \to T}$
carried by the pool genes. It requires no modeling assumptions, and with
$\hat\rho_0$ as the reference it is a strict lower bound: contamination that
reaches even unexposed cells enters $\hat\rho_0$ and is not counted. The
ambient reference described below lowers the baseline to recover part of that
contamination.

*Step 3: extrapolate from the pool to all genes.* Leaked molecules are S-cell
transcripts, and the pool genes account for a measurable share $s_{S \to T}$
of the transcripts of S cells, namely their share of the S pseudobulk. If
leakage samples the source transcriptome proportionally, which is the single
modeling assumption of the construction, then the same share $s$ of all
leaked molecules falls on pool genes, so that $L = s \cdot A_{S \to T}$.
Solving for the target quantities:

$$\hat A_{S \to T} = \frac{L}{s}, \qquad
\hat r_{S \to T} = \frac{L}{s \cdot M_T}.$$

On pancreas the pools carry roughly half of their sources' transcript output,
so the extrapolation raises totals about 2× above the demonstrable lower bound
$L$. Figure 1b maps the resulting per-pair rates $\hat r_{S \to T}$.

Dataset-wide totals are sums of the per-pair counts over the dataset's total
molecule count $M$: the extrapolated burden
$\sum_{\text{pairs}} \hat A_{S \to T} / M$, which the audit's
`plot_remaining` bars report, and its demonstrated lower bound
$\sum_{\text{pairs}} L / M$. Both are clean sums. Each gene belongs to the
pool of its unique top-expressing type and each cell to a single target type,
so no molecule is counted by two pairs.

### When the estimate is not reliable

Step 3 multiplies the pool leakage by $1/s$. A pool of genes the target also
expresses gives a small $s$ and an excess that the target's own state can
produce: a macrophage that raises its antigen-presentation genes next to
dendritic cells shows an excess on the dendritic markers CD74 and HLA-DR,
which macrophages carry at 80 to 90% of the dendritic level. On CosMx lung
sections that pair's pool carries 6% to 16% of the dendritic transcripts,
none of its genes is in the strict tier, and the estimate reaches 23% to
38% of the macrophages' molecules.

A pair's estimate is therefore marked unreliable when fewer than three of
its markers are at least three times higher in the source than in the
target's cells with no source neighbor (`n_specific_markers`, `reliable`
in the pairs table). The estimate itself is kept, so that the values
before and after a correction stay comparable, and the maps draw an
unreliable pair as an outline in the color of its value rather than a
filled cell. On the eight CosMx lung sections the mark falls on 4.6% of
the detected pairs, which carry 11.5% of the estimated admixed
molecules: the dendritic-cell pairs into macrophages in every section,
neutrophil pairs on one section, and pairs between the T-cell labels.
Requiring strict-tier markers instead would mark 40% of the detected
pairs.

### The ambient reference

Zero observed neighbors does not mean free of contamination. A section is a
thin slab, so a cell with no source cells among its 15 nearest can sit
directly above or below source cells and carry their material. Among target
cells with no source neighbors, source-marker content decays severalfold with
lateral distance to the nearest source cell and arrives as gene-diverse
patches matching the source profile.

The audit therefore takes its reference from cells with zero source cells
among a progressively larger neighborhood of 30, 60, 120 and 240 nearest
cells, the largest corresponding to a lateral radius of about 100 um. It uses
the largest neighborhood that still has enough reference molecules
(Figure 5). This bounds the hidden exposure of the reference cells by direct
observation, without comparing against distant tissue, where cells of the
same type can be biologically different. The reference is a monotone fit
across this sequence of neighborhood sizes (the *reference ladder*), read at
its deepest well-populated size. Every size contributes to the stability of
the estimate, and nothing beyond the measured ladder is assumed: free-form
extrapolation past the deepest size changes the median reference by under 3%
while failing unpredictably on sparse pairs. A ladder still declining at its
deepest size, as in Figure 5a, leaves the pair's estimate conservative; the
per-pair decline over the final step is reported so that such pairs are
visible. Content of any target cell above this ambient level counts as
leakage.

On simulations with planted contact, hidden out-of-section and ambient
contamination, the zero-exposure reference recovers 36% of the true admixture
and the ambient reference 65%, always conservatively: material arriving from
beyond the ladder's radius stays uncounted.

The ambient reference affects the absolute estimates only. The audit's
cleanup scores read the dependence on exposure rather than the absolute
level: a correction is credited for flattening the curve toward $\hat\rho_0$,
because removal of the component below it, which does not depend on exposure,
cannot be verified against the exposure contrast. Pair detection is likewise
based on the exposure gradient under either reference.

![Figure 5](figures/audit_fig5.png)

**Figure 5. The ambient reference.** **(a)** The reference ladder for the
pancreas pair with the largest reference correction. Points show the marker
rate among target cells with zero source cells among their K nearest as K
grows; the line is the monotone fit across the ladder, the red point marks the
chosen neighborhood, and the dashed line is the resulting ambient reference.
**(b)** The same pair's exposure profile. The dotted line is the
zero-neighbor rate $\hat\rho_0$ and the dashed line the ambient reference; the
gap between them is contamination carried by cells with no visible source
neighbors, which the ambient reference counts as leakage.

### Detecting pairs and scoring a correction

Pairs are detected when the exposed counts exceed the $\hat\rho_0$
expectation by a one-sided Poisson test (Benjamini–Hochberg $q < 0.01$) with
$L \geq 200$. This detects 39 of 42 candidate pairs on pancreas, 13 on the
breast crop and 27 on NSCLC, with no manual curation.

A pair is estimated only when the target type has enough cells (200 by
default), enough of them have no source neighbor to measure $\hat\rho_0$
(100), and the screen leaves at least three markers. `skipped_pairs()` lists
the pairs that fail one of these, with the reason; every other pair is
estimated, and `pairs()` reports whether it was detected. On the three
serial sections of one CosMx lung patient (15 types, 210 ordered pairs per
section), the audit detects 157 to 158 pairs per section and estimates 38 to
48 more without detecting them. Most of these fall below the 200-molecule
minimum or the significance level, with estimated rates mostly under 1%.
It skips 4 to 14 pairs, nearly all for a target type with too few cells. The
pairs not detected carry 2.4% to 3.7% of the estimated admixed molecules.
Several replicates can pool their evidence for such pairs
([multisample.md](multisample.md)).

Against the ambient reference, the reference deepens for 36 of the 39
pancreas pairs (median correction 1.21x, total estimate 1.57M molecules), and
the screen excludes 21 genes as likely induced, led by CFTR at 3.3-fold its
transfer expectation. On breast 5K all 29 pairs deepen and the estimate
roughly doubles to 18.4M molecules, about 22% of the dataset. On NSCLC, the
27 detected pairs carry an estimated 4.4M molecules. The flagged genes, and
the measurements separating them from transferred material, are discussed in
[generative.md](generative.md).

A correction is scored by recomputing $L$ on the corrected counts and taking
$\mathrm{sensitivity} = 1 - L_{\mathrm{after}} / L_{\mathrm{before}}$
(Figure 1a, blue versus red). Two details of the recomputation matter. The bin
totals $M_B$ are kept at their pre-correction values, so that removing
molecules lowers the measured rates instead of shrinking the denominators.
The baseline $\hat\rho_0$ is re-estimated on the corrected counts, which makes
sensitivity blind to over-removal by construction: a correction that removes
every molecule of a marker gene, native ones included, still reaches
sensitivity 1. That damage is measured separately by the specificity metrics
below. The coverage factor $s$ cancels in the ratio, so cleanup scores do not
depend on the extrapolation step.

Applied across all detected pairs of a standard single-fit cleanup
(Figure 1c), sensitivity varies widely between pairs. The largest pair,
exocrine → ductal with an estimated $\hat A \approx 380{,}000$ admixed
molecules, is missed entirely, a failure that aggregate statistics would
hide.

![Figure 1](figures/audit_fig1.png)

**Figure 1. The admixture audit.** **(a)** Strict-tier admixture-marker rates
$\hat\rho_B$ in target cells, stratified by the number of source-type
neighbors, before (red) and after (blue) a standard cleanup (bare ls-NMF fit,
membrane scoring, pancreas dataset). The dotted line is the zero-exposure rate
$\hat\rho_0$. The black dashed line is the pair's ambient reference (the deep
end of the ladder shown in Figure 5), and the gap between the two is
contamination carried even by cells with no visible source neighbors. The
rise with exposure reflects contamination. Cleanup quality is scored by how
completely the blue curve flattens, that is, by the excess of exposed bins
above $\hat\rho_0$, because only that exposure-linked excess is verifiable
within the audit; the absolute estimates in (b) measure all content above the
ambient reference. Compare the near-complete flattening of
endocrine → endothelial with fibroblast → immune, where the curves coincide
exactly: the correction issued no removal rule for that pair, so its
molecules were untouched. **(b)** Estimated per-pair admixture rates
$\hat r_{S \to T}$ on pancreas, measured against each pair's ambient
reference (Figure 5), as percent of the target type's molecules leaked in
from the source; blank cells mark pairs not detected. About a fifth of the
ductal/tumor-cell molecules are estimated to originate in exocrine cells.
**(c)** Estimated cleanup sensitivity for every detected pair (bars), with
each pair's estimated admixed-molecule count $\hat A_{S \to T}$ overlaid
(orange, log scale). Take-home: cleanup effectiveness is measurable without
molecule-level ground truth, and a standard single-fit correction is highly
uneven across cell-type pairs, including a near-zero score on one of the
largest leakage pairs (exocrine → ductal).

### Relation to reference-based contamination estimates

The audit differs deliberately from the Bayesian per-molecule contamination
estimator of Mitchel et al. (2025). That estimator classifies each molecule
using cell-type expression profiles from an scRNA-seq reference, weighted by
cell-type adjacency. It counts as contamination any expression the reference
fails to predict for the target type. More importantly for evaluating
corrections, it returns zero for a correction that deletes all source-gene
molecules from target cells, native molecules included. The audit needs no
reference. It requires the signal to rise with source exposure, so native
expression, however unexpected, is absorbed by the unexposed baseline. It
also cannot be satisfied by over-removal, which instead appears in the
own-marker false-removal rate.

## From excess removal to sensitivity and specificity

The audit's two headline metrics estimate standard classification quantities,
each on a subset of molecules whose true origin is nearly certain. A third
measure checks the amount removed across the whole gene panel.

- **Estimated sensitivity.** For strict-tier markers, the excess above the
  zero-exposure baseline estimates the number of truly leaked molecules, so
  the fraction of excess removed estimates TP/(TP+FN) on that subset. The
  estimate is biased upward for any marker-driven method: it samples leakage
  carried by source-specific genes, which is the easiest leakage to
  attribute.
- **Estimated false-positive rate.** Molecules of a cell type's own marker
  genes, inside cells of that type, are almost surely genuine. The fraction of
  them a correction removes, called below the **own-marker false-removal
  rate**, therefore estimates the false-positive rate
  ($\mathrm{specificity} = 1 - \mathrm{FPR}$). Its bias runs the other way,
  since it samples the molecules easiest to keep. A worst-case companion
  metric, the retained fraction on the most-affected cell-type pair, exposes
  losses of shared genes that pooled rates average away, for example CFTR,
  which is genuinely expressed by both exocrine and ductal cells.
- **Excess over the reference level.** For every gene a type expresses, the
  type that sheds it is the other type expressing it most. The gene's level in
  the target type's reference cells for that source type, which are out of
  reach of transfer from it, is what the target type would carry without
  admixture. The share of the gene's content above that level is the excess,
  and a correction should remove about that much. A correction that removes
  much less leaves transfer in place; one that removes much more takes own
  expression. Genuine spatial variation of own expression also produces
  excess, so this comparison is read per type and over all genes,
  molecule-weighted, together with the mean absolute deviation of removal
  from excess, and not gene by gene. On pancreas the generative correction
  removes 0.22 of the content of the 1,534 type–gene pairs covered, against
  an excess of 0.25, with a deviation of 0.17. It removes more than the excess
  in exocrine cells (0.14 against 0.11) and fibroblasts (0.29 against 0.28),
  and less in ductal (0.22 against 0.34), immune (0.38 against 0.41) and
  endothelial cells (0.38 against 0.41). In these types the distant cells
  differ from the exposed cells in state as well as in exposure.

The two marker-based gene sets bracket the unmeasurable middle of shared and
non-distinctive genes. All headline results below are reported in these
terms, with the excess comparison as the panel-wide check on the amount
removed.

## Running the audit

In R, each panel of Figure 1 corresponds to one call:

```r
ds <- cellAdmix(bundle_dir, output_dir = "out", annotation = annotation)
fit <- ds$fit()

audit <- fit$audit_admixture()        # measure the exposure dose-response
audit$plot_map()                      # per-pair admixture-rate map (Figure 1b)

correction <- fit$correct(fit$score_membrane())  # molecule-vote ensemble cleanup

report <- audit$evaluate(correction)  # per-pair sensitivity, own-marker false removal
report$summary()
report$plot_cleanup()                 # sensitivity bars, molecule counts (Figure 1c)
report$plot_map()                     # admixture maps before and after the correction

audit$plot_exposure("Exocrine epithelial", "Endothelial",
  correction = correction)            # one pair's dose-response curves (Figure 1a)
audit$plot_remaining(list(membrane = correction))  # estimated admixture left
audit$pairs()                         # every estimated pair, detected or not
audit$skipped_pairs()                 # the pairs not estimated, with the reason
audit$exposure(correction = correction)   # the per-bin table behind plot_exposure()
audit$remaining(list(membrane = correction))  # the table behind plot_remaining()
```

The audit uses the ambient reference and the induced-gene screen described
above. `evaluate()` warns on the basis of the corrected counts themselves: a
detected pair is flagged when its molecules were measurably not removed,
whatever the rule list states. When a correction is given, the exposure
profile shades the band between the curve before the correction and the curve
after it, which is the admixture the correction removed at each exposure
level.

The Python bindings expose the same objects and methods, such as
`fit.audit_admixture()`, `audit.plot_map()` and `audit.evaluate(correction)`;
see [python-bindings.md](python-bindings.md) and the example notebooks for
both languages.

### Memory and run size

Everything the audit takes from the counts is a sum: the molecules of a
marker panel in each cell of a type, and the molecules of each gene over a
group of cells. For a fit, a dataset and a correction stored as a run, the
counts of cells by genes are therefore held once in the core, in 8 bytes per
nonzero cell-gene entry (a whole-transcriptome panel gives about 0.6
entries per molecule), and both bindings receive only the sums, computed on
the dataset's threads; neither R nor Python builds a sparse matrix. The
counts of a run are read from its molecule table by row groups, without a
structure per molecule. `evaluate()`, and `exposure()` and `remaining()`
when given a correction, hold the counts of the corrected run in the same
form while they run (the entries of a corrected run, which is stored tile
by tile, take up to a third more than 8 bytes each). With the tables per
cell and the session itself, the audit takes 11 to 14 bytes per nonzero
entry of the audited run and the audit with its evaluation 21 to 23,
whatever the number of molecules: a section of 1.1 billion molecules in
0.7 million cells with 0.68 billion entries is audited in 7 GB and
evaluated in 13 GB. The counts are whole molecules and their sums are
accumulated as integers, so each sum is the one a sparse matrix of the same
counts gives, on any number of threads. The number of entries is not limited
to what a sparse matrix of R holds (2^31 - 1).

Two conditions raise the memory needed while the counts of a run are read.
The reading reserves address space for one and a half entries per molecule
(12 bytes per molecule) and writes only the entries that exist, so a limit
on the virtual memory of the process, as opposed to the memory in use, has
to leave that room. And a run whose molecule table holds most cells in
several separate stretches of rows (a table in no order of cells; the runs
written by the package hold each cell together, or split only the cells on
the border of a tile) is brought into the order of the cells with two copies
of its entries held for the time of the reading.

A sparse matrix is still built where a step needs one:
`plot_annotation_tree()`, the count accessors (`fit$counts()`,
`correction$counts()`), and the steps of the generative model that work on
a matrix (its association test, its outputs as AnnData or
SingleCellExperiment objects, the comparison of removals between samples).
The generative model itself is fitted from the counts held in the core and
builds none ([generative.md](generative.md), "Memory and run size"). Its
count-level correction holds fractional counts: `evaluate()` builds their
matrix for the time of the evaluation and sums it with the matrix
expressions, as it sums every correction when the audit itself was built
from a matrix; in R such a matrix is limited to 2^31 - 1 entries, and a
request beyond that stops with an error that names the limit.

The counts held in the core belong to the session. An audit written to a
file keeps its tables and can evaluate corrections after it is read back: in
Python the pickled audit carries its counts as a sparse matrix; in R an
audit saved with `saveRDS()` carries the path of the run or the input store
it was made from and reads the counts from there at its first use, so that
run or store has to be in place (an audit that cannot find it, or finds
other counts there, stops with an error that says so).

## Seed dependence of factorization and scoring

The comparisons in the rest of this page score cleanup against the
zero-exposure baseline $\hat\rho_0$.

Rerunning the identical pipeline with a different random seed changes the
result at every level (Figure 2). Under invsqrt KL-NMF the factorization
itself is unstable: factors matched across two runs agree only weakly in which
genes they own (median correlation 0.48, against 0.92 for the dense ls-NMF
factors; Figure 2a). The instability originates in surplus rank. With more
factors than well-separated expression programs, each restart settles on a
different, near-equivalent split of the surplus. The training objective
neither distinguishes these solutions nor predicts their cleanup quality, so
neither selecting the restart with the best objective nor adding restarts
helps.

Downstream, the lists of removal decisions (source → target rules) that pass
scoring are comparatively reproducible (Jaccard ≈ 0.83 between runs;
Figure 2b). The remaining disagreements, however, concentrate on a few pairs
with high leakage. The exocrine → ductal decision flips between runs and
carries a quarter of the dataset's estimated leakage, and the per-molecule
labels that the decisions act on vary much more. As a result, the final
removed-molecule sets of two runs share only about half their members (median
Jaccard 0.56 for invsqrt, 0.45 for ls-NMF; Figure 2c) despite similar totals.
This holds for ls-NMF despite its stable factors; there, the variation enters
through the per-molecule label assignments.

![Figure 2](figures/audit_fig2.png)

**Figure 2. Seed dependence of factorization and scoring (pancreas, membrane
scoring, ten random seeds).** Each dot compares two seeds; bars mark medians.
**(a)** Factor variability: gene-ownership correlation of matched factors
between two runs. **(b)** Scoring variability: overlap (Jaccard index) of the
kept removal-decision sets. **(c)** Net effect: overlap of the final
removed-molecule sets. Take-home: single-fit corrections are irreproducible
at the molecule level, with only about half of the removed molecules agreeing
between two runs (c). The two variants get there differently: the factors of
invsqrt KL-NMF differ between runs (a), while the factors and decision lists
of ls-NMF are largely stable (a, b) and the variation enters through its
weakly committed per-molecule labels.

## Ensemble corrections by molecule voting

Because each seed's correction is a per-molecule decision, the corrections of
several runs can be combined. The pipeline is run N times, each molecule
receives a vote from every run that removed it, and molecules whose vote count
reaches a threshold are removed. The threshold trades sensitivity against
specificity; Figure 3 shows both sides as the threshold varies.

Three properties stand out (Figure 3). First, the best operating point is a
minority vote, around 3 of 10, not a majority. The factor structure that
correctly cleans a given pair arises in only a minority of restarts, so
demanding majority agreement discards genuine cleanup: sensitivity halves
between thresholds 3 and 5 on pancreas membrane scoring (Figure 3a). Second,
the threshold is also a necessary safeguard. Requiring a single vote, which
takes the union of all runs' removals, accumulates every run's individual
overcorrections, up to a 31% own-marker false-removal rate in the worst case
(ls-NMF, breast membrane). The threshold of 3 cuts this to about 1% at nearly
the same sensitivity (Figure 3b). Third, the vote count separates systematic
removals from one-off ones. Retention on the worst-affected pair approaches 1
as the threshold rises, showing that losses of shared genes are low-vote
events contributed by one or two runs, while removals of genuine leakage
gather as many votes as the restart pool supplies.

A lighter alternative pools only the removal decisions across seeds and
applies them with each fit's own labels, with each imported decision checked
again by the importing fit's native-factor check. This rule-level consensus
repairs variance at the decision stage: it rescued every failing seed on
pancreas membrane scoring (0.40 → 0.85). It cannot supply labels a fit never
produced. The molecule-level vote covers it whenever at least the threshold
number of runs label the molecules correctly.

![Figure 3](figures/audit_fig3.png)

**Figure 3. The vote threshold sets the balance between sensitivity and false
removal (10 seeds; the recommended variant for each scoring method).**
**(a)** Estimated sensitivity (strict tier) versus the number of votes
required to remove a molecule. **(b)** Own-marker false-removal rate (log
scale) versus the same threshold. The grey line marks the recommended
threshold of 3. Take-home: around 3 of 10 votes retains nearly all the
sensitivity of the most permissive setting while cutting false removals by up
to an order of magnitude; majority and stricter thresholds discard genuine
cleanup because correct removals are typically minority events across
restarts.

## Evaluating corrections across datasets and scoring methods

Figure 4 and Table 1 summarize the strict-tier sensitivity of the main
correction strategies across all combinations of dataset, scoring method and
factorization variant. Three regularities emerge.

The 3-of-10 molecule vote lands in the upper half of the single-seed range in
every combination, and above the best individual seed in most, while removing
the dependence on the seed entirely, at own-marker false-removal rates of
0.03-3.2%.

The rule-level consensus captures much of the same benefit where failures
occur at the decision stage. It raises ls-NMF bridge scoring on breast from
0.34 to 0.78-0.84, but it cannot help when the failing fit never labels the
relevant molecules correctly in the first place.

No correction strategy helps where the factorization never produces the
needed structure. Pancreas bridge scoring under invsqrt KL-NMF stays at or
below about 0.22 at every threshold. In that case anchor-based recovery
reached 0.52-0.67, which points to changes at the level of the factorization
rather than to better ensembling.

| dataset (scoring) | ls-NMF single fits | ls-NMF vote ≥3/10 (false-removal %) | invsqrt single fits | invsqrt vote ≥3/10 (false-removal %) |
|---|---|---|---|---|
| pancreas (membrane) | 0.38 – 0.44 | 0.45 (2.9%) | 0.40 – 0.88 | **0.86** (3.2%) |
| pancreas (bridge) | 0.14 – 0.53 | **0.55** (3.2%) | 0.15 – 0.17 | 0.19 (2.9%) |
| breast (membrane) | 0.73 – 0.85 | **0.81** (1.0%) | 0.77 – 0.80 | **0.81** (0.4%) |
| breast (bridge) | 0.34 – 0.69 | **0.75** (0.3%) | 0.26 – 0.76 | 0.71 (0.03%) |
| NSCLC (bridge) | 0.72 – 0.80 | **0.82** (1.0%) | 0.69 – 0.74 | 0.74 (0.2%) |

**Table 1. Strict-tier estimated sensitivity across the evaluation matrix.**
Single-fit columns give the min-max range over individually evaluated seed
refits; vote columns give the 3-of-10 molecule-vote ensemble (votes pooled
over ten seeds) with its own-marker false-removal rate in parentheses. Bold
marks the stronger vote-ensemble arm in each row.

![Figure 4](figures/audit_fig4.png)

**Figure 4. Cleanup across datasets, scoring methods, variants, and
correction strategies.** Each group shows, for one dataset and scoring
method, the two factorization variants (ls = ls-NMF, inv = invsqrt KL-NMF):
individual seed fits (grey), rule-level consensus applied per seed (orange
squares), and the 3-of-10 molecule-vote ensemble (red star). Take-home: the
molecule vote is the only strategy that is uniformly in the upper range of
the single fits while being deterministic given the restart pool. Under the
vote, invsqrt KL-NMF is at least as good as ls-NMF for membrane scoring in
every case measured, and ls-NMF at least as good as invsqrt for bridge
scoring, so the variant choice should follow the scoring method.

## Conclusions

The audit makes admixture cleanup measurable on real data, at the resolution
of cell-type pairs, in terms of estimated sensitivity and specificity, and
with no manual curation. Method comparison and tuning thereby become
empirical. Applied to cellAdmix it yields three conclusions:

1. **Single-fit corrections are irreproducible.** Identical settings produce
   removal sets sharing only about half their molecules across seeds, with
   pair-level effectiveness flipping between complete and absent. Neither
   factorization variant escapes this: for invsqrt KL-NMF the variation
   arises in factor ownership, for ls-NMF in scoring decisions and molecule
   labels.
2. **Ensembling the correction succeeds where selecting a restart does
   not.** The restart objective does not identify good corrections, but the
   restarts jointly contain them. Molecule-level voting across seeds
   outperforms every single-fit arm, and its threshold sets the balance
   between sensitivity and specificity in a transparent way that can be
   calibrated per dataset. Under the vote, the choice of factorization
   follows the scoring method: invsqrt KL-NMF for membrane-scored
   corrections, ls-NMF for bridge-scored ones. The two have complementary
   failure modes. Sharp invsqrt factors give membrane scoring its cleanest
   contrast, while the contact-based bridge statistic is blind to diffuse
   leakage regardless of variant and benefits from the concentrated per-type
   evidence of ls-NMF.
3. **Ensemble correction by molecule vote is the package's default.** The
   correction is derived from N independent restarts of the full
   fit-score-correct pipeline. The fit computes these restarts anyway for its
   stability diagnostic, so the additional cost is N scoring passes, which
   run in parallel. A molecule is removed when at least about 30% of
   restarts remove it, with each restart's native-factor check retained as
   its own false-positive filter. This is what `correct()` does by default,
   voting over the fit's restart pool at `vote = 0.3`. Voting over single
   random-initialization restarts matches voting over independent
   best-of-restart fits on membrane scoring and clearly exceeds it on bridge
   scoring. On pancreas membrane scoring under invsqrt KL-NMF the two reach
   0.848 and 0.857 strict-tier sensitivity at equal false removal, and ls-NMF
   bridge scoring improves from 0.55 to 0.67 at 0.5% false removal. On this
   evaluation the default achieves 0.45-0.86 strict-tier sensitivity at
   0.03-3.2% own-marker false removal, consistently in the upper range of the
   individual restarts. The threshold remains available to the user and can
   be calibrated per dataset by the sweep shown in Figure 3.

Two known limits bound the approach. Leakage carried on genes shared between
source and target remains only partially removable by any current strategy.
Regimes where the factorization never forms the needed factors, such as
pancreas bridge scoring under invsqrt KL-NMF, require remedies at the level
of the factorization; on small panels, anchor-based recovery is the most
promising candidate measured here.

## References

Mitchel J., Gao T., Cole E., Petukhov V., Kharchenko P.V. Impact of
Segmentation Errors in Analysis of Spatial Transcriptomics Data. bioRxiv
2025.01.02.631135 (2025).
