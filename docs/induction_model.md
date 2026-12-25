# Admixture with induced expression: the method

In segmented spatial transcriptomics data a cell's counts include
molecules that are not its own: fragments of neighboring cells, material
from cells above or below the imaged plane, and ambient background.
Admixture correction removes molecules of source-type genes whose content
in target cells rises with the number of source-type neighbors. The same
rise is also produced by the target cell's own transcription responding
to its neighborhood, for example a duct cell switching on an activation
program where it borders acinar tissue. A correction that removes
everything that rises with exposure erases this biology. The method
described here models each cell's counts as a sum of their origins,
removes the admixed and background parts, and keeps the cell's own
expression, including the part induced by its neighbors.

This page gives the model, how each quantity is measured and estimated,
the test for neighbor-associated expression, the options with their
defaults, and the measurements that support each choice.
[generative.md](generative.md) gives the overview and usage, with
figures, evaluations and limits.

## Overview

The input is the count matrix, the cell positions and a cell type
annotation. The output is, for every cell and gene, the number of
molecules to remove. There are six steps, each with a section below.

| Step | What is done | Result |
|---|---|---|
| 1. Measure | The admixture audit detects which source types contaminate which target types and names each pair's marker genes. Each cell's neighbors of every type are counted. Each source's expression profile is measured on its cells that border the target type. | pairs; exposures; source profiles |
| 2. Dose–response | For each pair, how the content of the source's marker genes in target cells rises with the number of source neighbors. | an exposure prior for every cell and source |
| 3. Screen | For each pair, the genes whose excess in exposed cells is out of proportion to the source profile. | the genes on which induced expression is allowed |
| 4. Fit | The generative model (Figure 1) decomposes each cell's counts into own expression, admixture from each source, background and induced expression. Each target type is fitted by expectation–maximization. Steps 2 to 4 are then repeated with the source profiles corrected by the previous fit (two rounds by default). | per-cell fractions; the type's programs |
| 5. Correct | Each count is split in proportion to the fitted components; the admixed and background shares are removed, the own and induced shares kept. | molecules removed per cell and gene |
| 6. Test | After the fit: for every gene of a target type, whether its counts depend on the numbers of neighboring cells of each type beyond what admixture explains; called associations can be kept. | an association table |

The fit (step 4) only attributes molecules to origins. The removal is
step 5, a separate operation on the fit's output, so that corrections
with and without retention of induced expression come from one fit.

## The model

![Figure 1](figures/generative_fig1.png)

**Figure 1.** A target cell (blue) overlaps a neighboring source cell
(red), so its segmentation boundary (dashed) collects the cell's own
expression (blue), molecules admixed from the neighbor (red), background
(grey) and the cell's own response to the neighbor (green). The formula
gives each origin a term in the same color.

For a target type, the count $`y_{cg}`$ of gene $`g`$ in cell $`c`$ is a
Poisson draw. Its expected value is the cell's total molecule count
$`t_c`$ times a rate that sums four terms. Each term is a gene profile
shared by all cells of the type, times a weight for the cell:

- **Own expression**: the type's expression programs $`F_k`$, one per NMF
  factor aligned to the type (one or two per type on the pancreas
  section), with the cell's weight $`\theta_{ck}`$ on each.
- **Admixed molecules**: for each source type $`s`$ the audit detected for
  the target, the expression profile $`P_s`$ of the $`s`$ cells that
  border the target type, with $`\alpha_{cs}`$ the fraction of the cell's
  molecules that came from $`s`$.
- **Background**: a profile over the strict genes, with the cell's
  background fraction $`\beta_c`$.
- **Induced expression**: for each source $`s`$, a profile $`M_s`$ that is
  nonzero only on the genes the screen selected, scaled by the cell's
  exposure prior $`\lambda_{cs}`$ (step 2) and a per-cell strength
  $`\rho_{cs}`$.

A small uniform floor keeps every expected rate positive: 0.2% of cell
content spread over all genes (`floor_total`).

Some of these quantities are measured before the fit; the others are
estimated by it in nested loops. Figure 2 (step 4) shows which loop sets
which quantity.

Two definitions are used throughout. A gene is **owned** by the cell
type in which it makes up the largest share of the transcriptome, pooled
over all cells of the type. A target cell is **exposed** to source $`s`$
when at least one $`s`$ cell is among its 15 nearest neighbors
(`neighbor_k`).

## Step 1: what is measured

Five sets of quantities are measured before the fit.

- **Pairs and genes.** From the audit: the detected source–target pairs,
  each with its marker genes (the source's genes most specific against
  the target) and its strict genes (essentially absent from the target).
- **Exposure.** For every cell and type $`x`$, the number $`N_{cx}`$ of
  $`x`$ cells among its 15 nearest neighbors. For a cell with none, the
  number of nearest neighbors that must be inspected before an $`x`$ cell
  appears, recorded against the ranks 30, 60, 120 and 240 (`dose_ladder`).
- **Source profiles.** For each pair, the gene shares among the molecules
  of the source cells whose center lies within 30 µm of the center of the
  nearest target cell (`near_um`). Where the data flag the molecules that
  overlap a nucleus (Xenium), the profile mixes the profile of the
  molecules inside nuclei with that of the molecules outside them, with
  one nuclear share per source type estimated before the fit (see
  "Mixing the two compartments" below). Without the flag (CosMx), all
  molecules are counted. `profile_compartment` changes this rule:
  `"outside"` counts only the molecules outside the nuclear mask, and
  `"whole"` all molecules. When the selected cells hold fewer than
  30,000 molecules (`near_min_molecules`), the radius widens to 100 µm,
  then to all cells of the source type. The shares of genes the target
  owns are set to zero (`owned_gene_profile`, below).
- **Programs.** One starting program per NMF factor that is aligned to
  the type, or that is unaligned and labels at least 5% of the type's
  molecules. The program is the gene shares of the type's molecules
  labeled with that factor. A type without an aligned factor gets one
  pooled profile. The alternatives are clustering the type's cells into
  `n_programs` programs, one pooled profile for every type, or supplied
  matrices (`init`).
- **Background.** The strict-gene shares, and their share of cell
  content, in target cells farther than 250 µm from any source cell
  (`far_um`). When those cells hold fewer than 20,000 molecules
  (`far_min_molecules`), the level is half the strict-gene rate of all
  unexposed cells.

The paragraphs below give the reasons for these choices and their
measured effects.

**Why the ladder of neighbor ranks.** Admixture reaches cells with no
source among their 15 nearest neighbors; on the NSCLC section nearly half
of it sits there. The baseline therefore has to be taken from cells far
from any source, and the ranks place unexposed cells by their distance
from one.

**Why the bordering cells.** Cell states are not uniform across a tissue,
and material from activated interface cells carries their elevated
activation-gene share. Measured against the average ductal cell, the
excess of CXCL6, CFB and PPP1R1B in exocrine cells next to ducts is ten
to twenty times what admixture could deliver, and would be read as
induction in the exocrine cells. Measured against the bordering ductal
cells, it is exactly proportional.

**Whether the bordering cells are enough.** The profile should be
measured on more molecules than the admixture it has to explain, so that
its sampling error on a gene is below the counting error of the gene's
excess in the target cells.

| Section | Pairs | Pairs at 30 µm | Cells in the profile: smallest, median | Profile molecules per molecule attributed to the pair: smallest, median |
|---|---|---|---|---|
| Xenium pancreas | 39 | 31 | 1,086; 5,166 | 1.4; 13 |
| CosMx NSCLC | 27 | 27 | 998; 3,065 | 3.0; 22 |
| Xenium breast 5K | 29 | 29 | 6,220; 28,189 | 0.5; 9 |

The exceptions are on the pancreas section. Three pairs into endocrine
cells use 100 µm. The five pairs of the mural source use all its cells,
because its 2,553 cells hold 28,632 molecules outside nuclei, below the
minimum in total; that profile is therefore not specific to the
interface. The minimum is a fixed number, not scaled to the pair's
admixture: one breast pair (endothelial into epithelial cells) has a
profile of half as many molecules as are attributed to it.

**Which molecules of those cells.** Counting only the molecules outside
the nuclear mask assumes that the admixed material is cytoplasm from
across a shared boundary. A neighbor that overlaps the target from above
or below contributes its nucleus too. Which holds differs between pairs
and tissues, and neither single compartment is better throughout. The
table gives held-out removal, the share of the neighbor-linked rise of
withheld source markers that is removed, with the profile taken from the
molecules outside nuclei or from all molecules of the same cells:

| Section | Molecules outside nuclei | All molecules |
|---|---|---|
| Xenium pancreas, 377 genes | 0.983 | 0.984 |
| Xenium breast 5K | 0.870 | 0.886 |
| Xenium lymph node 5K | 0.961 | 0.954 |

The screen (step 3) depends on the choice more than the removal does. A
profile under-represents the transcripts of the compartment it leaves
out or dilutes. Where the admixed material comes from that compartment,
those genes exceed the profile's expectation and are selected as
induced. On breast, 53 genes are selected only with the outside-nuclei
profile: nucleus-rich transcripts such as MIAT and MEG3, and MS4A1 and
CD19 in epithelial cells next to T and NK cells. The fit keeps 41,000 of
their 70,000 excess molecules in the target cells. On the lymph node, 21
genes are selected only with the whole-cell profile: cytoplasm-rich
transcripts of cells with long processes, such as CXCL12 and DPT in T
cells next to fibroblastic reticular cells. When the other profile is
used, the association test of step 6 calls none of these genes for its
source, and the admixed amount they need falls to 1.5 to 1.8 times the
predicted one. For comparison, unscreened genes need 1.3 to 1.4 times
the predicted amount, and genes selected with both profiles 2.3 to 3.8
times. A gene that is screened with only one of the two profiles
therefore reflects the profile's compartment, not induction.

**Mixing the two compartments.** With `profile_compartment = "fitted"`,
the default, the share of nuclear material in what a source type passes
on is estimated from the data. For every pair, the excess of each
source-owned gene in exposed over unexposed target cells is regressed,
as in the screen (step 3), on a mix of the two profiles. The share that
minimizes the weighted squared error summed over the source type's pairs
serves for all of them. The share is searched on a grid of 0.05, the
amount of admixed material is free per pair, and genes disproportionate
under both single profiles are left out as candidate responses.

On simulated sections in which the transferred material is whole-cell,
cytoplasmic for thin cells, or a mix that differs by type, the estimate
lies within 0.15 of the true share for most types. Its error against the
truth equals that of the correct single profile; for whole-cell
transfer it is 0.354 with the fitted mix, 0.355 with the whole-cell
profile and 0.364 with the outside-nuclei profile. The fitted mix also
lowers the error and the own loss by a few thousandths and brings the
profile within 0.07 to 0.09 of the true composition of the transferred
material (0.11 to 0.13 with the outside-nuclei profile), while the
planted responses removed rise by one to three points.

On the real sections the fitted shares follow the cell shapes:

- breast: epithelial cells 0.05, endothelial and fibroblast cells 0.00,
  B and plasma cells 0.40, T and NK cells 0.60, myeloid cells 0.80;
- lymph node: dendritic cells, follicular dendritic cells and CD169+
  macrophages 0.00, fibroblastic reticular cells 0.05, B cell classes
  0.20 to 0.40, Tfh cells 0.60, naive CD4 T cells 0.65.

Held-out removal with the fitted mix is 0.980 on pancreas, 0.892 on
breast and 0.958 on the lymph node, against 0.983 / 0.984, 0.871 / 0.886
and 0.961 / 0.954 with the two single profiles. The screen's
compartment-specific selections disappear: on breast 98 genes are
selected, 88 of them among the 97 selected with both single profiles.
The fitted mix keeps less of the reference response genes'
exposure-linked excess on the pancreas (0.830 against 0.880) and breast
(0.809 against 0.831) sections, and slightly more on the lymph node
(0.809 against 0.802). `"outside"` is the setting for a run where the
retention of responses matters more than the nuclear part of the
transferred material.

**Why target-owned genes are zeroed, and the cost.** On a gene the
target expresses most, admixed and own molecules cannot be told apart at
count level. They are left in place, so false removal of a type's own
markers is impossible by construction. The cost falls on types whose
cells are mostly foreign material, such as thin stromal cells on a dense
section. The genes they own by this definition are largely housekeeping
genes that the foreign material also carries, and a profile that
declares the foreign material free of them cannot describe a cell made
of it. On the breast-based simulated section, where endothelial cells
are three-quarters foreign, the zeroed genes make up 12% of what those
cells receive. The fit removes 0.57 of the molecules of cells whose true
foreign fraction is above 0.8, and the corrected endothelial profile is
further from the true own profile than the uncorrected one (total
variation 0.179 against 0.156).

`owned_gene_profile = "unexposed"` sets the target-owned genes of a
pair's profile to their level in the source cells that have no cell of
the target's group among their nearest neighbors, scaled to the
bordering profile over the other genes. This is the source's own level
of those genes, free of material received from the target: a genuine
marker of the target stays near zero, while a shared gene keeps the
level the foreign material carries. On the breast-based simulated
section this setting raises the removal from the cells above 0.8 to
0.75 and the recall of received molecules from 0.37 to 0.43, and brings
the endothelial profile to 0.127 from the truth; every other type's
profile also moves closer. The own loss rises from 0.121 to 0.146 and
the own-marker false removal from 0.000 to 0.030. On the pancreas-based
sections recall rises by one to two points and the own loss by one. On
the real sections the withheld-marker removal changes by +0.011
(breast), +0.002 (lymph node lineages) and −0.004 (pancreas), the
removed share rises by one to two points, and the exposure-linked
excess of reference response genes kept falls by 0.003, 0.031 and 0.002.

`"measured"` keeps the bordering cells' level on those genes. This
carries the target's own markers received by the bordering source cells
into the removal: own-marker false removal is 0.045 on the breast-based
section, and 0.051 on one pancreas-based section against 0.010 with
`"unexposed"`. The default is `"zero"`.

## Step 2: the dose–response

For each pair, the target cells are placed on an axis: exposed cells by
their number of source neighbors (1, 2, 3, …), unexposed cells by the
ladder rank at which the first source cell appears, deepest first. The
content of the pair's marker genes in each cell, as a fraction of its
molecules, is fitted as a non-decreasing function of the position on
the axis. All sources of the type are fitted at once and additively
(`dose_mode = "joint"`), so that content explained by a co-located
source is not credited to the pair. The reference level is the fitted
value at the deepest unexposed stratum that holds at least 20,000
molecules (`dose_reference_min_molecules`).

The prior $`\lambda_{cs}`$ is the fitted content above the reference,
divided by the marker genes' share of the source profile so that it
becomes a fraction of the whole profile, and capped at 0.6
(`lambda_max`). It is zero everywhere unless the exposed cells' marker
content exceeds the unexposed cells' by three standard errors
(`dose_min_z`).

A prior is used rather than a direct per-cell estimate because a single
cell holds too few source molecules to fix its admixed fraction. The
dose–response pools the cells with the same exposure, and in the fit
each cell's own counts then adjust the estimate within bounds. The prior
ties removal to the measured rise with neighbor count: permuting the
spatial covariates collapses removal to 0.025 of the exposure-linked
excess on the pancreas section. The three-standard-error requirement
keeps a pair without a rise from removing anything, because a monotone
fit of a covariate with no signal drifts upward.

## Step 3: the screen

The screen selects, for each pair, the genes on which the induced term
may be nonzero. It is run for each pair with at least 50 exposed and 50
unexposed target cells. For every gene the source owns, it compares the
excess of the gene in exposed cells over the unexposed cells' rate with
the excess that admixture would produce. Admixed material adds molecules
of each gene in proportion to the gene's share of the source profile.
The excess is therefore regressed on the profile shares through the
origin, with weights from the variance expected under the proportional
relation, and the slope gives the amount of admixed material.

A gene is selected when its excess exceeds the proportional expectation
by more than eight standard deviations (`induced_z`) and by at least 50
molecules (`induced_min_excess`). The standard deviation counts the
counting noise and a 15% relative error in the profile's share of the
gene (`profile_cv`). The pair's induced profile is nonzero on the
selected genes only. A shortfall below the proportion is never selected.

The induced term needs a screen because, left free on all genes, it
would absorb admixture as induction wherever the profile is slightly
off. The 15% allowance is needed because without it a gene carried in
very large amounts is selected for a deviation of a few percent: AMY2A,
at 1.08 times its expectation, reaches significance on counting noise
alone, while induced genes deviate 2.7- to 22-fold. The allowance also
sets the method's limit: induction on a source's dominant genes that
stays within the margin is removed as admixture. On planted induction,
retention begins where a gene's excess exceeds its admixture expectation
about three-fold and is complete beyond ten-fold.

## Step 4: the fit

The fit is a set of nested loops, and each loop sets different
quantities of the model.

![Figure 2](figures/induction_fig2.png)

**Figure 2.** The model with every quantity colored by the loop that sets
it (top), and the loops in the order they run (below). Grey: measured
before the fit. Violet: the source profiles, changed only between rounds.
Orange: the exposure prior, set by the dose–response (step 2). Teal:
estimated by the iterations.

### Iterations

The innermost loop is expectation–maximization for one target type, all
its cells and all its sources together. One iteration divides every
count among the model's terms in proportion to their current expected
contributions. It then re-estimates each quantity from the molecules
attributed to it: per cell, the program weights $`\theta_{ck}`$, the
admixed fractions $`\alpha_{cs}`$, the background fraction $`\beta_c`$
and the induced strengths $`\rho_{cs}`$; per gene, the programs $`F_k`$
and the induced profiles $`M_s`$. The source profiles, the prior and the
screened gene set stay fixed.

A run is 40 iterations (`em_iterations`). This is enough: with a limit
of 1,000, the runs stop on their own when the log-likelihood no longer
changes, and 0.2% of the removed molecules differ from those after 40
iterations. Two runs are made: the strength with which $`\alpha_{cs}`$
is tied to the prior is estimated from the result of the first and used
in the second. Three features of the iterations matter for the result.

- The admixed fraction $`\alpha_{cs}`$ is pulled toward the prior
  $`\lambda_{cs}`$ with a strength, in molecules, estimated per pair from
  the spread of the cells' fractions around the prior. The strength is
  bounded to 5–1000 (`alpha_strength_min`, `alpha_strength_max`), so a
  cell with many molecules is governed by its counts and a cell with few
  by the prior. The estimate cannot exceed five times the prior
  (`alpha_cap`) and is zero where the prior is zero.
- The programs are re-estimated with each cell weighted by
  $`1/(1 + 20 \sum_s \lambda_{cs})`$ (`dose_weight`), so that lightly
  exposed cells determine them. Without this weighting, a program shared
  between source and target absorbs the admixed molecules as a cell
  state, and the pair's removal collapses.
- The induced profiles move only on the screened genes. The per-cell
  strength $`\rho_{cs}`$, with a gamma prior of mean 1 (`rho_shape`) and
  a cap of 30 (`rho_cap`), concentrates the induced content in the cells
  that respond.

The prior is not revised after the iterations. The dose–response of
step 2 is measured on the uncorrected counts, and the iterations may
leave part of the rise of marker content with the number of source
neighbors in the counts that would be kept. Measuring that remainder and
adding it to the prior changes 1.8% of the removed molecules on the
breast section and the removal of withheld markers by 0.004.

### Target types and rounds

Within a round the target types are fitted one after another and
independently: each fit uses only the type's own cells and the source
profiles.

The rounds correct the source profiles. A source profile is measured on
source cells that border the target, and those cells themselves hold
admixed molecules. Which of a type's molecules are its own is known only
once the type has been fitted as a target, and that fit needs its
sources' profiles; the rounds resolve this circularity by iteration.
Each round fits every type and yields, for every type and gene, the
share of the type's molecules attributed to its own programs. The next
round multiplies each measured profile by its source type's shares and
repeats steps 2 to 4 for every type from the same starting programs, so
the corrected profiles are all that is carried between rounds. The
changes shrink five- to seven-fold per round, and accuracy stops
improving after the second:

| Rounds | Removed molecules that changed cell or gene since the previous round | Largest change of a pair's attributed molecules | Held-out removal | Error against the truth (simulated) |
|---|---|---|---|---|
| 1 | | | 0.975 | 0.502 |
| 2 | 6.4% | 48% | 0.983 | 0.481 |
| 3 | 0.9% | 4.5% | 0.983 | 0.481 |
| 4 | 0.2% | 0.8% | 0.983 | 0.481 |

The first three columns are from the pancreas section (39 pairs), the
last from a simulated pancreas section with known molecule origins.
Held-out removal is the share of the exposure-linked excess removed on
marker genes withheld from the fit. The error is the summed absolute
difference between removed and truly admixed molecules, relative to the
admixed total. Two rounds are the default (`outer_rounds`). A third
costs another full fit and improves no accuracy measure; on the breast
section, held-out removal is 0.867 after three rounds against 0.870
after two.

The correction of the profiles is approximate. The own shares are
averaged over all cells of the source type, while the profile comes from
its bordering cells. On the source's own genes nothing is attributed to
admixture, so those shares are not corrected.

`profile_update = "kept_counts"` replaces this correction. The next
round's profile is rebuilt from the bordering cells' counted molecules,
each cell-gene count weighted by the share the previous round kept in
that cell (own, induced and floor shares). The profile is then the
fitted own expression of the bordering cells, including what their
neighbors induce in them, and the rounds are an iteration toward a fixed
point. On the pancreas section the removed molecules change by 6%
between the first and second round, 1% between the second and third,
and 0.4% between the third and fourth. The total variation distance
between the profile used and the profile the fit implies falls from 0.20
to 0.015, 0.005 and 0.003, against 0.025 for the default's second round.
Accuracy at two rounds matches the default: held-out removal 0.978 /
0.978 on pancreas, 0.871 / 0.871 on breast and 0.961 / 0.961 on the
lymph node; simulated error 0.3625 / 0.364.

Further rounds change little on pancreas, breast and the simulated
sections (breast 0.868 at four rounds; simulated error 0.3619). On the
lymph node section, however, the third round moves 12% of the removed
molecules and lowers held-out removal to 0.955 (0.958 at the fourth).
There, several pairs of closely related types share their marker genes,
and a gene is protected from removal only in the type that owns it. The
second round attributes the other type's own molecules of such genes to
admixture, the kept counts of its bordering cells then lack them, and
its profile shifts toward broadly expressed genes, which draws more
molecules to it in the next round. The type-wide own share of the
default correction has the same direction but is damped by the many
unexposed cells of the type, which is why the default stops after two
rounds.

### Two annotation levels

The annotation sets which cells form one source and which genes a type
owns. An annotation finer than the expression it can resolve harms the
fit in two ways. Related types that share their markers each own only
some of them, so every pair between them removes the other's markers
from its cells. A lineage split into clusters is also a weaker source:
pairs with its small clusters fall below the detection thresholds, and
each cluster's dose–response rests on few cells. On the Xenium pancreas
section the twenty clusters behind the seven types remove 24% of the
exocrine markers from exocrine cells and lower the removal of withheld
markers at the seven-type pairs from 0.978 to 0.855. On simulated
sections, one type split into two identical labels loses a third of its
own molecules.

The fit therefore separates the two levels. `program_types` passes a
finer annotation nested in the audit's types. The audit's types act as
sources (exposure, bordering cells, profiles, owned genes,
dose–response); each finer label is a target with its own programs; and
the genes a source type owns stay with every finer label in it. On the
simulated split sections this fit lies within 0.003 of the fit with the
true labels on error and own loss. With the finer labels as targets, the
removal of withheld markers is:

- pancreas, twenty clusters: 0.930 at the seven-type pairs, with none of
  a type's own markers removed;
- breast, 22 clusters: 0.894, against 0.868 for the six types alone;
- lymph node, twenty types under eight lineages: 0.972, against 0.990.

With per-cluster response selections (`induced_share = "cluster"`,
below) the same figures are 0.941, 0.895 and 0.973. Nearly all of the
gain comes from the pooled sources. With the clusters as sources and only
the pairs within a lineage left out, the pancreas gives 0.872, and
ownership at the lineage level alone adds nothing. The ownership level
only decides whether a type's own markers can be removed. `owner_types`
sets it apart from the sources when needed: with the lineages as sources
and the clusters owning genes, removal is 0.943 with 1 to 3% of each
type's markers removed, against 0.941 and none, both with per-cluster
selections.

The groups must be the lineages, and they have to come from the user.
Members of one lineage can lie far apart in expression: the pancreas
section's ductal states are up to 0.71 apart in total variation. Labels
of different lineages can be close: a ductal cluster lies 0.06 from an
exocrine one, and the lymph node's stromal labels 0.13 from T cells,
since a heavily admixed type resembles its contaminant. Neither profile
distance nor the cells' spatial neighborhoods therefore recover the
lineages; agreement with the hand-made groups is 0.35 to 0.65 on the
pancreas and breast sections and 0.92 at best on the lymph node. An
inferred grouping does harm: average-linkage groups by profile distance
give 0.796 on the pancreas section, below the clusters alone, with up
to 6% of a type's markers removed. Grouping too coarsely costs as much:
with the ductal and exocrine lineages as one source group, the
contamination between them is no longer modeled and the withheld-marker
removal falls to 0.785.

What the fit can detect on its own is when two source types have nearly
the same expression profile. It reports every pair closer than 0.15 in
total variation (`close_types_tv`; `close_types` on the fitted model,
with a warning). Such a pair is either two labels of one type, to be
grouped, or one type made largely of the other's material; the fit
cannot tell these two cases apart. On the breast section the endothelial
and fibroblast lineages lie 0.11 apart, being mostly foreign material.
On a simulated section, a cluster of the most admixed ductal cells lies
0.07 from the exocrine cells and 0.58 from the other ductal cells;
grouping it with the exocrine cells raises the error from 0.43 to 0.53,
while grouping it with the ductal cells lowers it to 0.38.

The same distance is drawn before any fit, for any annotation level, by
`plot_annotation_tree()` on the dataset or the audit. It shows the
labels in an average-linkage tree, with every branch under the threshold
colored as a set. Coarser annotation levels appear as strips beside the
labels, showing the value most of a label's cells carry there. The
median distance between two random halves of one label is shown as the
sampling noise a distance carries: 0.02 on the pancreas section's
377-gene panel and 0.05 on the breast section's 5,000-gene panel, a
third of the threshold. A set is one type to the model. A set whose
strip shows two values of the level that acts as the sources is a
population the grouping splits: on the pancreas section the four
CFTR-high clusters form one set, two of them under the ductal lineage
and two under the exocrine one.

Whether an annotation resolves its types can also be read from
`related_types()` on the fitted model. For each ordered pair of the
audit's types it gives the distance between their profiles; the owner's
markers that the other type expresses at half the owner's level or more,
with the share of the other type's molecules in them; and the molecules
the fit attributed to the owner in the other type's cells. Types a few
hundredths apart in profile distance whose markers make up a tenth or
more of each other's molecules are one type to the fit, and belong in
one group.

The screen that protects induced expression runs per target. With finer
labels as targets it runs per cluster, so a lineage's response that its
clustering concentrates in one cluster passes the screen there only. A
gene selected in one cluster is therefore also granted to the other
clusters of its lineage for the same source, each keeping only the part
of its excess the transfer profile does not explain (`induced_share`;
`"cluster"` keeps each cluster's own selections). On the breast section
the two-level fit with per-cluster selections keeps 0.787 of the
exposure-linked excess of reference response genes, against 0.831 for
the six types alone. The reason is that 65 of the 97 genes pass the
screen in one cluster of their lineage and are removed as contamination
in the others, where their excess is small or in proportion to the
transfer profile. The shared selections restore 0.827 and raise the
lymph node lineages' 0.747 to 0.776, with no change in the
withheld-marker removal or the molecules removed. On the pancreas
section they gain 0.003, while the removal of the cytoplasm-rich
withheld markers falls by 0.024, the contamination a shared gene
carries. Simulated sections with responses planted across a whole type
are unchanged.

### Mislabeled cells

The fit takes the annotation as given, and a cell carrying the wrong
label is corrected as a cell of that label. The typical clustering error
is a cell made mostly of a neighbor's material and labeled with the
neighbor's type. Such a cell cannot be found from its counts, since its
composition is the label's. On simulated sections with 5, 10 and 20% of
the exposed cells relabeled this way, no statistic of the fit or of the
cell's neighborhood separates them (recall below 5% at a 2% false-flag
rate). Such a cell keeps about a quarter of its foreign molecules and
loses three quarters of its own, the minority material that the fit
removes as contamination. At 20%, the relabeled cells, now counted as
source cells, lower the correctly labeled cells' recall from 0.78 to
0.66.

A cell given an unrelated label is treated as a cell of that label
contaminated by its own type. The fit removes most of its molecules:
88% on the pancreas-based section and 64% on the breast-based one. This
makes such cells visible on the first section: at a threshold of 0.85 on
the removed fraction, three quarters of them are flagged at 1.8% of the
correct ones, the most contaminated among them. On the second section
they are not visible, because correctly labeled thin cells are as
heavily removed.

The fit therefore reports no label-error flag. The quantity to inspect
is the fraction of each cell's molecules the correction removed.
`cell_summary()` on the fitted model or its correction gives it with the
cell's molecule count, the share removed and the source the fit
attributed most of it to. `plot_removed_fraction()` draws its
distribution per type, with the median and mean, so that a second mode
at the high end shows. A cell most of whose molecules are removed is
mostly foreign material, whether it is mislabeled or a correctly labeled
cell overrun by its neighbors, and nothing in its counts tells the two
apart. Such cells are better excluded from downstream comparisons than
relabeled. On the real sections the cells above 0.85 are 0 to 7% of a
type, lying among cells of other types. A type whose median lies near
0.5 is a thin type overrun as a whole, which the fit corrects as far as
the composition allows.

## Step 5: the correction

For every count, the fitted rate is split into its components. The
admixed and background shares are removed, and the own, induced and
floor shares are kept. `correct(retain_induced = FALSE)` removes the
induced share as well, which shows directly what retention protects;
the fit is not repeated for either. A molecule-level correction
(`realize`) draws the removed molecules at random among the cell's
molecules of the gene, because within one gene of one cell nothing
distinguishes a transferred molecule from an own one: the amount is
rounded to a whole number at random (the integer part, plus one with
probability equal to the fraction), and that many of the cell's molecules
of the gene are chosen with equal probability, from random numbers that
depend on the seed, the cell and the gene alone.

## Step 6: the association test

The test asks, gene by gene, whether a target type's counts depend on
the numbers of neighboring cells of each type beyond what own
expression, admixture and background explain (`detect_responses`). It
is run after the fit, with the fit's per-cell quantities held fixed. The
fit itself estimates per-cell quantities with the gene profiles held in
common. A per-gene scale on its admixed term would let that term absorb
induced expression (CFTR's excess in ductal cells is 3.8 times its
admixed expectation), which is why the per-gene question is asked
separately.

From the fit, three molecule counts are formed for every cell $`c`$ of
the target type and gene $`g`$ and held fixed:

- $`U_{cg}`$, the cell's own expression of the gene: its weighted
  programs, or with `own = "type"` the type's pooled own profile scaled
  by the cell's own amount. The latter leaves to the neighbor terms an
  exposure-linked state that the programs would span.
- $`V_{csg}`$, the molecules admixed from each source $`s`$.
- $`B_{cg}`$, background plus floor.

The admixed count uses the source profile extended to the genes it
leaves at zero (the genes the target's group owns and the contested
genes) on which the source's own rate is at least a tenth of the
target's. The fit never removes admixture there, but a source can carry
such genes in quantity, and without the extension that material would
read as an association. For each target type and gene, one regression
is fitted over all cells of the type:

```math
y_{cg} \sim \mathrm{Poisson}\!\left(
a_g\, U_{cg} + \sum_s b_{sg}\, V_{csg} + B_{cg} +
\sum_{x \ne T} \left( \gamma_{xg}\, N_{cx} + \delta_{xg}\, D_{cx} \right)
\right), \qquad a_g,\ b_{sg},\ \gamma_{xg},\ \delta_{xg} \ge 0 .
```

Here $`x`$ runs over every labeled type other than the target $`T`$,
whether or not the fit has it as a source. $`N_{cx}`$ is the number of
$`x`$ cells among the cell's nearest neighbors. $`D_{cx}`$, present only
with `kernels = "both"`, is the number of $`x`$ cells between 20 and
60 µm per 1000 µm² (`range_um`). The two terms cover two distance ranges
over which the same type's effect can appear: immediate contact and the
wider surroundings. $`a_g`$ and $`b_{sg}`$ are per-gene scales of the
own and admixed terms, and $`\gamma_{xg}`$ and $`\delta_{xg}`$ are the
gene's rates per neighbor of type $`x`$. The fit's induced term is left
out, so that an association has to appear in $`\gamma`$ and $`\delta`$.
The null hypothesis is that all $`\gamma`$ and $`\delta`$ are zero: the
gene's counts are explained by own expression, admixture and background,
each rescaled by a non-negative per-gene factor.

**Calls.** The regression is fitted by maximum likelihood under the
non-negativity constraints, with the covariance of the coefficients from
the inverse Fisher information at the estimate. Two statements are read
from this one regression for each gene.

The first is per neighboring type. The gene is called for type $`x`$
when $`\hat\gamma_{xg}`$ or $`\hat\delta_{xg}`$ is at least 6 standard
errors above zero (`z_min`; one-sided tail probability about
$`10^{-9}`$) and the type's terms explain at least `min_share` of the
gene's content (default 0). These calls name the type, and they are the
calls acted on.

The second is for the neighborhood as a whole. It is a Wald statistic
over all the gene's $`\gamma`$ and $`\delta`$ except those of the type
that owns the gene, whose association with its own gene cannot be told
from admixture. The statistic is compared with a chi-squared
distribution and reported as the normal quantile of the same tail
probability (`joint_z`; `joint_called` at 6). It is reported with every
row of the gene and is not acted on. It covers the case where types
co-occur. On a simulated section with responses following a regional
share of stromal cells, the four stromal types rise together, and no
single type reaches the threshold for most planted genes (3 of 16
gene–type pairs are called), while the neighborhood statistic finds all
4 genes.

The threshold of 6 is not calibrated on a null distribution of the
data. On simulated sections with Poisson counts the test makes 0 to 2
false calls per section, and the non-negativity constraints make the
chi-squared reference conservative.

**Summary per pair.** For an overview, the table is condensed to one row
per neighboring type and target. Each row gives the number of genes
whose rate reaches a z of 3 and the number called, and two amounts:

- the share of the target's molecules the response accounts for,
  $`\sum_{c,g} \hat\gamma_{xg} N_{cx} / \sum_{c,g} y_{cg}`$, which
  includes the contact frequency;
- the response to one neighbor as a fraction of a target cell's
  molecules, $`\sum_g \hat\gamma_{xg}`$ over the mean molecules per
  target cell, with its error from the genes' errors added in
  quadrature. Neither the dose nor the detection depth enters it.

The two amounts are summed over a gene set fixed across the samples
compared: the union of the genes at a z of 3 in any sample. A sum over
genes selected in the same sample carries its selection, and a sum over
all genes carries a positive floor from the non-negativity constraint
that grows as cells and contacts shrink
([generative.md](generative.md)).

**Why the admixed scales are free.** For one gene the profile is a single
number, so an error in the source's share of the gene appears as a wrong
amount of admixture with the pattern of $`\hat\alpha_{cs}`$ across
cells. That pattern rises with the neighbor count (correlation 0.78
across the ductal cells of a simulated section). With the amount fixed
at the profile's value, the error is read as an association: CD19 on
that section, with 36% more admixed molecules than the profile predicts
and no planted response, is called at z = 7.6 with 4,900 molecules
attributed to neighbors. With $`b_{sg}`$ free it is not called. What
the scales cannot absorb is variation that is not proportional to
$`U_{cg}`$ or $`V_{csg}`$: counts that rise with $`N_{cx}`$ in cells
that received little material. The cost is that a response on a gene of
the source profile, proportional to the material received, is absorbed
by $`b_{sg}`$ and missed. Fixing the amount, or sharing one scale per
source, recovers one to three more planted responses per simulated
section. It also calls 16 to 36 genes per section with no planted
response (28,000 to 72,000 molecules) and, on the real pancreas section,
the T-cell genes in fibroblasts.

**Why every type's neighbors sit in one regression.** A remainder of
admixture that follows one type's neighbors must not be credited to
another type nearby. Regressing one source at a time calls 50 to 62
target-owned genes per simulated section, and credits planted genes to
the wrong type 60 to 74 times on the section with responses at several
distances; with all types together these figures are none and 4. With
all types together the test calls 33 of 62 planted gene–type pairs on
the correct type, none of the target's own genes, at most one gene of
the neighboring type per section, and one third-type gene over five
sections (159 molecules).

**Keeping what is called.** `retain_responses(responses)` takes, for
each called type, target and gene, the attributed molecules
$`\hat\gamma_{xg} N_{cx} + \hat\delta_{xg} D_{cx}`$ in every target cell
out of the cell's removal of that gene; nothing else changes. An
association is a statistical statement under the assumption of
short-range interactions. The test does not say whether it reflects a
response to neighbors or a regional state that rises with them.

## Settings

Options of `fit_generative` are passed by name (R:
`audit$fit_generative(...)`; Python: `audit.fit_generative(...)`).
Options of the test are arguments of `detect_responses`. "Fixed" marks
values that are not options.

| Setting | Default | Meaning |
|---|---|---|
| `neighbor_k` | 15 | nearest neighbors counted for $`N_{cx}`$ |
| `dose_ladder` | 30, 60, 120, 240 | neighbor ranks stratifying unexposed cells; empty for a single stratum |
| `dose_mode` | `"joint"` | all sources of a type fitted additively; `"marginal"` fits one at a time |
| `dose_reference_min_molecules` | 20,000 | molecules the reference stratum must hold |
| `dose_min_z` | 3 | standard errors by which exposed cells' marker content must exceed unexposed cells' for a nonzero prior; 0 disables |
| `lambda_max` | 0.6 | cap on the exposure prior |
| `near_um` | 30 µm | source cells within this distance of the nearest target cell (center to center) give the source profile |
| `near_min_molecules` | 30,000 | molecules the profile's cells must hold; below this the radius widens to 100 µm (fixed), then to all source cells |
| `profile_compartment` | `"fitted"` | molecules forming the source profile where the run flags nuclear overlap: a mix of the inside and outside profiles with one nuclear share per source type, estimated from the excess of its genes in exposed target cells; `"outside"` for the molecules outside the nuclear mask only; `"whole"` for all molecules |
| `owned_gene_profile` | `"zero"` | the pair profile's shares of the genes the target's group owns: zero; `"measured"` keeps the bordering source cells' level; `"unexposed"` sets them to the level of the source cells with no cell of the target's group among their nearest neighbors, scaled to the bordering profile over the other genes |
| `profile_update` | `"own_share"` | correction of the profiles between rounds: multiply by the source type's per-gene own share; `"kept_counts"` rebuilds each profile from the bordering cells' counts weighted by what the previous round kept of them |
| `far_um` | 250 µm | minimum distance from any source cell for the background reference |
| `far_min_molecules` | 20,000 | below this the background level is half the strict-gene rate of unexposed cells |
| `floor_total` | 0.002 | uniform floor as a fraction of cell content |
| fixed | 50 | minimum exposed and minimum unexposed cells for a pair to be screened |
| fixed | 10 | reweighting iterations of the screen's proportional fit |
| `profile_cv` | 0.15 | relative error allowed in the profile's share of a gene |
| `induced_z` | 8 | screen's selection threshold, in standard deviations |
| `induced_min_excess` | 50 | minimum excess, in molecules, of a selected gene |
| `alpha_prior_strength` | 0 | prior strength on $`\alpha_{cs}`$ in molecules; 0 estimates it per pair |
| `alpha_strength_start`, `alpha_strength_min`, `alpha_strength_max` | 10, 5, 1000 | strength of the first run and the bounds of the estimate |
| `alpha_cap` | 5 | $`\alpha_{cs}`$ may not exceed this multiple of the prior |
| `ambient_prior_strength`, `ambient_cap` | 300, 5 | the same for the background scale |
| `rho_shape`, `rho_cap` | 2, 30 | shape of the gamma prior (mean 1) and cap of the induced strength |
| `dose_weight` | 20 | program update weights cells by $`1/(1 + \texttt{dose\_weight} \sum_s \lambda_{cs})`$ |
| `em_iterations` | 40 | iteration limit of each of the two expectation–maximization runs |
| `outer_rounds` | 2 | rounds of the fit; each round after the first uses source profiles corrected by the previous one |
| `program_types` | none | a finer annotation nested in the audit's types: its labels are the targets with their own programs, the audit's types the sources |
| `owner_types` | none | the level at which genes are owned, when it differs from the sources': a gene belongs to the label with its highest level, and a source or target owns it when its cells carry that label |
| `induced_share` | `"group"` | with `program_types`, a gene the screen selects in one finer label is also granted to the other labels of its group for the same source, each keeping the part of its excess the transfer profile does not explain; `"cluster"` keeps each label's own selections |
| `close_types_tv` | 0.15 | source types whose pooled profiles lie closer than this (total variation) are reported in `close_types` with a warning: two labels of one type, or one type made largely of the other's material; 0 disables |
| `owner_margin` | 1 | above 1, a gene whose second-highest level over the ownership groups reaches the highest divided by the margin is contested: owned by both groups and untouchable in both, and left out of the screen |
| `decisions` | none | the decisions of other fits of the same tissue (`pool_decisions()`, [multisample.md](multisample.md)): their pairs are fitted wherever the sample has both types, with their marker pools and strict genes; their gene ownership replaces the fit's own; the genes they grant to a pair's induced term are retained like the genes the pair's own screen selects; a pair whose profile they carry is fitted with it in place of the profile measured on the sample's bordering cells. Every fitted model carries the decisions it used as `decisions` |
| `init` | the NMF fit | where the starting programs come from: the NMF factors aligned to each type, `"clusters"`, `"pseudobulk"` or supplied matrices |
| `update_programs` | true | whether the iterations re-estimate the programs' gene profiles; false holds them at their initialization (programs from a reference, or a known profile) |
| `n_programs` | 4 | programs per type with `init = "clusters"`; not used with the NMF fit |
| `use_ambient`, `use_induced` | true, true | component switches |
| `permute_covariates_seed` | 0 | control: permutes every cell's spatial covariates together; 0 leaves them in place |
| `z_min` | 6 | threshold of both statements of `detect_responses` |
| `min_share` | 0 | minimum share of the gene's content the type's terms must explain for a call |
| `kernels`, `range_um` | `"contact"`, 20–60 µm | `"both"` adds the $`D_{cx}`$ term, counted in this ring |
| `flag_z` | 3 | the rows that can carry caveats: z at least `flag_z` ([generative.md](generative.md), What else an association may be) |
| `own` | `"fitted"` | the own term of the test: the cell's expression programs as the fit weighted them, which take up any expression they span, an exposure-linked state included; `"type"` uses the type's pooled own profile scaled by each cell's own amount, so that only the cell's size and its type's profile are accounted for and every expression that follows the neighbors is left to the neighbor terms |
| fixed | 0.1 | profile extension: genes the pair profile leaves at zero (owned by the target's group, or contested) on which the source's rate is at least this fraction of the target's |
| `n_iter` | 200 | iteration limit of the regression's fit, which stops earlier when no coefficient of any gene changes by more than 1e-6 of itself |
| `num_threads` | the fit's | number of threads |

## Evaluation in brief

On the Xenium pancreas section, each pair's marker pool was split in
half and the model guided by one half only. The model removes 0.983 of
the exposure-linked excess on the held-out half. An exposure-regression
corrector guided by the same genes removes 0.906, and the molecule-vote
ensemble 0.961 at 7.5% own-marker false removal, against 0.000 for the
model. The screened genes keep 81% of their exposure-linked excess
(CFTR: 95,000 of 111,000 excess molecules stay in the ductal cells),
while unscreened marker content is removed at 96–99%. Permuting the
spatial covariates collapses removal to 0.025. On CosMx NSCLC the
held-out figure is 0.942 with 11.6% of molecules removed. On Xenium
breast 5K it is 0.870 with 9.1% removed; 72% of the shortfall lies in
one pair (endothelial into epithelial cells) whose exposure prior is
zero when half of its markers guide the fit. The figures, controls,
spike-in tests and the account of the identifiability limit are in
[generative.md](generative.md).
