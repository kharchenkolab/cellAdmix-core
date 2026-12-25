# Admixture and induced expression: a generative model

Admixture correction removes source-marker molecules whose content in
target cells rises with the number of source-type neighbors. Two
different processes produce such an exposure-linked excess. One is
admixture: molecules from neighboring cells (spilled fragments,
out-of-plane material) and ambient background that fall inside the
target cell's segmentation boundary. The other is transcription by the
target cell itself in response to its neighborhood, for example a cell
that switches on an activation program at a tissue interface. A
correction that removes both flattens every gradient, and with it the
biology that spatial data are often collected to see: interface cell
states, induced programs, ligand–receptor signaling.

This page describes a generative model that decomposes each cell's
counts into components by origin, so that induced expression can be told
apart from admixed molecules and retained. It first defines the model,
how it is fitted and the screen that selects induced genes, and shows
the fitted model on one pair. It then describes how to run the model and
read its outputs, and the test of associations with neighboring cell
types that follows the fit. The later sections give the validation, the
limits of the separation, the biological findings on the example
datasets, and a simpler corrector that adopts the model's retention of
induced genes. The audit vocabulary used throughout (exposure, marker
pools, the ambient reference) is defined in [audit.md](audit.md); the
derivations behind each step are given in
[the method summary](induction_model.md).

## The model

For each annotated target cell type, the observed count $`y_{cg}`$ of
cell $`c`$ at gene $`g`$ is modeled as a Poisson draw whose expected value
adds up the four origins of the molecules inside the cell's segmentation
boundary:

![Figure 1](figures/generative_fig1.png)

**Figure 1. The model.** A target cell (blue) overlaps a neighboring source cell
(red), so its segmentation boundary (dashed) collects the cell's own
expression programs (blue), molecules admixed from the neighbor (red),
background (grey), and the cell's own response induced by the neighbor
(green). The formula beside it gives each origin a term, in the same colors.

Indices are $`c`$ for cells, $`g`$ for genes, $`k`$ for expression programs and
$`s`$ for source cell types; per-cell weights are lower-case Greek letters
and gene profiles capital Latin letters. $`t_c`$ is the cell's total
molecule count, so every bracketed quantity is a fraction of the cell's
content. The components, and where each one's parameters come from:

- **Own programs** ($`\theta_{ck}`$, $`F_{kg}`$): the target type's
  expression programs, that is, gene profiles $`F_k`$ with per-cell
  weights $`\theta_{ck}`$. In the recommended configuration they are
  initialized from the profiles of the molecules labeled with the type's
  own NMF factors; the other initializations are described under
  [Initializing the expression programs](#initializing-the-expression-programs).
  The programs are re-estimated during fitting, predominantly from
  lightly contaminated cells: each cell's contribution is down-weighted
  by its prior contamination fraction. Without this weighting, a program
  shared between source and target absorbs the admixed molecules as if
  they were a cell state, and almost nothing is removed for the affected
  pair.
- **Admixed molecules** ($`\alpha_{cs}`$, $`P_{sg}`$): one term per
  detected source type. This is the contamination the correction
  removes. The profile $`P_s`$ is the expression profile of the source
  cells that border the target type, measured before the fit; the next
  section describes how, and how it is corrected for those cells' own
  admixture. A bordering profile is used because cell states are not
  uniform across a tissue: molecules admixed from activated interface
  cells carry their elevated share of activation genes, and against a
  global profile those genes would be misread as induced.
  
  The profile is zeroed on the genes the target type owns. A gene is
  *owned* by the cell type in which it makes up the largest share of the
  transcriptome, counting over all the type's cells together. On owned
  genes contamination cannot be distinguished from own expression, so it
  is left in place, and the model cannot remove the target's own markers.
  For a type whose cells are mostly foreign material, the owned genes are
  largely shared genes that the foreign material also carries;
  `owned_gene_profile = "unexposed"` keeps them in the profile at the
  source's own level, measured in its cells with no target neighbor.
  [The method summary](induction_model.md#step-1-what-is-measured) gives
  the trade-off.
  
  The per-cell fraction $`\alpha_{cs}`$ is estimated for every cell
  around a prior mean $`\lambda_{cs}`$, the cell's exposure to the
  source. The prior is derived from the pair's dose–response: the
  content of the source's marker genes in target cells as a function of
  their number of source neighbors. The prior, the strength with which it
  holds the estimate, and the bounds on the estimate are given in the
  next section.
- **Background** ($`\beta_c`$, $`A_g`$): ambient molecules, restricted to
  the strict genes, which are essentially absent from the target
  natively. The profile and level are measured on target cells far from
  any source cell, and each cell has a bounded scale. This component
  removes the exposure-independent baseline of strict genes.
- **Induced by neighbors** ($`\lambda_{cs}`$, $`\rho_{cs}`$, $`M_{sg}`$): a
  sparse term whose induction profile $`M_s`$ is nonzero only on genes
  selected by the induced-expression screen (its own section below). The
  response scales with the cell's exposure $`\lambda_{cs}`$, the same dose
  that is the prior of the admixed share, and the per-cell strength
  $`\rho_{cs}`$ concentrates the induced content in the cells that respond.
  This content is retained; the genes' proportional (admixed) share is
  still removed.
- **Uniform floor** ($`\varepsilon_g`$): 0.2% of cell content spread over
  all genes, keeping the division of each count well-defined where every
  structured component is near zero.

## How the model is fitted

The model is fitted one target cell type at a time. All cells of the
type are fitted together, in one model that contains every source type
the audit detected for it, the type's own expression programs, the
background term and the induced term. Types are fitted independently of
one another. The whole procedure runs twice (two outer rounds); the
second round uses source profiles corrected by the first round's result.
Within a type, the fit has three stages: quantities measured from the
data before any fitting, the exposure prior and the screen, and the
iterations that estimate the per-cell quantities.

### Quantities measured before fitting

- **Exposure.** For every cell and every type $`x`$, the number of $`x`$ cells
  among the cell's 15 nearest neighbors, $`N_{cx}`$. For a cell with none, the
  number of nearest neighbors that must be inspected before an $`x`$ cell
  appears, recorded against the rungs 30, 60, 120 and 240.
- **Pairs and their genes.** The source–target pairs come from the audit,
  each with its marker pool (the source's genes most specific against the
  target) and its strict genes (genes essentially absent from the target).
  Gene ownership is computed from the per-type expression profiles.
- **Source profile $`P_s`$ for a pair.** The share of each gene among the
  molecules of the source cells that lie within 30 µm of the nearest
  target cell (center to center). The radius widens to 100 µm, then to
  all source cells, when those cells hold fewer than 30,000 molecules.
  
  Which molecules are counted depends on whether the data flag nuclear
  overlap. With the flag, the profile mixes the profile of the molecules
  inside nuclei with that of the molecules outside them, at a nuclear
  share estimated per source type: the mix that best predicts, over the
  type's pairs, the excess of the source-owned genes in exposed target
  cells. This estimate uses the screen's regression with the amount free
  per pair, and the share is reported as `nuclear_share` in the pair
  table. Without the flag, all molecules are counted.
  `profile_compartment` (default `"fitted"`, the mix just described)
  sets the rule explicitly: `"outside"` counts only the molecules outside
  the nuclear mask, `"whole"` all of them.
  
  The shares of the genes the target type owns are set to zero by
  default (`owned_gene_profile = "zero"`). `"measured"` keeps them at the
  bordering cells' level, and `"unexposed"` sets them to the level of the
  source cells with no target neighbor, scaled to the bordering profile
  over the other genes.
  
  In the second round each share is first multiplied by the source
  type's own fraction for that gene (defined below) and the profile is
  renormalized. With `profile_update = "kept_counts"` the profile is
  instead rebuilt from the bordering cells' counts, each cell-gene count
  weighted by the share the first round kept in that cell, so that it is
  the fitted own expression of the bordering cells.
- **Own programs $`F_k`$.** From the NMF fit, the gene shares of the
  molecules labeled with the factors aligned to the type (the alternatives
  are described under
  [Initializing the expression programs](#initializing-the-expression-programs)).
  Strict genes are set to zero in the programs when the background term
  is in use.
- **Background profile $`A_g`$ and level.** The gene shares, over the strict
  genes, of the molecules of target cells farther than 250 µm from any
  source cell, and their share of those cells' content. When such cells hold
  fewer than 20,000 molecules, the level falls back to half the strict-gene
  rate of all unexposed cells.
- **Floor $`\varepsilon_g`$.** 0.2% of the cell's content, spread evenly over
  all genes.

### The exposure prior $`\lambda_{cs}`$

For each pair the target cells are placed on an axis: exposed cells by
their number of source neighbors (1, 2, 3, …), unexposed cells by the rung
at which the first source cell appears, deepest first, so that admixed
content should not decrease along the axis. The content of the pair's
marker genes in each cell, as a fraction of the cell's molecules, is then
fitted as a non-decreasing function of the position on this axis (an
isotonic regression, each cell weighted by its molecule count). All sources
of the target type are fitted at once, additively, so that content a
co-located source explains is not credited to the pair. The reference level
is the fitted value at the deepest unexposed stratum that holds at least
20,000 molecules, and never above the pooled rate of all unexposed cells.
The prior is

```math
\lambda_{cs} = \min\{(\text{fitted}_{cs} - \text{reference}_s) / \text{share}_s,\ 0.6\} ,
```

where share$`_s`$ is the share of the marker genes in $`P_s`$, so that the
marker content is converted into a fraction of the whole profile. The prior
is zero at the reference stratum and below it. If the exposed cells'
marker content does not exceed the unexposed cells' by three standard
errors, the pair's prior is zero everywhere. This guard is needed because
a monotone fit of a covariate that carries no signal drifts upward; it
keeps such a pair from removing anything.

### The screen

Before the iterations, the induced-expression screen runs on each pair
and selects the genes on which the induced profile $`M_s`$ may be
nonzero. It selects them from the excess of those genes in exposed
cells relative to the proportion the source profile predicts. The screen
uses only the counts, the profile and the prior, not a fitted model. It
is described in [its own section](#the-induced-expression-screen) below.

### The iterations

The per-cell quantities are estimated by expectation–maximization for the
Poisson model, in the form of multiplicative updates. Starting values:
$`\alpha_{cs} = \lambda_{cs}`$, $`\beta_c`$ at the background level,
$`\rho_{cs} = 1`$, and $`\theta_{ck}`$ set to the cell's remaining share
$`\max(1 - \sum_s \lambda_{cs} - \text{background level}, 0.2)`$ spread
over the programs by their share of the type's pooled expression.

In each iteration, for each cell $`c`$ and each of its nonzero counts, the
expected rate per molecule is
```math
r_{cg} = \sum_k \theta_{ck} F_{kg} + \sum_s \alpha_{cs} P_{sg} + \beta_c A_g + \sum_s \lambda_{cs} \rho_{cs} M_{sg} + \varepsilon_g
```
and the ratio $`w_{cg} = y_{cg} / (t_c r_{cg})`$ of observed to expected
count divides the count among the components in proportion to their
contributions. The updates are:

- **Program weights**, no prior:
  ```math
  \theta_{ck} \leftarrow \theta_{ck} \sum_g F_{kg} w_{cg} .
  ```
- **Admixed fractions**, pulled toward the prior with a strength $`s_s`$
  measured in molecules: with $`e_{cs} = t_c \alpha_{cs} \sum_g P_{sg} w_{cg} / \sum_g P_{sg}`$
  the number of the cell's molecules the current fit attributes to the
  source,
  ```math
  \alpha_{cs} \leftarrow \min\{(e_{cs} + s_s \lambda_{cs}) / (t_c + s_s),\ 5\lambda_{cs}\} .
  ```
  A cell with many molecules is governed by its counts, a cell with few by
  the prior. The estimate cannot exceed five times the prior and is zero
  where the prior is zero. This ties the removal to the measured
  dose–response and makes the permutation control under
  [Validation](#validation) meaningful.
- **Background scale**, likewise toward its level with strength 300,
  capped at five times the level.
- **Induced strength**, with a gamma prior of shape 2 and a cap of 30:
  ```math
  \rho_{cs} \leftarrow \min\{(2 + z_{cs}) / (2 + t_c \lambda_{cs} \sum_g M_{sg}),\ 30\} ,
  ```
  where $`z_{cs}`$ is the number of molecules attributed to the pair's
  induced term.
- **Programs** $`F_{kg}`$, updated from all cells of the type with each cell
  weighted by $`1 / (1 + 20 \sum_s \lambda_{cs})`$, so that lightly exposed
  cells determine them, then renormalized. `update_programs = false` holds
  the programs at their initialization instead, for programs supplied
  from a reference or a known profile.
- **Induced profile** $`M_{sg}`$, updated on the screened genes only.

The source profiles, the background profile, the prior $`\lambda_{cs}`$ and
the set of screened genes stay fixed throughout.

The iterations run in two passes of forty (fewer if the log-likelihood
has converged). The first pass uses $`s_s = 10`$. The prior strength
$`s_s`$ is then estimated per pair from the spread of the cells'
attributed fractions $`e_{cs}/t_c`$ around the prior, net of the binomial
counting variance, as the pseudo-count of a beta distribution with that
spread, bounded to 5–1000; the second pass uses this estimate. On
simulated pancreas sections the estimates come out at 5 to 15, and the
recall of admixed molecules is 2 to 3 points higher than with a fixed
strength of 300, at equal loss of own molecules. The exposure prior is
not revised after the fit: re-measuring the rise of marker content on
the counts the fit keeps, and adding the remainder to the prior, changes
1.8% of the removed molecules on the breast section and the removal of
withheld markers by 0.004.

### The output of a round, and the second round

For every count, the share kept is the own, induced and floor part of the
rate, $`(\sum_k \theta_{ck} F_{kg} + \sum_s \lambda_{cs} \rho_{cs} M_{sg} + \varepsilon_g) / r_{cg}`$,
and the rest is removed. Without retention of induced expression, the
induced part is removed too. For every gene, the type's *own fraction*
is the share of its molecules of that gene, over all its cells, that the
fit attributes to the own programs.

The second round repeats everything for every type, with each source
profile corrected by that source type's own fractions. The correction is
needed because the profile of what a source sheds is measured on its
interface cells, which are themselves contaminated; it removes from the
profile the genes that are present in those cells only through
admixture. The rounds are thus an iteration on the source profiles. Only
the profiles are carried from one round to the next, and every round
refits every type from the same starting programs. Two rounds are run by
default (`outer_rounds`). On the pancreas section the second round moves
6.4% of the removed molecules to another cell or gene and raises
held-out removal from 0.975 to 0.983. A third round moves 0.9%, changes
no pair's attributed molecules by more than 4.5% and leaves held-out
removal at 0.983.

The correction of the profiles is approximate. It averages over all
cells of the source type, while the profile is measured on its interface
cells, so it is likely too weak where it is applied. On the source's own
genes nothing can be attributed to admixture, so those shares are not
corrected at all.
[Figure 2 of the method summary](induction_model.md#step-4-the-fit) shows
which loop of the fit sets which quantity of the model.

In outline:

```
for round in 1, 2:
    for each target type T with detected sources:
        P_s  <- interface profile of each source s (round 2: each gene times s's own fraction),
                zero on genes T owns
        F    <- T's expression programs from the NMF factors
        A    <- background profile of T from cells far from any source
        for each source s of T:
            lambda_cs <- dose-response of s's marker genes along the exposure axis,
                         fitted jointly over all sources of T; zero without a significant rise
            M_s       <- screen: genes whose excess in exposed cells exceeds
                         the proportion P_s predicts
        alpha <- lambda; beta <- background level; rho <- 1; theta <- the cell's remaining share
        repeat 40 times:
            divide each count among the components in proportion to their expected contributions
            update theta_c, alpha_cs (toward lambda_cs), beta_c, rho_cs for every cell
            update F (cells weighted toward lightly exposed ones) and M (screened genes only)
        estimate the prior strength s_s per source from the spread of alpha around lambda
        repeat the 40 iterations with it
        removed_cg <- y_cg x (admixed + background share of r_cg)
        own fraction of T per gene <- for the next round's profiles
```

| Estimated in the iterations | Fixed during the iterations |
|---|---|
| Per cell: $`\theta_{ck}`$, $`\alpha_{cs}`$, $`\beta_c`$, $`\rho_{cs}`$ | Source profiles $`P_s`$, background profile $`A_g`$ |
| Per gene, shared by the type's cells: programs $`F_{kg}`$; induced profile $`M_{sg}`$ on the screened genes | Exposure prior $`\lambda_{cs}`$; the screened gene set |

## The fitted model on one pair

Figure 2 shows the fitted model on one pair: admixture from malignant
cells into fibroblasts on the CosMx NSCLC section (fine labels). The
content of malignant-specific genes in fibroblasts, read as a fraction
of the whole malignant profile, is 2.0% of a fibroblast's molecules
when no malignant cell is among its 240 nearest neighbors. It rises
steadily as malignant cells come closer, to 9.7% with four or more
among the 15 nearest. The prior is this dose–response measured above
the deepest stratum, and the fitted admixture fraction follows it: 7.9%
of the molecules of fibroblasts with four or more malignant neighbors,
and 1.4% over all 13,151 fibroblasts.

The three genes in panels b–d show the three outcomes the model
distinguishes. KRT19, a malignant marker that fibroblasts do not
express, is removed at every stratum: the exposure-linked part by the
admixture term, the baseline of 2.8 per 10,000 by the background term.
MMP7 is also a malignant gene, but fibroblasts near malignant cells
carry 3.1 times the excess that admixture from the bordering malignant
cells can deliver. The screen flags it, and the fibroblasts keep 34 of
their 42 molecules per 10,000 at four or more neighbors. DCN, a
fibroblast gene, falls from 78 to 37 per 10,000 as malignant cells come
closer. As one of the target's own genes it has no admixture component,
and the correction leaves its repression exactly as observed.

![Figure 2](figures/generative_fig2.png)

**Figure 2. The model fitted on admixture from malignant cells into
fibroblasts (CosMx NSCLC).** Fibroblasts are grouped by the number of
malignant cells among their 15 nearest neighbors (1, 2, 3, 4+), and
those with none by how far the neighborhood must be widened before a
malignant cell appears (none among 15, 30, 60, 120, 240 nearest).
**(a)** The share of fibroblast molecules admixed from malignant cells
by stratum: the observed content of the twelve most malignant-specific
genes, scaled to the whole profile of the malignant cells that border
fibroblasts (dark), the model's prior (dashed) and the fitted admixture
fraction (bars); grey numbers are the fibroblasts in each stratum.
**(b–d)** Three genes in fibroblasts, observed (red) and retained after
correction (blue), with the observed level in the deepest stratum
dotted: KRT19, admixture only, removed entirely; MMP7, induced above its
admixture expectation, its excess retained; DCN, repressed near
malignant cells, retained unchanged.

## The induced-expression screen

The screen decides, for each pair, on which genes the induced term may be
nonzero. It compares, gene by gene, the excess of the gene in exposed
target cells with the excess that admixture of the source's material would
produce, and selects the genes whose excess is too large to be admixture.
The procedure, for a pair with source $`s`$ and target type $`T`$:

1. The target cells are split into exposed cells (at least one $`s`$ cell
   among the 15 nearest neighbors) and unexposed cells (none). Both groups
   must hold at least 50 cells.
2. For each gene $`g`$, the excess is the number of molecules of $`g`$ in the
   exposed cells beyond what the unexposed cells' rate predicts for the
   exposed cells' total molecule count:
   ```math
   \text{excess}_g = c^{\text{exp}}_g - c^{\text{un}}_g \, t^{\text{exp}} / t^{\text{un}} .
   ```
3. Admixed material should add molecules of each gene in proportion to the
   gene's share $`\psi_g`$ of the source profile $`P_s`$. Over the genes the
   source owns, the excess is regressed on $`\psi_g`$ through the origin by
   weighted least squares. Each gene is weighted by the inverse of the
   variance its excess would have if the proportional relation held: the
   counting variance of the unexposed reference plus the proportional
   expectation itself. The slope and the weights are iterated ten times.
   The slope is the amount of admixed material per unit of profile share.
   Weights taken from the observed counts instead would favor the genes
   that happen to fall below the proportion and pull the slope toward
   them, so that admixed genes above it would read as induced.
4. The residual of each gene is standardized,
   ```math
   z_g = (\text{excess}_g - \text{slope} \cdot \psi_g) / \sqrt{V_g + (0.15 \cdot \text{slope} \cdot \psi_g)^2} ,
   ```
   where $`V_g`$ is the counting variance of the excess and the second term
   allows a 15% error in the profile's share of the gene. Without that
   term, a gene carried in very large amounts would be selected for a
   deviation of a few percent. On the pancreas section, AMY2A at 1.08
   times its expectation would reach formal significance on counting
   noise alone, while the genes that are induced deviate 2.7- to 22-fold.
5. A gene is selected when $`z_g > 8`$ and its excess exceeds 50 molecules.
   Its induced profile value $`M_{sg}`$ starts as the part of its excess above
   the proportional expectation, per unit of dose, and is refined in the
   iterations on the selected genes only.

The selected genes keep their disproportionate excess in the corrected
counts, concentrated by the per-cell strength $`\rho_{cs}`$ in the cells
that respond, while their proportional share is still removed as
admixture. Because the second term of the denominator grows with the
expectation, a shortfall below the proportion can never be selected; the
screen acts on excess only.

Each gene is tested individually against the proportional fit to the
*source-cell profile*. There is no induced-profile template, and no
correlation among induced genes is assumed or used. Figure 3a shows the
test on the pancreas exocrine → ductal pair. Each point is one
exocrine-owned gene. Its vertical position is the measured excess: how
many extra molecules of that gene appear in ductal cells as exocrine
neighbors accumulate. Its horizontal position is how many extra
molecules proportional admixture would deliver, given the gene's share
of the exocrine profile. A gene on the diagonal is fully accounted for
by admixture. The genes line up on the diagonal across three orders of
magnitude, and AMY2A, the gene with the largest expected excess, sits
exactly on it. CFTR, PROX1 and CA4 carry several times more excess than
admixture can deliver, and are flagged.

Figure 3b asks the same question for the reverse direction: ductal cells
are now the source and exocrine cells the targets, and the plot shows
the excess of ductal-owned genes found in exocrine cells. The question
is whether the CXCL6, CFB and PPP1R1B molecules that appear in exocrine
cells near ductal tissue are induced in the exocrine cells or admixed
from the ductal cells. The answer depends on which ductal cells define
the admixture expectation. The grey points are all ductal-owned genes,
with the expectation computed from the bordering ductal cells; these are
the data the proportional fit is made from, and they line up on the
diagonal. The activation genes CXCL6, CFB and PPP1R1B are drawn twice:
an open circle at the expectation computed from the average ductal
cell, and a filled point at the expectation computed from the ductal
cells that border exocrine tissue, with an arrow connecting the two
positions of the same gene. The measured excess, the vertical position,
is the same in both cases; only the expectation moves. Against the
average profile the three genes appear to carry ten to twenty times more
excess than admixture could deliver, and would be called induced.
Against the profile of the bordering cells, the same excess is what
admixture delivers, and the genes land on the diagonal: admixture, not
induction. The length of the shift is itself a measurement. It shows
that the material shed by the bordering ductal cells is about ten times
richer in each of these transcripts than material from an average ductal
cell.

The two panels show different genes although both concern
transcriptional changes in ductal cells at the exocrine border. The
elevated expression of CXCL6, CFB and PPP1R1B is a genuine induced change
*of the ductal cells*. In the ductal cells, however, these are the cells'
own genes, which the audit never counts as admixture and the model
cannot remove, since contamination profiles are zeroed on target-owned
genes. The change therefore needs no flag and appears in no screen. Its
only risk of misinterpretation arises in the neighbors that receive the
admixed products, which is panel b. The screens therefore examine only
source-owned genes, the genes whose excess could be mistaken for admixed
source material. Panel a's flagged genes are the case where this
confusion is real: CFTR, PROX1 and CA4 are assigned to exocrine cells by
top expression yet switched on by ductal cells at the border, so their
induced excess looks like exocrine admixture and must be flagged to be
retained. For CFTR the ownership call is a near-tie (71,145 per million
in exocrine cells versus 70,475 in ductal cells), but either assignment
preserves the gene. Owned by exocrine cells, its ductal excess is
flagged and retained; owned by ductal cells, it would be a target-owned
gene and protected in ductal cells by construction.

![Figure 3](figures/generative_fig3.png)

**Figure 3. What the screen compares.** **(a)** *Induced changes
deviate from the admixture expectation.* Each point is one
exocrine-owned gene in the exocrine → ductal pair: measured excess in
ductal cells (vertical) against the excess that proportional admixture
would deliver given the gene's share of the interface-local exocrine
profile (horizontal). The diagonal means "fully accounted for by
admixture". The dashed curve marks the largest excess still consistent
with proportional admixture, allowing counting noise and a 15% error in
the profile itself, with a wide safety margin; the genes above it
(CFTR, PROX1, CA4) are flagged as induced. As in (b), both expectations
are drawn for these genes, from the average exocrine cell (open red)
and from the bordering exocrine cells (filled green). Here the two
coincide within 1%, so the markers superimpose: the exocrine
composition is the same at the border, and the border-state effect of
(b) is a property of the ductal cells rather than a general feature of
interfaces. No lower bound is drawn: at this safety margin the
allowance exceeds the expectation itself, so a shortfall can never be
flagged and the screen acts only on excess. **(b)** The
same plot for the reverse admixture direction, ductal → exocrine. Grey:
all ductal-owned genes under the expectation from the bordering ductal
cells, the data the proportional fit is made from; the dashed curve is
the same significance bound as in (a). CXCL6, CFB and PPP1R1B appear
twice, connected by an arrow: at the expectation from the average
ductal profile (open red, above the bound, where they would be flagged
as induced) and from the bordering ductal cells (filled green, within
it). Their measured excess does not change between the two, only the
expectation does, and with the profile of the cells the material
actually comes from, all three sit on the diagonal. The horizontal
shift shows how much richer in each transcript the material shed by the
bordering ductal cells is than material from an average ductal cell.

A separate question is how a flagged gene is known to be induced rather
than admixed from a *different* source type. Two mechanisms address it,
and one risk remains. First, each gene is screened in the pair of its
own top-expressing type: a gene owned by another type is tested against
that type's profile, in that type's pair, where its admixture reads as
proportional. Second, the fitted model is simultaneous over every
detected source. A target cell carries one contamination term per
source, each anchored to that source's own neighbor count, so molecules
arriving from a second source load onto that source's term; the induced
term receives only what no modeled source can explain. The remaining
risk is material from a source with no detected pair, such as an
unannotated or rare cell type. It has no term to load onto, and its
genes could be misread as induced if their arrival correlates with a
modeled source's exposure. The screen's reports (`markers()` in the
audit, the per-pair induced tables of the model) name the flagged genes
so that such cases can be inspected.

The same screen, applied to the audit's marker panels, is how the
package excludes induced genes from admixture estimation (see
[audit.md](audit.md) and the binding documentation); flagged genes and
their measured disproportionality are reported by `markers()`.

## Using the model

### Fitting and correcting

The fit is separate from the correction, and no step requires a
factorization: an NMF fit enters only as the recommended initializer of
the model's expression programs.

```r
ds <- cellAdmix(source, output_dir, annotation = annotation)
audit <- ds$audit_admixture()          # measurement: counts, positions, annotation
nmf_fit <- ds$fit()                    # used only to initialize the model
model <- audit$fit_generative(init = nmf_fit)
correction <- model$correct()          # or correct(retain_induced = FALSE)
audit$evaluate(correction)
```

The Python workflow is the same (`ds.audit_admixture()`,
`audit.fit_generative(init=nmf_fit)`, …), and the R and Python bindings
give identical results. `fit$audit_admixture()` computes the same audit
from a fitted run's counts. `correct_generative()` fits the model and
derives the correction in one call.

Corrections are derived from a fitted model without refitting.
`model$correct()` keeps the induced expression, and
`model$correct(retain_induced = FALSE)` removes the fitted induced share
along with the contamination; comparing the two shows what the
retention protects.

### Reading the outputs

The fitted model exposes:

- `composition()`, the per-cell decomposition into the model's
  components;
- `induced`, the retained induced genes;
- `pairs`, the per-pair summaries;
- `cell_summary()`, the removal per cell: each cell's molecules, the
  number and fraction removed, and the source the fit attributed most
  of them to.

`plot_removed_fraction()` draws the distribution of the removed fraction
per type, as one density row per type with the median and mean. Cells
that are mostly foreign material, either mislabeled or overrun by a
neighbor, form a second mode at the high end; the method page says what
to make of them.

The correction is saved as one object: `correction$to_sce()` in R gives a
SingleCellExperiment and `correction.to_anndata()` in Python an AnnData
object, with the corrected and the original counts, the removal and the
contamination fraction from each source per cell, the removed share and
the owning type per gene, and the model's pairs and induced genes.
Passing the association test's table stores it too. The layout, shared
by the two languages, is described in [outputs.md](outputs.md).

```r
sce <- correction$to_sce(responses = det)    # det from model$detect_responses()
saveRDS(sce, "corrected.rds")
```

```python
adata = correction.to_anndata(det)
adata.write_h5ad("corrected.h5ad")
```

Both objects hold the corrected and the original counts as matrices in
memory. For a section too large for that, `correction$write_counts(path)`
(`correction.write_counts(path)` in Python), or from the model
`model$write_corrected_counts(path, retain_induced = TRUE)`
(`model.write_corrected_counts(path, retain_induced=True)`), writes the corrected counts to
one Parquet file, row group by row group, without building a matrix: one
row per nonzero count, cell after cell, with the positions of the cell and
the gene (`cell_idx`, `gene_idx`, from 0), the id of the cell (`cell_id`),
the count before the correction (`count`) and the corrected count
(`corrected`). A cell without counts has one row in which `gene_idx`,
`count` and `corrected` are empty, so that the file lists every cell. The
gene names are stored in the footer of the file (key `genes`, joined by
the unit separator character), and the file holds any number of cells.
`celladmix_read_corrected_counts(path)` in R and
`celladmix.read_corrected_counts(path)` in Python read it back as the
matrix `counts()` gives, and any Parquet reader reads it by row groups.

The model gives the same quantities in both languages without a
correction: `genes()` and `cells()`, in the order of the counts;
`removed(retain_induced)`, the removal of every nonzero count in the
order of the entries of the count matrix by cell; and
`corrected_counts(retain_induced)`, the matrix that `counts()` of the
corresponding correction gives.

### A molecule-level correction

The corrections above act on the counts of each cell and gene.
`model.realize(nmf_fit)` writes a molecule-level correction: a corrected
molecule store in the layout of the factor-based cleanup, in which the
removal in each cell and gene is drawn at random over the cell's
molecules of that gene. The draw is random because the positions of the
molecules of one gene in one cell carry almost no information on their
origin. Where source cells lie above or below the target, nothing tells
a transferred molecule from an own one; where they lie beside it,
position adds less than one percentage point of precision. On a
simulated pancreas section with a known origin per molecule, the
realized correction recalls 0.83 of the admixed molecules at a precision
of 0.86 and removes no own-marker molecule. The ten-member molecule vote
of the factor-based cleanup recalls 0.79 at a precision of 0.82 and
removes 3.3%.

The draw is made separately for every cell and gene. The model's amount
$`a`$ for the cell and gene is rounded to a whole number $`k`$: its integer
part, plus one with probability equal to its fraction, and at most the
$`n`$ molecules the cell has of the gene, so that the expected number
removed equals the amount. The $`k`$ molecules are then chosen among the
$`n`$ with equal probability for every choice, by going through the
molecules in the order of the run's molecule file and taking each with
probability (number still to take) / (molecules still to come). Both the
rounding and the choice use random numbers that depend only on `seed`, the
cell's id and the gene's name. A cell and gene therefore loses the same
molecules whatever the rest of the run holds, and the same seed gives the
same corrected run on any number of threads. The corrected run records the
draw and its seed in its manifest (`realization_draw`, here
`cell_gene_sequential/1`, and `realization_seed`). The name identifies the
procedure described here; a corrected run whose manifest carries another
name, or none, was not drawn by it.

The amounts of a model refer to the counts the model was fitted on, so
`realize()` applies to the run whose molecules those counts are: for every
cell and gene the run must hold as many molecules as the model's counts
state. This holds for a model fitted from the audit of the fit, and for a
model fitted from a matrix of the same counts (cells and genes are matched
by id and name, in any order). A model fitted on other counts, such as a
matrix that was scaled or filtered differently from the run, is refused:
the call stops before anything is written and names the first cell and
gene whose numbers differ.

The run is read by row groups. `realize()` holds the model's counts and
removal, which stay in the core, one bit per molecule of the run, and a
bounded buffer of the rows being written (about 80 bytes per molecule for
up to 16.8 million molecules at a time); no table of all molecules is
loaded.

### Finer annotation levels

When the annotation has a finer level than the one the audit ran on,
`audit.fit_generative(program_types=labels)` (in R,
`audit$fit_generative(program_types = labels)`) fits the finer labels as
the targets, each with its own programs, while the audit's types remain
the sources and the owners of genes. A finer annotation used on its own
both removes the markers that related types share and weakens every
split source, as [the method page](induction_model.md) measures.

`model.related_types()` reports which of the audit's types the
annotation does not resolve. The fit also warns about pairs of source
types whose profiles are nearly the same (`close_types`, closer than
`close_types_tv` in total variation), which indicates two labels of one
type or one label contaminated by the other. The grouping into lineages
has to be supplied by the user: the lineages that make good source
groups are neither close in profile nor recoverable from the cells'
neighborhoods, and a grouping inferred from either does worse than the
finer labels alone. `owner_types` sets the level at which genes are
owned, when it should differ from the sources' level. A response the
screen finds in one finer label protects the same gene in the other
labels of its lineage (`induced_share`).

### Initializing the expression programs

The expression programs that represent each type's own states are an
initialization, selected by the `init` argument:

- an NMF fit supplies them from its factor-labeled molecules. This is
  the recommended configuration, and the default for an audit derived
  from a fit;
- `"clusters"` derives them by clustering each type's cells, with
  weights favoring lightly dosed cells. This is the default for an audit
  derived directly from a dataset;
- `"pseudobulk"` uses one pooled profile per type;
- a named set of profile matrices supplies them explicitly, for example
  from an external reference.

The choice matters little for removal. Across pancreas, NSCLC and
breast 5K the initializations agree at the level of removal entries to
0.91–1.00, with sensitivities within a few points of each other and zero
own-marker removal in every case. The model's constraints (the
dose-anchored contamination, the protection of target-owned genes and
the contamination-weighted program updates) determine where the fit
converges far more than its starting point does. The initialization does
matter for retention on large panels. On breast 5K the
factor-initialized model flags 180 induced genes and keeps 78% of their
excess, against 129 genes and 62% under the simpler initializations:
richer starting programs let the model separate more induced structure
from admixture. The NMF initialization is therefore recommended when a
fit exists, since it is the validated configuration and preserves the
most induced expression; the alternatives serve when no factorization is
available.

Each target type can carry at most 32 detected contamination sources and
32 own-expression programs (`n_programs`, default 4); a fit that would
exceed either limit stops with an error.

### Main options

The defaults are the configuration evaluated under
[Validation](#validation). The options below change the parts of the fit
described above; [the settings table](induction_model.md#settings) of
the method page lists every setting with its default.

| Option | Default | Effect |
|---|---|---|
| `dose_mode` | `"joint"` | the dose prior fitted jointly over all sources of a type; `"marginal"` fits one source at a time |
| `dose_ladder` | 30, 60, 120, 240 | neighbor ranks stratifying the unexposed cells; empty for a single unexposed stratum |
| `dose_min_z` | 3 | standard errors by which a dose–response must rise to enter the prior; 0 disables the guard |
| `outer_rounds` | 2 | rounds of the fit, each with source profiles corrected by the previous one |
| `profile_compartment` | `"fitted"` | which molecules of the bordering cells form a source profile where the run flags nuclear overlap: `"fitted"`, `"outside"` or `"whole"` |
| `owned_gene_profile` | `"zero"` | the source profile's shares of target-owned genes: `"zero"`, `"measured"` or `"unexposed"` |
| `profile_update` | `"own_share"` | how the profiles are corrected between rounds; `"kept_counts"` rebuilds them from the bordering cells' kept counts |
| `update_programs` | true | re-estimate the programs during the fit; false holds them at their initialization |
| `permute_covariates_seed` | unset | a control: permutes every cell's spatial covariates together |

### Runtime and progress

The fit takes about 20 seconds on the pancreas dataset, under a minute on
NSCLC, about a minute on 8 threads for a CosMx lung section (960 genes,
100,000 to 140,000 cells) and a few minutes on breast 5K. On larger
panels and whole-transcriptome datasets it can take hours. The result
does not depend on the number of threads. The association test
described next takes one to two minutes on eight threads for every cell
type against every other on a CosMx lung section.

With progress reporting on (`verbose=True`, the default in Python;
`verbose = TRUE` in R, where it is off by default as for the package's
other R functions), the fit prints timestamped `[INFO ...]` lines. They
cover the spatial covariates, the preparation of the molecule table and
the program initialization, and the interface-local source profiles.
Then, for each outer round and target type (counted as "round 1/2,
target B (3/24)"), they report its cells, sources and nonzero counts,
the dose prior, the induced-expression screen, each
expectation–maximization pass with its iteration count, log-likelihood
and relative change, and the molecules attributed to contamination. Long
loops over pairs or iterations report their position at most every
`progress_interval_sec` seconds (default 5). Each line is flushed as it
is written, so a log redirected to a file follows the fit.

### Memory and run size

The model is fitted from the counts of cells by genes that the audit holds
in the core, 8 bytes per nonzero cell-gene entry
([audit.md](audit.md), "Memory and run size"). The fit reads each cell's
entries where they are held and copies none of them; neither R nor Python
builds a sparse matrix for it, and the positions of entries are 64-bit, so
the number of entries is not limited to what a sparse matrix of R holds
(2^31 - 1). Besides the counts, a fit holds:

- its two removals (with the induced share retained and with it removed
  too), one value per entry each: 16 bytes per entry. They stay in the
  core. The fitted model holds a handle to them, takes the per-cell sums
  of `cell_summary()` there, and hands out a vector only when asked
  (`model$removed()` in R copies it; `model.removed()` in Python reads the
  core's memory without a copy and is not writable);
- while the source profiles are made, the molecule tallies of a fit
  initialized from an NMF fit: the run's molecule table is read by row
  groups, four columns of it, on the fit's threads, into the molecules of
  each gene per cell outside and inside the nuclei, 8 bytes per tallied
  entry (the entries of the two compartments together number about 1.1
  times the count entries on a whole-transcriptome panel), and the
  molecules per type, factor and gene (types x factors x genes values).
  No structure per molecule is held. The tallies are released before the
  removals are allocated, unless the source profiles are rebuilt from kept
  counts (`profile_update = "kept_counts"`), which keeps them and one more
  value per entry;
- for the target type being fitted, one rate per entry of its cells
  (8 bytes per entry of the largest type), the coefficients of its cells
  (a few values per cell and program or source), and the sums over genes
  of up to 64 ranges of its cells (64 x genes x (programs + sources)
  values);
- tables per cell and type (the exposure counts, the distance and the rank
  of the nearest cell of every type), per pair and gene, and the per-cell
  outputs.

The peak of a fit is therefore the memory of the audit (its counts and
tables, 11 to 14 bytes per entry) plus 16 bytes per entry for the two
removals, 8 bytes per entry of the largest target type, and tables of a
few hundred megabytes: about 30 bytes per count entry and 8 per entry of
the largest type. It does not depend on the number of molecules or on the
number of threads. On a region of a whole-transcriptome kidney section
(150 million molecules, 99 million entries, 63,504 cells of 21 types, 95
fitted pairs) the audit takes 1.3 GB and the fit peaks at 3.4 GB in
Python and 3.2 GB in R. By the same count a section of 0.68 billion
entries in 0.7 million cells needs about 21 GB, and a section of 1.5
billion entries about 50 GB. While the molecule table is tallied the fit
reserves address space for 16 bytes per entry and writes only the entries
that exist, so a limit on the virtual memory of the process has to leave
that room.

The audit built from a sparse matrix (not from a fit or a dataset) is
fitted from the arrays of that matrix in place, and its removals are held
in the core in the same way.

The steps that follow a fit differ in what they hold. `model$correct()`
builds nothing: the correction holds the model, and the corrected count
of an entry is its count less its removal wherever it is read (on the
region above the correction takes a second and no memory beyond the
fit's 3 GB).
`cell_summary()`, the tables of the model, `retain_responses()` and
`correction$write_counts()` work from the counts and the removals in the
core. A sparse matrix is built where a step works on one:
`correction$counts()` builds the matrix of corrected counts at each call
(12 bytes per entry) and does not keep it; `evaluate()` of a count-level
correction builds that matrix and its form by gene for the time of the
evaluation (24 bytes per entry; 5.6 to 5.8 GB at its peak on the region),
and sums the fractional counts with the matrix expressions of each
language; the outputs as AnnData or SingleCellExperiment objects
build the matrices they hold; and the comparison of removals between
samples builds the removal as a matrix for the time of the call.
`realize()` reads the run by row groups and the counts and the removal in
the core ("A molecule-level correction"). The association test builds the
count matrix (12 bytes per entry), which is then kept with the audit's
counts. A model belongs to the session that fitted
it: a Python model stored with pickle carries its removals, and an R model
is prepared for `saveRDS()` with `model$for_saving()`, which copies the
removals into the R object, from which a model read back restores them.

In R the call returns the model, so that `saveRDS(model$for_saving(), file)`
stores a complete model (the copy takes 16 bytes per count entry), and a
model read back restores its removals from the copy at their first use.
The collection model has the same method, `for_saving()`, which prepares
the model of every sample; a Python collection model is stored with
`pickle` as a single model is. An R model saved without the call keeps its
tables (`pairs`, `induced`, the programs and decisions), and every method
that needs a removal (`removed()`, `cell_summary()`, `correct()`,
`realize()`, the corrected counts, the tables that compare samples) stops
with a message that names `for_saving()`; `print()` states that the
removal was not stored.

### Worked examples

Worked examples with figures accompany the package: a
[minimal pancreas example](../examples/xenium_pancreas_membrane_377_full/pancreas_generative_minimal.md)
(the workflow above, executed), a
[full pancreas walkthrough](../examples/xenium_pancreas_membrane_377_full/pancreas_generative.md)
that characterizes the admixture and induction patterns in depth, down
to the decomposition of individual cells and molecule-level views of a
contaminated cell, and the same characterization on
[CosMx NSCLC](../examples/cosmx_nsclc_giotto/nsclc_generative.md) and
[Xenium breast 5K](../examples/xenium_breast_membrane_5k_full/breast_5k_generative.ipynb).
The NSCLC analysis is also given with the Python bindings
([nsclc_generative.ipynb](../examples/cosmx_nsclc_giotto/nsclc_generative.ipynb)),
step for step alongside the R page; both compare the volcano plot of
neighborhood-associated changes before and after correction.

## Testing associations with neighboring cell types

The test described here is a separate step that follows the fit
(`model.detect_responses()`, `model$detect_responses()` in R). It asks,
for every gene of a target type, whether its counts depend on the numbers
of neighboring cells of each type beyond the dependence that admixture
produces. It has a different form from the fit because it estimates
different unknowns.

### What the test compares

The fit estimates per-cell quantities: for every cell, the fraction of its
molecules admixed from each source ($`\alpha_{cs}`$), the weights of its own
expression programs, and its background level. These can be estimated only
because the gene profiles ($`P_s`$, $`F_k`$, $`A_g`$) are held in common across all
cells: a cell's admixed fraction is read from all of its genes at once, as the
amount of the source's whole profile that its counts contain. The profiles
have to be fixed for this to work. A profile free to change gene by gene
would make the admixed fraction of a cell indistinguishable from its own
expression, and the division of each count into origins, which is what the
correction removes, would no longer be determined.

The test estimates per-gene quantities. Here the fit's per-cell
quantities enter as known covariates: each cell's fitted own expression,
its fitted admixed amount from each source, its background. No per-cell
quantity is re-estimated, which keeps the test from re-dividing the
molecules the fit has already divided. For one gene a profile is a
single number, so the fit's profiles enter the test only through the
fitted per-cell fractions, which were estimated from all genes together,
and through which genes they leave at zero.

The hypothesis tested, for a target type $`T`$, a gene $`g`$ and a neighboring type
$`x`$, is the following. Under the null hypothesis the expected count of $`g`$ in a
cell $`c`$ of type $`T`$ is described by the fit's components, each rescaled by a
non-negative factor for this gene:
```math
E[y_{cg}] = a_g\,\widehat{\mathrm{own}}_{cg} + \sum_s b_{sg}\,\widehat{\mathrm{admixed}}_{csg} + \widehat{\mathrm{background}}_{cg} .
```
Under the alternative, terms proportional to the numbers of neighboring $`x`$
cells are added, $`\gamma_{xg} N_{cx} + \delta_{xg} D_{cx}`$ with
$`\gamma_{xg}, \delta_{xg} \ge 0`$. The null model is contained in the
alternative. The test asks whether the neighbor counts explain variation
in the gene's counts that the best admixture-only description of that
gene does not: it is a test of the neighbor count, not of the profile.

The test's evidence is a pattern across cells, not an amount. For one
gene, the own term and each admixed term are fixed patterns across the
cells of the type: the cell's fitted own expression of the gene, and the
amount of each source's material the cell received. The per-gene scales
$`a_g`$ and $`b_{sg}`$ can raise or lower the gene's counts by any factor
along those patterns, so the test does not use how many molecules of the
gene the fit predicts. A gene with twice the admixed molecules the
profile predicts, in the same cells, is explained by the null model.
What the scales cannot produce is a pattern they do not have: counts
that rise with the number of neighboring $`x`$ cells in cells that
received little of their material. That pattern is the evidence for an
association. The fitted per-cell fractions make it readable, because
cells with the same number of neighbors differ in how much material they
received. Across the ductal cells of the simulated pancreas section, for
example, fitted exocrine material and exocrine neighbor count are
correlated at 0.78, not 1.

The own term has two forms, selected by `own`. With the fitted form, the
default, the pattern is the cell's expression programs as the fit
weighted them. An exposure-linked state that the programs span is then
part of the null model and is not reported as an association. On
simulated sections with one planted response, whether the programs span
it depends on the factorization each section's fit starts from, and the
same response is then read at a different rate in different sections.
With `own = "type"` the pattern is the type's pooled own profile scaled
by each cell's own amount. Only the cell's size and its type's profile
are then accounted for, and every expression that follows the
neighbors, whatever its cause, is left to the neighbor terms. Under
either form, a response in a gene the neighboring type itself carries is
taken up by that type's admixed term, since its pattern across cells is
the dose. On a gene the source does not shed there is no admixed term,
and any dependence on the neighbor count beyond the cell's own
expression and background is an association.

The scales are free because fixing them is worse. With the admixed term
held at the profile's amount, the null model is wrong for every gene
whose share of the shed material the profile misjudges, and the error
has the pattern of the material, which rises with the neighbor count. On
the simulated section, CD19 carries 36% more admixed molecules in ductal
cells than the exocrine profile predicts and has no planted response.
With its scale free, the mean difference between observed and expected
counts per cell stays within 0.02 molecules at every neighbor count, and
the gene is not called. With the amount fixed, that difference grows
from 0.02 molecules in cells without exocrine neighbors to 0.99 in cells
with six or more, and the gene is called at z = 7.6 with 4,900 molecules
attributed to the neighbors. A planted response on STC2, which exocrine
cells do not shed, is called either way: at z = 16 with the scale free
and 37 with the amount fixed. The difference is the part of the response
that $`b_{sg}`$ absorbs through the extension of the profile to shared
genes, described below.

The free scale also limits what the test can find. On a gene the source
sheds, a response whose pattern across cells is that of the material
received, or close to it, is absorbed by $`b_{sg}`$ and not called. The
planted CD68 response is missed with the scale free or fixed, because the
profile over-predicts the gene and the response is hidden inside the
over-prediction. The alternatives to the free scale were measured on the
simulated sections described below, on a sixth section whose genes are
shed with the per-gene transfer propensities measured on the real
pancreas section (0.3 to 3 times the proportional amount), and on the
two real sections:

- With the admixed term held at the fit's amount, or given one scale per
  source shared by all its genes, the test recovers one to three more
  planted responses per section. It also calls 16 to 36 genes per
  section that have no planted response, carrying 28,000 to 72,000
  molecules. On the section with transfer propensities it calls 18 to 20
  of the genes whose propensity exceeds 1.5, and on the real pancreas
  section it calls the T-cell genes in fibroblasts at 0.15 to 0.28 of
  their content, where those genes rise in proportion to the neighbors'
  own content, as admixed molecules do.
- Pulling each gene's scale toward its source's, by a spread estimated
  from the source's genes, recovers nothing more and adds 3 to 7 such
  calls per section.
- Estimating a per-gene factor of the source from its other target
  types, so that an excess specific to one target reads as a response
  and one shared by all targets as a property of the source gene, calls
  none of the propensity genes and recovers the planted responses on
  genes the source sheds. It does call the genes a source expresses only
  at its interface with that target, its own induced genes carried into
  the target, and again the T-cell genes in fibroblasts: the profile of
  what a source sheds is specific to the pair.
- Using the fit's dose prior $`\lambda_{cs}`$ in place of the fitted
  fraction $`\hat\alpha_{cs}`$ is worse on every count, because the
  fitted fraction carries each cell's actual admixed content, which is
  what separates the neighbor count from admixture.

The free scale is therefore the price of a test whose calls are not the
profile's errors.

The test takes the fit's components as inputs and does not change them;
the fitted model and its correction stay as they are unless the called
associations are explicitly kept (`retain_responses`, below). An
association is a statistical statement made under the assumption of
short-range interactions. Whether it reflects a response to neighbors or
a regional state that rises with them, the test does not say.

### The regression and its statistics

![Figure 4](figures/generative_fig4.png)

**Figure 4. The regression of the test, which follows the fit.** The colors are
those of Figure 1. Hats mark values taken from the fit and not re-estimated;
$`a_g`$, $`b_{sg}`$, $`\gamma_{xg}`$ and $`\delta_{xg}`$ are estimated here, per gene and
constrained to be non-negative, separately for each target type $`T`$. The tested
coefficients are $`\gamma_{xg}`$ and $`\delta_{xg}`$; the fit's induced term is left
out, so that an association has to appear in them.

The terms of the regression are the following.

- **Own programs.** The cell's own expression as fitted, with one free scale
  $`a_g`$ per gene.
- **Admixed from sources.** The fitted admixed fraction $`\hat\alpha_{cs}`$ of
  every source the fit carries for the target type, with one free scale
  $`b_{sg}`$ per source and gene. The profile $`\tilde P_{sg}`$ equals the
  fit's $`P_{sg}`$, extended to genes the fit zeroes, as described below.
- **Background and floor.** Held at the fitted values.
- **Association with neighboring types.** For every labeled type $`x`$ other than
  the target, whether or not the fit carries it as a source: $`N_{cx}`$, the
  number of cells of type $`x`$ among the cell's nearest neighbors, with
  coefficient $`\gamma_{xg}`$ (molecules per neighbor). With `kernels="both"` the
  regression also includes $`D_{cx}`$, the number of cells of type $`x`$ between 20
  and 60 µm of the cell per 1000 µm², with coefficient $`\delta_{xg}`$, so that an
  association with cells beyond the nearest neighbors can load on it.

The regression is fitted by maximum likelihood, and the covariance of the
coefficients comes from the inverse Fisher information at the estimate. Two
tests follow, at a threshold of z = 6.

- **Per neighboring type.** $`z = \hat\gamma_{xg}/\mathrm{SE}(\hat\gamma_{xg})`$, and
  likewise for $`\delta_{xg}`$; a gene is called for type $`x`$ when either z reaches
  the threshold.
- **Over the neighborhood.** A Wald test that all neighbor coefficients of the
  gene are zero, $`W = \hat\beta^\top \hat\Sigma^{-1} \hat\beta`$, compared with a
  $`\chi^2`$ distribution with as many degrees of freedom as there are coefficients
  and reported as the normal z of equal one-sided tail probability
  (`joint_z`, `joint_called`). It finds an association that several
  co-occurring types share and none carries alone. It leaves out the
  coefficients of the gene's owner (the type with the highest rate of the gene,
  `owner`), because an association of a gene with neighbors of the type that
  mainly expresses it cannot be told from admixture.

Three parts of this design keep the remainder of admixture from reading
as an association.

First, the free scales $`b_{sg}`$ absorb an error in the shape of a
source's profile. On the simulated sections described below, the removal
itself is accurate where a source's material is concentrated: in ductal
cells with exocrine neighbors, and with no planted response on those
genes, the molecules removed from exocrine-owned genes are 1.00 to 1.02
of the true admixed and background molecules there, at every neighbor
count. But the profile puts 85% of its mass on those genes where the
truly admixed material has 81%, so that on genes owned by other types
the fit's expectation of exocrine material is 68% of the truth. Those
molecules are mostly still removed, under the terms of other sources
(total removal on such genes is 0.94 to 1.01 of the truth), but the fit
does not attribute them to exocrine cells, and without the free scale
they would read as an association with exocrine neighbors.

Second, every type's neighbor counts sit in the same regression, so that
a remainder following one type's neighbors is not credited to another
type that happens to sit nearby.

Third, the profile is extended to genes both types express. The fit
zeroes $`P_{sg}`$ on the genes the target's group owns and on the genes
contested between groups, and never removes admixture there, but a
source can carry such a gene in quantity: exocrine cells carry the
ductal genes CAV1 and CAPN8 into ductal cells at up to a quarter of a
molecule per cell, more than the cells' own expression at high exposure.
$`\tilde P_{sg}`$ therefore takes the source's own rate of every gene the
profile leaves at zero, wherever that rate is at least a tenth of the
target's, both measured in cells with no neighbor of the other type.
Without this extension, the admixture left in such a gene, which follows
the source's neighbors, would be read as a response, and whether it was
would depend on which type the gene's highest rate falls to in that
section.

### How well the test performs

On five simulated pancreas sections with responses planted in known
genes (on contact, by gene level, by density at 20 to 60 and 60 to
120 µm, decaying with distance, and following a regional share of
stromal cells within 100 µm), the test calls 33 of the 62 planted gene
and neighboring-type pairs on the correct type, and the test over the
neighborhood finds 33 of the 50 planted genes. Among genes without a
planted response it calls none owned by the target, one owned by a type
that is neither the target nor the one it was called against (159
molecules over all five sections), and at most one owned by the
neighboring type per section.

For comparison, regressing one source at a time, with the other
sources' admixture held fixed and no other type's neighbors in the
regression, calls 50 to 62 target-owned genes per section with $`N`$
alone. With $`N`$ and $`D`$ it calls 21 to 27 genes of types that are
neither the target nor the neighbor, attributing 12,000 to 23,000
molecules, 80% to 93% of whose content in the target is admixture. On
the section with responses at several distances it credits a planted
gene to the wrong type 60 to 74 times, against 4 times for the joint
test.

The misses are genes the source profile carries (the limit described
above), genes the target's own programs already carry in the exposed
cells' state, and responses of a few thousand molecules from sparse
types. The regional responses are found by the test over the
neighborhood (4 of 4 genes) but on one type only for 3 of the 16 gene
and type pairs: the four stromal types rise together across a region,
and an association they share has no single type.

On the same section with responses at several distances, the share of a
planted response's attributed molecules that falls on $`D`$ rather than
$`N`$ is 0.00 for responses on contact, 0.97 to 1.00 for responses at 20
to 60 µm, and 0.84 to 0.98 for responses at 60 to 120 µm or decaying
over 30 or 80 µm. The two terms therefore tell contact from distance,
but not one distance from another. A response whose distance profile
neither term matches can be credited in part to a type that sits at that
distance (4 such calls on that section).

On the real pancreas section, with both terms, the test calls CFTR,
PROX1, FXYD2 and PPP1R1B in ductal cells next to acini at a third to a
half of their content. It makes 63 calls over all types, and the test
over the neighborhood finds 90 genes, against 222 calls when each source
is regressed alone. Testing every cell type against every other is fast
enough (see [Runtime and progress](#runtime-and-progress)) to be the
ordinary use.

### What else an association may be

An association with a neighboring type is what a response to that type
predicts, but a regional state, a response acting beyond the nearest
neighbors and admixture the fit left in the cells can produce it too. Two
caveats mark the most frequent of these, on the rows whose z reaches
`flag_z` (3):

| Column | What it holds |
|---|---|
| `n_sources` | the number of neighboring types the gene rises with in the target at `flag_z` |
| `source_level_ratio` | the neighboring type's pooled rate of the gene over the target's |
| `several_sources` | `n_sources` of three or more: no single type accounts for the association |
| `source_carries_gene` | `source_level_ratio` of 2 or more: the association may be admixture left in the cells |
| `caveats` | the two marks in words ("several sources", "source carries the gene"), empty when neither applies |

On two simulated pancreas sections with responses planted on contact,
decaying over 30 µm and following the regional share of stromal types,
and with per-gene transfer propensities measured on the real section,
the marks separate what the truth says the associations are (rows at
z ≥ 6):

| Truth | Rows | Several sources | Source carries the gene |
|---|---|---|---|
| a planted response, credited to the planted type | 18 | 0.22 | 0.00 |
| a planted response, credited to another type | 12 | 1.00 | 0.00 |
| a regional state | 12 | 0.75 | 0.00 |
| no planted response | 3 | 0.00 | 0.33 |

Every response planted on contact and credited to its type rises with
that type alone; the planted rows marked as several sources belong to
the response decaying over 30 µm, which is also credited to other types.
A regional state rises with the several types that make up the region.
At z ≥ 3, half of the 20 rows without a planted response are genes the
neighbor expresses 8 to 175 times more than the target. A regional state
that follows a single type is missed by both: one of its genes was
credited to another type with no caveat.

The caveats describe an association; they do not remove it. A gene can
also behave as no cell's expression: COL9A2 on CosMx lung sections makes
up about 1% of every type's molecules, grows with the cell's segmented
area rather than its molecules, as the negative-control probes do, and
rises with five or six neighboring types in malignant cells. Its rows
carry the "several sources" caveat, but nothing in the table says what
the gene is; its association with the neighbors should not be read as a
response.

Where the bundle gives cell areas, `cell_area` (the cells' areas by cell
id, e.g. the `cell_area` column of the dataset's `controls()`) adds a term
proportional to each cell's area, with its own free per-gene scale,
beside the own expectation, which follows the cell's molecule count.
Expression that scales with the area rather than with the molecules then
loads on that term (`area_fit` gives the molecules it explains) and not on
the neighbors of cells whose area follows their neighborhood. On the CosMx
section Lung5_Rep1, the negative-control probes rise or fall with 22 of 194
pairs of neighboring and target type at |z| ≥ 3 when only the molecule
count is accounted for, and with 2 when the area is. In the association
test, the area term removes 56 of 412 calls and adds none; COL9A2 keeps 10
of its 22 calls, NPPC 7 of 12 and DUSP5 19 of 27. In most types the term
takes up almost nothing (median under 1% of a gene's molecules); in
malignant cells it takes up a median of 5%. The term is optional: where
the area itself follows the neighbors, a genuine response proportional to
the neighbors can load on it too.

```r
area <- stats::setNames(ds$controls()$cell_area, ds$controls()$cell_id)
model$detect_responses(own = "type", cell_area = area)
```

```python
area = ds.controls().set_index("cell_id")["cell_area"]
model.detect_responses(own="type", cell_area=area)
```

### Keeping the called associations

What the test calls can be kept: `model.retain_responses(responses)`
takes, for each called type, target and gene, the attributed molecules
in every target cell ($`\hat\gamma_{xg} N_{cx} + \hat\delta_{xg} D_{cx}`$)
out of the cell's removal of that gene, and changes nothing else. On the
simulated sections this lowers the share of the planted induced
molecules that are removed from 0.48 to 0.38 and from 0.86 to 0.71, at a
cost of 0.006 to 0.024 in the recall of admixed molecules; the screen's
own retention keeps almost none of these molecules. The retention is
partial because the rate the regression attributes to a neighbor is
only the part of the response that the free admixed scale does not
already absorb.

### An overview of the detected influences

The test's table has one row per neighboring type, target and gene. Two
functions condense and draw it (`influence_summary()` and
`plot_influence_overview()` in Python, `celladmix_influence_summary()` and
`celladmix_plot_influence_overview()` in R). The summary has one row per
neighboring type and target (and sample, when the table carries one) with
what the test found and how large the influence is:

- `n_genes`, the genes whose rate per neighbor reaches a z of 3 (looser
  than the test's own call threshold), and `n_called`, the genes the test
  called. Both grow with the number of cells and contacts, as any count of
  significant genes does.
- `molecule_fraction`, the share of the target's molecules the test
  attributes to the response to that type: the response molecules
  ($`\hat\gamma_{xg} N_{cx}`$ summed over the cells and the genes of the
  set) over all the target's molecules. It includes the contact frequency,
  so it says how much of the type's expression in this tissue follows that
  neighbor.
- `effect`, the response to one neighbor as a fraction of a target cell's
  molecules: the rates per neighbor summed over the set, divided by the
  mean molecules per target cell, with `effect_se` from the genes'
  standard errors added in quadrature. Detection depth cancels and the
  dose does not enter, so this is the quantity to compare across sections
  and patients.

The gene set the two amounts are summed over is a choice. A sum over the
genes selected by significance in the same sample carries that sample's
selection. A sum over all genes carries a positive floor, because every
rate is constrained to be non-negative and a gene with no response
contributes a small positive error; the floor grows as cells and
contacts become fewer (on a lung section it equals the whole sum for the
rare neighboring types and a quarter of it for fibroblasts). By default
the summary therefore sums the genes at a z of 3 in the row's own test
for a single sample (`gene_set="own"`). For a table with samples, it
sums the union of such genes over the samples for the pair (`"union"`),
so that every sample sums the same genes and their effects can be
compared. A list of genes fixes the set outright. On the three serial
sections of one lung patient, the per-pair effect agrees between
sections at a correlation of 0.75 to 0.91 with the union set, against
0.65 to 0.86 with each section's own selection, and the standard errors
(0.01 percentage points for the well-dosed pairs) tell a measured effect
from the floor.

The dose is reported with the effect (`n_cells`, `exposed_fraction`,
`mean_neighbors`). `low_dose` marks pairs with fewer than 0.05 neighbors
of the type per target cell, where a rate rests on few contacts and does
not reproduce: regulatory T cells touching 0.3% of a lung section's
tumor cells read 2.3% per neighbor in one section and 0.7% in the next.
The per-cell counts behind the dose, each type's cells among a cell's
nearest neighbors, are the table `model.neighbor_counts()`
(`model$neighbor_counts()` in R), which the test regresses on.

The overview draws the summary as two panels on one grid of neighboring
type by target type. Panel a shows what passed: a dot per pair sized by
`n_genes`, with a ring sized by `n_called`, colored by the molecule
fraction. Panel b shows the effect size: a dot sized and colored by the
response to one neighbor in percent of a cell's molecules, filled when
the estimate exceeds twice its standard error and open otherwise.
Low-dose cells are hatched and their dots open; cells the test could not
run are grey. With samples, the figure holds one pair of panels per
sample on common color scales, or, for one target, the samples as
columns.

```python
det = model.detect_responses()                # every target type against every neighboring type
summary = ca.influence_summary(det)          # one row per neighboring type and target
fig = ca.plot_influence_overview(det)        # the two panels
```

```r
det <- model$detect_responses()
summary <- celladmix_influence_summary(det)
celladmix_plot_influence_overview(det)
```

## Validation

All evaluation uses the audit's gene-split evaluation: each pair's
20-gene marker pool is split in half, everything that guides the model
sees only the guide half, and performance is the fraction of
exposure-linked excess removed on the held-out half, weighted across the
39 detected pancreas pairs.

- **Generalization to held-out genes**: 0.983 (median 1.000), against
  0.906 for an exposure-regression corrector guided by the same genes
  and 0.961 for the default molecule-vote ensemble. The ensemble reaches
  its number at 7.5% false removal of own markers, the model at 0.000. A
  dose measured on half the markers generalizes best to the other half
  when it is delivered through a full source profile with per-cell
  posterior updates. The evaluation measures against the post-correction
  zero-neighbor baseline of the held-out genes, which the dose prior's
  ladder of unexposed strata cleans, so the number is not inflated by
  contamination left at the baseline. Against the audit's ambient
  reference, the exposed-cell excess removed is 0.975, against 0.940
  with a single unexposed stratum.
- **Removal in the default configuration**: 0.975 weighted removal,
  taking out 1.28M of the dataset's 6.19M cell-assigned molecules (the
  ensemble removes 1.99M for the same downstream benefit). This includes
  the contamination the audit measures in cells with no source among
  their 15 nearest neighbors, which a single unexposed stratum leaves in
  place. The flagged genes retain 81% of their exposure-linked excess in
  aggregate (for CFTR, 95k of its 111k excess molecules stay in the
  ductal cells), while unflagged marker content is removed at 96–99%.
- **Spike-in test**: with four classes of molecules planted in one
  pair's exposed cells, the model removes 81–85% of in-plane fragments,
  out-of-plane fragments and ambient singletons, at every setting of the
  planted induction. The planted induction itself is retained or removed
  depending on how far it exceeds the admixture expectation of its
  genes; the full sweep over gene ranks and planted amounts is shown in
  Figure 5 and discussed under the identifiability limit below.
- **Replication on CosMx NSCLC** (98,002 cells, 960-gene panel, 27
  detected pairs): the same configuration reaches 0.942 on held-out
  genes, removes 11.6% of the molecules, keeps own-marker removal at
  zero and the permutation control at exactly zero. Against the audit's
  ambient reference it removes 0.976 of the leakage, where a single
  unexposed stratum removes 0.785; on this denser tissue nearly half of
  the contamination sits in cells with no source among their 15 nearest
  neighbors. Downstream purity rises from 0.811 to 0.902. The screen
  flags the same kind of interface biology: heat-shock and
  immediate-early programs (HSPA1A/B, DUSP5, RGS2), macrophage
  activation (GLUL, SRGN), and collagen programs at
  endothelial–fibroblast borders.
- **Replication on Xenium breast 5K** (688,099 cells, 5,101-gene panel,
  29 detected pairs): held-out accuracy is 0.870 with 9.1% of molecules
  removed, the permutation control at exactly zero, own-marker removal
  at zero, and purity rising from 0.702 to 0.822. Wherever a pair has
  strict genes, their leakage is removed at 0.96. The shortfall
  concentrates in immune and stromal pairs whose held-out markers are
  shared between source and target on a panel this large; the model
  attributes such content to the target's own expression rather than
  remove it. One such pair, endothelial into epithelial cells, whose
  exposure prior is zero when half of its markers guide the fit, holds
  72% of the shortfall.
- **Controls**: permuting every cell's spatial covariates together
  reduces removal to 0.025 in the gene-split evaluation and 0.011
  against the audit's reference; the dose prior, not a downstream
  threshold, carries this control. Own-marker false removal is 0.000
  pooled and for the worst type. Downstream cell-type
  k-nearest-neighbor purity rises from 0.804 to 0.966, within a quarter
  point of the ensemble's 0.968.

## The identifiability limit

Any method of this family, which models target counts as own expression
plus admixture proportional to a source profile, with the amount of
admixture tied to a spatial measurement such as the neighbor count, can
separate induction from admixture through only three signals. Each has a
floor.

*Disproportionality* is bounded by how well the source profile is known.
Interface-composition effects alone shift profiles by 10–60%, so
induction on a source's dominant expression channels is invisible until
it rivals the admixture itself. A planted 14% increment on the
pancreas's top acinar genes is undetectable in principle, while the
same mass on mid-rank genes is recovered at 94%.

*Spatial coherence* is real but weak at single-molecule resolution in
dense tissue. Fragments arrive as gene-diverse patches, while induced
molecules sit among the cell's own; but per-molecule likelihood ratios
stay under an order of magnitude, against prior odds of order a thousand
to one that a strict-gene molecule in an exposed cell is contamination.

*Concentration of induction in responding cells* can sharpen a gene
already flagged but cannot flag one hidden below the disproportionality
floor.

What this model, and any model of this family, can claim is therefore:
induced expression is preserved when it is disproportionate to the
local source profile; induction proportionate to a source's own top
markers is indistinguishable from admixture at count level and will be
removed.

Figure 5 shows this boundary measured directly. Synthetic induced
expression was planted across a range of gene ranks and amounts, and
its retained fraction charted against the gene's total exposure-linked
excess relative to the admixture expectation. Retention begins where the
excess exceeds the expectation about three-fold and is essentially
complete beyond ten-fold, while excess below two-fold is removed as
admixture. The real flagged genes, plotted at their measured
disproportionality and their realized retained fractions, fall on the
same curve: the model treats real and planted induction alike. Its
largest real retention decision, CFTR (flagged in Figure 3a), sits well
inside the recoverable range at 3.8-fold.

![Figure 5](figures/generative_fig5.png)

**Figure 5. The separation boundary.** Fraction of planted induced
expression retained, as a function of the gene's exposure-linked excess
relative to the admixture expectation (blue: spike-in sweep over planted
gene ranks and amounts, pancreas); red squares: the real flagged genes
at their measured disproportionality. The dotted line marks 80%
retention.

## The interface-activation finding

The three genes of Figure 3b are an instance of a general finding: what
looks like induction in a cell's neighbors can be activation of the
cell itself, carried over by admixture. The direct evidence is in the
source cells' own cytoplasm, measured independently of any target.
Ductal cells within 30 µm of another cell type carry 1.1–1.6 times the
ductal-average share of CXCL6, CFB and PPP1R1B; they are plausibly the
inflamed tumor edge, and that elevation, compounded across the admixed
material, accounts for the neighbors' excess.

The genes the screen does flag as induced behave differently: their
excess tracks exposure but not the composition shift on the source side,
at 2.7- to 22-fold their admixture expectation. On pancreas they are
led by CFTR, the canonical duct gene, which peaks in duct cells at
acinar interfaces, followed by interface programs of fibroblasts, immune
cells and endothelial/mural cells. The same screen applied across
datasets flags, on breast 5K, the myoepithelial contractile and
matrix-interface programs of epithelial cells at stromal and vascular
borders (MYH11, MYLK, CNN1, MYL9, DST; THBS1, COL4A1, LTBP2) together
with chemokine and immediate-early genes (CCL19, CXCL9, CXCL10, CXCL2;
ATF3, FOSL1), and the classic stress and chemokine programs on NSCLC
(FOS, JUNB, HSPA1A/B, CCL3/4, CXCL2/3).

## Induced changes across all genes

The screen serves admixture estimation and so examines only
source-owned genes. The corrected counts allow a more general question:
for each source and target type, which genes, of any ownership and in
either direction, change their expression in the target cells with that
source's proximity? On the retained counts, with admixture and ambient
molecules removed, each gene of a target type is fitted with a Poisson
regression on all sources' exposures jointly, so that spatially
correlated neighborhoods do not attribute one source's effect to
another. The error estimates are widened by the variability measured in
the residuals, and a change is reported at a deviation of six such
errors with at least a 4% change per neighboring cell
(`generative_induced_changes()` in the examples' figure helpers,
[examples/generative_plots](../examples/generative_plots/README.md)); the
package's own test of associations, which works from the fit's
components rather than the corrected counts, is described
[above](#testing-associations-with-neighboring-cell-types).

Two safeguards accompany every reported gene. First, rerunning the
identical fit with the exposure values permuted across cells, in one
joint permutation that preserves the correlation between sources,
yields zero reported changes across all seven pancreas target types,
against 672 observed. Second, each gene carries the fraction of its
content the model removed as admixture, together with its share of the
source's admixture profile. Genes with essentially nothing removed (55%
of the reported changes, including half on the target's own genes) are
pure expression changes. The remainder are entangled with the division
between admixture and own expression and inherit its uncertainty. CFTR
is in this second group by construction, since a sixth of its content in
ductal cells is removed as admixture, and its retention rests on the
separation measured in Figure 5.

The pancreas results (Figure 6) extend the interface picture in both
directions. Ductal cells near exocrine tissue not only gain the induced
program (PPP1R1B, CFB, CXCL2 among the unambiguous group) but lose part
of their identity program: GPRC5A, MALL, FHL2, GPX2 and TMC5 fall
one-and-a-half to three-fold per exocrine neighbor. Exocrine cells near
ductal tissue induce CFTR, PROX1 and CA4 reciprocally, so the duct-gene
program is a property of the epithelial boundary, expressed on both of
its sides. Fibroblasts near exocrine tissue express a complement and
matrix program (C7 at 1.6-fold per neighbor, SFRP4, FBLN1, PDGFRA,
DPT), and ductal/tumor cells adjacent to fibroblasts suppress their
proliferation program (MKI67, CDK1, CCNB2, CENPF). Under a coarse
annotation, a shift of subtype composition within the target class
reads as expression change. The immune rows near tumor (macrophage
markers rising, T-cell markers falling) are most naturally read as
composition, not per-cell state.

![Figure 6](figures/generative_fig6.png)

**Figure 6. Neighborhood-associated expression changes on the corrected
counts.** Each point is one gene of the target type: fold change per
source neighbor (horizontal, log scale) against the significance of the
association (vertical). Filled points are the unambiguous group, in
which essentially none of the gene's content was removed as admixture:
green increasing near the source, purple decreasing. Open grey points
are entangled with the division between admixture and own expression.
**(a)** Ductal cells by exocrine proximity: the induced interface program
on the right, the loss of the ductal identity program on the left.
**(b)** Fibroblasts by exocrine proximity: the complement and matrix
program.

## Inputs estimated from the same data, and how they are checked

Several of the model's inputs are estimated from the same contaminated
data the model is meant to explain. Each such dependence has its own
check.

*Gene ownership.* Ownership is computed from the observed per-type
expression profiles, and contamination between two types is part of why
their rates for a shared gene are close. Recomputing ownership on the
corrected counts changes the owner of 8 of the panel's 377 genes. All
are near-ties with margins of a few percent, and none is among the genes
any result here rests on. The dependence is real but confined to genes
whose ownership was undecided either way.

*Source profiles.* The admixture profile of each source is measured from
its bordering cells, which are themselves the most contaminated members
of their type. The fit addresses this by iterating: after all types are
fitted once, each profile is cleaned by its own type's fitted
own-expression fraction per gene, and the fit repeats, so that a profile
progressively sheds the contamination it carried. With
`profile_update = "kept_counts"` the cleaning is done per cell and gene
of the bordering cells rather than per gene of the type, and the rounds
converge toward profiles that are the fitted own expression of those
cells; the method page gives the measurements.

*The dose.* Each pair's contamination dose is measured against its own
source's neighbor count, but neighborhoods are correlated: where there
are mural cells there are endothelial cells, so a marginal measurement
assigns some of one source's material to another. Re-estimating every
pair's dose jointly across all sources' exposures shifts the median pair
by 12% (the marginal estimate being the larger), with one pair beyond
1.5-fold: mural → ductal, whose mural dose halves once the accompanying
vessel cells are accounted for. The simultaneous fit limits the effect,
since molecules are attributed by competition among all sources at the
count level, and the dose prior itself is estimated jointly across all
of a target type's sources (`dose_mode = "joint"`, the default), so each
pair keeps only its own component of the dose–response.

*Detection on the model's own output.* The analysis of induced changes
across all genes runs on retained counts, so an error in the division
between admixture and own expression could create or erase a change.
Two measurements bound this. As reported above, 55% of the changes are
on genes with essentially nothing removed, where no such error is
possible. And rerunning the identical test on the raw, uncorrected
counts, 79% of the reported changes are visible there too, with 96%
agreement in direction in the unambiguous group. The changes visible
only after correction are recovered true changes, not artifacts:
contamination inflates the total molecule count of exposed cells, which
lowers every gene's rate there and masks genuine changes. CFB's
induction in ductal cells measures z = 3.8 on raw counts and z = 52 on
corrected ones. An uncorrected neighborhood analysis is therefore
confounded in two ways: admixed molecules add false positives, and
inflated totals hide true changes.

## A practical composite

Two parts of the model carry over directly to the much simpler
exposure-regression corrector: the screen, with its bordering-cell
profiles and its allowance for profile error, and the per-gene retention
of the disproportionate share of the excess. The resulting corrector,
called the composite here, measures the removal dose on unflagged genes
only and caps each flagged gene's removable content at its proportional
(admixed) share, leaving the induced share with the cell. In the same
gene-split evaluation, the composite removes admixed content at the full
power of the regression corrector (0.992 on held-out genes excluding
flagged ones, every pair covered) while retaining 79.6% of the excess of
the flagged genes. Without the cap on flagged genes it retains 8.4%, and
the full model retains 79.5%. Own-marker removal is zero and the
permutation control is clean. On the CosMx NSCLC dataset the composite
passes the same checks, at 0.998 on non-flagged content and 80.1%
retention.

The three correctors suit different needs. The exposure-regression
corrector is the simplest and fastest way to flatten exposure-linked
marker gradients, at the cost of removing induced and interface
expression along with admixture. The composite adds retention of
identified induced genes at essentially no cost in removal power or
complexity. The full generative model additionally offers the best
generalization to held-out genes and per-cell decompositions by
component (contamination fraction per source, ambient share, induced
activity) as outputs in their own right, at the cost of more computation
and minutes of runtime.
