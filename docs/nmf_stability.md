# NMF Restart Stability

When a fit uses multiple NMF restarts (`nmf_n_runs > 1`), cellAdmix-core
reports a per-factor stability diagnostic alongside the selected
factorization. Stability measures how reproducibly each factor of the selected
run is found again by independent random restarts. It answers two questions:

- **Which factors can be trusted?** A factor that independent random restarts
  find again reflects structure in the data. A factor that appears in only one
  restart depends on the seed and should be interpreted with caution.
- **Is the rank appropriate?** The number of stable factors levels off at the
  number of factors the data can resolve. Raising the rank past that point
  adds unstable factors rather than new structure.

Stability is a diagnostic only. It does not gate scoring or correction; the
default molecule-vote ensemble correction absorbs seed dependence by voting
across the restarts.

## Definition

Stability is measured on **gene-ownership profiles**. The selected run's
loading matrix H is renormalized so that each gene's loadings sum to one
across factors, which describes a factor by the genes it owns rather than by
raw loading magnitudes. This cancels gene abundance, so two unrelated factors
score near zero even when all factors share a strong abundance component. It
also makes the values comparable across `nmf_variant` settings and across
ranks.

The factors of the selected run are paired one-to-one with the factors of
each other restart by a maximum-similarity (Hungarian) assignment on the
Pearson correlations of their ownership profiles. The per-factor stability is
the mean matched correlation across the comparison restarts:

- values near 1 mean the factor is found again with the same gene ownership in
  every restart;
- values near 0 mean nothing specific to this factor reproduces;
- **0.3** is the default threshold for counting a factor as stable, and values
  above roughly 0.6 indicate factors that are found again reliably.

Two genuinely similar factors, for example two states of one cell type, do
not lower each other's score, because each is compared against its own
matched partner.

Stability certifies reproducibility across restarts, not biological validity.
The restarts share the same training subsample, so stability does not capture
sensitivity to resampling of the training data.

## How the restarts are set up

Restarts differ only in their random seed. When cluster initialization is
active (`nmf_init = "auto"` with an annotation available, or
`nmf_init = "cluster"`), only the first restart is cluster-initialized and
the remaining restarts use fully random initialization. The restart with the
best final objective is selected from all restarts, and the
cluster-initialized one frequently wins. Stability, however, is averaged over
the random restarts only. The diagnostic therefore asks whether independent
random starts find the selected solution again, not whether identically
initialized runs stay where they started.

Stability needs at least two comparison restarts to be informative. The
default of at least 10 restarts serves both the diagnostic and the member
pool of the ensemble correction. With `nmf_n_runs = 1` the reported stability
is a placeholder of 1.0 and `stability_comparison_runs` is 0.

## Usage

R:

```r
fit <- ds$fit(nmf_n_runs = 10)
fit$plot_stability()          # per-factor stability vs. factor importance
fit$stability()               # the underlying table
```

Python:

```python
fit = ds.fit(nmf_n_runs=10)
fit.plot_stability()
fit.manifest["nmf_diagnostics"]["selected_factor_stability"]
```

The verbose fit log summarizes the same information, for example
`stable_factors=8/24`, together with the spread of the final objective across
restarts.

## Reading the diagnostic

A large gap between the rank and the stable-factor count is the primary sign
that the rank is set higher than the data support. Factors below the
threshold should be treated as noise when interpreting factors or building
correction rules by hand; the pipeline itself does not exclude them.

Low stability across the board on a large panel usually indicates undersized
NCV neighborhoods rather than an intrinsic property of the data. Spreading few
neighborhood draws over thousands of genes leaves almost no gene
co-occurrence signal per neighborhood. The automatic `ncv_k` default scales
the neighborhood with the panel size to avoid this; see the fitting
documentation in [r-bindings.md](r-bindings.md).

## Reported fields

The run manifest's `nmf_diagnostics` block records:

| field | meaning |
|---|---|
| `selected_factor_stability` | per-factor matched ownership correlation, ordered like the factors |
| `stable_factor_count` | number of factors at or above `stability_threshold` |
| `stability_threshold` | threshold used for the count (default 0.3) |
| `stability_comparison_runs` | how many independent restarts the average uses |
| `candidate_best_match_correlations` | per-restart mean matched correlation against the selected run |
| `stability_metric` | `"ownership_matched"`; manifests lacking the field load as `"best_match_legacy"` |

A manifest marked `"best_match_legacy"` holds best-match Pearson correlations
on raw loadings, without one-to-one matching. These values are not comparable
to ownership-matched values and should not be used for comparisons across
variants; refitting gives ownership-matched stability.
