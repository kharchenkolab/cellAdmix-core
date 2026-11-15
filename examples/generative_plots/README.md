# Figure helpers for the generative examples

`generative_plots.R` and `generative_plots.py` hold the figure functions the
generative example notebooks use: the composition of a cell type's content
by exposure, the per-cell contamination map, the per-gene rate contrast with
exact intervals, the neighborhood-change volcano, and supporting views
(burden by type, example-cell composition, induced-gene retention,
state-space UMAPs). They take the package's public objects and return
tables or plots.

Inputs, by name, in both languages:

- `before`, `after`: gene x cell count matrices with cell ids, from
  `ds$counts()` / `ds.counts()` and `correction$counts()` /
  `correction.counts()` (Python functions also take the gene and cell lists
  those calls return).
- `annotation`: cell types by cell id (named vector in R, Series in Python).
- `cells_xy`: the cell table from `ds$cells()` / `ds.cells()`.
- `exposure`: source-type neighbor counts per cell id, from
  `generative_exposure(cells_xy, annotation, source)`.
- `model`: a fitted `audit$fit_generative()` / `audit.fit_generative()`
  object; `nmf_fit`: the NMF fit, needed only for the molecule-level
  cell rendering.

Usage from a notebook in `examples/<dataset>/`:

```r
source("../generative_plots/generative_plots.R")
```

```python
import sys; sys.path.insert(0, "../generative_plots")
from generative_plots import *
```
