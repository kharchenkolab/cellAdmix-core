# Corrected data as AnnData and SingleCellExperiment objects

A correction is saved and passed on as one object that holds the
corrected counts together with the original counts, what was removed from
each cell and gene, and the tables that explain the correction. Python
returns an AnnData object and R a SingleCellExperiment, with the same
content under the same names, so an analysis can move between the two
languages, and between the object and an h5ad file, without losing
anything. Every kind of correction is written this way: a single sample's
or a collection's, from the generative model or from the factor-based
ensemble.

## Making the object

```python
correction = model.correct()                        # or score.correct(...), a collection's correct()
adata = correction.to_anndata()                     # celladmix.to_anndata(correction) does the same
adata = correction.to_anndata(responses)            # with the association test's table
adata.write_h5ad("corrected.h5ad")

ca.add_to_anndata(existing, correction)             # into an object you already have
```

```r
correction <- model$correct()
sce <- correction$to_sce()                          # celladmix_as_sce(correction) does the same
sce <- correction$to_sce(responses)
saveRDS(sce, "corrected.rds")

sce <- celladmix_add_to_sce(existing, correction)   # into an object you already have
seu <- celladmix_add_to_seurat(seu, correction = correction, responses = responses)
```

`responses` is a table from `detect_responses()` or, for a collection,
`responses()`; the object stores it with its summary per neighboring type
and target (`influence_summary()`).

## The layout

| Content | AnnData (cells x genes) | SingleCellExperiment (genes x cells) |
|---|---|---|
| corrected counts | `X` | assay `corrected` (the first assay) |
| original counts | `layers["counts"]` | assay `counts` |
| per-cell columns | `obs` | `colData` |
| coordinates | `obsm["spatial"]` | `reducedDim(sce, "spatial")` |
| per-cell matrices | `obsm[...]` | `reducedDim(sce, ...)` |
| per-gene columns | `var` | `rowData` |
| tables | `uns["celladmix"]` | `metadata(sce)$celladmix` |

The counts are molecules: the generative correction removes expected
amounts, so its corrected counts are fractional. They are the counts to
normalize and analyze downstream; the original counts are kept beside them.

**Per cell.**

- `cell_type`, the annotation the correction used (with `label` when the
  generative model was fitted on a finer annotation than the audit's
  types).
- `n_molecules`, `n_molecules_corrected`, `n_removed` and
  `removed_fraction`: the cell's molecules before and after the
  correction, the molecules removed and their share.
- For the generative model: `main_source`, the source type with the
  largest fitted contamination fraction in the cell, with that fraction
  (`main_source_fraction`); `contamination_fraction`, the fitted fraction
  of the cell's molecules attributed to all sources together; and
  `ambient_fraction`, the fitted ambient fraction.
- For the factor-based correction: `dominant_factor`, the factor with the
  largest share of the cell's molecules.
- For a collection: `sample`.

**Per-cell matrices.**

- `spatial`: the cell's x and y coordinates.
- `celladmix_contamination` (generative model): the fitted contamination
  fraction of each cell from each source type, one column per source,
  zero where the type does not admix into the cell's type.
- `celladmix_neighbors` (generative model): the number of cells of each
  type among the cell's nearest neighbors, the counts the association
  test regresses on.
- `celladmix_factors` (factor-based correction): each factor's share of
  the cell's molecules.

**Per gene.** `removed_fraction`, the share of the gene's molecules
removed over all cells; for the generative model `owner`, the cell type
that owns the gene (a gene is never removed from its owner's cells).

**Tables** in `uns["celladmix"]` / `metadata(sce)$celladmix`:

- `method` (`"generative"` or `"factor"`) and `name`, the correction's
  name; `retained_induced` for the generative model.
- `pairs` and `induced` (generative model): the fitted source and target
  pairs with their removed and induced molecules, and the genes retained
  as induced expression.
- `rules` and `ensemble` (factor-based correction): the rules applied and
  the ensemble vote.
- `responses` and `influence_summary`, when the association test's table
  was given.

The breakdown of each removed amount by source for every cell and gene is
not stored: it is as large as the counts for every source. The model gives
it for one target type at a time (`model.expectation(target)` /
`model$expectation(target)`).

## Collections

A collection's correction makes one object with every sample: the cells
are named `<sample>_<cell_id>`, the convention of Seurat's `merge()`, and
`sample` is a per-cell column. The tables carry a `sample` column, a
per-cell matrix has the union of the samples' columns (zero where a sample
lacks the type), and the per-gene removed share is over all samples. With
`by_sample=True` (`by_sample = TRUE` in R) the result is one object per
sample, named by sample, with the samples' own cell ids.

## Corrected counts as a file

A generative correction can also be written without a matrix in memory:
`correction.write_counts(path)` / `correction$write_counts(path)` writes
one Parquet file with a row per nonzero count (`cell_idx`, `cell_id`,
`gene_idx`, `count`, `corrected`) by row groups, read back by
`celladmix.read_corrected_counts(path)` /
`celladmix_read_corrected_counts(path)`; see
[generative.md](generative.md), "Reading the outputs".

## Adding to an existing object

`add_to_anndata()` and `celladmix_add_to_sce()` match cells by name (or
by a named column holding the cell ids, `cell_ids=`) and genes by name.
They add the corrected counts as a layer or assay (`celladmix_corrected`
by default), the per-cell and per-gene columns with the prefix
`celladmix_`, the per-cell matrices except `spatial` (the object keeps its
own coordinates) and the tables. Cells and genes the correction does not
cover get zeros and missing values.

`celladmix_add_to_seurat()` adds the corrected counts as an assay
(`cellAdmix`), the per-cell columns and the contamination fraction from
each source (`celladmix_contamination_<source>`) as metadata, and the
tables, the per-gene columns and the other per-cell matrices to
`Misc(object, "cellAdmix")$outputs`. In Python,
`add_corrected_counts_to_spatialdata()` does the same for a SpatialData
table.

## Moving between the languages

An h5ad file written by `adata.write_h5ad()` holds the whole layout.
`lstar` ([kharchenkolab/lstar](https://github.com/kharchenkolab/lstar))
converts it to a SingleCellExperiment or a Seurat object and back, and
`zellkonverter::readH5AD(path, X_name = "corrected")` reads it into a
SingleCellExperiment with the assay names above: the layers become
assays, `obs` and `var` become `colData` and `rowData`, `obsm` becomes
the reduced dimensions and `uns` the metadata.
