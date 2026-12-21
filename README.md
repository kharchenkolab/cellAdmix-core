# cellAdmix-core

`cellAdmix-core` is a C++ implementation of the core
[cellAdmix](https://github.com/kharchenkolab/cellAdmix) workflow for detecting
and correcting transcript-level admixture in spatial transcriptomics data.

The package is designed around a high-performance C++ core with language
bindings. The current public interfaces are the R package `cellAdmixCore` and
an initial Python package, with integrations for Seurat and SpatialData-style
workflows.

The implementation is optimized for large molecule-level datasets. Xenium
bundles are handled as first-class inputs, with molecule tables streamed into an
encoded on-disk store so large experiments do not need to be kept fully in R or
Python memory. As a rough local benchmark, on Xenium 5K data (breast 5K;
96.6M kept molecules and 694K cells), a 10-thread batch run with
auto-annotation, rank-30 fit, membrane scoring, a single-fit correction
(`--ensemble 1`), and a minimal report completed in about 62 minutes with
peak RSS about 42 GB; the default ensemble correction repeats the
molecule-assignment and scoring stages once per ensemble member. (The
breast tutorials run the same dataset with curated annotations and
stricter cell QC, which keeps 82.1M molecules across 688K cells at
rank 12.)

The quickest way to see the workflow end to end is the
[pancreas quickstart notebook](examples/xenium_pancreas_membrane_377_full/pancreas_quickstart.md):
fit, audit the dataset's admixture, correct, and verify the cleanup in a few
short steps.

## Highlights

- C++ core for neighborhood composition construction, NMF fitting, molecule
  assignment, spatial smoothing, admixture scoring, and correction.
- R bindings with a high-level `cellAdmix()` constructor and R6 workflow.
- Python bindings with a high-level `CellAdmix` class and optional SpatialData
  adapter.
- Native Xenium bundle support, including transcript tables, cell metadata,
  boundaries, and morphology images when available. 10x Atera output
  directories are read the same way, through Xenium-layout tables written once
  from their Zarr stores ([docs/inputs.md](docs/inputs.md#atera)).
- Generic tabular input support for `.csv`, `.csv.gz`, `.tsv`, `.tsv.gz`, and
  Parquet molecule tables.
- Seurat integration: use a Seurat object for cells, genes, annotations, and
  downstream storage while using the original Xenium bundle as the
  molecule-complete backing source.
- Optional quick cell clustering and marker diagnostics when no annotation is
  available.
- Corrections saved as one AnnData (Python) or SingleCellExperiment (R)
  object in a layout shared by both languages, and added back to existing
  AnnData, SingleCellExperiment, Seurat and SpatialData objects
  ([docs/outputs.md](docs/outputs.md)).
- Admixture audit: exposure-gradient estimates of leaked molecules per
  cell-type pair, independent of the factorization, with post-correction
  verification of cleanup sensitivity and false removal
  ([docs/audit.md](docs/audit.md)).
- Ensemble correction by default: molecule-level voting across NMF restarts
  stabilizes seed-dependent corrections, with the vote threshold as a
  sensitivity/specificity dial.
- Multi-sample processing: a consensus factorization across samples gives
  replicates one shared factor space, one pooled rule set, and one shared
  ensemble vote, with per-sample corrections and audits; the generative
  model fits every sample with one set of pooled decisions (pairs, gene
  ownership, screened genes) and one set of expression programs, within
  each group of replicates, and each sample's own amounts
  ([docs/multisample.md](docs/multisample.md)).

## NMF Methods

cellAdmix-core supports several factorization modes. `ls_nmf` is the
default; in the audit's cleanup evaluations ([docs/audit.md](docs/audit.md))
the most effective variant follows the scoring method — `invsqrt_kl` for
membrane-scored corrections on stained data, `ls_nmf` for bridge-scored
ones.

| `nmf_variant` | Description |
|---|---|
| `ls_nmf` | Default. Weighted least-squares NMF following the original cellAdmix formulation; produces the most reproducible cell-type-native factors across restarts. |
| `invsqrt_kl` | Sparse KL-NMF with inverse-square-root gene-prevalence weighting; marker-driven loadings at the cost of lower restart stability. Best cleanup with membrane scoring. |
| `kl` | Sparse KL-NMF without gene weighting. |
| `sqrt_kl` | Sparse KL-NMF after square-root transformation of NCV counts. |

Multirun fits report a per-factor restart stability diagnostic used for
factor trust and rank selection; see
[docs/nmf_stability.md](docs/nmf_stability.md).

## Installation

See [docs/install.md](docs/install.md) for system dependencies and R/Python
binding installation. The repository includes CMake presets, a vcpkg manifest,
and GitHub Actions smoke builds for the C++ core plus R and Python bindings.
The C++ core can also be installed as a CMake package
(`find_package(celladmix CONFIG)`, target `celladmix::core`) for use by other
tools; [docs/interface.md](docs/interface.md) names the part of it they may
rely on.

## R Bindings

The R interface is documented in [docs/r-bindings.md](docs/r-bindings.md).

Minimal R workflow:

```r
library(cellAdmixCore)

ds <- cellAdmix("data", output_dir = "out", annotation = cell_annotation)
fit <- ds$fit()
score <- fit$score_membrane()
rules <- score$rules()
correction <- score$correct(rules = rules)
corrected_counts <- correction$counts()
```

The R documentation page links to more detailed notes on inputs, scoring
methods, batch processing, and example notebooks.

## Python Bindings

The Python interface is documented in
[docs/python-bindings.md](docs/python-bindings.md). It is a thin pybind11 layer
over the same C++ analysis store and run artifacts used by the R package.

Minimal Python workflow:

```python
import celladmix as ca

ds = ca.CellAdmix("data", output_dir="out", annotation=cell_annotation)
fit = ds.fit()
score = fit.score_membrane()
rules = score.rules()
correction = score.correct(rules=rules)
counts, genes, cells = correction.counts()
```

Batch processing from Python is available through
[`scripts/celladmix_batch.py`](scripts/celladmix_batch.py). The current Python
batch entrypoint supports Xenium and Atera bundle inputs and mirrors the core R batch
workflow:

```bash
python scripts/celladmix_batch.py --input data --output out \
  --annotation annotations/annotation.csv.gz \
  --annotation-col merged_annotation \
  --score auto --report --threads 10
```

See [docs/python-batch.md](docs/python-batch.md) for options and current
Python-side limitations.

## Examples

Rendered tutorials with embedded output are grouped by binding: the R
tutorials are rendered markdown pages, the Python tutorials are Jupyter
notebooks.

### R Examples

- [Pancreas quickstart](examples/xenium_pancreas_membrane_377_full/pancreas_quickstart.md): the recommended workflow in its shortest form - fit, audit, correct, verify.
- [Minimal CosMx NSCLC tutorial](examples/cosmx_nsclc_giotto/celladmix_cosmx_minimal.md): a compact tabular example mirroring the original cellAdmix [NSCLC tutorial](https://github.com/kharchenkolab/cellAdmix/blob/main/vignettes/NSCLC_tutorial_fulldata.ipynb).
- [Detailed Xenium pancreas tutorial](examples/xenium_pancreas_membrane_377_full/pancreas_membrane_scoring_clean.md): the full walkthrough on a membrane-stained Xenium bundle - audit, membrane and bridge scoring on their recommended factorizations (`invsqrt_kl` and `ls_nmf`), and the variant comparison behind that pairing.
- [Seurat Xenium integration tutorial](examples/xenium_pancreas_membrane_377_full/pancreas_seurat_integration.md): the same pancreas dataset, using Seurat for cell-level state and cellAdmix for molecule-complete fitting, scoring, and correction.
- [Xenium breast 5K membrane scoring tutorial](examples/xenium_breast_membrane_5k_full/breast_5k_membrane_scoring.md): the full-scale 5K-panel workflow behind the timing benchmark above.
- [Multi-sample processing of two Xenium breast replicates](examples/xenium_breast_replicates/breast_replicates_multisample.md): two replicate sections through the consensus factorization, pooled rules, shared-ensemble correction, and per-sample audits, with every diagnostic table explained and a checklist for reporting on a pilot run.
- [Multi-sample diagnostics on the breast replicates](examples/xenium_breast_replicates/breast_replicates_diagnostics.md): the companion page of diagnostic panels that set each sample's own factorization, scoring evidence, correction and audit against the consensus.
- [Replicate sections under the generative model](examples/cosmx_lung_replicates/generative_multisample.md): three serial CosMx lung sections loaded as a collection, fitted with the generative model under pooled decisions, the corrected counts and expression profiles of every cell type written per section, and the cell states of every section before and after the correction.
- [Neighbor influences across patients](examples/cosmx_lung_cohort/generative_cohort.md): eight CosMx lung sections of five patients grouped by patient from the data, corrected per patient, tested for the genes that rise in each cell type with each neighboring type, with the standard overview of the influences and the tumor cells followed across the sections, the floor set by serial sections, the influences every patient shares, a comparison between two patients and one influence checked against the raw counts.

### Python Examples

- [Standalone Xenium pancreas tutorial](examples/xenium_pancreas_membrane_377_full/pancreas_python_standalone.ipynb): the pancreas dataset through the standalone Python API.
- [SpatialData Xenium integration tutorial](examples/xenium_pancreas_membrane_377_full/pancreas_spatialdata_integration.ipynb): the same pancreas dataset through a SpatialData-first workflow.
- [Standalone Xenium breast 5K tutorial](examples/xenium_breast_membrane_5k_full/breast_5k_python_standalone.ipynb): the same core workflow at 5K-panel scale.
- [Multi-sample processing of two Xenium breast replicates](examples/xenium_breast_replicates/breast_replicates_multisample_python.ipynb): the same two-replicate workflow and diagnostics through the Python collection API.
- [Replicate sections under the generative model](examples/cosmx_lung_replicates/generative_multisample.ipynb): the same three CosMx lung sections through the Python collection API, with the corrected profiles and the cell states before and after the correction; `prepare_cosmx_sections.py` turns the published flat files into bundles.
- [Neighbor influences across patients](examples/cosmx_lung_cohort/generative_cohort.ipynb): the eight CosMx lung sections of five patients through the Python collection API, from the grouping by patient to the overview of influences and the comparison between patients with its floor.

## Documentation

- [docs/README.md](docs/README.md): documentation index.
- [docs/install.md](docs/install.md): installation instructions.
- [docs/r-bindings.md](docs/r-bindings.md): R interface overview.
- [docs/inputs.md](docs/inputs.md): supported input formats.
- [docs/scoring_methods.md](docs/scoring_methods.md): bridge, membrane, and coherence scoring definitions.
- [docs/nmf_stability.md](docs/nmf_stability.md): the per-factor restart stability diagnostic.
- [docs/audit.md](docs/audit.md): the admixture audit methodology and factorization/scoring comparisons.
- [docs/multisample.md](docs/multisample.md): consensus factorization and pooled rules across samples.
- [docs/outputs.md](docs/outputs.md): corrections as AnnData and SingleCellExperiment objects.
- [docs/python-bindings.md](docs/python-bindings.md): Python interface and SpatialData integration overview.
- [docs/python-batch.md](docs/python-batch.md): Python command-line batch workflow.
- [docs/interface.md](docs/interface.md): the interface of the C++ core for other tools.

## Status

This is an early release (version 0.1.0). The C++ core, R bindings, and
Python bindings are usable, but their interfaces may still evolve as the
package matures; the part of the C++ core declared in
[docs/interface.md](docs/interface.md) changes only with its interface
version.
