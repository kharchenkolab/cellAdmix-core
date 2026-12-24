# Python Batch Processing

`scripts/celladmix_batch.py` runs the core cellAdmix workflow from the Python
bindings without opening a notebook. It is intended for command-line Xenium
and Atera processing and mirrors the high-level behavior of `scripts/celladmix_batch.R`
where the Python bindings currently expose the needed backend features.

## Minimal Run

```bash
python scripts/celladmix_batch.py --input data --output out \
  --annotation annotations/annotation.csv.gz \
  --annotation-col merged_annotation \
  --score auto --report --threads 10
```

This performs:

- dataset construction and on-disk input-store reuse/building;
- NMF factor fitting with the default `ls_nmf` variant;
- membrane scoring when a membrane image is discoverable, otherwise bridge
  scoring;
- score-rule generation at `--p-thresh`;
- molecule correction unless `--no-correct` is supplied — by default a
  molecule-vote ensemble across the fit's NMF restarts (`--ensemble` caps
  the member count, `--vote` sets the removal threshold, `--ensemble 1`
  applies a single-fit correction);
- summary table output and optional HTML report generation.

If no annotation is available, pass `--auto-annotate` to cluster cell-level
expression profiles and use the resulting clusters as provisional labels:

```bash
python scripts/celladmix_batch.py --input data --output out \
  --auto-annotate --score auto --report --threads 10
```

With `--report`, auto-annotation also writes `annotation_report.html`.
`--annotation-report` can be used to request that report explicitly.

## Outputs

The output directory receives:

- `batch_summary.json` and `batch_summary.csv`: run-level metadata,
  including `removal_file`, the path of the correction's removal file
  (empty when none was written);
- `fit_summary.csv`: compact fit metadata;
- `factor_top_genes.csv`: top loading genes per factor;
- `score_summary.csv`: factor/source/target score summaries;
- `score_rules.csv`: factor/target correction rules;
- `correction_summary.csv`: compact per-cell-type correction summary when
  correction is run;
- `report_minimal.html`: compact report when `--report` is supplied.

For `--auto-annotate`, the output directory also receives:

- `annotation_clusters.csv`: cell ids and generated cluster labels;
- `annotation_cluster_markers.csv`: quick one-vs-rest marker summaries for
  the generated clusters when an annotation report is requested;
- `annotation_report.html`: UMAP/spatial cluster overview when `--report` or
  `--annotation-report` is supplied.

With a supplied annotation and `--annotation-report`, the output directory
receives `annotation_markers.csv` with one-vs-rest marker summaries for the
annotated types.

The fit, molecule labels, corrected run, and input-store caches are written
under the same `output_dir` run-store layout used by the notebook API. The
corrected run holds its removal file, `correction_removal.parquet`: the
state of every row of the bundle's transcript file (kept, removed, or not
seen by the correction), readable without the run store (see
[interface.md](interface.md)). The log names its path, or the reason when
none was written (the input store does not record the rows of its source
file, or `--no-removal-file`).

## Common Options

```bash
python scripts/celladmix_batch.py --help
```

Important options:

- `--threads N`: default worker count for fit, scoring, and NMF restarts.
- `--rank auto|N`: factor rank; `auto` uses the annotation-based default.
- `--nmf-variant ls_nmf|invsqrt_kl|kl|sqrt_kl`: NMF formulation (the first
  is the default; `invsqrt_kl` is the recommended pairing for membrane
  scoring).
- `--nmf-runs auto|N`: multiseed NMF restarts; `auto` uses
  `max(10, --threads)`.
- `--score auto|membrane|bridge`: scoring method.
- `--targets A,B,C`: restrict correction rules to selected target cell types.
- `--ensemble N` / `--vote X`: ensemble correction member cap and vote
  threshold; `--ensemble 1` applies a single-fit correction.
- `--auto-annotate`: cluster cells when no annotation is supplied.
- `--annotation-report`: write an annotation report even without the main
  batch report.
- `--no-correct`: fit and score only.
- `--no-removal-file`: do not write the removal file of the correction.
- `--report`: write a compact self-contained HTML report.

## Current Python Limitations

The Python bindings implement Xenium and Atera bundle processing. The CLI exposes
tabular and related schema options for parity with the R script, but generic
tabular input fails with an explicit message:

- Use `scripts/celladmix_batch.R` for generic tabular inputs.
- Coherence scoring is not exposed in the Python batch script yet.

The Python standalone and SpatialData notebooks cover interactive workflows:

- `examples/xenium_pancreas_membrane_377_full/pancreas_python_standalone.ipynb`
- `examples/xenium_pancreas_membrane_377_full/pancreas_spatialdata_integration.ipynb`
