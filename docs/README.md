# Documentation

This folder contains user-facing documentation for `cellAdmix-core`.

## User Documentation

- [Installation](install.md): system dependencies, R/Python binding
  installation, and installing the C++ core for use from another CMake
  project.
- [R bindings](r-bindings.md): high-level R workflow, common operations, batch
  processing, and example notebooks.
- [Inputs](inputs.md): supported input formats and input-specific options.
- [Scoring methods](scoring_methods.md): bridge, membrane, and coherence
  scoring definitions, and the native-factor and position checks on
  removal rules.
- [NMF restart stability](nmf_stability.md): the per-factor stability
  diagnostic, restart recipe, and how to use it for factor trust and rank
  selection.
- [Admixture audit](audit.md): the audit methodology
  and the factorization/scoring comparisons behind the recommended
  workflow settings.
- [Admixture and induced expression](generative.md): the generative model
  separating transferred material from proximity-induced transcription,
  its validation, and the induced-gene retention it enables.
- [Multi-sample processing](multisample.md): consensus factorization across
  samples, pooled rules with per-sample support, and per-sample
  corrections under one shared factor space; the generative model fitted
  on every sample with pooled decisions and shared expression programs.
- [Corrected data as AnnData and SingleCellExperiment objects](outputs.md):
  the layout every correction is saved in, shared by Python and R, and
  adding a correction to an existing AnnData, SingleCellExperiment or
  Seurat object.
- [Python bindings](python-bindings.md): Python API and SpatialData integration.
- [Python batch processing](python-batch.md): CLI workflow for Xenium batch
  processing through the Python bindings.
- [The interface for other tools](interface.md): the part of the C++ core
  other tools may rely on (versions, the input store manifest, file content
  signatures, the Xenium feature classification, and the molecules a stored
  correction removed), with the matching R and Python functions.

## Examples

- [Pancreas quickstart](../examples/xenium_pancreas_membrane_377_full/pancreas_quickstart.md)
- [Minimal CosMx NSCLC tutorial](../examples/cosmx_nsclc_giotto/celladmix_cosmx_minimal.md)
- [Detailed Xenium pancreas tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_membrane_scoring_clean.md)
- [Seurat Xenium integration tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_seurat_integration.md)
- [Xenium breast 5K membrane scoring tutorial](../examples/xenium_breast_membrane_5k_full/breast_5k_membrane_scoring.md)
- [Multi-sample processing of two Xenium breast replicates](../examples/xenium_breast_replicates/breast_replicates_multisample.md)
- [Multi-sample diagnostics on the breast replicates](../examples/xenium_breast_replicates/breast_replicates_diagnostics.md)
- [Replicate sections under the generative model](../examples/cosmx_lung_replicates/generative_multisample.md): three serial CosMx lung sections corrected with pooled decisions, with the corrected expression profiles of every cell type and the cell states before and after the correction, per section.
- [Neighbor influences across patients](../examples/cosmx_lung_cohort/generative_cohort.md): eight CosMx lung sections of five patients, corrected per patient and tested alike, with the overview of influences, the floor from serial sections and a comparison between two patients.
- [Standalone Xenium pancreas tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_python_standalone.ipynb)
- [SpatialData Xenium integration tutorial](../examples/xenium_pancreas_membrane_377_full/pancreas_spatialdata_integration.ipynb)
- [Standalone Xenium breast 5K tutorial](../examples/xenium_breast_membrane_5k_full/breast_5k_python_standalone.ipynb)
- [Multi-sample processing of two Xenium breast replicates (Python)](../examples/xenium_breast_replicates/breast_replicates_multisample_python.ipynb)
- [Replicate sections under the generative model (Python)](../examples/cosmx_lung_replicates/generative_multisample.ipynb): the same three sections through the Python collection API.
- [Neighbor influences across patients (Python)](../examples/cosmx_lung_cohort/generative_cohort.ipynb): the eight-section cohort through the Python collection API.
- [Generative correction in brief (pancreas)](../examples/xenium_pancreas_membrane_377_full/pancreas_generative_minimal.md)
- [Generative correction on Xenium pancreas](../examples/xenium_pancreas_membrane_377_full/pancreas_generative.md)
- [Generative correction on CosMx NSCLC](../examples/cosmx_nsclc_giotto/nsclc_generative.md)
- [Generative correction on CosMx NSCLC (Python)](../examples/cosmx_nsclc_giotto/nsclc_generative.ipynb)
- [Generative correction on Xenium breast 5K (Python)](../examples/xenium_breast_membrane_5k_full/breast_5k_generative.ipynb)
