"""Dataset-level Python API."""

from __future__ import annotations

import hashlib
import os
import shutil
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from . import _core
from .fit import CellAdmixFit
from .io import annotation_vectors, ensure_list, read_annotation, recommended_rank
from .state import clustering_result_to_frame


def _default_threads() -> int:
    """The ``CELLADMIX_NUM_THREADS`` environment variable, or else the core
    count capped at 10."""
    env = os.environ.get("CELLADMIX_NUM_THREADS", "").strip()
    if env.isdigit() and int(env) > 0:
        return int(env)
    return max(1, min(10, os.cpu_count() or 1))


def _annotation_hash(annotation) -> str:
    if annotation is None:
        return ""
    digest = hashlib.sha1()
    for cell, label in sorted(zip(annotation.index.astype(str), annotation.astype(str))):
        digest.update(cell.encode())
        digest.update(b"=")
        digest.update(label.encode())
        digest.update(b";")
    return digest.hexdigest()


_COMPARABLE_FIT_PARAMS = (
    "rank", "nmf_variant", "nmf_init", "molecule_scoring", "ncv_k", "graph_k",
    "same_label_ratio", "nmf_iterations", "nmf_n_runs", "nmf_train_max_rows",
    "nmf_min_molecules", "seed", "training_scope_cell_types",
)


def _fit_param_diff(manifest: dict, requested: dict, annotation_hash: str) -> list[str]:
    """Describe requested fit parameters that differ from a cached run.

    Only caller-specified parameters participate; automatically resolved
    values (e.g. an omitted ncv_k) match whatever the cached run recorded.
    """

    def normalize(value):
        if isinstance(value, (list, tuple, set)):
            return ",".join(sorted(map(str, value)))
        return str(value)

    recorded_options = manifest.get("pipeline_options", {}) or {}
    diff = []
    for name in _COMPARABLE_FIT_PARAMS:
        if name not in requested or name not in recorded_options:
            continue
        recorded = normalize(recorded_options[name])
        wanted = normalize(requested[name])
        if recorded != wanted:
            diff.append(f"{name}: {recorded} -> {wanted}")
    recorded_hash = manifest.get("annotation_hash") or ""
    if recorded_hash and annotation_hash and recorded_hash != annotation_hash:
        diff.append("annotation content")
    return diff


def _fixed_profile_arguments(profiles, members):
    """Flatten fixed profiles (a factor x gene frame with gene columns) and
    an optional list of member frames of the same shape into the binding's
    row-major vectors; ``None`` when no profiles were given."""
    if profiles is None:
        if members is not None:
            raise ValueError("nmf_fixed_h_members requires nmf_fixed_h")
        return None
    frame = pd.DataFrame(profiles)
    genes = [str(g) for g in frame.columns]
    out = {
        "nmf_fixed_h": frame.to_numpy(dtype=float).ravel(order="C").tolist(),
        "nmf_fixed_h_genes": genes,
    }
    if members:
        flat = []
        for member in members:
            member = pd.DataFrame(member)
            if member.shape[0] != frame.shape[0]:
                raise ValueError("every nmf_fixed_h_members frame must have as many factors as nmf_fixed_h")
            missing = [g for g in genes if g not in member.columns]
            if missing:
                raise ValueError("nmf_fixed_h_members frames must carry the gene columns of nmf_fixed_h")
            flat.extend(member[genes].to_numpy(dtype=float).ravel(order="C").tolist())
        out["nmf_fixed_h_members"] = flat
    return out


def _store_filter_settings(store_manifest) -> dict:
    """The dataset filter settings recorded in an input store's filter
    signature (Xenium stores), as constructor keyword arguments."""
    import json

    if not store_manifest or store_manifest.get("source_type") != "xenium":
        return {}
    try:
        recorded = json.loads(store_manifest.get("filter_signature") or "{}")
    except ValueError:
        return {}
    out = {}
    for key in ("cell_filter", "gene_filter"):
        if recorded.get(key):
            out[key] = list(recorded[key])
    if "min_qv" in recorded:
        out["min_qv"] = float(recorded["min_qv"])
    for key in ("keep_unassigned", "keep_non_gene"):
        if key in recorded:
            out[key] = bool(recorded[key])
    if recorded.get("feature_classes"):
        out["feature_classes"] = dict(recorded["feature_classes"])
    return out


class CellAdmix:
    """A cellAdmix dataset backed by a Xenium or Atera bundle and an on-disk cache.

    ``source`` is a Xenium output directory (``experiment.xenium`` with Parquet
    tables) or an Atera output directory (``experiment.spatial`` with zipped
    Zarr stores); the Atera stores are converted once into Xenium-layout tables
    under ``output_dir`` (see :mod:`celladmix.atera`).

    Control features (negative-control probes and codewords, blank and
    unassigned codewords, genomic controls) are kept out of the gene matrix:
    their class comes from the bundle's codeword category, the controls its
    ``gene_panel.json`` lists, or the feature name. ``feature_classes`` maps
    feature names to a class that takes precedence: ``"gene"`` counts a
    feature as a gene, any other value sets it aside as a control of that
    class. :meth:`features` lists every feature with its class.
    """

    def __init__(
        self,
        source=None,
        *,
        output_dir: str | os.PathLike = "out",
        format: str = "xenium",
        annotation=None,
        annotation_col: Optional[str] = None,
        cell_id_col: str = "cell_id",
        num_threads: Optional[int] = None,
        cell_filter=None,
        gene_filter=None,
        min_qv: float = -1.0,
        keep_unassigned: bool = False,
        keep_non_gene: bool = False,
        feature_classes: Optional[dict] = None,
    ):
        self.source = None if source is None else Path(source)
        self.output_dir = Path(output_dir)
        self.format = format
        self.num_threads = int(num_threads or _default_threads())
        self.cell_filter = ensure_list(cell_filter)
        self.gene_filter = ensure_list(gene_filter)
        self.min_qv = float(min_qv)
        self.keep_unassigned = bool(keep_unassigned)
        self.keep_non_gene = bool(keep_non_gene)
        self.feature_classes = {str(k): str(v) for k, v in (feature_classes or {}).items()}
        self.annotation = (
            read_annotation(annotation, annotation_col=annotation_col, cell_id_col=cell_id_col)
            if annotation is not None
            else None
        )
        self.store_dir = self.output_dir / "input_store"
        self.runs_dir = self.output_dir / "runs"
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.runs_dir.mkdir(parents=True, exist_ok=True)

    def __repr__(self) -> str:
        ann = "none" if self.annotation is None else f"{self.annotation.nunique()} labels"
        source = None if self.source is None else str(self.source)
        return (
            f"CellAdmix(format={self.format!r}, source={source!r}, "
            f"output_dir={str(self.output_dir)!r}, annotation={ann}, "
            f"num_threads={self.num_threads})"
        )

    @classmethod
    def attach_existing(
        cls,
        output_dir: str | os.PathLike,
        *,
        source=None,
        format: Optional[str] = None,
        annotation=None,
        annotation_col: Optional[str] = None,
        cell_id_col: str = "cell_id",
        num_threads: Optional[int] = None,
    ):
        """Attach to an existing cellAdmix output directory.

        This does not build or scan the input store. If ``source`` is omitted,
        the method uses the source path recorded in ``input_store/store.json``
        when available, and the filter settings (cell and gene filters,
        minimum QV, unassigned and non-gene molecules, feature classes) are
        taken from the store. The output directory may have been moved or
        copied: :meth:`ensure_store` reuses the store when the source files
        match it by content, and uses it as it is when the source is not
        available. Bundle-dependent methods such as membrane image discovery
        and :meth:`controls` need a usable source path.
        """
        output_dir = Path(output_dir)
        store_dir = output_dir / "input_store"
        store_manifest = None
        if store_dir.exists():
            try:
                store_manifest = _core.read_input_store_manifest(str(store_dir))
            except Exception:
                store_manifest = None
        if source is None and store_manifest is not None:
            source = store_manifest.get("source_path") or None
        if format is None and store_manifest is not None:
            format = store_manifest.get("source_type") or "xenium"
        if source is not None and not Path(source).exists():
            # A recorded source that is not at the recorded path (a moved or
            # copied output directory): an Atera conversion kept under the
            # output directory still holds the source files.
            from . import atera

            converted = output_dir / atera.CACHE_DIRNAME
            if (converted / atera.XENIUM_MANIFEST).exists():
                source = converted
        return cls(
            source,
            output_dir=output_dir,
            format=format or "xenium",
            annotation=annotation,
            annotation_col=annotation_col,
            cell_id_col=cell_id_col,
            num_threads=num_threads,
            **_store_filter_settings(store_manifest),
        )

    def _store_counts(self):
        """Counts and the cell table assembled from the input store."""
        import scipy.sparse as sp

        self.ensure_store(materialize_molecules=False, verbose=False)
        raw = _core.collect_input_store_counts(str(self.store_dir))
        matrix = sp.csc_matrix(
            (raw["values"], raw["indices"], raw["indptr"]),
            shape=(len(raw["genes"]), len(raw["cells"])))
        table = pd.DataFrame(dict(cell_id=raw["cells"], x=raw["cell_x"],
                                  y=raw["cell_y"]))
        return matrix, list(raw["genes"]), list(raw["cells"]), table

    def counts(self):
        """Gene-by-cell counts as ``(matrix, genes, cells)``, assembled
        from the input store (no fit involved)."""
        matrix, genes, cells, _ = self._store_counts()
        return matrix, genes, cells

    def cells(self) -> pd.DataFrame:
        """Cell table (id and position) from the input store."""
        return self._store_counts()[3]

    def controls(self) -> pd.DataFrame:
        """Per cell of the dataset (``cell_id``), the counts of the bundle's
        control features by class, ``control_<class>`` (negative control
        probes and codewords, unassigned and blank codewords, genomic
        controls: the classes :meth:`features` lists), and the cell's ``cell_area`` and ``nucleus_area``
        from cells.parquet (NaN when the bundle has none). Control molecules
        are read under the dataset's cell filter and minimum QV, as the
        genes are, and never enter the gene matrix."""
        if getattr(self, "_controls", None) is None:
            if self.source is None:
                raise ValueError("controls() reads the source bundle; this dataset has no source path")
            raw = _core.load_xenium_cell_controls(str(self.xenium_source(verbose=False)),
                                                  cell_filter=self.cell_filter, min_qv=self.min_qv,
                                                  feature_classes=self.feature_classes)
            self._control_features = pd.DataFrame({"feature": raw["feature"], "class": raw["feature_class"],
                                                   "molecules": raw["feature_molecules"]})
            table = pd.DataFrame({f"control_{k}": v for k, v in sorted(raw["counts"].items())},
                                 index=pd.Index(raw["cell_id"], name="cell_id"))
            table["cell_area"] = raw["cell_area"]
            table["nucleus_area"] = raw["nucleus_area"]
            cells = pd.Index([str(c) for c in self.cells()["cell_id"]], name="cell_id")
            table = table.reindex(cells)
            counts = [c for c in table.columns if c.startswith("control_")]
            table[counts] = table[counts].fillna(0).astype(int)
            self._controls = table.reset_index()
        return self._controls.copy()

    def _panel_controls(self) -> dict:
        """The controls the bundle's gene panel lists that the feature names
        do not reveal, without those the user's ``feature_classes`` decide."""
        if self.source is None or self.format not in ("xenium", "atera"):
            return {}
        panel = _core.xenium_panel_controls(str(self.xenium_source(verbose=False)))
        return {k: v for k, v in panel.items() if k not in self.feature_classes}

    def features(self) -> pd.DataFrame:
        """Every feature of the bundle seen in the dataset's cells, with its
        ``class`` (``"gene"`` or the control class), the rule that set it
        (``source``: ``"user"`` for ``feature_classes``, ``"gene panel"`` for a
        control the bundle's gene_panel.json lists under a gene-like name,
        ``"bundle"`` for the codeword category or the feature name) and its
        ``molecules`` in the dataset's cells. Genes come first, controls after,
        by class."""
        matrix, genes, _ = self.counts()
        self.controls()
        panel = self._panel_controls()
        gene_rows = pd.DataFrame({"feature": genes, "class": "gene",
                                  "molecules": np.asarray(matrix.sum(axis=1)).ravel().astype(int)})
        table = pd.concat([gene_rows, self._control_features], ignore_index=True)
        table["source"] = ["user" if f in self.feature_classes else "gene panel" if f in panel else "bundle"
                           for f in table["feature"]]
        table["order"] = (table["class"] != "gene").astype(int)
        table = table.sort_values(["order", "class", "feature"]).drop(columns="order")
        return table[["feature", "class", "source", "molecules"]].reset_index(drop=True)

    def plot_annotation_tree(self, annotation=None, *, levels=None, **kwargs):
        """The labels of the active annotation (or of ``annotation``)
        arranged by the distance between their pooled expression profiles,
        with the sets of labels the admixture model cannot tell apart;
        ``levels`` names coarser annotations of the same cells drawn as
        strips. See :func:`celladmix.plotting.plot_annotation_tree`."""
        from .plotting import plot_annotation_tree

        if annotation is None:
            annotation = self.annotation
        if annotation is None:
            raise ValueError("plot_annotation_tree requires a cell annotation")
        return plot_annotation_tree(self.counts(), annotation, levels=levels, **kwargs)

    def audit_admixture(self, **kwargs):
        """The admixture audit straight from the dataset.

        The audit needs only the counts, cell positions, and annotation —
        no factorization is run or required. ``fit.audit_admixture()``
        gives the same audit computed from a fitted run's counts.
        """
        from .audit import CellAdmixAudit

        return CellAdmixAudit.from_dataset(self, **kwargs)

    def load_fit(self, run_id_or_path) -> CellAdmixFit:
        """Load a persisted fit by run id or path."""
        run_path = Path(run_id_or_path)
        if not run_path.exists():
            run_path = self.runs_dir / str(run_id_or_path)
        manifest = _core.read_run_manifest(str(run_path))
        run_dir = Path(manifest["paths"]["root_dir"])
        return CellAdmixFit(self, str(run_dir), manifest)

    def set_annotation(self, annotation, *, annotation_col: Optional[str] = None, cell_id_col: str = "cell_id"):
        """Set or replace the active cell annotation."""
        self.annotation = read_annotation(annotation, annotation_col=annotation_col, cell_id_col=cell_id_col)
        return self

    def ensure_store(self, *, force: bool = False, materialize_molecules: bool = True, verbose: bool = True):
        """Build or reuse the on-disk input store.

        Stores are built from Xenium and Atera output. An existing store is
        reused when its source files match the ones it was built from: first
        by path, size and modification time, then, for a moved or copied
        bundle, by a content signature of each file (see the input store
        section of docs/inputs.md); it is rebuilt when the source content or
        the filter settings differ, with the reason printed, and always with
        ``force=True``. A complete store (counts, and molecules when they are
        required) is used as it is when the source is absent or not
        available. A completed store of any other input format (built by the
        R package, e.g. from a CosMx molecule table) is reused as is.
        """
        existing = None
        if not force and (self.store_dir / "store.json").exists():
            try:
                existing = _core.read_input_store_manifest(str(self.store_dir))
            except Exception:
                existing = None
        complete = existing is not None and existing.get("has_cell_gene_counts", False) and (
            existing.get("has_molecules") or not materialize_molecules)
        if self.format not in ("xenium", "atera"):
            if complete:
                return existing
            raise NotImplementedError(
                f"The Python bindings build input stores from Xenium and Atera output; "
                f"build the {self.format!r} store with the R package and attach it with "
                f"CellAdmix.attach_existing()")
        if self.source is None or not self.source.exists():
            if complete:
                if not getattr(self, "_store_without_source_reported", False):
                    where = "no source path is set" if self.source is None else f"the source {self.source} is not available"
                    print(f"Using the input store in {self.store_dir} as it is: {where}", flush=True)
                    self._store_without_source_reported = True
                return existing
            if self.source is None:
                raise ValueError(
                    "Cannot build an input store without a source path. "
                    "Pass source=... or attach to an existing completed run."
                )
            raise FileNotFoundError(
                f"The source {self.source} is not available and the input store in {self.store_dir} "
                f"is missing or incomplete")
        if verbose and not getattr(self, "_panel_reported", False):
            panel = self._panel_controls()
            if panel:
                print(f"The gene panel lists {len(panel)} controls under gene-like names, set aside as "
                      f"{', '.join(sorted(set(panel.values())))}: {', '.join(sorted(panel))} "
                      f"(features() lists every feature's class; feature_classes= overrides it)")
            self._panel_reported = True
        # The C++ store builder owns parsing, the comparison with an existing
        # store and parquet materialization; the Python layer only normalizes
        # user options and paths.
        manifest = _core.build_xenium_store(
            str(self.xenium_source(verbose=verbose)),
            str(self.store_dir),
            cell_filter=self.cell_filter,
            gene_filter=self.gene_filter,
            min_qv=self.min_qv,
            keep_unassigned=self.keep_unassigned,
            keep_non_gene=self.keep_non_gene,
            feature_classes=self.feature_classes,
            materialize_molecules=materialize_molecules,
            force=force,
            num_threads=self.num_threads,
        )
        for line in manifest.pop("store_notices", []):
            print(line, flush=True)
        return manifest

    def xenium_source(self, *, force: bool = False, verbose: bool = True) -> Path:
        """The Xenium bundle the store builder reads for this dataset's source.

        A Xenium source is returned unchanged. An Atera output directory
        (``experiment.spatial`` with Zarr stores) is converted once into
        Xenium-layout Parquet tables under ``<output_dir>/atera_xenium``, which
        are reused while the Atera files are unchanged.
        """
        from . import atera

        if not atera.is_atera_bundle(self.source):
            if self.format == "atera":
                raise ValueError(f"Not an Atera output directory: {self.source}")
            return self.source
        return atera.ensure_xenium_tables(
            self.source, self.output_dir / atera.CACHE_DIRNAME, force=force, verbose=verbose)

    def fit(
        self,
        *,
        rank: Optional[int] = None,
        rank_multiplier: float = 1.2,
        rank_cap: int = 30,
        nmf_variant: str = "ls_nmf",
        nmf_init: str = "auto",
        nmf_n_runs: Optional[int] = None,
        molecule_scoring: str = "gene_loadings",
        run_id: Optional[str] = None,
        overwrite: bool = False,
        num_threads: Optional[int] = None,
        verbose: bool = True,
        **kwargs,
    ) -> CellAdmixFit:
        """Fit NMF factors and molecule labels.

        By default, rank is inferred from the active annotation and at least
        10 independent NMF restarts are run (more with higher thread counts),
        so the stability diagnostic and the ensemble correction have a full
        member pool.

        ``nmf_fixed_h`` (a factor-by-gene frame with gene columns) replaces
        the factorization by a fixed-profile projection: every molecule is
        labeled against the given profiles in their given order, and
        ``nmf_fixed_h_members`` (a list of frames of the same shape) becomes
        the run's ensemble member pool. Multi-sample consensus fits use this
        step; see :class:`celladmix.CellAdmixCollection`.

        ``parquet_row_group_size`` (65,536) sets the row groups of the run's
        Parquet files and ``molecule_block_rows`` (524,288) the molecules per
        block of the pass that labels all molecules (blocks of whole cells,
        processed side by side on the threads; a row group of the run's
        ``molecules.parquet`` ends with each block). Neither changes the
        values the run holds.
        """
        self.ensure_store(force=False)
        threads = int(num_threads or self.num_threads)
        explicit_n_runs = nmf_n_runs
        fixed = _fixed_profile_arguments(
            kwargs.pop("nmf_fixed_h", None), kwargs.pop("nmf_fixed_h_members", None))
        if fixed is not None:
            # Supplied profiles define the factor count and are labeled
            # against as given (fixed-profile projection).
            rank = int(len(fixed["nmf_fixed_h"]) // len(fixed["nmf_fixed_h_genes"]))
        rank = int(rank or recommended_rank(self.annotation, multiplier=rank_multiplier, cap=rank_cap))
        nmf_n_runs = int(nmf_n_runs or max(threads, 10))
        run_id = run_id or f"fit_rank{rank}_{nmf_variant}"
        run_dir = self.runs_dir / run_id
        annotation_hash = _annotation_hash(self.annotation)
        if (run_dir / "run.json").exists():
            if overwrite:
                shutil.rmtree(run_dir)
            else:
                manifest = _core.read_run_manifest(str(run_dir))
                requested = dict(kwargs)
                requested.update(
                    rank=rank, nmf_variant=nmf_variant, nmf_init=nmf_init,
                    molecule_scoring=molecule_scoring)
                if explicit_n_runs is not None:
                    requested["nmf_n_runs"] = nmf_n_runs
                diff = _fit_param_diff(manifest, requested, annotation_hash)
                if not diff:
                    # Cached runs are reused only when the request matches them.
                    if verbose:
                        recorded = manifest.get("package_version") or ""
                        note = (
                            f"; fitted with package {recorded}, pass overwrite=True to refit"
                            if recorded and recorded != _core.core_version()
                            else ""
                        )
                        print(f"Reusing cached run {run_id} (parameters match{note})")
                    return CellAdmixFit(self, str(run_dir), manifest)
                if verbose:
                    print(f"Parameters changed for run {run_id} ({', '.join(diff)}); refitting")
                shutil.rmtree(run_dir)

        cell_ids, labels = annotation_vectors(self.annotation)
        # Training strata are aligned to the store cell order inside C++.
        training_strata = _core.training_strata_for_cells(str(self.store_dir), cell_ids, labels)
        result = _core.fit_store(
            str(self.store_dir),
            str(run_dir),
            rank,
            nmf_variant=nmf_variant,
            nmf_init=nmf_init,
            molecule_scoring=molecule_scoring,
            nmf_n_runs=nmf_n_runs,
            num_threads=threads,
            training_cell_strata=training_strata,
            annotation_hash=annotation_hash,
            verbose=verbose,
            **(fixed or {}),
            **kwargs,
        )
        explicit_ncv_k = kwargs.get("ncv_k")
        if explicit_ncv_k and int(explicit_ncv_k) > 0:
            n_genes = len(result.get("genes", []))
            if n_genes > 100 * int(explicit_ncv_k):
                import math
                import warnings

                warnings.warn(
                    f"ncv_k={explicit_ncv_k} is small for a {n_genes}-gene panel: "
                    "neighborhoods carry almost no gene co-occurrence signal and "
                    "NMF factors become seed-dependent. Consider the automatic "
                    f"default (omit ncv_k; ~{round(20 * math.sqrt(n_genes / 400))} "
                    "for this panel, subject to cell size) or gene subsetting.",
                    stacklevel=2,
                )
        return CellAdmixFit(self, str(run_dir), result)

    def cell_state_umap(
        self,
        *,
        cells_max: int | None = 5000,
        min_molecules: int = 10,
        min_genes: int = 5,
        n_variable_genes: int = 1000,
        pca_dims: int = 30,
        graph_k: int = 15,
        cluster_resolution: float = 1.0,
        compute_umap: bool = True,
        umap_neighbors: int = 15,
        umap_epochs: int = 200,
        umap_parallel_optimization: bool = True,
        normalization_scale: float = 5000.0,
        seed: int = 1,
        num_threads: Optional[int] = None,
    ):
        """Compute a cell-state UMAP from original input-store counts."""
        self.ensure_store(force=False, materialize_molecules=False)
        result = _core.cluster_store_counts(
            str(self.store_dir),
            min_molecules=min_molecules,
            min_genes=min_genes,
            cells_max=-1 if cells_max is None else int(cells_max),
            n_variable_genes=n_variable_genes,
            pca_dims=pca_dims,
            graph_k=graph_k,
            cluster_resolution=cluster_resolution,
            compute_umap=compute_umap,
            umap_neighbors=umap_neighbors,
            umap_epochs=umap_epochs,
            num_threads=int(num_threads or self.num_threads),
            umap_parallel_optimization=umap_parallel_optimization,
            normalization_scale=normalization_scale,
            seed=int(seed),
        )
        return clustering_result_to_frame(result, annotation=self.annotation)
