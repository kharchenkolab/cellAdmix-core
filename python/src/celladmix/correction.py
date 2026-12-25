"""Corrected run objects."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import _core
from .state import clustering_result_to_frame


class CellAdmixCorrection:
    """A corrected cellAdmix run."""

    def __init__(self, run_path: str, manifest: dict, rules=None):
        self.run_path = Path(run_path)
        self.manifest = manifest
        self.rules = rules

    def __repr__(self) -> str:
        removed = self.manifest.get("n_removed", "unknown")
        return f"CellAdmixCorrection(run_path={str(self.run_path)!r}, n_removed={removed})"

    def summary(self) -> pd.DataFrame:
        """Return a compact per-cell-type correction summary."""
        return _compact_correction_summary(self.cell_summary())

    def ensemble(self) -> dict:
        """Return molecule-vote ensemble diagnostics for this correction."""
        histogram = self.manifest.get("vote_histogram")
        return {
            "members": self.manifest.get("n_members", 1),
            "min_votes": self.manifest.get("min_votes", 1),
            "n_removed": self.manifest.get("n_removed"),
            "vote_histogram": histogram,
        }

    def cell_summary(self) -> pd.DataFrame:
        """Return per-cell molecule removal statistics."""
        path = self.manifest.get("correction_summary_parquet")
        if path is None:
            path = self.run_path / "correction_summary.parquet"
        return pd.read_parquet(path)

    def _cell_gene_counts(self, num_threads: int = 1):
        """The corrected run's counts held in the core (see
        ``_core.CellGeneCounts``), read from its molecules on
        ``num_threads`` threads; the audit takes its sums there."""
        return _core.run_cell_gene_counts(str(self.run_path), int(num_threads))

    def counts(self):
        """Return corrected counts as a scipy CSC matrix with genes x cells orientation."""
        from scipy import sparse

        # The native layer returns CSC arrays directly; keep orientation explicit
        # here because AnnData expects the transpose.
        raw = _core.collect_counts(str(self.run_path))
        data = np.asarray(raw["data"], dtype=float)
        indices = np.asarray(raw["indices"], dtype=np.int32)
        indptr = np.asarray(raw["indptr"], dtype=np.int64)
        genes = list(raw["genes"])
        cells = list(raw["cells"])
        matrix = sparse.csc_matrix((data, indices, indptr), shape=(len(genes), len(cells)))
        return matrix, pd.Index(genes, name="gene"), pd.Index(cells, name="cell_id")

    def to_anndata(self, responses=None):
        """The correction as an AnnData object: the corrected counts in
        ``X``, the original counts in ``layers["counts"]``, the per-cell
        removal, coordinates and factor composition, and the rules in
        ``uns["celladmix"]``. See :func:`celladmix.to_anndata`."""
        from .outputs import to_anndata

        return to_anndata(self, responses)

    def cell_state_umap(
        self,
        *,
        annotation: pd.Series | None = None,
        cells_max: int = 5000,
        min_molecules: int = 10,
        min_genes: int = 5,
        n_variable_genes: int = 1000,
        pca_dims: int = 30,
        graph_k: int = 15,
        umap_neighbors: int = 15,
        umap_epochs: int = 200,
        normalization_scale: float = 5000.0,
        seed: int = 1,
        num_threads: int = 1,
    ) -> pd.DataFrame:
        """Compute a cell-state UMAP from corrected counts."""
        # Corrected runs are already materialized on disk, so clustering can
        # reuse the same native count-collection path as uncorrected runs.
        result = _core.cluster_run_counts(
            str(self.run_path),
            min_molecules=min_molecules,
            min_genes=min_genes,
            cells_max=int(cells_max),
            n_variable_genes=n_variable_genes,
            pca_dims=pca_dims,
            graph_k=graph_k,
            compute_umap=True,
            umap_neighbors=umap_neighbors,
            umap_epochs=umap_epochs,
            num_threads=int(num_threads),
            normalization_scale=normalization_scale,
            seed=int(seed),
        )
        return clustering_result_to_frame(result, annotation=annotation)

    def plot_removed_molecules(self):
        """Plot per-cell molecule removal counts and fractions."""
        from .plotting import plot_molecule_removal

        return plot_molecule_removal(self.cell_summary())

    def removed_molecules(self, *, order: str = "input", parent_run=None, input_store=None) -> dict:
        """Which molecules of the input this correction removed.

        See :func:`read_correction_removal`.
        """
        return read_correction_removal(
            self.run_path, order=order, parent_run=parent_run, input_store=input_store
        )

    def removed_source_rows(self, **kwargs) -> dict:
        """Which rows of the source molecule file this correction kept and removed.

        See :func:`read_correction_source_rows`.
        """
        return read_correction_source_rows(self.run_path, **kwargs)

    def write_removal_file(self, path, **kwargs) -> dict:
        """Write this correction as a removal file.

        See :func:`write_correction_removal_file`.
        """
        return write_correction_removal_file(self.run_path, path, **kwargs)


def read_correction_removal(run_path, *, order: str = "input", parent_run=None, input_store=None) -> dict:
    """Read which molecules of the input a stored correction removed.

    The corrected run is followed back through the run it was derived from
    to the fit run and its input store; nothing is recomputed.

    Parameters
    ----------
    run_path
        Directory of a corrected run (``correction.run_path``).
    order
        ``"input"`` (default) returns one state per molecule in the order of
        the input: a molecule's position is its zero-based rank among the
        rows of the source file that the input store kept, in file order.
        ``"store"`` follows the rows of the store's ``molecules.parquet``,
        where molecules are grouped by cell.
    parent_run
        Directory of the run the correction was derived from, when it is
        neither the recorded parent nor two levels above ``run_path``.
    input_store
        Input store of the fit run, when it is neither the recorded store nor
        ``<output_dir>/input_store`` for a fit run in ``<output_dir>/runs``.

    Returns
    -------
    dict
        ``state``: an int8 array with one entry per molecule of the input
        store, 1 kept, 0 removed, -1 not part of the fit run (for example
        outside its analysis crop); ``n_kept``, ``n_removed`` and
        ``n_outside``, the counts of the three states; ``chain_length``, the
        number of runs from the corrected run to the fit run; and the
        directories used (``corrected_run``, ``fit_run``, ``input_store``).
    """
    result = _core.read_correction_removal(
        str(run_path),
        parent_run="" if parent_run is None else str(parent_run),
        input_store="" if input_store is None else str(input_store),
        order=order,
    )
    result["state"] = np.asarray(result["state"], dtype=np.int8)
    return result


def _reader_threads(num_threads) -> int:
    if num_threads is None:
        from .dataset import _default_threads

        return int(_default_threads())
    return max(1, int(num_threads))


def read_correction_source_rows(
    path, *, parent_run=None, input_store=None, source_file=None, states: bool = True, num_threads=None
) -> dict:
    """Read the states of a stored correction by row of the source molecule file.

    A tool that reads the transcript file of a bundle itself uses this to
    drop the molecules a correction removed: the states are indexed by the
    zero-based row of the file (the rows of a Parquet file in file order; the
    records of a delimited text file after the header, empty lines not
    counted).

    Every correction writes its removal file, ``correction_removal.parquet``,
    into the directory of its corrected run. For a corrected run, and when
    none of ``parent_run``, ``input_store`` and ``source_file`` is given, the
    states are read from that file when it records as many kept molecules as
    the run holds and, when the runs and the store can be found, the same
    ``correction_id`` as they give; otherwise they are read from the runs. A
    corrected run copied without its fit run and store is thus read from its
    file alone.

    Parameters
    ----------
    path
        Directory of a corrected run (``correction.run_path``), or a removal
        file written by :func:`write_correction_removal_file`.
    parent_run, input_store
        As in :func:`read_correction_removal`; used for a corrected run.
        Giving either reads the states from the runs.
    source_file
        The source molecule file, for an input store that does not record
        which rows it holds and whose file is no longer at the recorded path.
        The rows are then derived by applying the store's recorded filters to
        this file; its size must be the recorded one.
    states
        ``False`` returns only the description of the correction and of the
        source file, without reading states.
    num_threads
        Threads that read row groups (default: the package default).

    Returns
    -------
    dict
        ``state``: an int8 array with one entry per row of the source file,
        1 kept by the correction, 0 removed by it, -1 not seen by it (the row
        is not a molecule of the input store, or the molecule was not part of
        the fit run); ``None`` without states. ``n_kept``, ``n_removed``,
        ``n_not_seen``: the counts of the three states. ``state_digest``: the
        64-bit FNV-1a hash of the states. ``source_file``, ``source_name``,
        ``source_size``, ``source_signature``, ``n_source_rows``: the source
        molecule file as the store recorded it, with its size in bytes,
        content signature and number of rows, by which a reader checks that
        it reads the same file. ``correction_id``, ``correction_name``,
        ``corrected_run``, ``fit_run``, ``input_store``, ``chain_length``:
        the correction. ``origin`` (``"runs"`` or ``"file"``), ``path`` and
        ``source_rows_origin`` (``"stored"`` or ``"replayed"``): where the
        result came from. Counts that are not known are ``None``.
    """
    return _core.read_correction_source_rows(
        str(path),
        parent_run="" if parent_run is None else str(parent_run),
        input_store="" if input_store is None else str(input_store),
        source_file="" if source_file is None else str(source_file),
        states=bool(states),
        num_threads=_reader_threads(num_threads),
    )


def read_input_store_source_rows(store_dir, *, source_file=None, rows: bool = True, num_threads=None) -> dict:
    """Read which rows of the source molecule file an input store holds.

    The molecules of a store are the rows of the source molecule file (the
    transcript file of a bundle) that passed the store's filters; the
    molecule at position ``p`` of the input is the ``p``-th row marked here.
    The rows come from the store's record (``source_rows.parquet``, origin
    ``"stored"``) or, for a store of a Xenium Parquet transcript file
    without that record, from applying the store's recorded filters to the
    file (origin ``"replayed"``).

    Parameters
    ----------
    store_dir
        Directory of the input store (``ds.store_dir``).
    source_file
        The transcript file, when the rows have to be derived and the file
        is no longer at the path the store recorded; its size must be the
        recorded one.
    rows
        ``False`` returns only the description of the source file, as far
        as the store records it.
    num_threads
        Threads that read row groups when the rows are derived (default:
        the package default).

    Returns
    -------
    dict
        ``in_store``: a boolean array with one entry per row of the source
        file (``None`` without rows); ``source_file``, ``source_name``,
        ``source_size``, ``source_signature`` and ``n_source_rows`` (``None``
        when not known): the source file; ``n_molecules``: the store's
        number of molecules; ``origin`` (``"stored"`` or ``"replayed"``) and
        ``store_dir``.
    """
    return _core.read_input_store_source_rows(
        str(store_dir),
        source_file="" if source_file is None else str(source_file),
        rows=bool(rows),
        num_threads=_reader_threads(num_threads),
    )


def write_correction_removal_file(
    run_path, path, *, parent_run=None, input_store=None, source_file=None, num_threads=None
) -> dict:
    """Write a stored correction as a removal file.

    A removal file is one Parquet file with the state of every row of the
    source molecule file (column ``state``: 1 kept, 0 removed, -1 not seen)
    and, in its metadata, the size, content signature and number of rows of
    the source file and the identity of the correction. It is read by
    :func:`read_correction_source_rows` without the runs and the input store,
    so it can be carried to another machine in place of them. Every
    correction writes this file into its corrected run's directory as
    ``correction_removal.parquet``; this function writes it to another path.

    ``run_path`` is the directory of a corrected run (or a removal file to
    copy); the other arguments are those of
    :func:`read_correction_source_rows`. Returns the description of what was
    written (the entries of that function's result other than ``state``, and
    ``removal_file``).
    """
    return _core.write_correction_removal_file(
        str(run_path),
        str(path),
        parent_run="" if parent_run is None else str(parent_run),
        input_store="" if input_store is None else str(input_store),
        source_file="" if source_file is None else str(source_file),
        num_threads=_reader_threads(num_threads),
    )


def _compact_correction_summary(summary: pd.DataFrame) -> pd.DataFrame:
    required = {
        "cell_type",
        "n_molecules_before",
        "n_molecules_after",
        "n_removed",
        "fraction_removed",
    }
    if summary.empty:
        return pd.DataFrame()
    missing = required.difference(summary.columns)
    if missing:
        raise ValueError(f"correction summary is missing columns: {', '.join(sorted(missing))}")
    data = summary.copy()
    data["cell_type"] = data["cell_type"].fillna("unknown").replace("", "unknown").astype(str)
    data["modified"] = data["n_removed"].astype(float) > 0

    def summarize(group: pd.DataFrame, label: str) -> dict:
        modified = group[group["modified"]]
        molecules_before = float(group["n_molecules_before"].sum())
        molecules_removed = float(group["n_removed"].sum())
        return {
            "cell_type": label,
            "n_cells": int(len(group)),
            "n_modified_cells": int(group["modified"].sum()),
            "fraction_cells_modified": float(group["modified"].sum() / max(1, len(group))),
            "molecules_before": molecules_before,
            "molecules_after": float(group["n_molecules_after"].sum()),
            "molecules_removed": molecules_removed,
            "fraction_molecules_removed": float(molecules_removed / max(1.0, molecules_before)),
            "median_removed_per_modified_cell": float(modified["n_removed"].median()) if len(modified) else 0.0,
            "median_fraction_removed_per_modified_cell": (
                float(modified["fraction_removed"].median()) if len(modified) else 0.0
            ),
        }

    rows = [summarize(data, "all")]
    for cell_type, group in data.groupby("cell_type", sort=True):
        rows.append(summarize(group, str(cell_type)))
    return pd.DataFrame(rows)


# ---- molecule-level removal from count-level amounts ------------------------

def removal_amounts(source, retain_induced=True):
    """Per (cell, gene) removal amounts as three lists (cell identifiers,
    gene names, fractional molecule counts) from a fitted generative model
    (its removal, with or without the induced share retained) or from a
    ``(removed_matrix, genes, cell_ids)`` triple with the matrix in genes x
    cells orientation."""
    from scipy import sparse

    if hasattr(source, "_removal_matrix"):
        matrix = source._removal_matrix(retain_induced)
        genes, cell_ids = source._genes, source._cells
    else:
        matrix, genes, cell_ids = source
        matrix = sparse.csc_matrix(matrix, dtype=float)
    coo = matrix.tocoo()
    ok = coo.data > 0
    genes = np.asarray([str(g) for g in genes])
    cell_ids = np.asarray([str(c) for c in cell_ids])
    return (cell_ids[coo.col[ok]].tolist(), genes[coo.row[ok]].tolist(),
            coo.data[ok].astype(float).tolist())


def realize_correction(fit, model, *, name="generative", seed=0, retain_induced=True,
                       removal_file=True, num_threads=None):
    """A molecule-level correction from a fitted generative model: in every
    cell and gene the number of molecules the model removes (its fractional
    amount, rounded stochastically with ``seed``) is drawn at random from
    the cell's molecules of that gene, and the corrected store is written
    under the run as ``corrected/<name>`` by the native writer, in the
    layout of the factor-based cleanup. With ``retain_induced=False`` the
    induced share is removed as well. ``removal_file`` writes the corrected
    run's removal file as :meth:`CellAdmixFit.correct` does.

    The draw is made per cell and gene, from a generator keyed by the seed,
    the cell id and the gene name: the key rounds the amount and takes the
    molecules in the order of the run's molecule file, so the same seed
    gives the same corrected run on any number of threads (``num_threads``,
    by default those of the fit). The run is read by row groups; the counts
    and the removal are read where the model holds them. The manifest of
    the corrected run names the draw (``realization_draw``) and its seed."""
    # the model's counts and removal are read where they are held, in the core
    if model._held_in_core():
        counts = model._counts.handle
    else:
        matrix = model._matrix.tocsc()
        counts = _core.matrix_cell_gene_counts(matrix.indptr, matrix.indices, matrix.data,
                                               [str(g) for g in model._genes], [str(c) for c in model._cells])
    if num_threads is None:
        num_threads = getattr(model, "_num_threads", 1) or 1
    out_dir = Path(fit.run_path) / "corrected" / name
    result = _core.realize_run(str(fit.run_path), str(out_dir), counts, model._removal, bool(retain_induced),
                               int(seed), removal_file=bool(removal_file), num_threads=int(num_threads))
    result["realization"]["retained_induced"] = bool(retain_induced)
    return CellAdmixCorrection(str(out_dir), result, rules=None)
