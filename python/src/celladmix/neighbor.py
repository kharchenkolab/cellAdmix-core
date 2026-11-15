"""Neighbor-enrichment admixture score.

This module implements a deliberately simple cell-neighborhood score. It asks
whether cells that are spatially adjacent to a putative factor source cell type
carry higher per-cell fractions of that factor than otherwise comparable cells.
The output follows the same summary schema as membrane and bridge scores so
the standard score plotting and correction-rule helpers can be reused.
"""

from __future__ import annotations

import math
from collections.abc import Iterable

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import ttest_ind

from .factor_sources import factor_source_annotation
from .io import read_annotation
from .score import CellAdmixScore


def score_neighbor_enrichment(
    fit,
    *,
    annotation=None,
    source_prior=None,
    cells: pd.DataFrame | None = None,
    neighbor_k: int = 15,
    max_distance: float | None = None,
    min_cells_per_group: int = 20,
    min_effect: float = 0.0,
    use_z: bool = False,
    source_prior_min_score: float = 0.15,
    source_prior_min_margin: float = 0.03,
):
    """Score admixture by source-cell neighborhood enrichment.

    Parameters
    ----------
    fit:
        A :class:`~celladmix.fit.CellAdmixFit`.
    annotation:
        Optional cell annotation. If omitted, the annotation attached to the
        dataset is used.
    source_prior:
        Optional factor-source calls from ``fit.score_factor_sources()`` or an
        equivalent data frame. If omitted, source priors are computed from gene
        content using the current fit and annotation.
    cells:
        Optional cell-level factor table. Defaults to ``fit.cell_factors()``.
    neighbor_k:
        Number of spatial nearest neighbors used to define local exposure.
    max_distance:
        Optional physical-distance cutoff for considering a neighbor.
    min_cells_per_group:
        Minimum number of target cells with and without source-type neighbors
        required to test a target/source/factor combination.
    min_effect:
        Minimum mean factor-fraction increase required before reporting
        statistical evidence. Rows below this effect are retained with
        ``p_value = 1`` so plots remain explicit about tested combinations.
    use_z:
        Include the z coordinate in neighborhood searches when available.
    source_prior_min_score, source_prior_min_margin:
        Thresholds used when converting a source-prior score object into source
        calls.
    """
    cells = _prepare_cells(fit, cells=cells, annotation=annotation)
    if cells.empty:
        raise ValueError("no annotated cells with spatial coordinates are available")

    source_calls = _prepare_source_calls(
        fit,
        annotation=cells[["cell_id", "cell_type"]],
        source_prior=source_prior,
        min_score=source_prior_min_score,
        min_margin=source_prior_min_margin,
    )
    if source_calls.empty:
        raise ValueError("no called factor source priors are available")

    neighbor_sets = _source_neighbor_sets(
        cells,
        neighbor_k=neighbor_k,
        max_distance=max_distance,
        use_z=use_z,
    )
    summary = _score_summary(
        cells,
        source_calls,
        neighbor_sets,
        min_cells_per_group=max(1, int(min_cells_per_group)),
        min_effect=float(min_effect),
    )
    result = {
        "method": "neighbor_enrichment",
        "parameters": {
            "neighbor_k": int(neighbor_k),
            "max_distance": None if max_distance is None else float(max_distance),
            "min_cells_per_group": int(min_cells_per_group),
            "min_effect": float(min_effect),
            "use_z": bool(use_z),
            "source_prior_min_score": float(source_prior_min_score),
            "source_prior_min_margin": float(source_prior_min_margin),
        },
        # Pair-level rows are not meaningful for this cell-neighborhood score;
        # expose the same rows as both pairs and summary for object consistency.
        "scores": summary.to_dict(orient="records"),
        "summary": summary.to_dict(orient="records"),
    }
    return CellAdmixScore(fit, "neighbor_enrichment", result)


def _prepare_cells(fit, *, cells: pd.DataFrame | None, annotation) -> pd.DataFrame:
    cells = fit.cell_factors() if cells is None else cells.copy()
    required = {"cell_id", "x", "y"}
    missing = required.difference(cells.columns)
    if missing:
        raise ValueError(f"cell factor table is missing required columns: {', '.join(sorted(missing))}")
    labels = _annotation_series(fit, annotation)
    out = cells.copy()
    out["cell_id"] = out["cell_id"].astype(str)
    out["cell_type"] = labels.reindex(out["cell_id"]).to_numpy()
    out = out[out["cell_type"].notna()].copy()
    out["cell_type"] = out["cell_type"].astype(str)
    finite = np.isfinite(out["x"].astype(float)) & np.isfinite(out["y"].astype(float))
    out = out[finite.to_numpy()].reset_index(drop=True)
    return out


def _annotation_series(fit, annotation) -> pd.Series:
    if annotation is None:
        annotation = getattr(fit.dataset, "annotation", None)
    if annotation is None:
        raise ValueError("score_neighbor_enrichment() requires cell annotation")
    return read_annotation(annotation)


def _prepare_source_calls(
    fit,
    *,
    annotation: pd.DataFrame,
    source_prior,
    min_score: float,
    min_margin: float,
) -> pd.DataFrame:
    if source_prior is None:
        labels = pd.Series(annotation["cell_type"].to_numpy(), index=annotation["cell_id"].astype(str))
        source_prior = fit.score_factor_sources(annotation=labels)
    prior = factor_source_annotation(source_prior, min_score=min_score, min_margin=min_margin)
    if prior is None or prior.empty:
        return pd.DataFrame(columns=["factor", "source_cell_type"])
    called = prior[
        prior["called"].astype(bool)
        & prior["source_cell_type"].notna()
        & (prior["source_cell_type"].astype(str) != "")
    ].copy()
    if called.empty:
        return pd.DataFrame(columns=["factor", "source_cell_type"])
    called["factor"] = called["factor"].astype(int)
    called["source_cell_type"] = called["source_cell_type"].astype(str)
    return called[["factor", "source_cell_type"]].drop_duplicates().sort_values("factor")


def _source_neighbor_sets(
    cells: pd.DataFrame,
    *,
    neighbor_k: int,
    max_distance: float | None,
    use_z: bool,
) -> list[set[str]]:
    coord_cols = ["x", "y"]
    if use_z and "z" in cells.columns and np.isfinite(cells["z"].astype(float)).any():
        coord_cols.append("z")
    coords = cells[coord_cols].astype(float).to_numpy()
    n_cells = coords.shape[0]
    if n_cells <= 1:
        return [set() for _ in range(n_cells)]

    k = min(max(1, int(neighbor_k)) + 1, n_cells)
    distances, indices = cKDTree(coords).query(coords, k=k)
    distances = np.atleast_2d(distances)
    indices = np.atleast_2d(indices)
    if distances.shape[0] != n_cells:
        distances = distances.T
        indices = indices.T

    cell_types = cells["cell_type"].astype(str).to_numpy()
    out: list[set[str]] = []
    for row_i in range(n_cells):
        labels = set()
        for dist, idx in zip(distances[row_i], indices[row_i]):
            idx = int(idx)
            if idx == row_i or idx < 0 or idx >= n_cells:
                continue
            if max_distance is not None and float(dist) > float(max_distance):
                continue
            labels.add(str(cell_types[idx]))
        out.append(labels)
    return out


def _score_summary(
    cells: pd.DataFrame,
    source_calls: pd.DataFrame,
    neighbor_sets: Iterable[set[str]],
    *,
    min_cells_per_group: int,
    min_effect: float,
) -> pd.DataFrame:
    rows = []
    columns = [
        "factor",
        "factor_label",
        "source_cell_type",
        "target_cell_type",
        "mean_score",
        "mean_with_source_neighbor",
        "mean_without_source_neighbor",
        "n_with_source_neighbor",
        "n_without_source_neighbor",
        "p_value",
        "neg_log10_p",
    ]
    neighbor_sets = list(neighbor_sets)
    cell_types = sorted(cells["cell_type"].dropna().astype(str).unique().tolist())
    for source_row in source_calls.itertuples(index=False):
        factor = int(source_row.factor)
        source = str(source_row.source_cell_type)
        fraction_col = f"factor_{factor}_fraction"
        if fraction_col not in cells.columns:
            continue
        factor_values = cells[fraction_col].astype(float).to_numpy()
        has_source_neighbor = np.array([source in x for x in neighbor_sets], dtype=bool)
        for target in cell_types:
            if target == source:
                continue
            is_target = cells["cell_type"].to_numpy() == target
            with_values = factor_values[is_target & has_source_neighbor]
            without_values = factor_values[is_target & ~has_source_neighbor]
            with_values = with_values[np.isfinite(with_values)]
            without_values = without_values[np.isfinite(without_values)]
            if len(with_values) < min_cells_per_group or len(without_values) < min_cells_per_group:
                continue
            mean_with = float(np.mean(with_values))
            mean_without = float(np.mean(without_values))
            effect = mean_with - mean_without
            p_value = _one_sided_welch_pvalue(with_values, without_values) if effect > min_effect else 1.0
            rows.append(
                {
                    "factor": factor,
                    "factor_label": f"F{factor}",
                    "source_cell_type": source,
                    "target_cell_type": target,
                    "mean_score": effect,
                    "mean_with_source_neighbor": mean_with,
                    "mean_without_source_neighbor": mean_without,
                    "n_with_source_neighbor": int(len(with_values)),
                    "n_without_source_neighbor": int(len(without_values)),
                    "p_value": p_value,
                    "neg_log10_p": -math.log10(max(p_value, np.finfo(float).tiny)),
                }
            )
    return pd.DataFrame(rows, columns=columns)


def _one_sided_welch_pvalue(left: np.ndarray, right: np.ndarray) -> float:
    if len(left) < 2 or len(right) < 2:
        return 1.0
    result = ttest_ind(left, right, equal_var=False, alternative="greater")
    p_value = float(result.pvalue)
    if not np.isfinite(p_value):
        return 1.0
    return max(p_value, np.finfo(float).tiny)
