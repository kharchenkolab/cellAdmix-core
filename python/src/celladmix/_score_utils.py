"""Shared score annotation logic used by rules and plotting."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd


def score_annotation(summary: pd.DataFrame, *, p_thresh: float = 0.1, adjust_p: bool = False) -> dict:
    """Summarize score evidence into target matrix, source calls, and removal calls."""
    required = {"target_cell_type", "source_cell_type", "factor", "p_value", "neg_log10_p"}
    missing = required.difference(summary.columns)
    if missing:
        raise ValueError(f"score summary is missing required columns: {', '.join(sorted(missing))}")
    data = summary.dropna(subset=["target_cell_type", "source_cell_type", "factor"]).copy()
    if data.empty:
        return {
            "score_matrix": pd.DataFrame(),
            "source_score": pd.DataFrame(),
            "source_calls": {},
            "remove_calls": [],
            "threshold": -math.log10(p_thresh),
            "summary": data,
        }
    data["factor"] = data["factor"].astype(int)
    data["plot_p_value"] = data["p_value"].astype(float)
    if adjust_p:
        # Adjustment is applied over the provided summary rows, matching the
        # plotting/rule context rather than a global experiment-wide universe.
        data["plot_p_value"] = _benjamini_hochberg(data["plot_p_value"])
        data["plot_score"] = -np.log10(data["plot_p_value"])
    else:
        data["plot_score"] = data["neg_log10_p"].astype(float)
    data.loc[np.isnan(data["plot_score"]), "plot_score"] = np.nan

    cell_types = sorted(set(data["target_cell_type"]) | set(data["source_cell_type"]))
    factors = sorted(data["factor"].unique())
    columns = [f"F{factor}" for factor in factors]
    score_matrix = pd.DataFrame(np.nan, index=cell_types, columns=columns)
    source_score = pd.DataFrame(np.nan, index=cell_types, columns=columns)

    for cell_type in cell_types:
        for factor in factors:
            column = f"F{factor}"
            target_values = data.loc[
                (data["target_cell_type"] == cell_type) & (data["factor"] == factor),
                "plot_score",
            ]
            target_values = target_values[np.isfinite(target_values)]
            if len(target_values):
                score_matrix.loc[cell_type, column] = float(target_values.max())

            source_values = data.loc[
                (data["source_cell_type"] == cell_type) & (data["factor"] == factor),
                "plot_score",
            ]
            source_values = source_values[np.isfinite(source_values)]
            if len(source_values):
                source_score.loc[cell_type, column] = float(source_values.mean())

    threshold = -math.log10(p_thresh)
    source_calls: dict[int, str] = {}
    remove_calls: list[tuple[int, str]] = []
    for factor in factors:
        column = f"F{factor}"
        # Source calls come from source evidence; removal calls come from
        # significant target evidence after excluding the inferred source type.
        src = source_score[column].dropna()
        if not src.empty:
            source_calls[int(factor)] = str(src.idxmax())
        targets = score_matrix.index[
            np.isfinite(score_matrix[column].to_numpy())
            & (score_matrix[column].to_numpy() > threshold)
        ].tolist()
        source = source_calls.get(int(factor))
        for target in targets:
            if source is None or target != source:
                remove_calls.append((int(factor), str(target)))

    return {
        "score_matrix": score_matrix,
        "source_score": source_score,
        "source_calls": source_calls,
        "remove_calls": remove_calls,
        "threshold": threshold,
        "summary": data,
    }


def rules_from_annotation(annotation: dict, *, target_cell_types=None) -> pd.DataFrame:
    """Convert score annotation output into correction rules."""
    summary = annotation["summary"]
    rows = []
    target_set = None if target_cell_types is None else set(map(str, target_cell_types))
    for factor, target in annotation["remove_calls"]:
        if target_set is not None and target not in target_set:
            continue
        candidates = summary[
            (summary["factor"].astype(int) == int(factor))
            & (summary["target_cell_type"].astype(str) == str(target))
        ]
        if candidates.empty:
            p_value = np.nan
            neg_log10_p = np.nan
        elif "plot_p_value" in candidates.columns:
            best = candidates["plot_p_value"].astype(float).idxmin()
            p_value = float(candidates.loc[best, "p_value"])
            neg_log10_p = float(candidates.loc[best, "neg_log10_p"])
        else:
            best = candidates["p_value"].astype(float).idxmin()
            p_value = float(candidates.loc[best, "p_value"])
            neg_log10_p = float(candidates.loc[best, "neg_log10_p"])
        rows.append(
            {
                "factor": int(factor),
                "source_cell_type": annotation["source_calls"].get(int(factor), pd.NA),
                "target_cell_type": target,
                "p_value": p_value,
                "neg_log10_p": neg_log10_p,
                "rule_id": f"{int(factor)}_{target}",
            }
        )
    return pd.DataFrame(
        rows,
        columns=["factor", "source_cell_type", "target_cell_type", "p_value", "neg_log10_p", "rule_id"],
    )


def _benjamini_hochberg(values: pd.Series) -> np.ndarray:
    p = values.astype(float).to_numpy()
    out = np.full_like(p, np.nan, dtype=float)
    finite = np.isfinite(p)
    if not finite.any():
        return out
    idx = np.where(finite)[0]
    order = idx[np.argsort(p[finite])]
    ranked = p[order] * len(order) / np.arange(1, len(order) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out[order] = np.minimum(ranked, 1.0)
    return out

def cell_annotation_labels(cell_ids, annotation) -> list:
    """The label of each cell id as text, ``str(annotation.get(id, None))``:
    the text of the label, and ``"None"`` for a cell without one. For a
    Series with one entry per cell the labels are looked up in one pass
    over its index, with the same result."""
    ids = [str(c) for c in cell_ids]
    if isinstance(annotation, pd.Series) and annotation.index.is_unique:
        found = annotation.index.get_indexer(ids)
        values = annotation.to_numpy(dtype=object)
        return [str(values[i]) if i >= 0 else "None" for i in found]
    return [str(annotation.get(c, None)) for c in ids]


def source_exposure_counts(cells: pd.DataFrame, annotation, *, neighbor_k: int = 15, types=None,
                           labels=None, num_threads: int = 1):
    """Count annotated cell types among each cell's k nearest neighbor cells.

    Returns ``(counts, types)`` where counts is an ``len(cells) x len(types)``
    array aligned to the rows of ``cells``. Unannotated cells occupy space as
    neighbors but contribute no counts. ``types`` fixes the column set, so
    counts computed sample by sample (each within its own neighborhoods) can
    be stacked. ``labels`` gives the cells' labels when they were looked up
    already (:func:`cell_annotation_labels`); the neighbors are searched on
    ``num_threads`` threads, with the same result.
    """
    from . import _core

    types = list(types) if types is not None else sorted(map(str, pd.Series(annotation).dropna().unique()))
    type_index = {t: i for i, t in enumerate(types)}
    if labels is None:
        labels = cell_annotation_labels(cells["cell_id"], annotation)
    codes = [type_index.get(label, -1) for label in labels]
    raw = _core.cell_neighbor_type_counts(
        cells["x"].astype(float).tolist(),
        cells["y"].astype(float).tolist(),
        codes,
        len(types),
        int(neighbor_k),
        int(num_threads),
    )
    counts = np.asarray(raw["data"], dtype=float).reshape(raw["rows"], raw["cols"])
    return counts, types


def source_range_density(cells: pd.DataFrame, annotation, *, r_in: float = 20.0,
                         r_out: float = 60.0):
    """Annotated cell types among the cells between ``r_in`` and ``r_out``
    (micrometers) of each cell, per 1000 square micrometers of the annulus.

    Returns ``(density, types)`` with density aligned to the rows of
    ``cells``.
    """
    from . import _core

    types = sorted(map(str, pd.Series(annotation).dropna().unique()))
    type_index = {t: i for i, t in enumerate(types)}
    codes = [
        type_index.get(str(annotation.get(str(c), None)), -1)
        for c in cells["cell_id"].astype(str)
    ]
    raw = _core.cell_type_counts_within(
        cells["x"].astype(float).tolist(),
        cells["y"].astype(float).tolist(),
        codes,
        len(types),
        float(r_in),
        float(r_out),
    )
    counts = np.asarray(raw["data"], dtype=float).reshape(raw["rows"], raw["cols"])
    area = np.pi * (float(r_out) ** 2 - float(r_in) ** 2) / 1000.0
    return counts / area, types


def source_nearest_distance(cells: pd.DataFrame, annotation, *, labels=None, num_threads: int = 1):
    """Distance from every cell to the nearest cell of each annotated type.

    Returns ``(dist, types)`` with dist aligned to the rows of ``cells``;
    infinity for types with no cells. ``labels`` and ``num_threads`` as in
    :func:`source_exposure_counts`.
    """
    from . import _core

    types = sorted(map(str, pd.Series(annotation).dropna().unique()))
    type_index = {t: i for i, t in enumerate(types)}
    if labels is None:
        labels = cell_annotation_labels(cells["cell_id"], annotation)
    codes = [type_index.get(label, -1) for label in labels]
    raw = _core.cell_nearest_type_distance(
        cells["x"].astype(float).tolist(),
        cells["y"].astype(float).tolist(),
        codes,
        len(types),
        int(num_threads),
    )
    dist = np.asarray(raw["data"], dtype=float).reshape(raw["rows"], raw["cols"])
    return dist, types


def apply_native_check(
    rules: pd.DataFrame,
    fit,
    *,
    median_thresh: float = 0.1,
    expr_thresh: float = 0.05,
    outlier_min_frac: float = 0.1,
    neighbor_k: int = 15,
    cell_factors: pd.DataFrame | None = None,
    annotation=None,
    exposure=None,
) -> pd.DataFrame:
    """Flag likely-native factor/target rules using source-distant cells.

    For each rule (factor f, target T, source S), target cells with zero
    S-type cells among their nearest neighbors form the source-distant group.
    The rule is flagged ``keep=False`` when the factor persists in that group
    (median fraction above ``median_thresh``), when the distant expression is
    a cross-type outlier, when there is no positive exposure gradient, or when
    the check cannot be evaluated safely.
    """
    rules = rules.copy()
    checks = {
        "keep": [], "native_check": [], "native_distant_n": [],
        "native_exposed_n": [], "native_distant_median": [],
        "native_exposure_gradient": [], "native_distant_expr_frac": [],
    }
    if rules.empty:
        for key, values in checks.items():
            rules[key] = values
        return rules

    # The annotation, cell factors, and source exposure default to the fit's
    # own; a caller pooling several samples supplies all three, with exposure
    # computed within each sample and stacked as ``(counts, types)``.
    if annotation is None:
        annotation = getattr(getattr(fit, "dataset", None), "annotation", None)
    cells = cell_factors if cell_factors is not None else fit.cell_factors()
    if annotation is None or cells.empty:
        raise ValueError("native_check requires an annotation and cell factors")
    labels = cell_annotation_labels(cells["cell_id"], annotation)
    if exposure is not None:
        counts, types = exposure
        types = list(types)
    else:
        threads = int(getattr(getattr(fit, "dataset", None), "num_threads", 1) or 1)
        counts, types = source_exposure_counts(cells, annotation, neighbor_k=neighbor_k,
                                               labels=labels, num_threads=threads)
    cell_types = np.array(labels)
    # The cells of each type, found once for all rules.
    type_masks: dict = {}

    def cells_of(cell_type):
        mask = type_masks.get(cell_type)
        if mask is None:
            mask = type_masks[cell_type] = cell_types == cell_type
        return mask

    def factor_column(f):
        return cells[f"factor_{int(f)}_fraction"].to_numpy(dtype=float)

    for _, rule in rules.iterrows():
        target = str(rule["target_cell_type"])
        source = rule["source_cell_type"]
        record = dict(keep=True, native_check="pass", native_distant_n=np.nan,
                      native_exposed_n=np.nan, native_distant_median=np.nan,
                      native_exposure_gradient=np.nan, native_distant_expr_frac=np.nan)

        def flag(reason):
            record["keep"] = False
            record["native_check"] = reason

        if pd.isna(source) or str(source) not in types:
            flag("source_not_in_annotation")
        elif target not in types:
            flag("target_not_in_annotation")
        else:
            source_col = types.index(str(source))
            fractions = factor_column(rule["factor"])
            distant_mask = counts[:, source_col] == 0
            in_target = cells_of(target)
            distant = in_target & distant_mask
            exposed = in_target & ~distant_mask
            record["native_distant_n"] = int(distant.sum())
            record["native_exposed_n"] = int(exposed.sum())
            if distant.sum() <= 1:
                flag("no_distant_cells")
            elif exposed.sum() <= 1:
                flag("no_exposed_cells")
            else:
                fr_d = fractions[distant]
                fr_e = fractions[exposed]
                record["native_distant_median"] = float(np.median(fr_d))
                record["native_exposure_gradient"] = float(fr_e.mean() - fr_d.mean())
                record["native_distant_expr_frac"] = float((fr_d > expr_thresh).mean())
                if np.all(fr_d == 0) and np.all(fr_e == 0):
                    flag("no_expression")
                else:
                    # Cross-type outlier test on source-distant expression rates.
                    rates = []
                    for cell_type in types:
                        if cell_type == str(source):
                            continue
                        members = cells_of(cell_type) & distant_mask
                        rates.append(
                            float((fractions[members] > expr_thresh).mean())
                            if members.sum() > 1 else 0.0
                        )
                    rates = np.asarray(rates)
                    q3 = np.quantile(rates, 0.75)
                    upper = q3 + 1.5 * (q3 - np.quantile(rates, 0.25))
                    target_rate = record["native_distant_expr_frac"]
                    is_outlier = target_rate > upper and target_rate > outlier_min_frac
                    if record["native_distant_median"] > median_thresh:
                        flag("native_median")
                    elif is_outlier:
                        flag("native_outlier")
                    elif record["native_exposure_gradient"] < 0:
                        flag("no_gradient")
        for key in checks:
            checks[key].append(record[key])

    for key, values in checks.items():
        rules[key] = values
    return rules



def _dataset_threads(fit) -> int:
    """Thread count of the dataset a fit belongs to (1 when it has none)."""
    try:
        return max(1, int(fit.dataset.num_threads))
    except (AttributeError, TypeError, ValueError):
        return 1


def factor_position_stats(fit, *, member: int = -1, annotation=None) -> pd.DataFrame:
    """Positions of factor molecules within the cells of each type.

    One row per cell type and factor (one-based) under the run's own labels
    (``member=-1``) or one ensemble member's labels: ``n_molecules``, the
    share of them over the nucleus (``nuclear_fraction``), the same share
    over all molecules of the type (``type_nuclear_fraction``, with
    ``type_n_molecules``), and ``relative_distance``, the mean over the
    factor's molecules of the distance from the cell centroid divided by
    the mean distance of all molecules of the same cell. The nuclear
    shares are missing when the run has no nucleus-overlap flags. The table
    is cached in the run's ``scores`` directory per labeling and cell-type
    assignment.
    """
    from . import _core
    from .io import annotation_vectors

    if annotation is None:
        annotation = getattr(getattr(fit, "dataset", None), "annotation", None)
    cell_ids, labels = annotation_vectors(annotation)
    raw = _core.factor_position_stats(
        str(fit.run_path),
        ensemble_member=int(member),
        annotation_cell_ids=cell_ids,
        annotation_labels=labels,
        num_threads=_dataset_threads(fit),
    )
    has_nucleus = bool(raw.pop("has_overlaps_nucleus"))
    raw.pop("from_cache", None)
    frame = pd.DataFrame(raw)
    frame.attrs["has_overlaps_nucleus"] = has_nucleus
    return frame


def apply_position_check(
    rules: pd.DataFrame,
    fit,
    *,
    max_nuclear_ratio: float = 0.9,
    min_relative_distance: float = 1.0,
    min_molecules: int = 2000,
    member: int = -1,
    stats: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Flag rules whose factor molecules lie over the nucleus or toward the
    centroid of the target cells.

    Admixed molecules enter a cell across its boundary, so in the target
    type they are depleted over the nucleus and lie farther from the
    centroid than the cell's other molecules; transcripts of an
    intracellular compartment (for example transcripts retained in the
    nucleus) show the opposite. For each rule (factor f, target T), with
    the statistics of :func:`factor_position_stats` for the factor's
    molecules in cells of type T, the rule is flagged ``keep=False`` with
    the reason in ``position_check`` when

    - ``too_few_molecules``: fewer than ``min_molecules`` molecules of f
      lie in cells of type T (the position cannot be verified);
    - ``over_nucleus``: their share over the nucleus is at least
      ``max_nuclear_ratio`` times the share of all molecules of type T
      (applied only when the run has nucleus-overlap flags);
    - ``not_at_edge``: their mean distance from the cell centroid, relative
      to the mean distance of all molecules of the same cell, is at most
      ``min_relative_distance``.

    Passing rules read ``pass``. The check combines with an existing
    ``keep`` column (from the native-factor check): a rule is kept only
    when both checks keep it.
    """
    rules = rules.copy()
    columns = {
        "position_check": [], "position_n_molecules": [],
        "position_nuclear_fraction": [], "position_type_nuclear_fraction": [],
        "position_nuclear_ratio": [], "position_relative_distance": [],
    }
    if rules.empty:
        if "keep" not in rules.columns:
            rules["keep"] = []
        for key, values in columns.items():
            rules[key] = values
        return rules
    if stats is None:
        stats = factor_position_stats(fit, member=member)
    has_nucleus = bool(stats.attrs.get("has_overlaps_nucleus", stats["nuclear_fraction"].notna().any()))
    lookup = {
        (str(row.cell_type), int(row.factor)): row
        for row in stats.itertuples(index=False)
    }
    passed = []
    for _, rule in rules.iterrows():
        row = lookup.get((str(rule["target_cell_type"]), int(rule["factor"])))
        n = int(row.n_molecules) if row is not None else 0
        nf = float(row.nuclear_fraction) if row is not None else np.nan
        tnf = float(row.type_nuclear_fraction) if row is not None else np.nan
        ratio = nf / tnf if has_nucleus and np.isfinite(nf) and np.isfinite(tnf) and tnf > 0 else np.nan
        distance = float(row.relative_distance) if row is not None else np.nan
        if n < min_molecules:
            reason = "too_few_molecules"
        elif np.isfinite(ratio) and ratio >= max_nuclear_ratio:
            reason = "over_nucleus"
        elif not (distance > min_relative_distance):
            reason = "not_at_edge"
        else:
            reason = "pass"
        passed.append(reason == "pass")
        columns["position_check"].append(reason)
        columns["position_n_molecules"].append(n)
        columns["position_nuclear_fraction"].append(nf)
        columns["position_type_nuclear_fraction"].append(tnf)
        columns["position_nuclear_ratio"].append(ratio)
        columns["position_relative_distance"].append(distance)
    passed = np.asarray(passed, dtype=bool)
    if "keep" in rules.columns:
        prior = rules["keep"].fillna(True).astype(bool).to_numpy()
        rules["keep"] = prior & passed
    else:
        rules["keep"] = passed
    for key, values in columns.items():
        rules[key] = values
    return rules


def vetoed_calls_from_rules(rules: pd.DataFrame | None):
    """Removal calls rejected by the native-factor check, as a set of
    ``(factor, target_cell_type)`` pairs (the heatmap's ``remove_calls``
    format).

    A factor/target combination can carry one rule per source; the
    correction applies it as long as any rule survives, so the combination
    is vetoed only when every one of its rules is rejected. Returns ``None``
    when the table is missing, empty, or carries no ``keep`` column.
    """
    if rules is None or rules.empty or "keep" not in rules.columns:
        return None
    ids = list(zip(rules["factor"].astype(int), rules["target_cell_type"].astype(str)))
    kept = rules["keep"].isna() | (rules["keep"] == True)  # noqa: E712 - NA-safe
    surviving = {i for i, k in zip(ids, kept) if k}
    vetoed = set(ids) - surviving
    return vetoed or None
