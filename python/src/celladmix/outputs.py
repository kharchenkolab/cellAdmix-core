"""Corrections as AnnData objects.

Every correction (single sample or collection, factor-based or generative)
is written to one layout, described in docs/outputs.md and shared with the
R package's SingleCellExperiment output:

- ``X``: the corrected counts (cells x genes); ``layers["counts"]`` the
  original counts.
- ``obs``: the cell's type, its molecules before and after the correction,
  the molecules removed and their fraction (and ``sample`` for a
  collection); the generative model adds the main contaminating source with
  its fraction, the summed contamination fraction and the ambient fraction.
- ``obsm["spatial"]``: the cell coordinates. The generative model adds
  ``celladmix_contamination`` (the fitted contamination fraction of each
  cell from each source type) and ``celladmix_neighbors`` (each type's
  cells among the cell's nearest neighbors); the factor-based correction
  adds ``celladmix_factors`` (each factor's share of the cell's molecules).
- ``var``: the share of each gene's molecules removed, and for the
  generative model the type that owns the gene.
- ``uns["celladmix"]``: the method, the correction's name and its tables
  (the generative model's pairs and induced genes; the factor-based
  rules), and the association test's table with its summary when given.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
from scipy import sparse


def _align(matrix, genes, cells, to_genes, to_cells):
    """A genes x cells matrix reindexed to the given genes and cells
    (absent entries are zero)."""
    genes = pd.Index(np.asarray(genes).astype(str))
    cells = pd.Index(np.asarray(cells).astype(str))
    gi = genes.get_indexer(to_genes)
    ci = cells.get_indexer(to_cells)
    if (gi >= 0).all() and (ci >= 0).all():
        return sparse.csc_matrix(matrix)[gi][:, ci]
    m = sparse.csc_matrix(matrix).tocoo()
    gmap = pd.Series(np.arange(len(to_genes)), index=to_genes).reindex(genes).to_numpy()
    cmap = pd.Series(np.arange(len(to_cells)), index=to_cells).reindex(cells).to_numpy()
    r, c = gmap[m.row], cmap[m.col]
    ok = ~(np.isnan(r) | np.isnan(c))
    return sparse.csc_matrix((m.data[ok], (r[ok].astype(int), c[ok].astype(int))),
                             shape=(len(to_genes), len(to_cells)))


def _table(df: Optional[pd.DataFrame]) -> Optional[pd.DataFrame]:
    """A table that h5ad can store: list columns joined with "; ", other
    object columns as strings, missing strings empty, a plain index."""
    if df is None:
        return None
    out = pd.DataFrame(df).reset_index(drop=True).copy()
    for c in out.columns:
        col = out[c]
        if col.dtype == object or isinstance(col.dtype, pd.StringDtype):
            out[c] = [("; ".join(map(str, v)) if isinstance(v, (list, tuple, set, np.ndarray))
                       else "" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
                      for v in col]
    out.columns = [str(c) for c in out.columns]
    return out


def _removal_columns(counts, corrected):
    """Per cell: molecules before and after, removed, removed fraction; per
    gene: the removed share."""
    before = np.asarray(counts.sum(axis=0)).ravel()
    after = np.asarray(corrected.sum(axis=0)).ravel()
    removed = np.clip(before - after, 0.0, None)
    obs = pd.DataFrame({
        "n_molecules": before, "n_molecules_corrected": after, "n_removed": removed,
        "removed_fraction": np.divide(removed, before, out=np.zeros_like(before), where=before > 0)})
    g_before = np.asarray(counts.sum(axis=1)).ravel()
    g_after = np.asarray(corrected.sum(axis=1)).ravel()
    var = pd.DataFrame({"removed_fraction": np.divide(np.clip(g_before - g_after, 0.0, None), g_before,
                                                      out=np.zeros_like(g_before), where=g_before > 0)})
    return obs, var


def _generative_parts(correction, responses=None) -> dict:
    """The output content of a generative correction, from the model that
    made it."""
    model = getattr(correction, "_model", None)
    if model is None:
        raise ValueError("this correction carries no model; derive it with model.correct()")
    corrected, genes, cells = correction.counts()
    genes = pd.Index(np.asarray(genes).astype(str))
    cells = pd.Index(np.asarray(cells).astype(str))
    counts = _align(model._count_matrix(), model._genes, model._cells, genes, cells)
    corrected = sparse.csc_matrix(corrected)
    removal, var = _removal_columns(counts, corrected)
    removal.index = cells
    var.index = genes

    summary = correction.cell_summary().assign(cell_id=lambda d: d["cell_id"].astype(str)).set_index("cell_id")
    summary = summary.reindex(cells)
    obs = pd.DataFrame(index=cells)
    obs["cell_type"] = summary["cell_type"].to_numpy()
    if (summary["label"].astype(object) != summary["cell_type"].astype(object)).any():
        obs["label"] = summary["label"].to_numpy()
    for c in removal.columns:
        obs[c] = removal[c].to_numpy()
    comp = model._composition
    contamination = pd.DataFrame(0.0, index=cells, columns=sorted(comp["source"].unique()) if len(comp) else [])
    if len(comp):
        wide = comp.assign(cell_id=comp["cell_id"].astype(str)).pivot_table(
            index="cell_id", columns="source", values="contamination", aggfunc="sum")
        contamination.loc[:, :] = wide.reindex(index=cells, columns=contamination.columns).fillna(0.0).to_numpy()
    obs["main_source"] = summary["main_source"].to_numpy()
    obs["main_source_fraction"] = summary["main_source_fraction"].fillna(0.0).to_numpy()
    obs["contamination_fraction"] = contamination.sum(axis=1).to_numpy()
    obs["ambient_fraction"] = pd.Series(np.asarray(model._ambient_scale, dtype=float),
                                        index=pd.Index(np.asarray(model._cells).astype(str))).reindex(cells).fillna(0.0).to_numpy()

    obsm = {"celladmix_contamination": contamination}
    table = model._audit._cells_table
    xy = table.assign(cell_id=table["cell_id"].astype(str)).set_index("cell_id").reindex(cells)
    obsm["spatial"] = xy[["x", "y"]].to_numpy(dtype=float)
    obsm["celladmix_neighbors"] = model.neighbor_counts().reindex(cells).fillna(0).astype(float)

    owners = model.decisions.owners if model.decisions is not None else pd.Series(dtype=object)
    var["owner"] = pd.Series(owners, dtype=object).reindex(genes).to_numpy()
    uns = dict(method="generative", name=correction.name, retained_induced=bool(correction.retained_induced),
               pairs=model.pairs, induced=model.induced)
    _add_responses(uns, responses)
    return dict(corrected=corrected, counts=counts, genes=genes, cells=cells, obs=obs, var=var, obsm=obsm, uns=uns)


def _factor_parts(correction) -> dict:
    """The output content of a factor-based correction, from its run and the
    run it corrected."""
    import json
    from pathlib import Path
    from . import _core

    corrected, genes, cells = correction.counts()
    genes = pd.Index(np.asarray(genes).astype(str))
    cells = pd.Index(np.asarray(cells).astype(str))
    run = json.loads((Path(correction.run_path) / "run.json").read_text())
    parent = run.get("parent_run") or str(Path(correction.run_path).parent.parent)
    raw = _core.collect_counts(str(parent))
    original = sparse.csc_matrix((np.asarray(raw["data"], dtype=float), np.asarray(raw["indices"], dtype=np.int32),
                                  np.asarray(raw["indptr"], dtype=np.int64)),
                                 shape=(len(raw["genes"]), len(raw["cells"])))
    counts = _align(original, raw["genes"], raw["cells"], genes, cells)
    corrected = sparse.csc_matrix(corrected)
    removal, var = _removal_columns(counts, corrected)
    var.index = genes
    table = pd.read_parquet(Path(correction.run_path) / "cells.parquet")
    table = table.assign(cell_id=table["cell_id"].astype(str)).set_index("cell_id").reindex(cells)
    obs = pd.DataFrame(index=cells)
    if "cell_type" in table.columns:
        obs["cell_type"] = table["cell_type"].to_numpy()
    for c in removal.columns:
        obs[c] = removal[c].to_numpy()
    if "dominant_factor" in table.columns:
        obs["dominant_factor"] = table["dominant_factor"].to_numpy()
    obsm = {"spatial": table[["x", "y"]].to_numpy(dtype=float)}
    fcols = [c for c in table.columns if c.startswith("factor_") and c.endswith("_fraction")]
    if fcols:
        obsm["celladmix_factors"] = pd.DataFrame(table[fcols].to_numpy(dtype=float), index=cells,
                                                 columns=[c[: -len("_fraction")] for c in fcols]).fillna(0.0)
    uns = dict(method="factor", name=Path(correction.run_path).name,
               rules=correction.rules if isinstance(correction.rules, pd.DataFrame) else None,
               ensemble={k: v for k, v in correction.ensemble().items() if v is not None})
    return dict(corrected=corrected, counts=counts, genes=genes, cells=cells, obs=obs, var=var, obsm=obsm, uns=uns)


def _add_responses(uns, responses):
    if responses is None:
        return
    from .generative import influence_summary

    uns["responses"] = responses
    uns["influence_summary"] = influence_summary(responses)


def _parts(correction, responses=None) -> dict:
    from .generative import GenerativeCorrection
    from .correction import CellAdmixCorrection

    if isinstance(correction, GenerativeCorrection):
        return _generative_parts(correction, responses)
    if isinstance(correction, CellAdmixCorrection):
        parts = _factor_parts(correction)
        _add_responses(parts["uns"], responses)
        return parts
    raise TypeError(f"no output layout for {type(correction).__name__}")


def _collection_parts(collection_correction, responses=None) -> dict:
    """The samples' content bound into one, cells named "<sample>_<cell_id>"
    with the sample in obs; the per-sample tables stacked with a sample
    column."""
    per = {s: _parts(c) for s, c in collection_correction.corrections.items()}
    genes = per[next(iter(per))]["genes"]
    for s, p in per.items():
        if p["genes"].equals(genes):
            continue
        if set(p["genes"]) != set(genes):
            raise ValueError(f"sample {s} has a different gene panel")
        order = p["genes"].get_indexer(genes)
        p["corrected"], p["counts"] = p["corrected"][order], p["counts"][order]
        p["var"] = p["var"].reindex(genes)
        p["genes"] = genes
    cells = pd.Index(np.concatenate([[f"{s}_{c}" for c in p["cells"]] for s, p in per.items()]))
    obs = pd.concat([p["obs"].assign(sample=s) for s, p in per.items()], axis=0)
    obs.index = cells
    obs = obs[["sample"] + [c for c in obs.columns if c != "sample"]]
    obsm = {}
    for key in set().union(*[p["obsm"] for p in per.values()]):
        blocks = [p["obsm"].get(key) for p in per.values()]
        if all(isinstance(b, pd.DataFrame) for b in blocks if b is not None):
            cols = sorted(set().union(*[b.columns for b in blocks if b is not None]))
            frame = pd.concat([(b if b is not None else pd.DataFrame(index=p["cells"])).reindex(columns=cols)
                               for b, p in zip(blocks, per.values())], axis=0).fillna(0.0)
            frame.index = cells
            obsm[key] = frame
        else:
            width = max(np.shape(b)[1] for b in blocks if b is not None)
            obsm[key] = np.vstack([np.asarray(b, dtype=float) if b is not None else np.full((len(p["cells"]), width), np.nan)
                                   for b, p in zip(blocks, per.values())])
    removed_share = pd.concat([p["var"]["removed_fraction"].rename(s) for s, p in per.items()], axis=1)
    counts_by_gene = {s: np.asarray(p["counts"].sum(axis=1)).ravel() for s, p in per.items()}
    total = sum(counts_by_gene.values())
    removed = sum(removed_share[s].to_numpy() * counts_by_gene[s] for s in per)
    var = pd.DataFrame({"removed_fraction": np.divide(removed, total, out=np.zeros_like(total), where=total > 0)}, index=genes)
    for c in per[next(iter(per))]["var"].columns:
        if c != "removed_fraction":
            var[c] = per[next(iter(per))]["var"][c].to_numpy()
    first = per[next(iter(per))]["uns"]
    uns = dict(method=first["method"], name=first["name"], samples=list(per))
    for key in set().union(*[p["uns"] for p in per.values()]):
        vals = {s: p["uns"].get(key) for s, p in per.items()}
        if all(isinstance(v, pd.DataFrame) for v in vals.values() if v is not None) and \
                any(isinstance(v, pd.DataFrame) for v in vals.values()):
            uns[key] = pd.concat([v.assign(sample=s) for s, v in vals.items() if v is not None], ignore_index=True)
        elif key not in uns:
            uns[key] = {s: v for s, v in vals.items() if v is not None} if len({repr(v) for v in vals.values()}) > 1 else first.get(key)
    if isinstance(getattr(collection_correction, "rules", None), pd.DataFrame):
        uns["rules"] = collection_correction.rules
    _add_responses(uns, responses)
    return dict(corrected=sparse.hstack([p["corrected"] for p in per.values()]).tocsc(),
                counts=sparse.hstack([p["counts"] for p in per.values()]).tocsc(),
                genes=genes, cells=cells, obs=obs, var=var, obsm=obsm, uns=uns)


def _clean_uns(value):
    if isinstance(value, pd.DataFrame):
        return _table(value)
    if isinstance(value, dict):
        return {str(k): _clean_uns(v) for k, v in value.items() if v is not None}
    if isinstance(value, (list, tuple)):
        if all(isinstance(v, (int, float, np.integer, np.floating)) for v in value):
            return np.asarray(value, dtype=float)
        return [str(v) for v in value]
    if isinstance(value, (np.integer, np.floating, np.bool_)):
        return value.item()
    return value


def _clean_obs(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for c in out.columns:
        if out[c].dtype == object:
            out[c] = pd.Categorical(out[c].where(out[c].notna(), None))
    return out


def output_parts(correction, responses=None) -> dict:
    """The content of the output layout for any correction, as plain arrays
    and tables (genes x cells matrices); used by :func:`to_anndata` and
    :func:`add_to_anndata`."""
    if hasattr(correction, "corrections") and isinstance(correction.corrections, dict):
        return _collection_parts(correction, responses)
    return _parts(correction, responses)


def to_anndata(correction, responses=None, *, by_sample: bool = False):
    """The correction as an AnnData object in the package's output layout
    (see the module docstring and docs/outputs.md): the corrected counts in
    ``X``, the original counts in ``layers["counts"]``, the per-cell removal
    and the model's per-cell quantities in ``obs`` and ``obsm``, the
    per-gene removal in ``var`` and the tables in ``uns["celladmix"]``.
    ``responses``, a table from ``detect_responses()`` or a collection's
    ``responses()``, is stored with its summary. For a collection the
    samples are bound into one object (cells "<sample>_<cell_id>", the
    sample in ``obs["sample"]``), or, with ``by_sample=True``, returned as
    one object per sample in a dict."""
    import anndata as ad

    if by_sample:
        if not hasattr(correction, "corrections"):
            raise ValueError("by_sample needs a collection's correction")
        out = {}
        for s, c in correction.corrections.items():
            r = None if responses is None or "sample" not in responses.columns else \
                responses[responses["sample"] == s].drop(columns="sample")
            out[s] = to_anndata(c, r)
            out[s].obs.insert(0, "sample", s)
        return out
    parts = output_parts(correction, responses)
    adata = ad.AnnData(X=parts["corrected"].T.tocsr().astype(np.float64),
                       obs=_clean_obs(parts["obs"]), var=_clean_obs(parts["var"]))
    adata.obs_names = parts["cells"]
    adata.var_names = parts["genes"]
    adata.layers["counts"] = parts["counts"].T.tocsr().astype(np.float64)
    for key, value in parts["obsm"].items():
        adata.obsm[key] = value.astype(float) if isinstance(value, pd.DataFrame) else np.asarray(value, dtype=float)
    adata.uns["celladmix"] = _clean_uns(parts["uns"])
    return adata


def add_to_anndata(adata, correction, responses=None, *, layer: str = "celladmix_corrected",
                   prefix: str = "celladmix_", cell_ids: Optional[str] = None):
    """Add a correction to an existing AnnData object, matched by cell id
    (``obs_names``, or the ``obs`` column ``cell_ids``) and gene name: the
    corrected counts as ``layers[layer]``, the per-cell columns of the
    output layout in ``obs`` with ``prefix``, its ``obsm`` entries (except
    ``spatial``, which the object keeps) and the per-gene columns in
    ``var`` with ``prefix``, and the tables in ``uns["celladmix"]``. Cells
    and genes the correction does not cover get zeros and missing values.
    Returns the object, changed in place."""
    parts = output_parts(correction, responses)
    ids = pd.Index((adata.obs[cell_ids] if cell_ids else adata.obs_names).astype(str))
    pos = parts["cells"].get_indexer(ids)
    if not (pos >= 0).any():
        raise ValueError("no cell of the object is in the correction; pass cell_ids= to name the obs column of the ids")
    genes = pd.Index(adata.var_names.astype(str))
    matrix = _align(parts["corrected"], parts["genes"], parts["cells"], genes, ids)
    adata.layers[layer] = matrix.T.tocsr().astype(np.float64)
    obs = _clean_obs(parts["obs"].reindex(ids))
    for c in obs.columns:
        adata.obs[prefix + c] = obs[c].to_numpy()
    for key, value in parts["obsm"].items():
        if key == "spatial":
            continue
        frame = value if isinstance(value, pd.DataFrame) else pd.DataFrame(value, index=parts["cells"])
        aligned = frame.reindex(ids).fillna(0.0)
        aligned.index = adata.obs_names
        adata.obsm[key] = aligned.astype(float)
    var = parts["var"].reindex(genes)
    for c in var.columns:
        adata.var[prefix + c] = var[c].to_numpy()
    adata.uns["celladmix"] = _clean_uns(parts["uns"])
    return adata
