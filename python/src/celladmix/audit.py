"""Admixture audit: exposure-based estimates of per-cell-type-pair
admixture rates and admixed-molecule counts, and verification of
corrections against them.

The measure exploits the spatial structure of segmentation-driven admixture:
source-marker content in target cells rises with the number of source-type
neighbor cells, while unexposed target cells form an internal negative
control. See docs/audit.md for the methodology and validation.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

BIN_EDGES = [-0.5, 0.5, 1.5, 2.5, np.inf]
BIN_LABELS = ["0", "1", "2", "3+"]

# Minimum own-marker molecule count before the severe-over-removal warning
# applies (module-level so tests can lower it for small fixtures).
OWN_MARKER_WARN_MIN = 1000

# A pair's estimate is reliable when at least this many of its markers are at
# least this many times higher in the source than in the target's cells with
# no source neighbor; with fewer, the excess may be the target's own response
# on genes both types express, and the coverage scaling multiplies it.
SPECIFIC_RATIO = 3.0
MIN_SPECIFIC_MARKERS = 3


class _MatrixCounts:
    """Counts given as a sparse matrix (genes x cells), as for an audit
    built from a matrix and for a correction that exists as a matrix (the
    count-level correction of the generative model). The sums are taken
    with the matrix expressions the audit has always used, so a matrix of
    fractional values gives the same floating-point results as before."""

    def __init__(self, matrix, genes, cells):
        self._given = matrix
        self.matrix = matrix.tocsc()
        self.genes = pd.Index(genes)
        self.cells = pd.Index([str(c) for c in cells])
        self._rows = None

    def totals(self):
        # summed over the matrix as it was given; only the matrix
        # compressed by column is kept afterwards
        given, self._given = self._given, None
        return np.asarray((self.matrix if given is None else given).sum(axis=0)).ravel()

    def rows(self):
        # the same counts compressed by row, for the per-pair gene blocks
        if self._rows is None:
            self._rows = self.matrix.tocsr()
        return self._rows

    def release_rows(self):
        self._rows = None

    def gene_sums(self, cols):
        """Per gene, the sum over the cells ``cols``."""
        return np.asarray(self.matrix[:, cols].sum(axis=1)).ravel()

    def gene_block_sums(self, genes, cols):
        """Per listed gene, the sum over the cells ``cols``."""
        return _row_block_sum(self.rows(), genes, cols, axis=1)

    def set_sums(self, genes, cols):
        """Per cell of ``cols``, the sum over the listed genes (from the
        matrix compressed by row)."""
        return _row_block_sum(self.rows(), genes, cols, axis=0)

    def set_sums_by_column(self, genes, cols):
        """The same sums taken from the matrix compressed by column."""
        return np.asarray(self.matrix[genes][:, cols].sum(axis=0)).ravel()


class _CoreCounts:
    """Counts of a run or an input store held in the core
    (``_core.CellGeneCounts``, 8 bytes per nonzero entry). The audit takes
    its sums there, on the dataset's threads, and Python holds no matrix.
    The counts are whole molecules, so every sum is exact and equals the
    sum a sparse matrix of the same counts gives. ``matrix`` builds the
    sparse matrix when a step asks for it (the annotation tree, the
    association test of the generative model); the generative model is
    fitted from the handle itself."""

    def __init__(self, handle, num_threads=1, gene_name=None):
        self.handle = handle
        self.num_threads = max(1, int(num_threads or 1))
        # (the count accessor of a fit names its gene index)
        self.genes = pd.Index(handle.genes(), name=gene_name)
        self.cells = pd.Index([str(c) for c in handle.cells()])
        self._matrix = None

    def build_matrix(self):
        """The counts as a new sparse matrix (genes x cells), not kept."""
        from scipy import sparse

        if self._matrix is not None:
            return self._matrix
        raw = self.handle.to_arrays()
        return sparse.csc_matrix(
            (raw["data"], raw["indices"], raw["indptr"]),
            shape=(len(self.genes), len(self.cells)))

    @property
    def matrix(self):
        if self._matrix is None:
            self._matrix = self.build_matrix()
        return self._matrix

    def totals(self):
        return self.handle.totals(self.num_threads)

    def rows(self):
        return None

    def release_rows(self):
        pass

    # Cells and genes are given to the sums as arrays of positions of any
    # integer width; the core refuses a boolean mask and a position outside
    # the counts.
    def gene_sums(self, cols):
        return self.handle.gene_sums(np.asarray(cols), self.num_threads)

    def gene_block_sums(self, genes, cols):
        # (the sums of all genes come from the same pass over the entries
        # of the cells as the sums of a few would)
        return self.gene_sums(cols)[np.asarray(genes, dtype=int)]

    def set_sums(self, genes, cols):
        return self.handle.set_sums(np.asarray(genes), np.asarray(cols), self.num_threads)

    set_sums_by_column = set_sums


def _gene_sums(counts, cols):
    """Per gene, the sum over the cells ``cols`` of counts held in either
    form or given as a sparse matrix (genes x cells)."""
    if isinstance(counts, (_MatrixCounts, _CoreCounts)):
        return counts.gene_sums(cols)
    return np.asarray(counts[:, cols].sum(axis=1)).ravel()


def _pseudobulk_cols(counts, cols, scale=1e6):
    """Counts per million over the cells at the positions ``cols`` of counts
    held in either form."""
    if not len(cols):
        return np.full(len(counts.genes), np.nan)
    sums = counts.gene_sums(cols)
    return sums / max(sums.sum(), 1) * scale


def _pseudobulk(counts, cell_index, cells, scale=1e6):
    cols = cell_index.get_indexer(cells)
    cols = cols[cols >= 0]
    if not len(cols):
        n_genes = len(counts.genes) if isinstance(counts, (_MatrixCounts, _CoreCounts)) else counts.shape[0]
        return np.full(n_genes, np.nan)
    sums = _gene_sums(counts, cols)
    return sums / max(sums.sum(), 1) * scale


def _row_block_sum(rows_matrix, rows, cols, axis):
    """Sum of the ``rows`` x ``cols`` block of a matrix compressed by row,
    along ``axis``. Taking the rows first costs the rows' nonzeros alone;
    the same block taken from a matrix compressed by column costs a pass
    over every nonzero of the matrix."""
    block = rows_matrix[np.asarray(rows, dtype=int)]
    return np.asarray(block[:, cols].sum(axis=axis)).ravel()


def _marker_pool(profiles, types, source, baseline, n_pool=20, min_source_cpm=50.0,
                 baseline_floor=20.0):
    top = np.array(types)[np.argmax(profiles, axis=1)]
    s_idx = types.index(source)
    ok = (top == source) & (profiles[:, s_idx] >= min_source_cpm)
    cand = np.flatnonzero(ok)
    contrast = profiles[cand, s_idx] / np.maximum(baseline[cand], baseline_floor)
    order = np.lexsort((-profiles[cand, s_idx], -contrast))
    return cand[order][:n_pool]


def _bin_rates(marker_counts, totals, bins):
    from scipy import stats as sps

    rows = []
    for b in BIN_LABELS:
        mask = bins == b
        m = float(marker_counts[mask].sum())
        M = max(float(totals[mask].sum()), 1.0)
        rows.append(dict(bin=b, markers=m, totals=M, n_cells=int(mask.sum()),
            rate=m / M,
            rate_lo=sps.gamma.ppf(0.025, max(m, 1e-9)) / M,
            rate_hi=sps.gamma.ppf(0.975, m + 1) / M))
    return pd.DataFrame(rows)


def _excess(rates):
    from scipy import stats as sps

    r0 = float(rates.loc[rates["bin"] == "0", "rate"].iloc[0])
    exposed = rates[rates["bin"] != "0"]
    excess = float((np.maximum(exposed["rate"] - r0, 0) * exposed["totals"]).sum())
    expected = r0 * float(exposed["totals"].sum())
    m = float(exposed["markers"].sum())
    p = 1.0 if (expected <= 0 or m <= expected) else float(
        sps.poisson.sf(m - 1, expected))
    return excess, p


def _power(rates_before, rates_after):
    r0b = float(rates_before.loc[rates_before["bin"] == "0", "rate"].iloc[0])
    r0a = float(rates_after.loc[rates_after["bin"] == "0", "rate"].iloc[0])
    eb = np.maximum(rates_before.loc[rates_before["bin"] != "0", "rate"] - r0b, 0) \
        * rates_before.loc[rates_before["bin"] != "0", "totals"]
    ea = np.maximum(rates_after.loc[rates_after["bin"] != "0", "rate"] - r0a, 0) \
        * rates_before.loc[rates_before["bin"] != "0", "totals"]
    return np.nan if eb.sum() <= 0 else 1 - float(ea.sum()) / float(eb.sum())


def _pava_dec(y, w):
    """Weighted monotone-decreasing fit (pool-adjacent violators):
    stabilizes each rung's estimate with the whole ladder, without
    extrapolating beyond it."""
    val = list(map(float, y))
    wt = list(map(float, w))
    idx = [[i] for i in range(len(val))]
    i = 0
    while i < len(val) - 1:
        if val[i] < val[i + 1] - 1e-15:
            mw = wt[i] + wt[i + 1]
            mv = (val[i] * wt[i] + val[i + 1] * wt[i + 1]) / mw
            val[i], wt[i] = mv, mw
            idx[i].extend(idx[i + 1])
            del val[i + 1], wt[i + 1], idx[i + 1]
            i = max(0, i - 1)
        else:
            i += 1
    out = np.empty(sum(len(g) for g in idx))
    for j, group in enumerate(idx):
        for g in group:
            out[g] = val[j]
    return out


def _reference_rate(marker_counts, totals, zero_by_K, min_tail_totals=2e4):
    """Ambient reference: the pooled panel rate among target cells with zero
    source-type cells among their K nearest neighbor cells, for the largest
    K that retains enough reference molecules.

    A cell with zero source neighbors among its 15 nearest can still sit in
    source-rich surroundings - including source cells above or below the
    section plane - and carry their material; requiring zero source cells
    among progressively more neighbors selects cells in progressively
    source-free surroundings while spanning only a ~100 um lateral radius,
    so the comparison never leaves the local tissue neighborhood.
    ``zero_by_K``: ordered mapping of label -> boolean mask over the target
    cells, ascending in K; the first entry is the base exposure definition.
    """
    labels = list(zero_by_K)
    m_k = np.array([float(marker_counts[z].sum()) for z in zero_by_K.values()])
    M_k = np.array([float(totals[z].sum()) for z in zero_by_K.values()])
    rate_k = m_k / np.maximum(M_k, 1.0)
    # Monotone fit across all rungs; the reference is the fitted value at
    # the deepest well-populated rung - every rung contributes, nothing
    # beyond the measured ladder is assumed.
    fitted = _pava_dec(rate_k, np.maximum(M_k, 1.0))
    pooled = float(rate_k[0])
    ok = np.flatnonzero(M_k >= min_tail_totals)
    pick = int(ok.max()) if len(ok) else 0
    return (min(float(fitted[pick]), pooled), labels[pick], pooled,
            fitted)


def _reference_trend(d):
    lad = d["ref_ladder"]
    K = int(d["reference_kind"][1:])
    idx = lad.index[lad["K"] == K]
    if not len(idx) or idx[0] == 0:
        return np.nan
    prev = lad["rate_fitted"].iloc[idx[0] - 1]
    return float((prev - lad["rate_fitted"].iloc[idx[0]]) / max(prev, 1e-12))


def _excess_vs_ref(rates, ref_rate):
    """Leakage above an external reference rate, summed over all exposure
    bins - including the unexposed bin, whose content above the ambient
    reference is contamination from unobserved (out-of-section) neighbors."""
    return float((np.maximum(rates["rate"] - ref_rate, 0) * rates["totals"]).sum())


def _interface_profile(counts, s_cols, dist_T, radii=(30.0, 100.0, np.inf),
                       min_molecules=3e4):
    """Expression profile of the source cells that actually border the
    target type. Cell states are not uniform across a tissue: source cells
    at an interface can express activation genes several-fold above the
    source average, and material transferred from them carries that
    elevated share. Measuring transfer proportionality against the
    interface-local profile keeps such genes attributed to transfer;
    against the global profile they would look induced in the target. The
    radius widens when the near subset carries too few molecules."""
    s_cols = np.asarray(s_cols)
    d = np.nan_to_num(np.asarray(dist_T, dtype=float), nan=np.inf)
    for r in radii:
        sel = s_cols[d <= r]
        if not len(sel):
            continue
        cnt = np.asarray(_gene_sums(counts, sel), dtype=float).ravel()
        if cnt.sum() >= min_molecules or not np.isfinite(r):
            return cnt / max(cnt.sum(), 1.0)
    cnt = np.asarray(_gene_sums(counts, s_cols), dtype=float).ravel()
    return cnt / max(cnt.sum(), 1.0)


def _screen_panel(counts, totals, candidates, cols_exposed, cols_unexposed,
                  source_profile, n_pool=20, z_min=8.0,
                  excess_min=50.0, profile_cv=0.15):
    """Exclude likely induced genes from the marker panel.

    A gene whose exposure-linked excess in target cells is
    disproportionate to the interface-local source profile is more likely
    induced by proximity than transferred; it is excluded and the panel is
    filled from the remaining candidates in rank order. The proportional
    expectation is a regression of per-gene excess on the profile, each
    gene weighted by the variance of its count expected under the
    regression (a weight from the observed count would favor the genes
    that fall below the proportion), and the residual is standardized by
    counting noise plus a
    multiplicative profile-uncertainty term - without the latter, a small
    relative deviation on a large transfer channel reaches an arbitrary
    significance simply because the channel is large.
    """
    empty_stats = pd.DataFrame(columns=["gene", "excess", "expected",
                                        "fold", "z"])
    gset = np.asarray(list(candidates), dtype=int)
    t_exp = float(totals[cols_exposed].sum())
    t_un = float(totals[cols_unexposed].sum())
    if t_exp <= 0 or t_un <= 0 or not len(gset):
        return (np.asarray(candidates[:n_pool]), np.array([], dtype=int),
                empty_stats)
    if isinstance(counts, (_MatrixCounts, _CoreCounts)):
        m_exp = counts.gene_block_sums(gset, cols_exposed)
        m_un = counts.gene_block_sums(gset, cols_unexposed)
    else:  # a sparse matrix compressed by row
        m_exp = _row_block_sum(counts, gset, cols_exposed, axis=1)
        m_un = _row_block_sum(counts, gset, cols_unexposed, axis=1)
    excess = m_exp - m_un / t_un * t_exp
    var_count = m_exp + (t_exp / t_un) ** 2 * m_un + 1
    psi = np.maximum(source_profile[gset], 0.0)
    ratio = t_exp / t_un
    reference = (ratio + ratio ** 2) * m_un + 1
    slope = max(float(excess.sum()) / max(float(psi.sum()), 1e-12), 0.0)
    for _ in range(10):
        w = 1.0 / (reference + slope * psi)
        slope = max(float((w * excess * psi).sum())
                    / max(float((w * psi * psi).sum()), 1e-12), 0.0)
    expected = slope * psi
    z = (excess - expected) / np.sqrt(var_count + (profile_cv * expected) ** 2)
    sel = (z > z_min) & (excess > excess_min)
    flagged = gset[sel]
    stats = pd.DataFrame(dict(gene=flagged, excess=excess[sel],
        expected=expected[sel], fold=excess[sel] / np.maximum(expected[sel], 1e-9),
        z=z[sel]))
    pool = [g for g in gset.tolist() if g not in set(flagged.tolist())]
    return np.asarray(pool[:n_pool]), flagged, stats


class CellAdmixAudit:
    """Per-cell-type-pair admixture estimates and cleanup verification."""

    def __init__(self, counts, cells, annotation, *, neighbor_k=15, n_pool=20,
                 q_thresh=0.01, min_excess=200, min_target_cells=200,
                 min_reference_cells=100):
        """Build the audit from its actual inputs: counts as
        ``(matrix, genes, cell_ids)``, a cell table with ``cell_id``/``x``/
        ``y`` columns, and a cell-type annotation. No factorization is
        involved; ``from_fit`` and ``from_dataset`` construct these from
        the respective objects, with the counts held in the core instead
        of a matrix."""
        from ._score_utils import (
            cell_annotation_labels, source_exposure_counts, source_nearest_distance)

        if annotation is None:
            raise ValueError("audit_admixture requires a cell-type annotation")
        self.params = dict(neighbor_k=neighbor_k, n_pool=n_pool,
            q_thresh=q_thresh, min_excess=min_excess)
        self._default_init = "clusters"
        self._cells_table = cells
        if not isinstance(counts, (_CoreCounts, _MatrixCounts)):
            counts = _MatrixCounts(*counts)
        self._counts = counts
        self._genes = counts.genes
        self._cells = counts.cells
        self._totals = counts.totals()
        # The neighbors of the cells are searched on the threads of the
        # counts (those of the dataset for an audit of a fit or a dataset).
        threads = int(getattr(counts, "num_threads", 1) or 1)
        # Each cell's label is looked up once, for the exposure counts at
        # every neighborhood size, the nearest distances and the type table.
        ids = cells["cell_id"].astype(str)
        labels = cell_annotation_labels(ids, annotation)
        exp_counts, types = source_exposure_counts(cells, annotation,
            neighbor_k=neighbor_k, labels=labels, num_threads=threads)
        # Exposure at growing neighborhood sizes, used only to pick each
        # pair's reference cells (zero source neighbors among the K nearest).
        ladder_K = sorted({int(neighbor_k), 30, 60, 120, 240})
        ladder_K = [K for K in ladder_K if K >= int(neighbor_k)]
        expo_ladder = {}
        for K in ladder_K:
            expo_ladder[f"k{K}"] = exp_counts if K == int(neighbor_k) else source_exposure_counts(
                cells, annotation, neighbor_k=K, labels=labels, num_threads=threads)[0]
        ctypes = pd.Series(labels, index=ids)
        self._types = list(types)
        # Distance from every cell to the nearest cell of each type, for
        # selecting the interface-local source cells of each pair's screen.
        near_dist, near_types = source_nearest_distance(cells, annotation, labels=labels,
                                                       num_threads=threads)
        near_col = {t: i for i, t in enumerate(near_types)}
        # Per type: the rows of the cell table that are of the type and have
        # counts, and their positions among the cells of the counts.
        label_array = np.asarray(labels, dtype=object)
        col_of_row = self._cells.get_indexer(ids)
        type_rows = {t: np.flatnonzero((label_array == t) & (col_of_row >= 0)) for t in types}
        type_cols = {t: col_of_row[rows] for t, rows in type_rows.items()}
        profiles = np.column_stack([
            _pseudobulk_cols(counts, type_cols[t]) for t in types])
        self._profiles = profiles
        top = np.array(types)[np.argmax(profiles, axis=1)]
        self._native_markers = {}
        for ti, t in enumerate(types):
            cand = np.flatnonzero((top == t) & (profiles[:, ti] >= 200))
            others = [i for i in range(len(types)) if i != ti]
            max_other = profiles[cand][:, others].max(axis=1) if len(cand) else np.array([])
            spec = profiles[cand, ti] / np.maximum(profiles[cand, ti] + max_other, 1e-9)
            self._native_markers[t] = cand[np.argsort(-spec)][:10]
        self._ctypes = ctypes

        self._pairs = {}
        self._skipped = []
        for source in types:
            s_idx = types.index(source)
            for target in types:
                if target == source:
                    continue
                T_rows = type_rows[target]
                cols = type_cols[target]
                if len(T_rows) < min_target_cells:
                    self._skip(source, target, "few target cells", len(T_rows))
                    continue
                expo = exp_counts[T_rows, s_idx]
                if (expo == 0).sum() < min_reference_cells:
                    self._skip(source, target, "few target cells without a source neighbor",
                               len(T_rows), int((expo == 0).sum()))
                    continue
                baseline = _pseudobulk_cols(counts, cols[expo == 0])
                bins = pd.cut(expo, BIN_EDGES, labels=BIN_LABELS).astype(str)
                tot = self._totals[cols]
                candidates = _marker_pool(profiles, self._types, source,
                    np.nan_to_num(baseline), n_pool=10 * n_pool)
                psi_interface = _interface_profile(counts, type_cols[source],
                    near_dist[type_rows[source], near_col[target]])
                pool, induced, induced_stats = _screen_panel(counts,
                    self._totals, list(candidates), cols[expo > 0], cols[expo == 0],
                    psi_interface, n_pool=n_pool)
                if len(pool) < 3:
                    self._skip(source, target, "fewer than 3 markers", len(T_rows),
                               int((expo == 0).sum()), len(pool))
                    continue
                strict = pool[np.nan_to_num(baseline)[pool] <
                    0.05 * profiles[pool, s_idx]]
                mk_by_cell = counts.set_sums(pool, cols)
                rates = _bin_rates(mk_by_cell, tot, bins)
                excess_gradient, p = _excess(rates)
                # The reported leakage is measured against the ambient
                # reference (zero source neighbors among the largest
                # sufficiently populated neighborhood); detection stays
                # gradient-based.
                zero_by_K = {label: cts[T_rows, s_idx] == 0
                             for label, cts in expo_ladder.items()}
                ref_rate, ref_kind, ref_unexposed, ref_fitted = _reference_rate(
                    mk_by_cell, tot, zero_by_K)
                ref_mask = zero_by_K[ref_kind]
                ref_ladder = pd.DataFrame(dict(
                    K=[int(k[1:]) for k in zero_by_K],
                    rate=[float(mk_by_cell[z].sum()) / max(float(tot[z].sum()), 1.0)
                          for z in zero_by_K.values()],
                    rate_fitted=ref_fitted,
                    totals=[float(tot[z].sum()) for z in zero_by_K.values()]))
                excess = _excess_vs_ref(rates, ref_rate)
                if len(strict) >= 2:
                    mks = counts.set_sums(strict, cols)
                    rates_strict = _bin_rates(mks, tot, bins)
                    ref_s, _, _, _ = _reference_rate(mks, tot, zero_by_K)
                    excess_strict = _excess_vs_ref(rates_strict, ref_s)
                else:
                    rates_strict, excess_strict = None, np.nan
                # marker-pool share of the source transcriptome: the
                # extrapolation factor from pool leakage to total admixture
                coverage = float(profiles[pool, s_idx].sum()) / max(
                    float(profiles[:, s_idx].sum()), 1e-9)
                self._pairs[(source, target)] = dict(
                    source=source, target=target, cols=cols, bins=bins,
                    ref_mask=ref_mask, ref_ladder=ref_ladder,
                    pool=pool, strict=strict, induced=induced,
                    induced_stats=induced_stats,
                    rates=rates, rates_strict=rates_strict,
                    excess=excess, excess_gradient=excess_gradient, p=p,
                    reference_rate=ref_rate, reference_kind=ref_kind,
                    reference_rate_unexposed=ref_unexposed,
                    excess_strict=excess_strict, coverage=coverage,
                    target_molecules=float(tot.sum()))
        # (the counts by row are not kept: the audit is pickled with the
        # models it serves)
        counts.release_rows()
        pvals = np.array([d["p"] for d in self._pairs.values()])
        if len(pvals):
            order = np.argsort(pvals)
            q = np.empty_like(pvals)
            ranked = pvals[order] * len(pvals) / (np.arange(len(pvals)) + 1)
            q[order] = np.minimum.accumulate(ranked[::-1])[::-1]
            for d, qv in zip(self._pairs.values(), q):
                d["q"] = float(qv)
                d["detected"] = (qv < q_thresh
                    and d["excess_gradient"] >= min_excess)
        induced_all = sorted({int(g) for d in self._pairs.values()
                              for g in d["induced"]})
        if induced_all:
            names = [str(self._genes[g]) for g in induced_all[:8]]
            print(f"Excluded {len(induced_all)} likely induced gene"
                  f"{'s' if len(induced_all) > 1 else ''} from marker panels "
                  "(exposure-linked excess far above the source-profile "
                  f"expectation): {', '.join(names)}")

    # ---- tables ----
    def pairs(self, detected_only=False):
        rows = []
        for d in self._pairs.values():
            exposed = d["cols"][np.asarray(d["bins"]) != "0"]
            rows.append(dict(source=d["source"], target=d["target"],
                rate=d["excess"] / (d["coverage"] * max(d["target_molecules"], 1)),
                admixed_molecules=round(d["excess"] / d["coverage"]),
                excess=round(d["excess"]),
                excess_strict=None if np.isnan(d["excess_strict"]) else round(d["excess_strict"]),
                coverage=d["coverage"],
                q_value=d["q"], detected=d["detected"],
                reference_kind=d["reference_kind"],
                # ratio of the pooled unexposed rate to the ambient
                # reference: values above 1 quantify contamination from
                # out-of-section neighbors present in the unexposed cells
                reference_inflation=d["reference_rate_unexposed"]
                    / max(d["reference_rate"], 1e-12),
                # fractional decline over the ladder's final step: values
                # well above 0 mean the reference had not flattened at the
                # chosen neighborhood, so the estimate stays conservative
                reference_trend=_reference_trend(d),
                n_exposed=len(exposed), n_reference=int((np.asarray(d["bins"]) == "0").sum()),
                n_markers=len(d["pool"]), n_strict=len(d["strict"]),
                n_induced=len(d["induced"]),
                n_specific_markers=int((self._marker_ratio(d) >= SPECIFIC_RATIO).sum()),
                reliable=bool((self._marker_ratio(d) >= SPECIFIC_RATIO).sum() >= MIN_SPECIFIC_MARKERS)))
        df = pd.DataFrame(rows)
        return df[df["detected"]] if detected_only else df

    def detection_evidence(self):
        """Per estimated pair, the evidence its detection rests on: the
        marker molecules in target cells with a source neighbor, the number
        expected there at the rate of the cells without one, and the
        exposure-gradient excess, with the pair's marker pool and strict
        genes (by name). The evidence of several samples adds up to one
        pooled test (the collection's ``fit_generative``, ``detect_over``)."""
        genes = np.asarray(self._genes).astype(str)
        rows = []
        for d in self._pairs.values():
            rates = d["rates"]
            r0 = rates.loc[rates["bin"] == "0", "rate"]
            exposed = rates[rates["bin"] != "0"]
            rows.append(dict(source=d["source"], target=d["target"], detected=bool(d["detected"]),
                             markers=float(exposed["markers"].sum()),
                             expected=float(r0.iloc[0]) * float(exposed["totals"].sum()) if len(r0) else 0.0,
                             excess=float(d["excess_gradient"]),
                             pool=list(genes[d["pool"]]), strict=list(genes[d["strict"]])))
        return pd.DataFrame(rows, columns=["source", "target", "detected", "markers", "expected", "excess",
                                           "pool", "strict"])

    def _skip(self, source, target, reason, n_target, n_reference=None, n_markers=None):
        self._skipped.append(dict(source=source, target=target, reason=reason, n_target_cells=n_target,
                                  n_reference_cells=n_reference, n_markers=n_markers))

    def skipped_pairs(self):
        """The source-target pairs the audit could not estimate, with the
        reason: too few target cells, too few target cells without a source
        neighbor to measure the reference level, or fewer than three markers
        left after screening."""
        return pd.DataFrame(getattr(self, "_skipped", []), columns=[
            "source", "target", "reason", "n_target_cells", "n_reference_cells", "n_markers"])

    def _marker_ratio(self, d):
        """Each marker's rate in the source over its rate in the target's
        cells with no source neighbor (the baseline the markers were ranked
        against)."""
        if "marker_ratio" not in d:
            base_cols = d["cols"][np.asarray(d["bins"]) == "0"]
            sums = self._counts.gene_sums(base_cols)
            baseline = sums[d["pool"]] / max(float(sums.sum()), 1.0) * 1e6
            s_idx = self._types.index(d["source"])
            d["marker_ratio"] = self._profiles[d["pool"], s_idx] / np.maximum(baseline, 1e-9)
        return d["marker_ratio"]

    @classmethod
    def from_fit(cls, fit, **kwargs):
        """The audit over a fitted run's counts and cell table.

        A fit-derived audit defaults the generative model's
        expression-program initialization to this fit's factor-labeled
        molecules — the validated configuration, and the one that
        preserves the most induced biology on large panels."""
        from . import _core

        annotation = getattr(getattr(fit, "dataset", None), "annotation", None)
        if annotation is None:
            raise ValueError("audit_admixture requires a cell-type annotation")
        threads = getattr(getattr(fit, "dataset", None), "num_threads", 1) or 1
        counts = _CoreCounts(_core.run_cell_gene_counts(str(fit.run_path), int(threads)), threads,
                             gene_name="gene")
        audit = cls(counts, fit.cell_factors(), annotation, **kwargs)
        audit._default_init = fit
        return audit

    @classmethod
    def from_dataset(cls, dataset, **kwargs):
        """The audit straight from the dataset's input store — no
        factorization of any kind is run or required."""
        from . import _core

        if dataset.annotation is None:
            raise ValueError("audit_admixture requires a cell-type annotation")
        dataset.ensure_store(materialize_molecules=False, verbose=False)
        handle = _core.store_cell_gene_counts(str(dataset.store_dir))
        table = pd.DataFrame(dict(cell_id=handle.cells(), x=handle.cell_x(), y=handle.cell_y()))
        counts = _CoreCounts(handle, getattr(dataset, "num_threads", 1) or 1)
        return cls(counts, table, dataset.annotation, **kwargs)

    def fit_generative(self, **kwargs):
        """Fit the generative admixture model on the detected pairs.

        Decomposes each target cell's counts into own expression,
        per-source contamination, ambient background, and induced
        expression; see docs/generative.md. The returned model exposes
        the per-cell decomposition and the retained induced genes, and
        derives corrections via ``model.correct()``. The ``init``
        argument selects the expression-program initialization (an NMF
        fit, ``"clusters"``, ``"pseudobulk"``, or explicit profiles).
        With ``verbose=True`` (the default) the fit prints timestamped
        progress lines to standard output: its stages, and per target
        type the dose prior, the expectation-maximization passes with
        their log-likelihood, and the molecules attributed to
        contamination.
        """
        from .generative import fit_generative

        return fit_generative(self, **kwargs)

    def correct_generative(self, **kwargs):
        """Fit the generative model and derive its correction in one call.

        Equivalent to ``fit_generative(...).correct()``; the fitted model's
        decomposition is discarded. Returns a correction object accepted
        by ``evaluate``.
        """
        from .generative import correct_generative

        return correct_generative(self, **kwargs)

    def markers(self, source, target):
        d = self._pair(source, target)
        stats = d["induced_stats"].copy()
        if len(stats):
            stats["gene"] = self._genes[stats["gene"].to_numpy(dtype=int)]
        return dict(pool=list(self._genes[d["pool"]]),
            strict=list(self._genes[d["strict"]]),
            induced=list(self._genes[d["induced"]]),
            induced_stats=stats)

    def _pair(self, source, target):
        d = self._pairs.get((source, target))
        if d is None:
            raise KeyError(f"No audited pair {source} -> {target}")
        return d

    # ---- plots ----
    def plot_map(self, value="rate", detected_only=True, ax=None):
        import matplotlib.pyplot as plt

        df = self.pairs(detected_only=detected_only)
        if df.empty:
            raise ValueError("No detected admixture pairs")
        sources = sorted(df["source"].unique())
        targets = sorted(df["target"].unique())
        grid = np.full((len(sources), len(targets)), np.nan)
        unreliable = np.zeros(grid.shape, dtype=bool)
        text = {}
        for _, r in df.iterrows():
            i, j = sources.index(r["source"]), targets.index(r["target"])
            unreliable[i, j] = not bool(r.get("reliable", True))
            if value == "rate":
                grid[i, j] = 100 * r["rate"]
                text[(i, j)] = f"{100 * r['rate']:.1f}"
            else:
                grid[i, j] = r["admixed_molecules"]
                text[(i, j)] = (f"{r['admixed_molecules']/1000:.0f}k"
                    if r["admixed_molecules"] >= 1000
                    else f"{int(r['admixed_molecules'])}")
        if ax is None:
            _, ax = plt.subplots(figsize=(6.5, 5))
        im = ax.imshow(np.where(unreliable, np.nan, grid), cmap="Oranges", aspect="auto",
                       vmin=np.nanmin(grid), vmax=np.nanmax(grid))
        _outline_cells(ax, grid, unreliable, im)
        for (i, j), t in text.items():
            ax.text(j, i, t, ha="center", va="center", fontsize=8)
        ax.set_xticks(range(len(targets)), targets, rotation=40, ha="right")
        ax.set_yticks(range(len(sources)), sources)
        ax.set_xlabel("target cell type")
        ax.set_ylabel("source cell type")
        ax.set_title("Estimated admixture by cell-type pair\n"
            + ("estimated admixture rate: % of the target type's molecules"
               if value == "rate" else "cell text: estimated admixed molecules"),
            fontsize=10)
        if unreliable.any():
            ax.text(0, -0.02, _UNRELIABLE_NOTE, transform=ax.transAxes, ha="left", va="top",
                    fontsize=7, color="#555555")
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("grey")
        plt.colorbar(im, ax=ax, fraction=0.04,
            label="% of target-type molecules" if value == "rate"
            else "admixed molecules")
        return ax

    @property
    def _matrix(self):
        """The counts as a sparse matrix (genes x cells). An audit of a fit
        or a dataset holds its counts in the core and builds the matrix
        only when a step asks for it."""
        return self._counts.matrix

    def __getstate__(self):
        # A stored audit carries its counts as a matrix: the counts held in
        # the core belong to the process. The matrix is built for the stored
        # state only; the audit itself keeps holding its counts in the core.
        state = dict(self.__dict__)
        counts = state.get("_counts")
        if isinstance(counts, _CoreCounts):
            stored = _MatrixCounts(counts.build_matrix(), counts.genes, counts.cells)
            stored._given = None
            state["_counts"] = stored
        return state

    def __setstate__(self, state):
        # An audit stored before its counts were held apart from it carries
        # the matrix itself (``_matrix``), which is wrapped here.
        state = dict(state)
        if "_counts" not in state and "_matrix" in state:
            stored = _MatrixCounts(state.pop("_matrix"), state["_genes"], state["_cells"])
            stored._given = None
            state["_counts"] = stored
        self.__dict__.update(state)

    def _counts_after(self, correction):
        """The counts after ``correction`` in the audit's gene and cell
        order: the counts of its run held in the core when the audit's own
        counts are and the correction is stored as a run of the same genes
        and cells, and its aligned matrix otherwise."""
        own = self._counts
        collect = getattr(correction, "_cell_gene_counts", None)
        if isinstance(own, _CoreCounts) and collect is not None:
            after = _CoreCounts(collect(own.num_threads), own.num_threads)
            if after.genes.equals(self._genes) and after.cells.equals(self._cells):
                return after
        after, genes, cells = correction.counts()
        after = _align_counts(after, pd.Index(genes),
            pd.Index([str(c) for c in cells]), self._genes, self._cells)
        return _MatrixCounts(after, self._genes, self._cells)

    def _state_rates(self, counts, source=None, target=None, strict=True):
        if source is None:
            # Pool each pair's excess over its own ambient reference.
            # Pooling raw rates would mix pairs with very different
            # baselines, and the shifting pair composition across bins can
            # then produce spurious non-monotone curves (Simpson's paradox).
            excess = np.zeros(len(BIN_LABELS))
            var_tot = np.zeros(len(BIN_LABELS))
            totals = np.zeros(len(BIN_LABELS))
            n_pairs = 0
            for d in self._pairs.values():
                if not d["detected"]:
                    continue
                n_pairs += 1
                genes = d["strict"] if strict and len(d["strict"]) >= 2 else d["pool"]
                mk = counts.set_sums_by_column(genes, d["cols"])
                rates = _bin_rates(mk, self._totals[d["cols"]], np.asarray(d["bins"]))
                # each pair's excess over its own ambient reference, so the
                # zero-neighbor bin shows its structured contamination too
                m_ref = float(mk[d["ref_mask"]].sum())
                M_ref = max(float(self._totals[d["cols"]][d["ref_mask"]].sum()), 1.0)
                r_ref = m_ref / M_ref
                for bi, b in enumerate(BIN_LABELS):
                    row = rates[rates["bin"] == b].iloc[0]
                    excess[bi] += max(row["rate"] - r_ref, 0.0) * row["totals"]
                    var_tot[bi] += row["markers"] + (row["totals"] / M_ref) ** 2 * m_ref
                    totals[bi] += row["totals"]
            if n_pairs == 0:
                raise ValueError("No detected pairs to pool")
            sd = np.sqrt(var_tot)
            denom = np.maximum(totals, 1.0)
            return pd.DataFrame(dict(bin=BIN_LABELS,
                rate=excess / denom,
                rate_lo=np.maximum(excess - 1.96 * sd, 0.0) / denom,
                rate_hi=(excess + 1.96 * sd) / denom))
        d = self._pair(source, target)
        genes = d["strict"] if strict and len(d["strict"]) >= 2 else d["pool"]
        mk = counts.set_sums_by_column(genes, d["cols"])
        return _bin_rates(mk, self._totals[d["cols"]], np.asarray(d["bins"]))

    def plot_annotation_tree(self, annotation=None, *, levels=None, **kwargs):
        """The audit's cell types (or the labels of ``annotation``, for
        instance the finer labels of a two-level fit) arranged by the
        distance between their pooled expression profiles, with the sets
        of labels the admixture model cannot tell apart; ``levels`` names
        coarser annotations of the same cells drawn as strips. See
        :func:`celladmix.plotting.plot_annotation_tree`."""
        from .plotting import plot_annotation_tree

        if annotation is None:
            annotation = self._ctypes[self._ctypes != "None"]
        return plot_annotation_tree((self._matrix, self._genes, self._cells), annotation,
                                    levels=levels, **kwargs)

    def exposure(self, source=None, target=None, correction=None, strict=True) -> pd.DataFrame:
        """The table drawn by ``plot_exposure()``: per exposure bin (source-type
        cells among the nearest neighbors), the admixture-marker rate with its
        95% interval, before and, given a correction, after it. Without a pair
        the rates are each detected pair's excess over its own ambient
        reference, pooled; for one pair they are the raw rates, with the pair's
        ambient reference rate and kind in ``reference_rate`` and
        ``reference_kind``."""
        if (source is None) != (target is None):
            raise ValueError("Provide both source and target, or neither for the cumulative view")
        states = [("before", self._counts)]
        if correction is not None:
            states.append(("after cleanup", self._counts_after(correction)))
        frames = []
        for name, mat in states:
            rates = self._state_rates(mat, source, target, strict).copy()
            rates["state"] = name
            frames.append(rates)
        df = pd.concat(frames, ignore_index=True)
        if source is not None:
            d = self._pair(source, target)
            genes = d["strict"] if strict and len(d["strict"]) >= 2 else d["pool"]
            mk0 = self._counts.set_sums_by_column(genes, d["cols"])
            df["reference_rate"] = float(mk0[d["ref_mask"]].sum()) / max(
                float(self._totals[d["cols"]][d["ref_mask"]].sum()), 1.0)
            df["reference_kind"] = d["reference_kind"]
        return df

    def plot_exposure(self, source=None, target=None, correction=None,
                      strict=True, ax=None):
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(4.6, 3.6))
        return _draw_exposure(ax, self.exposure(source, target, correction, strict),
                              pooled=source is None, source=source, target=target)

    def plot_reference(self, source, target, ax=None):
        import matplotlib.pyplot as plt

        d = self._pair(source, target)
        lad = d["ref_ladder"]
        if ax is None:
            _, ax = plt.subplots(figsize=(4.2, 3.2))
        ax.plot(lad["K"], lad["rate_fitted"] * 1e3, "-", color="0.6", zorder=1)
        chosen = [f"k{int(k)}" == d["reference_kind"] for k in lad["K"]]
        usable = lad["totals"] >= 2e4
        for i in range(len(lad)):
            ax.plot(lad["K"].iloc[i], lad["rate"].iloc[i] * 1e3,
                "o" if usable.iloc[i] else "o",
                mfc=("#c0392b" if chosen[i] else "#34495e") if usable.iloc[i]
                    else "none",
                mec="#c0392b" if chosen[i] else "#34495e", ms=6, zorder=2)
        ax.axhline(d["reference_rate"] * 1e3, ls="--", c="0.25", lw=0.9)
        ax.set_xscale("log", base=2)
        ax.set_xticks(lad["K"].tolist(), [str(int(k)) for k in lad["K"]])
        ax.set_xlabel("neighborhood size K (zero source cells among K nearest)")
        ax.set_ylabel("admixture-marker rate in reference cells\n(per 1,000 molecules)")
        ax.set_title(f"{source} → {target}: ambient reference", fontsize=10)
        return ax

    def remaining(self, corrections=None) -> pd.DataFrame:
        """The table drawn by ``plot_remaining()``: the estimated admixture of
        the dataset, as % of all molecules before any correction, uncorrected
        and after each given correction, with 95% intervals."""
        corrections = corrections or {}
        states = {"uncorrected": self._counts}
        for name, corr in corrections.items():
            states[name] = self._counts_after(corr)
        denom = max(self._totals.sum(), 1)
        ys, los, his = [], [], []
        for mat in states.values():
            tot, var = 0.0, 0.0
            for d in self._pairs.values():
                if not d["detected"]:
                    continue
                mk = mat.set_sums_by_column(d["pool"], d["cols"])
                rates = _bin_rates(mk, self._totals[d["cols"]], np.asarray(d["bins"]))
                r0 = float(rates.loc[rates["bin"] == "0", "rate"].iloc[0])
                exposed = rates[rates["bin"] != "0"]
                # extrapolate each pair's pool excess by its marker coverage
                tot += float((np.maximum(exposed["rate"] - r0, 0) *
                    exposed["totals"]).sum()) / d["coverage"]
                M_exp = float(exposed["totals"].sum())
                M_ref = max(float(rates.loc[rates["bin"] == "0", "totals"].iloc[0]), 1)
                var += (float(exposed["markers"].sum()) + (M_exp / M_ref) ** 2 *
                    float(rates.loc[rates["bin"] == "0", "markers"].iloc[0])) / \
                    d["coverage"] ** 2
            ys.append(100 * tot / denom)
            los.append(100 * max(tot - 1.96 * np.sqrt(var), 0) / denom)
            his.append(100 * (tot + 1.96 * np.sqrt(var)) / denom)
        return pd.DataFrame({"state": list(states), "estimate": ys, "lo": los, "hi": his})

    def plot_remaining(self, corrections=None, ax=None):
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(4.4, 3.4))
        return _draw_remaining(ax, self.remaining(corrections))

    # ---- verification ----
    def evaluate(self, correction, warn_uncovered=True, yardstick_min_molecules=200,
                 extra_pairs=None):
        """Verify a correction against the audit's measurements: per-pair
        cleanup sensitivity, the own-marker false-removal rate per cell
        type, and the excess yardstick (``yardstick_min_molecules`` is the
        least content a gene needs in a type to enter it). ``extra_pairs``
        (a table with source and target) adds pairs the audit estimated but
        did not detect, such as the pairs a group's correction fitted
        because other samples detected them; they are reported with
        ``detected`` false and left out of the summary."""
        after = self._counts_after(correction)
        before = self._counts
        extra = set() if extra_pairs is None else set(zip(extra_pairs["source"], extra_pairs["target"]))
        rows = []
        for d in self._pairs.values():
            if not d["detected"] and (d["source"], d["target"]) not in extra:
                continue
            cols = d["cols"]
            tot = self._totals[cols]
            mask = d["ref_mask"]

            def ref_of(counts_g):
                return float(counts_g[mask].sum()) / max(
                    float(tot[mask].sum()), 1.0)

            def power_vs_ref(genes, rates_before, ref_before):
                mk = after.set_sums(genes, cols)
                rates_a = _bin_rates(mk, tot, d["bins"])
                eb = _excess_vs_ref(rates_before, ref_before)
                ea = _excess_vs_ref(rates_a, min(ref_of(mk), ref_before))
                return np.nan if eb <= 0 else 1 - ea / eb

            sens = power_vs_ref(d["pool"], d["rates"], d["reference_rate"])
            sens_strict = np.nan
            if d["rates_strict"] is not None:
                mks_b = before.set_sums(d["strict"], cols)
                sens_strict = power_vs_ref(d["strict"], d["rates_strict"],
                    ref_of(mks_b))
            rows.append(dict(source=d["source"], target=d["target"],
                admixed_molecules=round(d["excess"] / d["coverage"]),
                excess=round(d["excess"]), sensitivity=sens,
                sensitivity_strict=sens_strict, detected=bool(d["detected"])))
        # An audit with no detected pairs evaluates to an empty table with
        # the usual columns, so downstream summaries stay well defined.
        pairs = pd.DataFrame(rows, columns=[
            "source", "target", "admixed_molecules", "excess",
            "sensitivity", "sensitivity_strict", "detected"]) if not rows else pd.DataFrame(rows)
        fr_rows = []
        for t, gene_idx in self._native_markers.items():
            tc = self._ctypes.index[self._ctypes == t]
            cols = self._cells.get_indexer(tc)
            cols = cols[cols >= 0]
            own = float(before.set_sums(gene_idx, cols).sum())
            post = float(after.set_sums(gene_idx, cols).sum())
            fr_rows.append(dict(cell_type=t, own_marker_molecules=own,
                false_removal=1 - post / max(own, 1)))
        false_removal = pd.DataFrame(fr_rows)
        yardstick_genes = self._yardstick_genes(after, yardstick_min_molecules)
        yardstick = _yardstick_by_type(yardstick_genes)
        before.release_rows()
        after.release_rows()
        severe = false_removal[(false_removal["false_removal"] > 0.25)
            & (false_removal["own_marker_molecules"] >= OWN_MARKER_WARN_MIN)]
        for _, row in severe.iterrows():
            warnings.warn(
                f"Correction removed {100 * row['false_removal']:.0f}% of "
                f"{row['cell_type']}'s own-marker molecules - severe "
                "over-removal of near-surely-genuine expression", stacklevel=2)
        if warn_uncovered and len(pairs):
            # Warn from the measured removal, not from the rule list:
            # ensemble members can remove molecules for pairs absent from
            # the primary rules, and rules can exist yet remove nothing.
            for _, r in pairs[pairs["detected"]].iterrows():
                if (np.isfinite(r["sensitivity"]) and r["sensitivity"] < 0.2
                        and r["excess"] >= self.params["min_excess"] * 5):
                    warnings.warn(
                        f"Correction removed only {100 * max(r['sensitivity'], 0):.0f}% "
                        f"of the estimated ~{r['admixed_molecules']:,} admixed "
                        f"molecules from {r['source']} into {r['target']}",
                        stacklevel=2)
        return CellAdmixCleanupReport(self, correction, pairs, false_removal,
            yardstick, yardstick_genes)

    def _yardstick_genes(self, after, min_molecules=200):
        """Per cell type and gene: the share of the gene's content in the
        type's cells that lies above its level in the type's reference
        cells for the class that sheds the gene (the audited pair's
        reference stratum, out of reach of transfer from that class), and
        the share the correction removed. A gene's shedding class is the
        other type expressing it most; genes whose shedding class has no
        audited pair into the type, or with fewer than ``min_molecules``
        molecules in it, are left out."""
        columns = ["cell_type", "gene", "shedding_type", "molecules",
                   "excess_share", "removed_share"]
        rows = []
        types = np.array(self._types)
        for ti, t in enumerate(self._types):
            pairs_in = {d["source"]: d for d in self._pairs.values()
                        if d["target"] == t}
            if not pairs_in:
                continue
            cols = next(iter(pairs_in.values()))["cols"]
            tot = self._totals[cols]
            total = float(tot.sum())
            content = self._counts.gene_sums(cols)
            kept = after.gene_sums(cols)
            others = np.array([i for i in range(len(types)) if i != ti])
            shedding = types[others[np.argmax(self._profiles[:, others], axis=1)]]
            for source, d in pairs_in.items():
                mask = np.asarray(d["ref_mask"], dtype=bool)
                far_total = float(tot[mask].sum())
                genes = np.flatnonzero((shedding == source)
                                       & (content >= min_molecules))
                if far_total <= 0 or len(genes) == 0:
                    continue
                far = self._counts.gene_sums(cols[mask])
                for g in genes:
                    expected_own = far[g] / far_total * total
                    rows.append(dict(cell_type=t, gene=str(self._genes[g]),
                        shedding_type=source, molecules=float(content[g]),
                        excess_share=float(min(max(
                            1.0 - expected_own / content[g], 0.0), 1.0)),
                        removed_share=float(1.0 - kept[g] / content[g])))
        return pd.DataFrame(rows, columns=columns)


def _yardstick_by_type(genes):
    """The excess yardstick per cell type: molecule-weighted excess and
    removed shares over the type's genes, the mean absolute deviation of
    removal from excess, and a row over all types."""
    columns = ["cell_type", "genes", "molecules", "excess_share",
               "removed_share", "deviation"]
    if not len(genes):
        return pd.DataFrame(columns=columns)
    rows = []
    groups = list(genes.groupby("cell_type")) + [("all", genes)]
    for t, d in groups:
        w = d["molecules"].to_numpy()
        rows.append(dict(cell_type=t, genes=len(d), molecules=float(w.sum()),
            excess_share=float(np.average(d["excess_share"], weights=w)),
            removed_share=float(np.average(d["removed_share"], weights=w)),
            deviation=float(np.average(
                np.abs(d["removed_share"] - d["excess_share"]), weights=w))))
    return pd.DataFrame(rows, columns=columns)


def _align_counts(matrix, genes, cells, ref_genes, ref_cells):
    """Reindex a counts matrix onto the audit's gene/cell order."""
    from scipy import sparse

    cells = pd.Index([str(c) for c in cells])
    if pd.Index(genes).equals(ref_genes) and cells.equals(ref_cells):
        return matrix.tocsc()
    gi = ref_genes.get_indexer(genes)
    ci = ref_cells.get_indexer(cells)
    g_keep = np.flatnonzero(gi >= 0)
    c_keep = np.flatnonzero(ci >= 0)
    sub = matrix.tocsc()[:, c_keep].tocsr()[g_keep].tocoo()
    return sparse.csc_matrix((sub.data, (gi[g_keep][sub.row], ci[c_keep][sub.col])),
                             shape=(len(ref_genes), len(ref_cells)))


def _draw_exposure(ax, df: pd.DataFrame, pooled: bool, source=None, target=None):
    """The exposure profile drawn by ``plot_exposure()``: the before curve, the
    after curve when present with the band between the two (the admixture the
    correction removed), 95% error bars, and for one pair its zero-neighbor and
    ambient reference lines."""
    colors = {"before": "#c0392b", "after cleanup": "#2980b9"}
    x = np.arange(len(BIN_LABELS))
    states = [s for s in ("before", "after cleanup") if s in set(df["state"])]
    curves = {s: df[df["state"] == s].set_index("bin").reindex(BIN_LABELS) for s in states}
    if "after cleanup" in curves:
        before, after = curves["before"]["rate"].to_numpy(), curves["after cleanup"]["rate"].to_numpy()
        ax.fill_between(x, np.minimum(before, after) * 1e3, np.maximum(before, after) * 1e3,
                        color="#c0392b", alpha=0.12, linewidth=0)
    for name in states:
        rates = curves[name]
        ax.errorbar(x, rates["rate"] * 1e3,
            yerr=[(rates["rate"] - rates["rate_lo"]) * 1e3, (rates["rate_hi"] - rates["rate"]) * 1e3],
            fmt="o-", ms=4, capsize=2, color=colors[name], label=name)
    if not pooled:
        ax.axhline(curves["before"]["rate"].iloc[0] * 1e3, ls=":", c="grey", lw=0.8)
        ax.axhline(float(df["reference_rate"].iloc[0]) * 1e3, ls="--", c="0.25", lw=0.9)
    ax.set_xticks(range(len(BIN_LABELS)), BIN_LABELS)
    ax.set_xlabel("source-type cells among nearest neighbors")
    ax.set_ylabel("excess admixture-marker rate over pair ambient reference\n(per 1,000 molecules)"
        if pooled else "admixture-marker rate (per 1,000 molecules)\n"
        "(dotted: zero-neighbor rate; dashed: ambient reference)")
    ax.set_title("Admixture exposure profile (pooled over detected pairs)"
        if pooled else f"{source} \u2192 {target}", fontsize=10)
    if "after cleanup" in curves:
        ax.legend(frameon=False, fontsize=8, title="shaded: admixture removed", title_fontsize=8)
    return ax


def _draw_remaining(ax, df: pd.DataFrame):
    """Bars of the estimated admixture per state (uncorrected and after each
    correction); with a ``sample`` column the states are grouped by sample."""
    states = list(dict.fromkeys(df["state"]))
    if "sample" in df.columns:
        samples = list(dict.fromkeys(df["sample"]))
        palette = ["#95a5a6", "#34495e", "#2980b9", "#8e44ad", "#e67e22"]
        width = 0.7 / len(states)
        x = np.arange(len(samples))
        for k, state in enumerate(states):
            rows = df[df["state"] == state].set_index("sample").reindex(samples)
            pos = x - 0.35 + width * (k + 0.5)
            ax.bar(pos, rows["estimate"], width=width * 0.92, color=palette[k % len(palette)],
                   alpha=0.9, label=state)
            ax.errorbar(pos, rows["estimate"],
                yerr=[rows["estimate"] - rows["lo"], rows["hi"] - rows["estimate"]],
                fmt="none", ecolor="black", capsize=2, lw=0.8)
        ax.set_xticks(x, samples, rotation=40, ha="right")
        ax.legend(frameon=False, fontsize=8)
    else:
        x = np.arange(len(states))
        ax.bar(x, df["estimate"], width=0.6, color="#34495e", alpha=0.9)
        ax.errorbar(x, df["estimate"], yerr=[df["estimate"] - df["lo"], df["hi"] - df["estimate"]],
            fmt="none", ecolor="black", capsize=3, lw=0.8)
        ax.set_xticks(x, states)
    ax.set_ylabel("estimated admixture (% of all molecules)")
    ax.set_title("Remaining admixture by correction\n"
        "estimate over detected pairs; 95% intervals", fontsize=9.5)
    return ax


def _audit_pairs(audit, detected_only: bool = True) -> pd.DataFrame:
    """An audit's pairs table, empty with the map's columns when the audit found no pair."""
    pairs = audit.pairs()
    if pairs.empty:
        return pd.DataFrame(columns=["source", "target", "rate", "admixed_molecules", "detected"])
    return pairs[pairs["detected"]] if detected_only else pairs


def _pair_grid(pairs: pd.DataFrame, value: str):
    """Sources-by-targets grid of a pairs table's rate (in percent) or molecule
    estimate, the grid of the pairs whose estimate is not reliable, and the grid
    of the pairs the sample did not detect itself."""
    sources = sorted(pairs["source"].unique())
    targets = sorted(pairs["target"].unique())
    amount = (100 * pairs["rate"] if value == "rate" else pairs["admixed_molecules"]).to_numpy(dtype=float)
    flag = lambda col: pairs[col].fillna(True).to_numpy(dtype=bool) if col in pairs.columns else np.ones(len(pairs), dtype=bool)
    grid = np.full((len(sources), len(targets)), np.nan)
    unreliable = np.zeros(grid.shape, dtype=bool)
    undetected = np.zeros(grid.shape, dtype=bool)
    for source, target, v, ok, det in zip(pairs["source"], pairs["target"], amount, flag("reliable"), flag("detected")):
        i, j = sources.index(source), targets.index(target)
        grid[i, j], unreliable[i, j], undetected[i, j] = max(v, 0.0), not ok, not det
    return grid, unreliable, undetected, sources, targets


_UNRELIABLE_NOTE = (f"outlined: fewer than {MIN_SPECIFIC_MARKERS} of the pair's markers are "
                    f"{SPECIFIC_RATIO:g} times higher in the source than in the target; the estimate is unreliable")
_UNDETECTED_NOTE = ("in parentheses: not detected in this sample, fitted because other samples of its "
                    "group detect the pair, or their pooled evidence does")


def _report_pairs(report) -> pd.DataFrame:
    """The audit's pairs a cleanup report evaluated: the detected pairs and any
    extra pairs the evaluation was given (with ``detected`` false)."""
    after = report.pairs()
    if "detected" not in after.columns:
        return _audit_pairs(report.audit)
    pairs = _audit_pairs(report.audit, detected_only=False)
    keys = set(zip(after["source"], after["target"]))
    return pairs[[k in keys for k in zip(pairs["source"], pairs["target"])]]


def _outline_cells(ax, grid, unreliable, image):
    """Draw the cells of unreliable pairs as an outline in the color of their
    value, in place of a filled cell."""
    from matplotlib.patches import Rectangle

    for i, j in zip(*np.nonzero(unreliable & ~np.isnan(grid))):
        ax.add_patch(Rectangle((j - 0.42, i - 0.42), 0.84, 0.84, fill=False, linewidth=2.2,
                               edgecolor=image.cmap(image.norm(grid[i, j]))))


def _remaining_pairs(report) -> pd.DataFrame:
    """The audit's detected pairs with rate and molecules scaled by the share of
    the exposure-linked excess the correction left; a pair whose sensitivity could
    not be measured is left unchanged."""
    before = _report_pairs(report).copy()
    after = report.pairs()
    sensitivity = after.set_index(["source", "target"])["sensitivity"] if len(after) else pd.Series(dtype=float)
    keys = pd.MultiIndex.from_arrays([before["source"], before["target"]])
    left = 1 - sensitivity.reindex(keys).clip(lower=0).fillna(0).to_numpy()
    before["rate"] = before["rate"].to_numpy() * left
    before["admixed_molecules"] = before["admixed_molecules"].to_numpy() * left
    return before


def _draw_pair_map(ax, grid, unreliable, undetected, sources, targets, value, vmax, title):
    if grid.size == 0:
        ax.text(0.5, 0.5, "No detected admixture pairs", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        ax.set_title(title, fontsize=10)
        return None
    im = ax.imshow(np.where(unreliable, np.nan, grid), cmap="Oranges", aspect="auto", vmin=0, vmax=vmax)
    _outline_cells(ax, grid, unreliable, im)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            v = grid[i, j]
            if np.isnan(v):
                continue
            text = f"{v:.1f}" if value == "rate" else (f"{v / 1000:.0f}k" if v >= 1000 else f"{v:.0f}")
            if undetected[i, j]:
                text = f"({text})"
            ax.text(j, i, text, ha="center", va="center", fontsize=7)
    ax.set_xticks(range(len(targets)), targets, rotation=40, ha="right")
    ax.set_yticks(range(len(sources)), sources)
    ax.set_xlabel("target cell type")
    ax.set_ylabel("source cell type")
    ax.set_title(title, fontsize=10)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("grey")
    return im


def _plot_pair_maps(panels, value, axes=None):
    """Admixture maps in the style of ``CellAdmixAudit.plot_map``: ``panels`` is
    a list of rows, each a list of ``(title, pairs table)``; every panel shares
    one color scale. Returns the axes array (rows x columns)."""
    import matplotlib.pyplot as plt

    grids = [[(title, *_pair_grid(pairs, value)) for title, pairs in row] for row in panels]
    filled = [grid for row in grids for _, grid, _, _, _, _ in row if grid.size]
    if not filled:
        raise ValueError("No detected admixture pairs")
    vmax = max(np.nanmax(grid) for grid in filled)
    n_rows, n_cols = len(grids), max(len(row) for row in grids)
    if axes is None:
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(6.5 * n_cols, 5.2 * n_rows),
                                 squeeze=False, layout="constrained")
    else:
        axes = np.asarray(axes).reshape(n_rows, n_cols)
        fig = axes[0, 0].figure
    image = None
    for row_axes, row in zip(axes, grids):
        for ax, (title, grid, unreliable, undetected, sources, targets) in zip(row_axes, row):
            image = _draw_pair_map(ax, grid, unreliable, undetected, sources, targets, value, vmax, title) or image
    fig.colorbar(image, ax=axes.ravel().tolist(), fraction=0.02, pad=0.02,
                 label="% of target-type molecules" if value == "rate" else "admixed molecules")
    notes = [note for note, k in ((_UNRELIABLE_NOTE, 2), (_UNDETECTED_NOTE, 3))
             if any(panel[k].any() for row in grids for panel in row)]
    if notes:
        fig.text(0.01, 0.0, "\n".join(notes), ha="left", va="bottom", fontsize=8, color="#555555")
    return axes


class CellAdmixCleanupReport:
    """Per-pair cleanup verification produced by ``audit.evaluate()``.

    ``plot_map()`` draws the audit's admixture map before the correction next
    to the admixture that remains after it, on one color scale; a pair's
    remaining admixture is its estimate times the share of its exposure-linked
    excess the correction left.
    """

    def __init__(self, audit, correction, pairs, false_removal,
                 yardstick=None, yardstick_genes=None):
        self.audit = audit
        self.correction = correction
        self._pairs = pairs
        self._false_removal = false_removal
        self._yardstick_genes = (yardstick_genes if yardstick_genes is not None
                                 else pd.DataFrame())
        self._yardstick = (yardstick if yardstick is not None
                           else _yardstick_by_type(self._yardstick_genes))

    def pairs(self):
        return self._pairs

    def false_removal(self):
        return self._false_removal

    def yardstick(self):
        """The excess yardstick per cell type and over all: for the genes
        shed into the type by its audited sources, the molecule-weighted
        share of their content above the level in the type's reference
        cells (what a correction should at least remove), the share the
        correction removed, and the mean absolute deviation between the
        two."""
        return self._yardstick

    def yardstick_genes(self):
        """The excess yardstick gene by gene (cell type, gene, shedding
        type, molecules, excess share, removed share)."""
        return self._yardstick_genes

    def summary(self):
        p, fr = self._pairs, self._false_removal
        if "detected" in p.columns:
            p = p[p["detected"].astype(bool)]
        total = p["admixed_molecules"].sum()
        removed = (p["admixed_molecules"] * p["sensitivity"].clip(lower=0)).sum()
        y = self._yardstick
        y_all = y[y["cell_type"] == "all"] if len(y) else y
        return dict(detected_pairs=len(p),
            estimated_admixed_molecules=int(total),
            leakage_removed_overall=removed / max(total, 1),
            median_pair_sensitivity=float(p["sensitivity"].median()),
            own_marker_false_removal=float(
                (fr["false_removal"] * fr["own_marker_molecules"]).sum() /
                max(fr["own_marker_molecules"].sum(), 1)),
            yardstick_excess_share=float(y_all["excess_share"].iloc[0]) if len(y_all) else float("nan"),
            yardstick_removed_share=float(y_all["removed_share"].iloc[0]) if len(y_all) else float("nan"),
            yardstick_deviation=float(y_all["deviation"].iloc[0]) if len(y_all) else float("nan"))

    def plot_map(self, value="rate", axes=None):
        """Admixture maps before and after the correction, side by side, on
        one color scale; returns the two axes."""
        return _plot_pair_maps([[("before correction", _report_pairs(self)),
                                 ("after correction", _remaining_pairs(self))]], value, axes)

    def plot_cleanup(self, ax=None):
        import matplotlib.pyplot as plt

        p = self._pairs.sort_values("admixed_molecules")
        if ax is None:
            _, ax = plt.subplots(figsize=(7, 0.22 * len(p) + 1.5))
        y = np.arange(len(p))
        ax.barh(y, p["sensitivity"].clip(lower=0), color="#34495e", alpha=0.9)
        ax.scatter(np.full(len(p), 1.06), y, s=np.sqrt(p["admixed_molecules"]) / 3,
            color="#e67e22", alpha=0.85)
        ax.set_yticks(y, [f"{s} → {t}" for s, t in zip(p["source"], p["target"])],
            fontsize=7)
        ax.set_xlim(0, 1.12)
        s = self.summary()
        ax.set_xlabel("estimated cleanup sensitivity")
        ax.set_title("Cleanup verification by cell-type pair\n"
            f"leakage removed overall: {100*s['leakage_removed_overall']:.0f}%; "
            f"own-marker false removal: {100*s['own_marker_false_removal']:.2f}%",
            fontsize=9.5)
        return ax
