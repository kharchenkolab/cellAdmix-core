"""Generative admixture model.

Decomposes each cell's counts into its own expression, contamination from
each detected source type, ambient background, and neighborhood-induced
expression. The fitted model exposes the per-cell decomposition and the
retained induced genes, and derives corrections (with or without
retaining the induced expression) without refitting. The model, its
validation, and the limits of the separation are described in
docs/generative.md. The fit runs in the C++ core; this module marshals
the audit's measurements in and wraps the results.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

# The entry positions of genes among cells (retain_responses) are taken for
# some genes at a time: one table of positions, genes by cells, holds at
# most about this many values (32 MB).
_POSITION_VALUES = 1 << 22


class GenerativeCorrection:
    """Corrected counts derived from a fitted generative model: in every
    cell and gene the count less the model's removal, never below zero.
    The correction holds the model and no matrix: its cell summary comes
    from sums over the removal held in the core, :meth:`counts` builds
    the sparse matrix of fractional counts when it is asked for, and
    :meth:`write_counts` writes the same values to a Parquet file by row
    groups without building it."""

    def __init__(self, model, genes, cells, rules, name, retained_induced,
                 cell_types=None, cell_summary=None):
        self._model = model     # the model that made the correction, for its counts, removal and outputs
        self._genes = genes
        self._cells = cells
        self.rules = rules
        self.name = name
        self.retained_induced = retained_induced
        self._cell_types = cell_types
        self._cell_summary = cell_summary

    def counts(self):
        """Corrected counts as ``(matrix, genes, cells)``, the matrix
        genes x cells with fractional values. The matrix is built at each
        call (12 bytes per nonzero count) and not kept by the correction."""
        return self._model._corrected_matrix(self.retained_induced), list(self._genes), list(self._cells)

    def write_counts(self, path, rows_per_group=1 << 20):
        """Write the corrected counts to one Parquet file by row groups,
        without building their matrix (see the model's
        :meth:`GenerativeModel.write_corrected_counts`);
        :func:`celladmix.read_corrected_counts` reads the file back.
        Returns the path."""
        return self._model.write_corrected_counts(path, retain_induced=self.retained_induced,
                                                  rows_per_group=rows_per_group)

    def cell_summary(self):
        """Molecule removal per cell, as :meth:`GenerativeModel.cell_summary`
        gives it for the removal this correction applied."""
        return self._cell_summary.copy()

    def to_anndata(self, responses=None):
        """The correction with the model's per-cell and per-gene results as
        an AnnData object; ``responses`` (a table from
        :meth:`GenerativeModel.detect_responses`) is stored with its
        summary. See :func:`celladmix.to_anndata`."""
        from .outputs import to_anndata

        return to_anndata(self, responses)

    def plot_removed_fraction(self, **kwargs):
        """The fraction of molecules this correction removed per cell, as
        :meth:`GenerativeModel.plot_removed_fraction` draws it."""
        from .plotting import plot_removed_fraction

        return plot_removed_fraction(self._cell_summary, **kwargs)

    def cell_state_umap(self, *, annotation=None, cells_max=5000,
                        min_molecules=10, min_genes=5, n_variable_genes=1000,
                        pca_dims=30, graph_k=15, umap_neighbors=15,
                        umap_epochs=200, normalization_scale=5000.0, seed=1,
                        num_threads=1):
        """Cell-state UMAP of the corrected counts, matching the other
        corrections' ``cell_state_umap``."""
        from . import _core
        from .state import clustering_result_to_frame

        m = self.counts()[0].tocsc()
        result = _core.cluster_counts_matrix(
            indptr=m.indptr.tolist(), indices=m.indices.tolist(),
            values=m.data.astype(float).tolist(),
            genes=[str(g) for g in self._genes],
            cells=[str(c) for c in self._cells],
            min_molecules=min_molecules, min_genes=min_genes,
            cells_max=int(cells_max), n_variable_genes=n_variable_genes,
            pca_dims=pca_dims, graph_k=graph_k,
            umap_neighbors=umap_neighbors, umap_epochs=umap_epochs,
            num_threads=int(num_threads),
            normalization_scale=normalization_scale, seed=int(seed))
        if annotation is None:
            annotation = self._cell_types
        return clustering_result_to_frame(result, annotation=annotation)


class GenerativeDecisions:
    """The decisions of a generative fit that several samples of one tissue
    share when they are fitted alike: the pairs with their marker pool and
    strict genes (``pairs``: ``source``, ``target``, ``pool``, ``strict``,
    each gene set a list of gene names, and ``samples``, the samples whose
    own audit detected the pair), the owner of every gene at the ownership
    level (``owners``: a Series from gene name to label) and the genes
    granted to each pair's induced term (``induced``: ``source``,
    ``target``, ``gene``, ``samples``). A fitted model carries the decisions
    it used as ``model.decisions``; :func:`pool_decisions` makes one set
    from several models, and ``fit_generative(audit, decisions=...)`` fits
    a sample with it: the pairs are fitted wherever both types exist, the
    owners replace the fit's own ownership for the genes they name, and
    the granted genes keep in each pair the part of their excess the
    transfer profile does not explain, as genes the pair's own screen
    selects do. The amounts (doses, per-cell fractions) stay the sample's
    own, and so do the source profiles unless the set carries them
    (``profiles``: a dict from (source, target) to a Series of gene shares,
    the pair's fitted profile pooled over the samples, which
    ``pool_decisions(..., profiles=True)`` adds): a pair with a profile is
    fitted with it in every round in place of the profile measured on the
    sample's bordering cells."""

    def __init__(self, pairs, owners, induced, profiles=None, owners2=None):
        self.pairs = pairs.reset_index(drop=True)
        self.owners = pd.Series(owners, dtype=object)
        self.owners.index = self.owners.index.astype(str)
        # the second owner of a contested gene (None for the rest)
        self.owners2 = pd.Series(owners2, dtype=object) if owners2 is not None else \
            pd.Series([None] * len(self.owners), index=self.owners.index, dtype=object)
        self.owners2.index = self.owners2.index.astype(str)
        self.induced = induced.reset_index(drop=True)
        self.profiles = dict(profiles or {})

    def __repr__(self) -> str:
        return (f"GenerativeDecisions(pairs={len(self.pairs)}, owned_genes={int(self.owners.notna().sum())}, "
                f"contested={int(self.owners2.notna().sum())}, induced_grants={len(self.induced)}, "
                f"profiles={len(self.profiles)})")

    def contested(self) -> pd.DataFrame:
        """The genes owned by two groups (``gene``, ``owner``, ``co_owner``):
        untouchable in both."""
        both = self.owners2.notna()
        return pd.DataFrame(dict(gene=self.owners.index[both], owner=self.owners[both].to_numpy(),
                                 co_owner=self.owners2[both].to_numpy())).reset_index(drop=True)

    def summary(self) -> pd.DataFrame:
        """One row per decision kind with the number of decisions and, for
        the pairs and the grants, how many rest on one sample only."""
        n_pairs = len(self.pairs)
        n_grants = len(self.induced)
        one = lambda df: int((df["samples"].map(len) == 1).sum()) if "samples" in df.columns and len(df) else 0
        return pd.DataFrame([
            dict(decision="pairs", n=n_pairs, from_one_sample=one(self.pairs)),
            dict(decision="owned genes", n=int(self.owners.notna().sum()), from_one_sample=0),
            dict(decision="contested genes", n=int(self.owners2.notna().sum()), from_one_sample=0),
            dict(decision="induced grants", n=n_grants, from_one_sample=one(self.induced))])


def pool_decisions(models, *, profiles: bool = False, owner_margin=1.0, quorum: float = 0.2) -> GenerativeDecisions:
    """One set of decisions from the models of several samples (a dict from
    sample name to :class:`GenerativeModel`, or a list), to fit every sample
    alike: the pairs are the union of the models' pairs, each with the union
    of the marker pools and the strict genes common to the samples that
    have the pair; every gene's owner is the ownership group with the
    gene's highest level over the samples' cells together (the fit's own
    rule, applied to the pooled profiles; with ``owner_margin`` above 1 a
    gene whose second-highest level reaches the highest divided by the
    margin is contested and owned by both groups, untouchable in both, and
    with ``owner_margin="samples"`` a gene is contested when the models'
    own fits disagree on its owner and the disagreeing samples hold at
    least ``quorum`` of the gene's pooled molecules, the pooled owner and
    the other owner with the most molecules behind it then both owning
    it); the induced grants are the union of the genes the models'
    screens selected. With ``profiles`` the set
    also carries each pair's source profile, the models' fitted profiles
    averaged with each sample's molecule count as its weight. Samples whose
    fits differ in their levels (``program_types``, ``owner_types``) cannot
    be pooled."""
    if isinstance(models, dict):
        names = {str(k): m for k, m in models.items()}
    else:
        names = {str(i): m for i, m in enumerate(models)}
    if not names:
        raise ValueError("pool_decisions needs at least one model")
    # pairs: union; pool genes united, strict genes intersected
    pool_of, strict_of, samples_of = {}, {}, {}
    for name, m in names.items():
        for r in m.decisions.pairs.itertuples():
            key = (r.source, r.target)
            pool_of.setdefault(key, set()).update(r.pool)
            strict_of[key] = strict_of[key] & set(r.strict) if key in strict_of else set(r.strict)
            samples_of.setdefault(key, []).append(name)
    gene_order = {g: i for i, g in enumerate(next(iter(names.values()))._genes)}
    ordered = lambda gs: sorted(gs, key=lambda g: gene_order.get(g, len(gene_order)))
    pairs = pd.DataFrame([dict(source=s, target=t, pool=ordered(pool_of[(s, t)]), strict=ordered(strict_of[(s, t)]),
                               samples=samples_of[(s, t)]) for (s, t) in sorted(pool_of)],
                         columns=["source", "target", "pool", "strict", "samples"])
    # owners: the fit's rule on the pooled profiles of the ownership level
    counts, totals, typed_molecules = {}, {}, {}
    for name, m in names.items():
        labels = m._owner_labels
        genes = pd.Index(np.asarray(m._genes).astype(str))
        cells = pd.Index(np.asarray(m._cells).astype(str))
        typed_molecules[name] = pd.Series(0.0, index=genes)
        for lab in sorted(set(labels.dropna())):
            cols = cells.get_indexer(labels.index[labels == lab])
            cols = cols[cols >= 0]
            if not len(cols):
                continue
            v = pd.Series(m._gene_sums(cols), index=genes)
            counts[lab] = counts[lab].add(v, fill_value=0.0) if lab in counts else v
            totals[lab] = totals.get(lab, 0.0) + float(v.sum())
            typed_molecules[name] = typed_molecules[name] + v
    labs = sorted(counts)
    owners2 = None
    if labs:
        cpm = pd.DataFrame({lab: counts[lab] * 1e6 / max(totals[lab], 1.0) for lab in labs}).fillna(0.0)
        arr = cpm.to_numpy()
        order = np.argsort(-arr, axis=1)
        best = arr[np.arange(len(arr)), order[:, 0]]
        owners = pd.Series(np.array(labs, dtype=object)[order[:, 0]], index=cpm.index)
        owners[best <= 0] = None
        owners2 = pd.Series([None] * len(arr), index=cpm.index, dtype=object)
        if owner_margin == "samples":
            # contested where the samples' own fits disagree with the pooled
            # owner, each sample's vote weighted by its molecules of the gene,
            # and the disagreeing votes reaching the quorum of the gene's total
            votes, total = {}, pd.Series(0.0, index=cpm.index)
            for name, m in names.items():
                mol = typed_molecules[name].reindex(cpm.index).fillna(0.0)
                total = total + mol
                own = m.decisions.owners.reindex(cpm.index)
                for g, lab in own.items():
                    if isinstance(lab, str) and isinstance(owners.get(g), str) and lab != owners[g]:
                        votes.setdefault(g, {})[lab] = votes.get(g, {}).get(lab, 0.0) + float(mol[g])
            for g, by_lab in votes.items():
                if sum(by_lab.values()) >= quorum * max(float(total[g]), 1.0):
                    owners2[g] = max(by_lab, key=by_lab.get)
        elif float(owner_margin) > 1.0 and arr.shape[1] > 1:
            second = arr[np.arange(len(arr)), order[:, 1]]
            contested = (second > 0) & (second * float(owner_margin) >= best)
            owners2[contested] = np.array(labs, dtype=object)[order[contested, 1]]
    else:
        owners = pd.Series(dtype=object)
    # induced grants: the union of the screens' selections
    grants = {}
    for name, m in names.items():
        for r in m.decisions.induced.itertuples():
            grants.setdefault((r.source, r.target, r.gene), []).append(name)
    induced = pd.DataFrame([dict(source=s, target=t, gene=g, samples=v) for (s, t, g), v in sorted(grants.items())],
                           columns=["source", "target", "gene", "samples"])
    pooled_profiles = {}
    if profiles:
        acc, wsum = {}, {}
        for m in names.values():
            weight = m._total_molecules()
            genes = pd.Index(np.asarray(m._genes).astype(str))
            for key, prof in m._components.get("pair_profile", {}).items():
                v = pd.Series(np.asarray(prof, dtype=float), index=genes)
                if v.sum() <= 0:
                    continue
                v = v / v.sum() * weight
                acc[key] = acc[key].add(v, fill_value=0.0) if key in acc else v
                wsum[key] = wsum.get(key, 0.0) + weight
        pooled_profiles = {key: acc[key] / wsum[key] for key in acc}
    return GenerativeDecisions(pairs, owners, induced, pooled_profiles, owners2)



def share_programs(models, *, max_programs: int = 24) -> dict:
    """The expression programs of several fits of one tissue as one set
    per type, for refitting every sample with the same programs (the
    collection's ``fit_generative()``). ``models`` maps
    sample names to fitted :class:`GenerativeModel` objects (the fits
    with pooled decisions). Per type, the set is the union of the
    samples' fitted programs, genes matched by name; when it holds more
    than ``max_programs`` programs, the two closest (by total-variation
    distance) are repeatedly replaced by their mean until it fits.
    Returns a dict from type to a DataFrame of programs (rows, each a
    distribution over genes) by genes (columns)."""
    names = dict(models)
    if not names:
        raise ValueError("share_programs needs at least one fitted model")
    if max_programs < 1:
        raise ValueError("max_programs must be at least 1")
    by_type = {}
    for m in names.values():
        for t, df in m.programs().items():
            by_type.setdefault(t, []).append(df)
    out = {}
    for t, frames in by_type.items():
        union = pd.concat(frames, axis=0, ignore_index=True).fillna(0.0)
        P = union.to_numpy(dtype=float)
        P = P[P.sum(axis=1) > 0]
        P = P / P.sum(axis=1, keepdims=True)
        weight = np.ones(len(P))
        while len(P) > max_programs:
            # merge the closest pair, each program weighted by the number of programs it already holds
            d = 0.5 * np.abs(P[:, None, :] - P[None, :, :]).sum(axis=2)
            d[np.diag_indices(len(P))] = np.inf
            i, j = np.unravel_index(np.argmin(d), d.shape)
            merged = (weight[i] * P[i] + weight[j] * P[j]) / (weight[i] + weight[j])
            keep = [k for k in range(len(P)) if k not in (i, j)]
            P = np.vstack([P[keep], merged[None, :]])
            weight = np.concatenate([weight[keep], [weight[i] + weight[j]]])
        out[t] = pd.DataFrame(P, columns=union.columns)
    return out


class GenerativeModel:
    """A fitted generative admixture model.

    Attributes: ``pairs`` (per-pair dose, expected removal and induced
    molecule totals), ``induced`` (the retained induced genes with their
    disproportionality statistics), ``n_programs`` (expression programs
    fitted per type), ``whole_cell_profiles`` (True when the run carries
    no nucleus flag and whole-cell transfer profiles were used),
    ``close_types`` (pairs of source types whose pooled expression
    profiles lie within ``close_types_tv`` of each other, with their
    total-variation distance: two labels of one cell type, which should
    be grouped through ``program_types`` or merged, or one type made
    largely of the other's material; the fit treats each one's material
    in the other as contamination; also issued as a warning when the fit
    runs).
    """

    def __init__(self, audit, counts, genes, cells, removal,
                 pairs, induced, composition, ambient_scale, n_programs,
                 whole_cell_profiles, init, components=None, group_of=None,
                 close_types=None, decisions=None, owner_labels=None):
        self._cell_types = audit._ctypes
        # the decisions this fit used (its own, or the pooled ones it was given)
        # and the label of every cell at the ownership level, for pooling
        self.decisions = decisions
        self._owner_labels = owner_labels
        self._group_of = dict(group_of or {})    # finer target label -> audit type, when the fit used program_types
        self._audit = audit
        # The counts the model was fitted on, as the audit holds them (in the
        # core for an audit of a fit or a dataset), and the two removals,
        # held in the core and aligned with the entries of the counts taken
        # cell after cell. The model holds no matrix.
        self._counts = counts
        self._genes = genes
        self._cells = cells
        self._removal = removal
        self.pairs = pairs
        self.induced = induced
        self._composition = composition
        self._ambient_scale = ambient_scale
        self.n_programs = n_programs
        self.whole_cell_profiles = whole_cell_profiles
        self.init = init
        self._components = components or {}
        self._expectations = {}
        self.close_types = close_types if close_types is not None else \
            pd.DataFrame(columns=["type_a", "type_b", "tv_distance"])

    def __getstate__(self):
        # The removal is held in the core and belongs to the process: a
        # stored model carries its row pointer and its two vectors, and its
        # counts are those of its stored audit.
        state = dict(self.__dict__)
        removal = state.pop("_removal")
        state.pop("_counts", None)
        state["_stored_removal"] = dict(row_pointer=np.asarray(removal.row_pointer()),
                                        removed=np.array(removal.values(True)),
                                        removed_without_retention=np.array(removal.values(False)))
        return state

    def __setstate__(self, state):
        from . import _core

        state = dict(state)
        stored = state.pop("_stored_removal", None)
        if stored is None and "_removed" in state:
            # a model stored when it held its matrix and its removal vectors itself
            stored = dict(row_pointer=np.asarray(state.pop("_matrix").tocsc().indptr),
                          removed=state.pop("_removed"), removed_without_retention=state.pop("_removed_strict"))
        self.__dict__.update(state)
        self._counts = self._audit._counts
        self._removal = _core.GenerativeRemoval.from_arrays(
            np.asarray(stored["row_pointer"], dtype=np.int64), np.asarray(stored["removed"], dtype=float),
            np.asarray(stored["removed_without_retention"], dtype=float))

    def genes(self):
        """The genes of the model, in the order of the counts."""
        return list(self._genes)

    def cells(self):
        """The cells of the model, in the order of the counts."""
        return list(self._cells)

    def removed(self, retain_induced=True):
        """The model's removal as a vector with one value per nonzero count,
        in the order of the entries of the count matrix by cell (fractional
        molecules); with ``retain_induced=False`` the removal that takes the
        induced share too. The array reads the core's memory (no copy) and
        is not writable."""
        return self._removal.values(bool(retain_induced))

    def corrected_counts(self, retain_induced=True):
        """The corrected counts as a new sparse matrix (genes x cells): in
        every cell and gene the count less the removal, never below zero.
        The matrix is built at each call and not kept by the model."""
        return self._corrected_matrix(retain_induced)

    def write_corrected_counts(self, path, retain_induced=True, rows_per_group=1 << 20):
        """Write the corrected counts to one Parquet file, row group by
        row group, without building their matrix: one row per nonzero
        count, cell after cell, with ``cell_idx`` and ``gene_idx``
        (positions among the cells and genes, from 0), ``cell_id``,
        ``count`` (before the correction) and ``corrected``; a cell without
        counts has one row with empty ``gene_idx``, ``count`` and
        ``corrected``. The gene names are stored in the footer of the file.
        :func:`celladmix.read_corrected_counts` reads it back. Returns the
        path."""
        from . import _core

        if self._held_in_core():
            _core.write_corrected_counts(self._removal, bool(retain_induced), str(path), int(rows_per_group),
                                         counts=self._counts.handle)
        else:
            matrix = self._matrix.tocsc()
            _core.write_corrected_counts(self._removal, bool(retain_induced), str(path), int(rows_per_group),
                                         counts_indptr=matrix.indptr, counts_indices=matrix.indices,
                                         counts_values=matrix.data, genes=[str(g) for g in self._genes],
                                         cell_ids=[str(c) for c in self._cells])
        return str(path)

    @property
    def _matrix(self):
        """The counts as a sparse matrix (genes x cells), for the steps that
        work on one: built when first asked for and kept by the audit."""
        return self._audit._matrix

    @property
    def _removed(self):
        """The removal with the induced share retained, per count entry: an
        array that reads the core's memory (no copy; not writable)."""
        return self._removal.values(True)

    @property
    def _removed_strict(self):
        """The removal with the induced share removed too, per count entry."""
        return self._removal.values(False)

    def _held_in_core(self):
        from .audit import _CoreCounts

        return isinstance(self._counts, _CoreCounts)

    def _gene_sums(self, cols):
        """Molecules of each gene over the cells ``cols`` (positions)."""
        return np.asarray(self._counts.gene_sums(np.asarray(cols)), dtype=float).ravel()

    def _cell_totals(self, cols):
        """Molecules of each of the cells ``cols`` (positions)."""
        if self._held_in_core():
            return np.asarray(self._audit._totals, dtype=float)[np.asarray(cols)]
        return np.asarray(self._matrix[:, cols].sum(axis=0)).ravel()

    def _molecules_of(self, cols):
        """All molecules of the cells ``cols`` (positions)."""
        if self._held_in_core():
            return float(np.asarray(self._audit._totals, dtype=float)[np.asarray(cols)].sum())
        return float(np.asarray(self._matrix[:, cols].sum()))

    def _total_molecules(self):
        if self._held_in_core():
            return float(np.asarray(self._audit._totals, dtype=float).sum())
        return float(self._matrix.sum())

    def _count_matrix(self):
        """The counts as a sparse matrix (genes x cells) for one use: the
        matrix the audit keeps when it has built one, else a new one that
        is not kept."""
        if self._held_in_core():
            return self._counts.build_matrix()
        return self._matrix

    def _entry_pattern(self):
        """The gene index of every count entry and the row pointer over the
        cells (the ``indices`` and ``indptr`` of the matrix by cell), with
        which the removal is aligned."""
        if self._held_in_core():
            raw = self._counts.handle.to_arrays(values=False)
            return raw["indices"], raw["indptr"]
        matrix = self._matrix.tocsc()
        return matrix.indices, matrix.indptr

    def _removal_matrix(self, retain_induced=True):
        """The removal as a sparse matrix (genes x cells), built on request."""
        indices, indptr = self._entry_pattern()
        return sp.csc_matrix((np.asarray(self._removal.values(retain_induced), dtype=float), indices, indptr),
                             shape=(len(self._genes), len(self._cells)))

    def _corrected_matrix(self, retain_induced=True):
        """The corrected counts as a new sparse matrix (genes x cells): the
        count less the removal, never below zero."""
        removed = self._removal.values(retain_induced)
        shape = (len(self._genes), len(self._cells))
        if self._held_in_core():
            raw = self._counts.handle.to_arrays()
            data = raw["data"]
            np.subtract(data, removed, out=data)
            np.maximum(data, 0.0, out=data)
            return sp.csc_matrix((data, raw["indices"], raw["indptr"]), shape=shape)
        matrix = self._matrix.tocsc()
        corrected = sp.csc_matrix((matrix.data - removed, matrix.indices.copy(), matrix.indptr.copy()), shape=shape)
        corrected.data = np.maximum(corrected.data, 0.0)
        return corrected

    def programs(self):
        """The fitted expression programs of every target type: a dict
        from type to a DataFrame of programs (rows, each a distribution
        over genes) by genes (columns)."""
        genes = pd.Index(np.asarray(self._genes).astype(str))
        out = {}
        for t, F in self._components.get("programs", {}).items():
            F = np.asarray(F, dtype=float)
            sums = F.sum(axis=1, keepdims=True)
            out[t] = pd.DataFrame(F / np.where(sums > 0, sums, 1.0), columns=genes)
        return out

    def expectation(self, target):
        """The model's expectation per cell and gene for the cells of one
        target type, in molecules, as dense arrays (cells x genes):
        ``own`` (the cell's expression programs), ``admixed`` (a dict by
        source type), ``ambient``, ``induced`` (a dict by source type,
        only sources with induced genes) and ``floor`` (the uniform
        floor), with ``cells`` the column indices of the cells and
        ``totals`` their molecule counts."""
        if target in self._expectations:
            return self._expectations[target]
        comp = self._components
        if target not in comp.get("programs", {}):
            raise ValueError(f"no fitted pairs into {target!r}")
        n_genes = len(self._genes)
        cols = comp["cells_of"][target]
        totals = self._cell_totals(cols)
        cell_ids = pd.Index(np.asarray(self._cells)[cols])
        own = (comp["weights"][target] @ comp["programs"][target]) * totals[:, None]
        admixed, induced = {}, {}
        for (source, t), psi in comp["pair_profile"].items():
            if t != target:
                continue
            d = self._composition[(self._composition["source"] == source)
                                  & (self._composition["target"] == t)]
            d = d.set_index("cell_id").reindex(cell_ids)
            alpha = np.nan_to_num(d["contamination"].to_numpy(dtype=float))
            admixed[source] = np.outer(alpha * totals, psi)
            mi = comp["pair_induced_profile"][(source, t)]
            if mi.sum() > 0:
                ind = np.nan_to_num(d["induced"].to_numpy(dtype=float))
                induced[source] = np.outer(ind * totals, mi)
        ambient = np.outer(self._ambient_scale[cols] * totals,
                           comp["ambient_profile"].get(target, np.zeros(n_genes)))
        floor = np.full(own.shape, comp["floor_total"] / n_genes) * totals[:, None]
        out = dict(cells=cols, totals=totals, own=own, admixed=admixed,
                   ambient=ambient, induced=induced, floor=floor)
        self._expectations[target] = out
        return out

    def _association_design(self, t, own="fitted", kernels="contact", range_um=(20.0, 60.0), cell_area=None):
        """The inputs of the association test for one target type: the
        target cells' columns and counts (genes x cells, compressed by
        column), the expectation terms in low-rank form as (rank, cell
        factors, gene loadings) with the own term first and one admixed
        term per source, the fixed background (ambient and floor) in the
        same form, the sources, and the neighbor covariates with their
        (type, kind) names. Densified, the terms equal ``expectation()``'s
        arrays, the admixed ones extended to every gene the pair profile
        leaves at zero that the source expresses. With ``cell_area`` (a
        Series by cell id) a last term holds each cell's area times the
        gene's molecules per unit of area over the target's cells."""
        if own not in ("fitted", "type"):
            raise ValueError("own must be \"fitted\" or \"type\"")
        exposure, types, pos = self._exposure()
        both = kernels == "both"
        if both:
            density, _, _ = self._range(tuple(range_um))
        elif kernels != "contact":
            raise ValueError("kernels must be \"contact\" or \"both\"")
        comp = self._components
        if not hasattr(self, "_csc"):
            self._csc = self._matrix.tocsc()
        matrix = self._csc
        n_genes = len(self._genes)
        col_type = self._cell_types.reindex(pd.Index(np.asarray(self._cells).astype(str))) \
            .astype(object).to_numpy()

        def rate(cols):
            x = np.asarray(matrix[:, cols].sum(axis=1)).ravel()
            return x / max(float(x.sum()), 1.0)

        cols = comp["cells_of"][t]
        p = pos[cols]
        sub = matrix[:, cols].tocsc()
        totals = np.asarray(sub.sum(axis=0)).ravel()
        cell_ids = pd.Index(np.asarray(self._cells)[cols])
        W = comp["weights"][t] * totals[:, None]
        F = np.asarray(comp["programs"][t], dtype=float)
        if own == "fitted":
            terms = [(W.shape[1], W, F)]
        else:
            col = W.sum(axis=0) @ F
            terms = [(1, (W @ F.sum(axis=1))[:, None], (col / max(float(col.sum()), 1e-12))[None, :])]
        t_group = self._group_of.get(t, t)      # the audit type the target's cells belong to
        srcs = [s for (s, tt) in comp["pair_profile"] if tt == t]
        for s in srcs:
            psi = comp["pair_profile"][(s, t)]
            d = self._composition[(self._composition["source"] == s) & (self._composition["target"] == t)]
            alpha = np.nan_to_num(d.set_index("cell_id").reindex(cell_ids)["contamination"].to_numpy(dtype=float))
            loading = psi
            s_cols = np.flatnonzero(col_type == s)
            s_far = s_cols[exposure[pos[s_cols], types.index(t_group)] == 0]
            t_far = cols[exposure[p, types.index(s)] == 0]
            if len(s_far) >= 50 and len(t_far) >= 50 and psi.sum() > 0:
                r_s, r_t = rate(s_far), rate(t_far)
                shared = (psi <= 0) & (r_s > 0) & (r_s >= _SHARED_MIN * r_t)
                if shared.any():
                    loading = psi.copy()
                    loading[shared] = r_s[shared]
            terms.append((1, (alpha * totals)[:, None], np.asarray(loading, dtype=float)[None, :]))
        if cell_area is not None:
            area = pd.Series(cell_area, dtype=float)
            area.index = area.index.astype(str)
            area = area.reindex(cell_ids.astype(str)).to_numpy()
            if not np.isfinite(area).all():
                raise ValueError(f"cell_area lacks {int((~np.isfinite(area)).sum())} of the {t!r} cells")
            per_area = np.asarray(sub.sum(axis=1)).ravel() / max(float(area.sum()), 1e-12)
            terms.append((1, area[:, None], per_area[None, :]))
        amb = comp["ambient_profile"].get(t, np.zeros(n_genes))
        fixed = (2, np.column_stack([self._ambient_scale[cols] * totals, totals]),
                 np.vstack([amb, np.full(n_genes, comp["floor_total"] / n_genes)]))
        names, C = [], []
        for x in types:
            if x == t:
                continue
            for kind, values in [("contact", exposure[p, types.index(x)].astype(float))] + \
                    ([("range", density[p, types.index(x)])] if both else []):
                if values.sum() > 0:
                    names.append((x, kind))
                    C.append(values)
        C = np.column_stack(C) if C else np.zeros((len(cols), 0))
        return dict(cols=cols, counts=sub, terms=terms, fixed=fixed, sources=srcs, names=names, covariates=C)

    def detect_responses(self, source=None, target=None, z_min=6.0,
                         min_share=0.0, n_iter=200,
                         kernels="contact", range_um=(20.0, 60.0),
                         own="fitted", flag_z=3.0, cell_area=None,
                         num_threads=None, verbose=True):
        """Detect associations between the presence of neighboring cell
        types and the expression of a target type, on the fitted
        expectation. For each target type (or ``target``) and each gene,
        the counts of the target cells are regressed, as a Poisson model
        with non-negative scales, on the cell's own expectation, the
        admixed expectation of every source the fit carries for the type,
        each with its own free per-gene scale, and, for every other
        labeled type, the number of its cells among the cell's nearest
        neighbors (the exposure count); the ambient expectation and the
        floor are held fixed, and the fit's induced terms are left out, so
        that the test reads the response from the counts rather than from
        the screen (``screen_flagged`` says what the screen made of the
        gene).

        The regression runs in the C++ core on ``num_threads`` threads (by
        default those the fit was given), gene by gene from each gene's
        nonzero counts, with every expectation term in low-rank form (the
        cell's program weights or admixed amount times the programs or the
        pair profile), so that no cells-by-genes array is formed.

        ``own`` chooses the cell's own expectation: ``"fitted"``, the
        cell's expression programs as the fit weighted them, which take
        up any expression they span, an exposure-linked state included;
        or ``"type"``, the type's pooled own profile scaled by each cell's
        own amount, so that only the cell's size and its type's profile
        are accounted for and every expression that follows the
        neighbors is left to the neighbor terms.

        The free admixed scales absorb an error of a source profile and a
        remainder of admixture the fit left in the cells, which follows
        that source's neighbors; with every type's neighbors in one
        regression, such a remainder is not credited to another type that
        happens to sit near the source. The fit's admixed profiles are
        zeroed on the genes the target's group owns and on the genes
        contested between groups; here each source's admixed expectation
        is extended to every gene its profile leaves at zero that the
        source expresses on its own (at least a tenth of the target's
        rate, measured in cells away from each other), so that admixture
        on genes both types express, which the fit never removes, is not
        read as a response. The free scale also absorbs a response
        proportional to a source's dose on genes that source carries.

        Each row is a neighboring type (``source``), target and gene: the
        type's rate per neighbor (``contact_rate``, molecules of the gene
        per neighboring cell of the type) with its standard error and z,
        the molecules the term explains (``response_molecules``) and
        their share of the gene's content, and the gene is called for
        that type when the z reaches ``z_min`` and the molecules the
        type's terms explain make at least ``min_share`` of the gene's
        content. Beside the rate stands the dose: the number of target
        cells in the test (``n_cells``), the fraction of them with at
        least one neighbor of the type (``exposed_fraction``) and the
        mean number of such neighbors (``mean_neighbors``).
        :func:`influence_summary` condenses the table to one row per
        neighboring type and target, and :func:`plot_influence_overview`
        draws it. ``joint_z`` tests all neighboring types together (a Wald
        test over every neighbor term except those of the gene's
        ``owner``, the type with the highest rate, whose association with
        its own gene cannot be told from admixture), as a z of equal tail
        probability; ``joint_called`` marks a gene associated with the
        neighborhood, including where types that co-occur share the
        association and none reaches ``z_min`` alone.

        With ``kernels="both"`` each type also enters with its cells
        between ``range_um[0]`` and ``range_um[1]`` micrometers of the
        cell per 1000 square micrometers, so that a response to cells
        beyond the nearest neighbors loads on it; the table then carries
        ``range_rate``, ``range_se``, ``range_z`` and ``range_share`` (the
        range term's share of the type's response), and a gene is called
        for a type on either term's z.

        ``cell_area``, the cells' areas by cell id (a Series, e.g. the
        ``cell_area`` column of the dataset's ``controls()``), adds a term
        proportional to each cell's area, with its own free per-gene scale,
        beside the own expectation, which follows the cell's molecule count.
        Expression that scales with the cell's area rather than with its
        molecules, as the bundles' negative-control probes do, then loads on
        that term (``area_fit``, the molecules it explains) and not on the
        neighbors of cells whose area follows their neighborhood.

        Two caveats say what else an association may be. ``n_sources``
        counts the neighboring types the gene rises with in the target at
        ``flag_z``; ``several_sources`` marks three or more, where no single
        type accounts for the association, as with a regional state or a
        response acting beyond the nearest neighbors.
        ``source_level_ratio`` is the neighboring type's pooled rate of the
        gene over the target's; ``source_carries_gene`` marks a ratio of 2
        or more, where the association may be admixture the fit left in the
        cells. The two marks are set only on rows whose z reaches
        ``flag_z``, and ``caveats`` names them in words ("several
        sources", "source carries the gene")."""
        import time
        from scipy import stats
        from . import _core

        if own not in ("fitted", "type"):
            raise ValueError("own must be \"fitted\" or \"type\"")
        if kernels not in ("contact", "both"):
            raise ValueError("kernels must be \"contact\" or \"both\"")
        both = kernels == "both"
        _, types, _ = self._exposure()
        comp = self._components
        genes = np.asarray(self._genes).astype(str)
        flagged = {(r.source, r.target, r.gene) for r in self.induced.itertuples()} \
            if len(self.induced.columns) else set()
        if not hasattr(self, "_csc"):
            self._csc = self._matrix.tocsc()
        matrix = self._csc
        col_type = self._cell_types.reindex(pd.Index(np.asarray(self._cells).astype(str))) \
            .astype(object).to_numpy()
        labeled = [x for x in types if (col_type == x).any()]
        sums = np.column_stack([np.asarray(matrix[:, col_type == x].sum(axis=1)).ravel() for x in labeled])
        type_rates = sums / np.maximum(sums.sum(axis=0), 1.0)
        owner = np.array(labeled)[np.argmax(type_rates, axis=1)]
        rate_of = {x: type_rates[:, i] for i, x in enumerate(labeled)}
        threads = int(num_threads if num_threads is not None else getattr(self, "_num_threads", 1) or 1)
        n_genes = len(genes)
        type_code = {x: i for i, x in enumerate(types)}
        gene_group = np.array([type_code[o] for o in owner], dtype=np.int32)
        rows = []
        for t in comp["cells_of"]:
            if target is not None and t != target:
                continue
            design = self._association_design(t, own=own, kernels=kernels, range_um=range_um, cell_area=cell_area)
            cols, sub, terms, fixed = design["cols"], design["counts"], design["terms"], design["fixed"]
            srcs, names, C = design["sources"], design["names"], design["covariates"]
            if not names:
                continue
            t0 = time.time()
            fit = _core.fit_association_terms(
                sub.indptr.astype(np.int32), sub.indices.astype(np.int32), sub.data.astype(np.float64), n_genes,
                [(int(r), np.ascontiguousarray(u, dtype=float), np.ascontiguousarray(v, dtype=float)) for r, u, v in terms],
                (int(fixed[0]), np.ascontiguousarray(fixed[1], dtype=float), np.ascontiguousarray(fixed[2], dtype=float)),
                np.ascontiguousarray(C, dtype=float), C.shape[1],
                np.array([type_code[x] for x, _ in names], dtype=np.int32), gene_group, int(n_iter), 1e-6, threads)
            K = len(terms)
            if verbose:
                print(f"[detect_responses] {t}: {len(cols)} cells, {len(srcs)} admixed terms, "
                      f"{C.shape[1]} neighbor terms, {time.time() - t0:.0f}s", flush=True)
            coef = np.asarray(fit["coef"]).reshape(K + C.shape[1], n_genes)
            se = np.asarray(fit["se"]).reshape(K + C.shape[1], n_genes)
            term_totals = np.asarray(fit["term_totals"]).reshape(K, n_genes)
            b, b_se = coef[K:], se[K:]
            z = np.where(b_se > 0, b / np.where(b_se > 0, b_se, 1.0), np.nan)
            response = b * np.asarray(fit["covariate_totals"])[:, None]
            observed = np.asarray(fit["observed"])
            of_type = np.array([x for x, _ in names])
            joint_stat, joint_df = np.asarray(fit["joint_stat"]), np.asarray(fit["joint_df"])
            joint_response = np.asarray(fit["joint_response"])
            p_joint = np.where(joint_df > 0, stats.chi2.sf(joint_stat, np.maximum(joint_df, 1)), 1.0)
            joint_z = stats.norm.isf(np.clip(p_joint, 1e-300, 1.0))
            joint_called = (joint_df > 0) & (joint_z >= z_min) & \
                (joint_response / np.maximum(observed, 1e-9) >= min_share)
            # the neighboring types each gene rises with, on either term
            z_type = pd.DataFrame(np.nan_to_num(z, nan=-np.inf), index=of_type).groupby(level=0).max()
            n_sources = (z_type.to_numpy() >= flag_z).sum(axis=0)
            for x in dict.fromkeys(of_type):
                if source is not None and x != source:
                    continue
                ic = names.index((x, "contact")) if (x, "contact") in names else None
                ir = names.index((x, "range")) if (x, "range") in names else None
                k_adm = 1 + srcs.index(x) if x in srcs else None
                exposed = float((C[:, ic] > 0).mean()) if ic is not None else np.nan
                mean_nb = float(C[:, ic].mean()) if ic is not None else np.nan
                level = rate_of.get(x)
                for g in range(len(genes)):
                    r_c = response[ic, g] if ic is not None else 0.0
                    r_r = response[ir, g] if ir is not None else 0.0
                    total = r_c + r_r
                    share = total / max(observed[g], 1e-9)
                    z_c = z[ic, g] if ic is not None else np.nan
                    row = dict(
                        source=x, target=t, gene=genes[g], observed=float(observed[g]),
                        own_fit=float(coef[0, g] * term_totals[0, g]),
                        admixed_fit=float(coef[k_adm, g] * term_totals[k_adm, g]) if k_adm else 0.0,
                        contact_rate=float(b[ic, g]) if ic is not None else 0.0,
                        contact_se=float(b_se[ic, g]) if ic is not None else np.nan, z=float(z_c),
                        response_molecules=float(total), response_share=float(share),
                        n_cells=int(len(cols)), exposed_fraction=exposed, mean_neighbors=mean_nb,
                        screen_flagged=(x, t, genes[g]) in flagged)
                    if cell_area is not None:
                        row["area_fit"] = float(coef[K - 1, g] * term_totals[K - 1, g])
                    significant = bool(np.isfinite(z_c) and z_c >= z_min)
                    if both:
                        z_r = z[ir, g] if ir is not None else np.nan
                        row.update(range_rate=float(b[ir, g]) if ir is not None else 0.0,
                                   range_se=float(b_se[ir, g]) if ir is not None else np.nan,
                                   range_z=float(z_r), range_share=float(r_r / max(total, 1e-9)),
                                   range_in_um=float(range_um[0]), range_out_um=float(range_um[1]))
                        significant = significant or bool(np.isfinite(z_r) and z_r >= z_min)
                    row.update(called=significant and share >= min_share, owner=str(owner[g]),
                               joint_z=float(joint_z[g]), joint_called=bool(joint_called[g]))
                    at_flag = bool(np.isfinite(z_c) and z_c >= flag_z) or \
                        bool(both and np.isfinite(row.get("range_z", np.nan)) and row["range_z"] >= flag_z)
                    ratio = float(level[g] / max(rate_of[t][g], 1e-12)) if level is not None and t in rate_of else np.nan
                    several = at_flag and n_sources[g] >= _SEVERAL_SOURCES
                    carries = at_flag and bool(np.isfinite(ratio) and ratio >= _SOURCE_LEVEL_RATIO)
                    row.update(n_sources=int(n_sources[g]), source_level_ratio=ratio, several_sources=several,
                               source_carries_gene=carries,
                               caveats="; ".join([c for c, on in (("several sources", several),
                                                                   ("source carries the gene", carries)) if on]))
                    rows.append(row)
        return pd.DataFrame(rows)

    def related_types(self, min_ratio=0.5):
        """How closely the annotation's types are related, and what the fit
        moved between them: an annotation finer than the expression it can
        resolve makes related types remove each other's markers.

        One row per ordered pair of the audit's types (owner, other):
        ``tv_distance`` between the two pseudobulk profiles (total variation,
        0 identical to 1 disjoint); ``n_owned``, the genes the owner owns
        (highest counts per million among the types); ``n_shared``, those
        of them the other type expresses at ``min_ratio`` of the owner's
        level or more; ``shared_share_of_other``, the share of the other
        type's molecules in those genes; ``attributed_molecules`` and
        ``attributed_share_of_other``, what the fit attributed to the owner
        as a source in the other type's cells (summed over the other's
        finer labels when the fit used ``program_types``). A large shared
        share with a small distance marks a pair the annotation does not
        resolve; the fit treats their shared markers as admixture in the
        non-owner.
        """
        cells = np.asarray(self._cells).astype(str)
        col_type = self._cell_types.reindex(pd.Index(cells)).astype(object).to_numpy()
        types = [t for t in self._audit._types if (col_type == t).any()]
        G = len(self._genes)
        prof = np.zeros((G, len(types)))
        totals = np.zeros(len(types))
        for i, t in enumerate(types):
            cols = np.flatnonzero(col_type == t)
            v = self._gene_sums(cols)
            totals[i] = v.sum()
            prof[:, i] = v / max(v.sum(), 1.0)
        owner = prof.argmax(axis=1)
        attributed = {}
        if len(self.pairs):
            for r in self.pairs.itertuples():
                key = (r.source, self._group_of.get(r.target, r.target))
                attributed[key] = attributed.get(key, 0.0) + float(r.removed_molecules_expected)
        rows = []
        for a, A in enumerate(types):
            owned = np.flatnonzero(owner == a)
            for o, O in enumerate(types):
                if o == a:
                    continue
                shared = owned[prof[owned, o] >= min_ratio * prof[owned, a]]
                moved = attributed.get((A, O), 0.0)
                rows.append(dict(owner=A, other=O,
                                 tv_distance=float(0.5 * np.abs(prof[:, a] - prof[:, o]).sum()),
                                 n_owned=int(len(owned)), n_shared=int(len(shared)),
                                 shared_share_of_other=float(prof[shared, o].sum()),
                                 attributed_molecules=moved,
                                 attributed_share_of_other=float(moved / max(totals[o], 1.0))))
        return pd.DataFrame(rows).sort_values(["shared_share_of_other"], ascending=False).reset_index(drop=True)

    def cell_summary(self, retain_induced=True):
        """Molecule removal per cell: ``cell_id``, ``cell_type`` (the
        audit's type), ``label`` (the label the fit used as the target: the
        finer label when the fit used ``program_types``, else the type),
        ``n_molecules_before``, ``n_molecules_after``, ``n_removed``,
        ``fraction_removed``, ``main_source`` (the source type to which the
        fit attributed the largest share of the cell's molecules) and
        ``main_source_fraction`` (that share). With ``retain_induced=False``
        the removal counts the induced share too.

        The removed fraction is the quantity to inspect for cells the
        correction cannot be relied on: a cell most of whose molecules are
        removed is mostly foreign material, whether it is labeled wrongly or
        is a correctly labeled cell overrun by its neighbors, and the fit
        cannot tell the two apart. Such cells make a second mode at the high
        end of a type's distribution (:meth:`plot_removed_fraction`) and are
        better excluded from downstream comparisons than relabeled."""
        return self._cell_summary(retain_induced)

    def _cell_summary(self, retain_induced=True):
        n_cells = len(self._cells)
        cells = pd.Index(np.asarray(self._cells).astype(str))
        # per cell the molecules before, and the removal summed over the
        # cell's entries in their order (in the core, on the fit's threads)
        if self._held_in_core():
            before = np.asarray(self._audit._totals, dtype=float).copy()
        else:
            matrix = self._matrix.tocsc()
            column = np.repeat(np.arange(n_cells), np.diff(matrix.indptr))
            before = np.bincount(column, weights=matrix.data, minlength=n_cells)
        taken = np.asarray(self._removal.cell_sums(bool(retain_induced), False,
                                                   int(getattr(self, "_num_threads", 1) or 1)), dtype=float)
        taken = np.clip(taken, 0.0, before)
        cell_type = self._cell_types.reindex(cells).astype(object).to_numpy()
        comp = self._composition
        label = pd.Series(cell_type.copy(), index=cells)
        main = pd.DataFrame({"main_source": pd.Series(dtype=object),
                             "main_source_fraction": pd.Series(dtype=float)})
        if len(comp):
            by_cell = comp.assign(cell_id=comp["cell_id"].astype(str))
            targets = by_cell.drop_duplicates("cell_id").set_index("cell_id")["target"]
            label.loc[targets.index.intersection(cells)] = targets.reindex(
                targets.index.intersection(cells)).astype(object)
            top = (by_cell.sort_values("contamination", kind="stable")
                   .drop_duplicates("cell_id", keep="last").set_index("cell_id"))
            main = pd.DataFrame({"main_source": top["source"].astype(object),
                                 "main_source_fraction": top["contamination"].astype(float)})
        main = main.reindex(cells)
        return pd.DataFrame({
            "cell_id": cells.to_numpy(),
            "cell_type": cell_type,
            "label": label.to_numpy(),
            "n_molecules_before": before,
            "n_molecules_after": before - taken,
            "n_removed": taken,
            "fraction_removed": np.divide(taken, before, out=np.zeros(n_cells), where=before > 0),
            "main_source": main["main_source"].to_numpy(),
            "main_source_fraction": main["main_source_fraction"].to_numpy(),
        })

    def plot_removed_fraction(self, retain_induced=True, **kwargs):
        """The distribution of the fraction of molecules removed per cell,
        one density per cell type (``by="label"`` for the fit's finer
        labels) with its median and mean; see
        :func:`celladmix.plotting.plot_removed_fraction`."""
        from .plotting import plot_removed_fraction

        return plot_removed_fraction(self.cell_summary(retain_induced), **kwargs)

    def composition(self, source=None, target=None):
        """Per-cell decomposition for one pair (or all pairs).

        Columns: cell_id, source, target, dose (the exposure-derived prior
        contamination fraction), contamination (the fitted fraction of the
        cell's molecules attributed to the source), induced_activity (the
        per-cell multiplier of the pair's induced term), ambient (the
        fitted ambient fraction of the cell).
        """
        d = self._composition
        if source is not None:
            d = d[d["source"] == source]
        if target is not None:
            d = d[d["target"] == target]
        return d.reset_index(drop=True)

    def correct(self, name="generative", retain_induced=True):
        """Derive a correction from the fitted model, without refitting.

        With ``retain_induced=False`` the induced share of each count is
        removed along with the contamination and ambient shares. The
        correction holds the model and builds no matrix: its
        ``cell_summary()`` is taken from sums in the core, and its
        ``counts()`` builds the matrix of corrected counts when asked.
        """
        rules = self.pairs[["source", "target"]].rename(columns={
            "source": "source_cell_type", "target": "target_cell_type"})
        return GenerativeCorrection(self, self._genes, self._cells,
                                    rules, name, retain_induced,
                                    cell_types=self._cell_types,
                                    cell_summary=self._cell_summary(retain_induced))

    def retain_responses(self, responses):
        """Keep the called responses: for each called neighboring type,
        target and gene in ``responses`` (a table from
        :meth:`detect_responses`), the response molecules in every target
        cell, the fitted rate per neighbor times the cell's count of that
        type among its nearest neighbors (and the range term likewise),
        are taken out of the cell's removal of that gene, and nothing else
        changes.
        Returns a new model whose corrections carry the retained
        responses; the removal without retention is unchanged."""
        from scipy import sparse

        called = responses[responses["called"]] if "called" in responses.columns else responses
        # a removal of its own for the new model (the retained side copied
        # in the core, the other shared), changed in place
        removal = self._removal.copy()
        removed = removal.values(True, True)
        held = self._held_in_core()
        position = None
        if not held:
            matrix = self._matrix
            position = sparse.csc_matrix(
                (np.arange(matrix.nnz) + 1, matrix.indices, matrix.indptr), shape=matrix.shape)
        gene_index = pd.Index(np.asarray(self._genes).astype(str))
        exposure, types, pos = self._exposure()
        with_range = "range_rate" in called.columns
        for (s, t), rows in called.groupby(["source", "target"]):
            if t not in self._components.get("cells_of", {}) or s not in types:
                continue
            cols = self._components["cells_of"][t]
            contact = exposure[pos[cols], types.index(s)].astype(float)
            if with_range:
                r0 = rows.iloc[0]
                density, _, _ = self._range((float(r0.range_in_um), float(r0.range_out_um)))
                at_range = density[pos[cols], types.index(s)]
            # where the genes of the called rows lie among the entries of
            # the target cells: taken for some genes at a time, so that the
            # table of positions (genes by target cells) stays small
            # whatever the number of called genes and target cells
            called_rows = list(rows.itertuples())
            row_genes = [gene_index.get_loc(str(r.gene)) for r in called_rows]
            at_a_time = max(1, int(_POSITION_VALUES // max(len(cols), 1)))
            for first in range(0, len(called_rows), at_a_time):
                where = self._counts.handle.entry_positions(
                    np.asarray(row_genes[first:first + at_a_time], dtype=np.int64), np.asarray(cols, dtype=np.int64),
                    int(getattr(self, "_num_threads", 1) or 1)) if held else None
                for k, r in enumerate(called_rows[first:first + at_a_time]):
                    g = row_genes[first + k]
                    response = r.contact_rate * contact
                    if with_range:
                        response = response + r.range_rate * at_range
                    p = where[k] if held else np.asarray(position[g, cols].todense()).ravel() - 1
                    ok = p >= 0
                    removed[p[ok]] = np.maximum(removed[p[ok]] - response[ok], 0.0)
        model = GenerativeModel(self._audit, self._counts, self._genes, self._cells,
                                removal, self.pairs, self.induced,
                                self._composition, self._ambient_scale, self.n_programs,
                                self.whole_cell_profiles, self.init,
                                components=self._components, group_of=self._group_of,
                                close_types=self.close_types)
        model.retained_responses = called.reset_index(drop=True)
        return model

    def _range(self, range_um):
        """Source cells between range_um[0] and range_um[1] micrometers of
        each cell per 1000 square micrometers, per column of the count
        matrix: the densities, the types and the row of each column in the
        cell table."""
        from ._score_utils import source_range_density

        cache = getattr(self, "_range_cache", {})
        key = (float(range_um[0]), float(range_um[1]))
        if key not in cache:
            audit = self._audit
            cells_table = audit._cells_table
            ann = audit._ctypes[audit._ctypes != "None"]
            density, types = source_range_density(cells_table, ann, r_in=key[0], r_out=key[1])
            pos = pd.Index(cells_table["cell_id"].astype(str)).get_indexer(
                [str(c) for c in self._cells])
            cache[key] = (density, types, pos)
            self._range_cache = cache
        return cache[key]

    def neighbor_counts(self) -> pd.DataFrame:
        """Per cell of the count matrix, the number of cells of each type
        among its nearest neighbors (the audit's ``neighbor_k``): the
        exposure counts the association test regresses on and the dose
        its table reports. Rows are the cells, columns the types."""
        exposure, types, pos = self._exposure()
        return pd.DataFrame(np.asarray(exposure)[pos], columns=list(types),
                            index=pd.Index(np.asarray(self._cells).astype(str), name="cell_id"))

    def _exposure(self):
        """Source cells among each cell's nearest neighbors (the exposure
        count), per column of the count matrix: the counts, the types and
        the row of each column in the cell table."""
        from ._score_utils import source_exposure_counts

        if not hasattr(self, "_exposure_cache"):
            audit = self._audit
            cells_table = audit._cells_table
            ann = audit._ctypes[audit._ctypes != "None"]
            exposure, types = source_exposure_counts(
                cells_table, ann, neighbor_k=self._components["neighbor_k"])
            pos = pd.Index(cells_table["cell_id"].astype(str)).get_indexer(
                [str(c) for c in self._cells])
            self._exposure_cache = (exposure, types, pos)
        return self._exposure_cache

    def realize(self, fit, name="generative", seed=0, retain_induced=True, removal_file=True,
                num_threads=None):
        """A molecule-level correction: the model's removal in every cell
        and gene, rounded stochastically, drawn at random from the cell's
        molecules of that gene and written as a corrected store under the
        fit's run (``corrected/<name>``, the layout of the factor-based
        cleanup). ``fit`` is the NMF fit the audit was built from. Within
        one gene in one cell nothing tells a transferred molecule from an
        own one on stacked pairs, and position adds under a point of
        precision on lateral ones, so the draw is random: per cell and gene,
        from a generator keyed by the seed, the cell id and the gene name,
        the amount is rounded and the molecules are taken in the order of
        the run's molecule file, so that the same seed gives the same
        corrected run on any number of threads (``num_threads``, by default
        those of the fit). The run is read by row groups, and the counts
        and the removal where the model holds them. ``removal_file`` writes
        the corrected run's removal file as :meth:`CellAdmixFit.correct`
        does; the run's manifest names the draw (``realization_draw``) and
        its seed."""
        from .correction import realize_correction

        return realize_correction(fit, self, name=name, seed=seed,
                                  retain_induced=retain_induced, removal_file=removal_file,
                                  num_threads=num_threads)

    def __repr__(self):
        removed = float(self._removed.sum())
        return (f"GenerativeModel(pairs={len(self.pairs)}, "
                f"induced_genes={len(self.induced)}, "
                f"removed_expected={removed:,.0f}, init={self.init!r})")


# Target-owned genes enter a source's admixed expectation in detection when
# the source expresses them at least at this fraction of the target's rate.
_SHARED_MIN = 0.1

# The caveats of the association test, checked on simulated sections with
# planted contact, range and regional responses: a gene rising with this
# many neighboring types or more, and a neighboring type carrying the gene
# at this multiple of the target's rate or more.
_SEVERAL_SOURCES = 3
_SOURCE_LEVEL_RATIO = 2.0


def fit_generative(audit, *, init=None, n_programs=4, num_threads=None,
                   seed=1, verbose=True, program_types=None, owner_types=None,
                   decisions=None, **options):
    """Fit the generative model on the audit's detected pairs.
    ``decisions`` (a :class:`GenerativeDecisions`, such as
    :func:`pool_decisions` makes from the fits of several samples) replaces
    the fit's own decisions: its pairs are fitted, with their marker pools
    and strict genes, wherever the sample has both types; the owners it
    names replace the fit's gene ownership; the genes it grants to a pair's
    induced term are retained like the genes the pair's own screen selects;
    a pair whose profile it carries is fitted with that profile in place of
    the one measured on the sample's bordering cells. The fitted model
    carries the decisions it used as ``decisions``. ``owner_margin`` (an
    option of the fit, 1 by default) lets a gene be owned by two groups:
    when the group with the second-highest level reaches the highest
    divided by the margin, the gene is contested and untouchable in both.

    ``program_types`` fits a finer annotation as the targets: a Series of
    labels indexed by cell id, nested in the audit's types (every cell of
    a finer label carries one audit type). The audit's types then act as
    the sources (exposure, bordering cells, profiles, owned genes and
    dose-response are those of the audit's type, and the genes it owns
    stay with the own expression of every finer label in it), while each
    finer label is a target with its own programs; each detected pair
    becomes one pair per finer label of its target. The pair tables name
    the source by the audit's type and the target by the finer label.
    ``owner_types`` (a Series of labels indexed by cell id) sets the level
    at which genes are owned: a gene is owned by the label with its
    highest level, and a source or target owns it when its cells carry
    that label; the labels must nest with the sources' types in either
    direction. Without it, genes are owned at the sources' level.
    ``init`` selects the expression-program initialization: an NMF fit
    object uses its factor-labeled molecules (the default for a
    fit-derived audit — the recommended configuration); ``"clusters"``
    derives programs by clustering each type's cells, weighted toward
    lightly dosed ones (the default for a dataset-derived audit);
    ``"pseudobulk"`` uses one pooled profile per type; a dict mapping
    cell-type names to
    profile matrices (programs x genes, columns aligned with the count
    matrix genes) supplies explicit programs, e.g. from an external
    reference. ``verbose`` prints timestamped ``[INFO ...]`` progress
    lines to standard output while the fit runs: the stages (spatial
    covariates, molecule-table preparation, program initialization,
    interface-local source profiles), then per outer round and target
    type the cell, source, and count sizes, the dose prior, the
    induced-expression screen, each expectation-maximization pass with
    its iteration count, log-likelihood, and relative change, and the
    molecules attributed to contamination. Within long loops a line is printed at most every
    ``progress_interval_sec`` seconds (default 5). Each line is flushed
    as it is written, so a redirected log follows the fit. Extra keyword
    arguments override the model's constants (see ``GenerativeOptions``
    in the C++ core).
    """
    from . import _core

    from .audit import _CoreCounts

    # The counts are read where the audit holds them: in the core for an
    # audit of a fit or a dataset (no matrix is built), as the arrays of the
    # matrix for an audit built from one.
    counts = audit._counts
    held = isinstance(counts, _CoreCounts)
    matrix = None if held else audit._matrix.tocsc()
    genes = audit._genes
    cells = audit._cells
    types = audit._types
    type_of = {t: i for i, t in enumerate(types)}

    cell_tbl = audit._cells_table
    order = pd.Index(cell_tbl["cell_id"].astype(str))
    pos = order.get_indexer(cells)
    if (pos < 0).any():
        raise ValueError("audit cells missing from the fit cell table")
    x = cell_tbl["x"].to_numpy()[pos]
    y = cell_tbl["y"].to_numpy()[pos]
    ctypes = audit._ctypes
    type_codes = np.array([type_of.get(ctypes.get(c, None), -1)
                           for c in cells], dtype=int)
    source_codes = None
    source_names = None
    if program_types is not None:
        # the audit's types become the source groups; the finer labels the targets
        fine = pd.Series(program_types).astype(object)
        fine.index = fine.index.astype(str)
        fine_of = fine.reindex([str(c) for c in cells])
        labels = sorted(set(fine_of.dropna().tolist()))
        if not labels:
            raise ValueError("program_types holds no label for the audit's cells")
        fine_code = {t: i for i, t in enumerate(labels)}
        source_codes = type_codes
        source_names = [str(t) for t in types]
        members = {}
        for c, t in zip(cells, type_codes):
            lab = fine_of.get(str(c))
            if t < 0 or not isinstance(lab, str):
                continue
            if members.setdefault(lab, types[t]) != types[t]:
                raise ValueError(f"program_types label {lab!r} spans the audit types "
                                 f"{members[lab]!r} and {types[t]!r}; the labels must nest in the audit's types")
        type_codes = np.array([fine_code.get(fine_of.get(str(c)), -1) if sc >= 0 else -1
                               for c, sc in zip(cells, source_codes)], dtype=int)
        types_of_group = {}
        for lab, grp in members.items():
            types_of_group.setdefault(grp, []).append(lab)
        types = labels
        type_of = fine_code

    owner_codes = None
    n_owner = 0
    if owner_types is not None:
        own = pd.Series(owner_types).astype(object)
        own.index = own.index.astype(str)
        own_of = own.reindex([str(c) for c in cells])
        own_labels = sorted(set(own_of.dropna().tolist()))
        own_code = {t: i for i, t in enumerate(own_labels)}
        owner_codes = np.array([own_code.get(own_of.get(str(c)), -1) if t >= 0 else -1
                                for c, t in zip(cells, type_codes)], dtype=int)
        if (owner_codes[type_codes >= 0] < 0).any():
            raise ValueError("owner_types must label every cell of the audit's types")
        n_owner = len(own_labels)

    gene_index = pd.Index(np.asarray(genes).astype(str))
    if decisions is None:
        own_pairs = [dict(source=d["source"], target=d["target"], pool=[int(g) for g in d["pool"]],
                          strict=[int(g) for g in d["strict"]])
                     for d in audit._pairs.values() if d["detected"]]
    else:
        # the given pairs, wherever the sample has both types; genes by name
        own_pairs = []
        for r in decisions.pairs.itertuples():
            pool = gene_index.get_indexer([str(g) for g in r.pool])
            strict = gene_index.get_indexer([str(g) for g in r.strict])
            own_pairs.append(dict(source=r.source, target=r.target, pool=[int(g) for g in pool if g >= 0],
                                  strict=[int(g) for g in strict if g >= 0]))
    source_level = source_names if program_types is not None else [str(t) for t in types]
    grants = {}
    given_profiles = {}
    if decisions is not None:
        for r in decisions.induced.itertuples():
            g = gene_index.get_loc(str(r.gene)) if str(r.gene) in gene_index else -1
            if g >= 0:
                grants.setdefault((r.source, r.target), []).append(int(g))
        for key, prof in decisions.profiles.items():
            v = pd.Series(prof, dtype=float)
            v.index = v.index.astype(str)
            given_profiles[tuple(key)] = v.reindex(gene_index).fillna(0.0).to_numpy()
    pair_specs = []
    pair_names = []
    for d in own_pairs:
        if d["source"] not in source_level or len(d["pool"]) < 1:
            continue
        if program_types is not None:
            src = source_names.index(d["source"])
            if decisions is None or d["target"] not in type_of:
                # the audit's pair, named at the type level: every state of the type,
                # also when one state carries the type's own name
                targets = sorted(types_of_group.get(d["target"], []))
            else:
                targets = [d["target"]]       # a pair the decisions name at the finer level
            for lab in targets:
                spec = dict(source_type=src, target_type=type_of[lab], pool=d["pool"], strict=d["strict"])
                if (d["source"], lab) in grants:
                    spec["induced_grant"] = sorted(grants[(d["source"], lab)])
                if (d["source"], lab) in given_profiles:
                    spec["profile"] = given_profiles[(d["source"], lab)].tolist()
                pair_specs.append(spec)
                pair_names.append((d["source"], lab))
            continue
        if d["target"] not in type_of:
            continue
        spec = dict(source_type=type_of[d["source"]], target_type=type_of[d["target"]],
                    pool=d["pool"], strict=d["strict"])
        if (d["source"], d["target"]) in grants:
            spec["induced_grant"] = sorted(grants[(d["source"], d["target"])])
        if (d["source"], d["target"]) in given_profiles:
            spec["profile"] = given_profiles[(d["source"], d["target"])].tolist()
        pair_specs.append(spec)
        pair_names.append((d["source"], d["target"]))
    if decisions is not None and not pair_specs:
        raise ValueError("none of the given pairs can be fitted on this sample: no pair has both its types here")
    # the ownership level: the owner_types labels, else the sources' types
    if owner_types is not None:
        owner_level = own_labels
        owner_labels = pd.Series(np.where(type_codes >= 0, own_of.to_numpy(), None),
                                 index=pd.Index([str(c) for c in cells])).dropna()
    else:
        owner_level = source_level
        src_code = source_codes if program_types is not None else type_codes
        owner_labels = pd.Series([owner_level[c] if c >= 0 else None for c in src_code],
                                 index=pd.Index([str(c) for c in cells])).dropna()
    gene_owner = gene_owner2 = None
    if decisions is not None and len(decisions.owners):
        code_of = {lab: i for i, lab in enumerate(owner_level)}
        given = decisions.owners.reindex(gene_index)
        gene_owner = [code_of.get(v, -1) if isinstance(v, str) else -1 for v in given.to_numpy()]
        given2 = decisions.owners2.reindex(gene_index)
        gene_owner2 = [code_of.get(v, -1) if isinstance(v, str) else -1 for v in given2.to_numpy()]

    # Resolve the initialization.
    molecules_parquet = ""
    cells_parquet = ""
    programs_flat: list[float] = []
    program_type: list[int] = []
    if init is None:
        init = audit._default_init
    if isinstance(init, str):
        if init not in ("clusters", "pseudobulk"):
            raise ValueError("init must be an NMF fit, 'clusters', "
                             "'pseudobulk', or a dict of program matrices")
        init_mode = init
        init_label = init
    elif isinstance(init, dict):
        init_mode = "pseudobulk"  # fallback for types without programs
        init_label = "explicit"
        for t, mat in init.items():
            if t not in type_of:
                raise ValueError(f"unknown cell type in init: {t}")
            arr = np.asarray(mat, dtype=float)
            if arr.ndim == 1:
                arr = arr[None, :]
            if arr.shape[1] != len(genes):
                raise ValueError("init programs must have one column per gene")
            for row in arr:
                programs_flat.extend(float(v) for v in row)
                program_type.append(type_of[t])
    else:
        init_mode = "factors"
        init_label = "nmf_factors"
        paths = init.manifest["paths"]
        molecules_parquet = str(paths["molecules_parquet"])
        cells_parquet = str(paths["cells_parquet"])

    opts = dict(options)
    opts.setdefault("neighbor_k", int(audit.params["neighbor_k"]))
    opts["init_mode"] = init_mode
    opts["n_programs"] = int(n_programs)
    opts["seed"] = int(seed)
    opts["verbose"] = bool(verbose)
    opts["type_names"] = [str(t) for t in types]
    if source_codes is not None:
        opts["source_codes"] = [int(v) for v in source_codes]
        opts["n_source_types"] = len(source_names)
        opts["source_names"] = source_names
    if owner_codes is not None:
        opts["owner_codes"] = [int(v) for v in owner_codes]
        opts["n_owner_types"] = int(n_owner)
    if gene_owner is not None:
        opts["gene_owner"] = [int(v) for v in gene_owner]
        opts["gene_owner2"] = [int(v) for v in gene_owner2]
    if num_threads is not None:
        opts["num_threads"] = int(num_threads)

    res = _core.fit_generative(
        counts_indptr=np.zeros(0, dtype=np.int64) if held else matrix.indptr,
        counts_indices=np.zeros(0, dtype=np.int32) if held else matrix.indices,
        counts_values=np.zeros(0, dtype=np.float64) if held else matrix.data,
        n_genes=len(genes),
        cell_ids=[str(c) for c in cells],
        x=np.asarray(x, dtype=float),
        y=np.asarray(y, dtype=float),
        type_codes=type_codes.astype(np.int32),
        n_types=len(types),
        molecules_parquet=molecules_parquet,
        cells_parquet=cells_parquet,
        pair_specs=pair_specs,
        factor_to_type=[],
        programs_flat=programs_flat,
        program_type=program_type,
        options=opts,
        counts=counts.handle if held else None,
    )

    removal = res["removal"]       # the two removals, held in the core
    ambient = np.asarray(res["ambient_scale"], dtype=float)
    comp_rows = []
    for j, (source, target) in enumerate(pair_names):
        cols = np.asarray(res["pair_cells"][j], dtype=int)
        if not len(cols):
            continue
        comp_rows.append(pd.DataFrame(dict(
            cell_id=np.asarray(cells)[cols],
            source=source, target=target,
            dose=np.asarray(res["pair_dose"][j], dtype=float),
            contamination=np.asarray(res["pair_alpha"][j], dtype=float),
            induced_activity=np.asarray(res["pair_rho"][j], dtype=float),
            induced=np.asarray(res["pair_induced"][j], dtype=float),
            ambient=ambient[cols])))
    composition = pd.concat(comp_rows, ignore_index=True) if comp_rows else \
        pd.DataFrame(columns=["cell_id", "source", "target", "dose",
                              "contamination", "induced_activity", "ambient"])

    induced = pd.DataFrame([
        dict(source=pair_names[r["pair"]][0], target=pair_names[r["pair"]][1],
             gene=genes[r["gene"]], excess=r["excess"],
             expected=r["expected"], z=r["z"],
             fold=r["excess"] / max(r["expected"], 1e-9))
        for r in res["induced"]])

    summaries = pd.DataFrame([
        dict(source=pair_names[r["pair"]][0], target=pair_names[r["pair"]][1],
             estimated_dose_molecules=r["prior_molecules"],
             removed_molecules_expected=r["posterior_molecules"],
             induced_molecules=r["induced_molecules"],
             mean_dose_exposed=r["mean_dose_exposed"],
             prior_unexposed_molecules=r["prior_unexposed_molecules"],
             cross_attributed_molecules=r["cross_attributed_molecules"],
             prior_strength=r["prior_strength"],
             nuclear_share=r.get("nuclear_share", 0.0))
        for r in res["pairs"]])

    n_programs_used = pd.Series(res["n_programs_used"], index=types)

    # source types with nearly the same expression profile
    src_names = source_names if source_names is not None else [str(t) for t in types]
    close_types = pd.DataFrame([
        dict(type_a=src_names[r["type_a"]], type_b=src_names[r["type_b"]], tv_distance=float(r["tv_distance"]))
        for r in res.get("close_types", [])], columns=["type_a", "type_b", "tv_distance"])
    if len(close_types):
        listed = "; ".join(f"{r.type_a} and {r.type_b} ({r.tv_distance:.3f})" for r in close_types.itertuples())
        warnings.warn(
            f"{len(close_types)} pair(s) of source types have nearly the same expression profile "
            f"(total-variation distance below {opts.get('close_types_tv', 0.15)}): {listed}. Either they are "
            "two labels of one cell type, which should be grouped (program_types) or merged, or one of them "
            "consists largely of the other's material; the fit treats each one's material in the other as "
            "contamination. See model.close_types and model.related_types().", stacklevel=2)

    # the fitted components, for the model's expectation per cell and gene
    n_genes = len(genes)
    programs, weights, cells_of, ambient_profile = {}, {}, {}, {}
    for ti, t in enumerate(types):
        progs = np.asarray(res["type_programs"][ti], dtype=float)
        if progs.size == 0:
            continue
        programs[t] = progs.reshape(-1, n_genes)
        cols = np.flatnonzero(type_codes == ti)
        cells_of[t] = cols
        weights[t] = np.asarray(res["type_weights"][ti], dtype=float).reshape(len(cols), -1)
        ambient_profile[t] = np.asarray(res["type_ambient_profile"][ti], dtype=float)
    components = dict(
        programs=programs, weights=weights, cells_of=cells_of,
        ambient_profile=ambient_profile,
        pair_profile={pair_names[j]: np.asarray(res["pair_profile"][j], dtype=float)
                      for j in range(len(pair_names)) if len(res["pair_profile"][j])},
        pair_induced_profile={pair_names[j]: np.asarray(res["pair_induced_profile"][j], dtype=float)
                              for j in range(len(pair_names)) if len(res["pair_induced_profile"][j])},
        floor_total=float(opts.get("floor_total", 0.002)),
        neighbor_k=int(opts["neighbor_k"]))

    # the decisions the fit used: the pairs with their gene sets, the
    # ownership the core applied, and the genes its screen selected
    owner_codes_used = np.asarray(res.get("gene_owner", []), dtype=int)
    owner2_codes_used = np.asarray(res.get("gene_owner2", []), dtype=int)
    owners = pd.Series([owner_level[c] if 0 <= c < len(owner_level) else None for c in owner_codes_used],
                       index=gene_index, dtype=object) if len(owner_codes_used) else pd.Series(dtype=object)
    owners2 = pd.Series([owner_level[c] if 0 <= c < len(owner_level) else None for c in owner2_codes_used],
                        index=gene_index, dtype=object) if len(owner2_codes_used) else None
    used_pairs = pd.DataFrame([dict(source=src, target=tgt, pool=[str(genes[g]) for g in spec["pool"]],
                                    strict=[str(genes[g]) for g in spec["strict"]], samples=[])
                               for (src, tgt), spec in zip(pair_names, pair_specs)],
                              columns=["source", "target", "pool", "strict", "samples"])
    used = GenerativeDecisions(used_pairs, owners,
                               induced[["source", "target", "gene"]].assign(samples=[[] for _ in range(len(induced))])
                               if len(induced) else pd.DataFrame(columns=["source", "target", "gene", "samples"]),
                               owners2=owners2)
    model = GenerativeModel(audit, counts, genes, cells, removal,
                           summaries, induced, composition,
                           ambient, n_programs_used,
                           bool(res["whole_cell_profiles"]), init_label,
                           components=components,
                           group_of=members if program_types is not None else None,
                           close_types=close_types, decisions=used, owner_labels=owner_labels)
    model._num_threads = int(num_threads) if num_threads is not None else 1
    return model


def read_corrected_counts(path, original=False):
    """Read a file of corrected counts written by
    :meth:`GenerativeCorrection.write_counts`: ``(matrix, genes, cells)``
    with the matrix genes x cells of fractional corrected counts, as
    ``correction.counts()`` gives it; with ``original=True`` the matrix of
    the counts before the correction follows as a fourth element."""
    from . import _core

    raw = _core.read_corrected_counts(str(path))
    shape = (len(raw["genes"]), len(raw["cells"]))
    matrix = sp.csc_matrix((raw["corrected"], raw["indices"], raw["indptr"]), shape=shape)
    if not original:
        return matrix, list(raw["genes"]), list(raw["cells"])
    counts = sp.csc_matrix((raw["counts"], raw["indices"].copy(), raw["indptr"].copy()), shape=shape)
    return matrix, list(raw["genes"]), list(raw["cells"]), counts


def correct_generative(audit, *, name="generative", **kwargs):
    """Fit the generative model and derive its correction in one call."""
    return fit_generative(audit, **kwargs).correct(name=name)


def influence_summary(responses, *, z_min=3.0, gene_set="auto", min_neighbors=0.05):
    """Condense the association test's table to one row per neighboring
    type and target (and sample, when the table carries one): what the
    test found and how large the influence is.

    ``n_genes`` is the number of genes whose rate per neighbor reaches
    ``z_min`` (3 by default, looser than the test's own call threshold),
    ``n_called`` the number the test called. The two amounts are summed
    over a gene set: ``molecule_fraction``, the share of the target's
    molecules the test attributes to the response to that neighboring
    type (the response molecules over all the target's molecules; it
    grows with the contact frequency), and ``effect``, the response to
    one neighbor as a fraction of a target cell's molecules (the rates
    per neighbor summed over the set, divided by the mean molecules per
    target cell; detection depth cancels), with ``effect_se`` from the
    genes' standard errors added in quadrature. ``gene_set`` is
    ``"own"``, the genes at ``z_min`` in that row's own test; ``"union"``,
    the genes at ``z_min`` for the pair in any sample, so that every
    sample sums the same genes and their effects can be compared;
    ``"auto"`` (the default), ``"union"`` when the table has samples and
    ``"own"`` otherwise; or a list of genes. A sum over genes selected in
    the same sample carries that sample's selection, and a sum over all
    genes carries a positive floor from the non-negative rates that
    grows as cells and contacts shrink; a set fixed across the samples
    compared avoids both. ``n_set`` counts the set's genes in the row.
    The dose travels with the effect: ``n_cells``, ``exposed_fraction``
    and ``mean_neighbors`` as the test reports them, and ``low_dose``
    marks fewer than ``min_neighbors`` neighbors of the type per target
    cell, where a rate rests on few contacts. A pair the test could not
    run (a ``reason`` in the table) keeps its reason with ``testable``
    False."""
    df = pd.DataFrame(responses)
    has_sample = "sample" in df.columns
    keys = (["sample"] if has_sample else []) + ["target", "source"]
    if "reason" in df.columns:
        untestable = df[df["reason"].notna()]
        df = df[df["reason"].isna()]
    else:
        untestable = df.iloc[:0]
    columns = ["n_cells", "exposed_fraction", "mean_neighbors", "n_genes", "n_called", "n_set",
               "molecule_fraction", "effect", "effect_se", "testable", "low_dose", "reason"]
    needed = {"gene", "observed", "contact_rate", "contact_se", "z", "response_molecules", "called",
              "n_cells", "exposed_fraction", "mean_neighbors"}
    missing = needed - set(df.columns)
    if missing and len(df):
        raise ValueError(f"the responses table lacks the columns {sorted(missing)}")
    if not len(df):
        # every pair untestable: the reasons alone
        u = untestable[keys + ["reason"]].drop_duplicates(subset=keys).copy()
        for c in columns[:-3]:
            u[c] = np.nan
        u["testable"], u["low_dose"] = False, False
        return u[keys + columns].sort_values(keys).reset_index(drop=True)
    df = df.assign(gene=df["gene"].astype(str))
    strong = (df["z"] >= z_min).fillna(False).to_numpy(dtype=bool)
    if isinstance(gene_set, str):
        if gene_set not in ("auto", "own", "union"):
            raise ValueError("gene_set must be \"auto\", \"own\", \"union\" or a list of genes")
        mode = gene_set if gene_set != "auto" else ("union" if has_sample else "own")
        if mode == "union":
            sets = df.loc[strong].groupby(["target", "source"])["gene"].agg(set).to_dict()
            in_set = np.array([g in sets.get((t, x), ()) for t, x, g in zip(df["target"], df["source"], df["gene"])],
                              dtype=bool)
        else:
            in_set = strong
    else:
        chosen = {str(g) for g in gene_set}
        in_set = df["gene"].isin(chosen).to_numpy(dtype=bool)
    se = df["contact_se"].to_numpy(dtype=float)
    se = np.where(np.isfinite(se), se, 0.0)
    work = df.assign(_strong=strong, _in=in_set,
                     _resp=np.where(in_set, df["response_molecules"].to_numpy(dtype=float), 0.0),
                     _rate=np.where(in_set, df["contact_rate"].to_numpy(dtype=float), 0.0),
                     _var=np.where(in_set, se ** 2, 0.0),
                     _called=df["called"].astype(bool))
    g = work.groupby(keys, sort=True)
    out = pd.DataFrame({
        "n_cells": g["n_cells"].first().astype(int),
        "exposed_fraction": g["exposed_fraction"].first().astype(float),
        "mean_neighbors": g["mean_neighbors"].first().astype(float),
        "n_genes": g["_strong"].sum().astype(int),
        "n_called": g["_called"].sum().astype(int),
        "n_set": g["_in"].sum().astype(int),
        "_resp": g["_resp"].sum(), "_rate": g["_rate"].sum(), "_var": g["_var"].sum(),
    })
    # the target's molecules: each gene's observed count once per sample and target
    per_target = work.drop_duplicates(subset=keys[:-1] + ["gene"]).groupby(keys[:-1])["observed"].sum()
    total = per_target.reindex(out.index.droplevel("source")).to_numpy(dtype=float)
    per_cell = total / np.maximum(out["n_cells"].to_numpy(dtype=float), 1.0)
    out["molecule_fraction"] = out["_resp"].to_numpy() / np.maximum(total, 1e-12)
    out["effect"] = out["_rate"].to_numpy() / np.maximum(per_cell, 1e-12)
    out["effect_se"] = np.sqrt(out["_var"].to_numpy()) / np.maximum(per_cell, 1e-12)
    out["testable"] = True
    out["low_dose"] = out["mean_neighbors"] < min_neighbors
    out["reason"] = None
    out = out.drop(columns=["_resp", "_rate", "_var"]).reset_index()
    if len(untestable):
        u = untestable[keys + ["reason"]].drop_duplicates(subset=keys).copy()
        for c in ["n_cells", "exposed_fraction", "mean_neighbors", "n_genes", "n_called", "n_set",
                  "molecule_fraction", "effect", "effect_se"]:
            u[c] = np.nan
        u["testable"] = False
        u["low_dose"] = False
        out = pd.concat([out, u[out.columns]], ignore_index=True)
    return out.sort_values(keys).reset_index(drop=True)


def _overview_size(n):
    return 6.0 + 20.0 * np.log2(np.maximum(np.asarray(n, dtype=float), 1.0))


def plot_influence_overview(responses, *, columns="target", target=None, samples=None, z_min=3.0, gene_set="auto",
                            min_neighbors=0.05, max_fraction=None, max_effect=None):
    """Draw the standard overview of the influences the association test
    detected, two panels on one grid of neighboring type (rows) by target
    type (columns): **a**, what passed, a dot per pair sized by the number
    of genes rising with the neighbor at ``z_min`` (a ring sized by the
    genes the test called) and colored by the share of the target's
    molecules the response accounts for; **b**, the effect size, a dot
    sized and colored by the response to one neighbor as a percentage of
    a target cell's molecules over the summary's gene set, filled when
    the estimate exceeds twice its standard error and open otherwise.
    Hatched cells have fewer than ``min_neighbors`` neighbors of the type
    per target cell, where a rate rests on few contacts; their dots are
    open and they do not set the color scale. Grey cells could not be
    tested, and the diagonal is blank. ``responses`` is the test's table or an
    :func:`influence_summary` of it (``z_min``, ``gene_set`` and
    ``min_neighbors`` go to the summary when a table is given). A table
    with samples draws one pair of panels per sample, on common color
    scales; with ``columns="sample"`` and a ``target``, the samples form
    the columns instead, which lays the same pairs side by side.
    ``samples`` orders the samples (and restricts the figure to them);
    without it they follow the table. ``max_fraction`` and ``max_effect``
    fix the upper ends of the two color scales (in percent). Returns the
    matplotlib figure."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle

    df = pd.DataFrame(responses)
    if not {"effect", "n_genes", "molecule_fraction"} <= set(df.columns):
        df = influence_summary(df, z_min=z_min, gene_set=gene_set, min_neighbors=min_neighbors)
    has_sample = "sample" in df.columns
    if columns not in ("target", "sample"):
        raise ValueError("columns must be \"target\" or \"sample\"")
    if samples is not None:
        if not has_sample:
            raise ValueError("samples needs a table with a sample column")
        order = [str(s) for s in samples]
        df = df[df["sample"].astype(str).isin(order)]
        df = df.iloc[np.argsort(df["sample"].astype(str).map({s: i for i, s in enumerate(order)}).to_numpy(), kind="stable")]
    if columns == "sample":
        if not has_sample or target is None:
            raise ValueError("columns=\"sample\" needs a table with samples and a target")
        df = df[df["target"] == target]
        panels = [(None, df)]
        col_values = list(dict.fromkeys(df["sample"]))
    else:
        if target is not None:
            df = df[df["target"] == target]
        panels = [(s, df[df["sample"] == s]) for s in dict.fromkeys(df["sample"])] if has_sample else [(None, df)]
        col_values = sorted(set(df["target"]))
    row_values = sorted(set(df["source"]))
    ok = df[df["testable"].astype(bool)]
    dosed = ok[~ok["low_dose"].astype(bool)]
    v_frac = max_fraction if max_fraction is not None else float(np.nanmax(100 * ok["molecule_fraction"])) if len(ok) else 1.0
    v_eff = max_effect if max_effect is not None else float(np.nanmax(100 * dosed["effect"])) if len(dosed) else 1.0
    v_frac, v_eff = max(v_frac, 1e-9), max(v_eff, 1e-9)
    cw = 0.26
    w = 2 * (max(cw * len(col_values), 1.8) + 1.4) + 1.6
    h = max(cw * len(row_values), 1.8) * len(panels) + 1.8
    fig, axes = plt.subplots(len(panels), 2, figsize=(w, h), squeeze=False, constrained_layout=True)
    ri = {r: i for i, r in enumerate(row_values)}
    ci = {c: j for j, c in enumerate(col_values)}
    mappable = [None, None]
    for k, (name, d) in enumerate(panels):
        d = d.copy()
        d["_col"] = d["sample"] if columns == "sample" else d["target"]
        for j, ax in enumerate(axes[k]):
            tested = {(c, r) for c, r, t in zip(d["_col"], d["source"], d["testable"]) if t}
            for r in row_values:
                for c in col_values:
                    if columns == "target" and r == c:
                        ax.add_patch(Rectangle((ci[c] - 0.5, ri[r] - 0.5), 1, 1, color="#e4e4e4", lw=0, zorder=1))
                    elif (c, r) not in tested:
                        ax.add_patch(Rectangle((ci[c] - 0.5, ri[r] - 0.5), 1, 1, color="#f2f2f2", lw=0, zorder=1))
            for c, r in zip(d.loc[d["low_dose"].astype(bool), "_col"], d.loc[d["low_dose"].astype(bool), "source"]):
                ax.add_patch(Rectangle((ci[c] - 0.5, ri[r] - 0.5), 1, 1, fill=False, hatch="////", ec="#d0d0d0",
                                       lw=0, zorder=1))
            ax.set_xticks(range(len(col_values)), col_values, rotation=90, fontsize=7)
            ax.set_yticks(range(len(row_values)), row_values if j == 0 else [], fontsize=7)
            ax.set_xlim(-0.5, len(col_values) - 0.5)
            ax.set_ylim(len(row_values) - 0.5, -0.5)
            ax.set_aspect("equal")
            ax.tick_params(length=0)
            for sp in ax.spines.values():
                sp.set_visible(False)
        ax_a, ax_b = axes[k]
        s = d[d["testable"].astype(bool) & (d["n_genes"] > 0)]
        if len(s):
            mappable[0] = ax_a.scatter([ci[c] for c in s["_col"]], [ri[r] for r in s["source"]],
                                       s=_overview_size(s["n_genes"]), c=100 * s["molecule_fraction"], cmap="Blues",
                                       vmin=0, vmax=v_frac, ec="#555555", lw=0.3, zorder=3)
        s = d[d["testable"].astype(bool) & (d["n_called"] > 0)]
        if len(s):
            ax_a.scatter([ci[c] for c in s["_col"]], [ri[r] for r in s["source"]], s=_overview_size(s["n_called"]),
                         facecolors="none", ec="#c0392b", lw=0.8, zorder=4)
        s = d[d["testable"].astype(bool) & (d["effect"] > 0)]
        if len(s):
            e = 100 * s["effect"].to_numpy(dtype=float)
            size = 8.0 + 120.0 * np.clip(e / v_eff, 0, 1)
            firm = ((s["effect"] >= 2 * s["effect_se"]) & ~s["low_dose"].astype(bool)).to_numpy()
            x, y = np.array([ci[c] for c in s["_col"]]), np.array([ri[r] for r in s["source"]])
            if firm.any():
                mappable[1] = ax_b.scatter(x[firm], y[firm], s=size[firm], c=e[firm], cmap="Blues", vmin=0, vmax=v_eff,
                                           ec="#555555", lw=0.3, zorder=3)
            if (~firm).any():
                ax_b.scatter(x[~firm], y[~firm], s=size[~firm], facecolors="none", ec="#4a78a8", lw=0.6, zorder=3)
        prefix = f"{name}: " if name is not None else ""
        ax_a.set_title(f"{prefix}a  genes rising with the neighbor", loc="left", fontsize=8)
        ax_b.set_title(f"{prefix}b  response to one neighbor", loc="left", fontsize=8)
    axes[0][0].set_ylabel("neighboring type", fontsize=8)
    if mappable[0] is not None:
        fig.colorbar(mappable[0], ax=list(axes[:, 0]), shrink=0.6, pad=0.02).set_label(
            "% of the target's molecules\nin the response", fontsize=7)
    if mappable[1] is not None:
        fig.colorbar(mappable[1], ax=list(axes[:, 1]), shrink=0.6, pad=0.02).set_label(
            "% of a cell's molecules\nper neighbor", fontsize=7)
    handles = [Line2D([], [], marker="o", ls="", mfc="#c6dbef", mec="#555555", ms=np.sqrt(_overview_size(n)),
                      label=f"{n} genes") for n in (2, 10, 50)]
    handles.append(Line2D([], [], marker="o", ls="", mfc="none", mec="#c0392b", ms=np.sqrt(_overview_size(10)),
                          label="ring: genes the test called"))
    handles.append(Line2D([], [], marker="o", ls="", mfc="none", mec="#4a78a8", ms=np.sqrt(60.0),
                          label="open: effect below twice its error, or few contacts"))
    handles.append(Patch(facecolor="white", edgecolor="#b0b0b0", hatch="////",
                         label=f"hatched: fewer than {min_neighbors:g} neighbors per target cell"))
    handles.append(Patch(facecolor="#f2f2f2", edgecolor="#d0d0d0", label="grey: not testable"))
    fig.legend(handles=handles, loc="outside lower left", ncol=3, frameon=False, fontsize=7, handletextpad=0.4)
    return fig
