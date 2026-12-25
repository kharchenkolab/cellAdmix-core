"""The audit against tables stored from an earlier build.

``data/audit_stored_inputs.json`` holds a small section: counts of cells by
genes, a cell table in an order other than that of the counts which also
holds cells without counts, labels, and the counts after a correction.
``data/audit_stored_tables.json`` holds the tables the audit gave for it
when the audit summed a sparse matrix (the build of commit 4f3960a). The
audit on the matrix and the audit on counts held in the core must both give
these tables: a mistake in the loop over the pairs, which both share, shows
here and not in a comparison of the two with each other.

``python test_audit_stored_tables.py --write`` writes the tables with the
installed build (and the inputs when they are absent)."""

import json
import sys
import unittest
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

DATA = Path(__file__).parent / "data"
INPUTS = DATA / "audit_stored_inputs.json"
TABLES = DATA / "audit_stored_tables.json"
AUDIT = dict(neighbor_k=6, min_target_cells=50, min_reference_cells=20, min_excess=50)


def make_inputs(seed=5, side=18):
    """A grid of cells, type A on the left and B on the right, with A's
    genes planted into the B cells of the two columns next to A at A's
    proportions, and extra a4 in the same cells (expression induced next to
    A, which the screen of the marker panel finds). The A cells within 100
    micrometers of B hold more than the 30,000 molecules that the profile of
    the interface asks for, so that profile is the one of those cells."""
    rng = np.random.default_rng(seed)
    genes = [f"a{i}" for i in range(5)] + [f"b{i}" for i in range(5)] + ["h1"]
    cell_ids, x, y, labels, rows = [], [], [], [], []
    for gy in range(side):
        for gx in range(side):
            c = len(cell_ids)
            is_a = gx < side // 2
            cell_ids.append(f"c{c:03d}")
            x.append(gx * 30.0 + 15.0 + float(rng.integers(-5, 6)))
            y.append(gy * 30.0 + 15.0 + float(rng.integers(-5, 6)))
            labels.append("A" if is_a else "B")
            count = np.zeros(len(genes), dtype=int)
            own = rng.multinomial(600, [0.2] * 5)
            if is_a:
                count[0:5] += own
            else:
                count[5:10] += own
                near = max(0, 2 - (gx - side // 2))        # 2 and 1 in the two columns next to A
                count[0:5] += rng.multinomial(60 * near, [0.2] * 5)
                count[4] += 80 * near
            count[10] = 100
            rows.append(count)
    counts = np.array(rows)
    # the counts after a correction: half of A's genes removed from the B
    # cells, and a tenth of b0 from every cell
    after = counts.copy()
    is_b = np.array(labels) == "B"
    after[is_b, 0:5] -= after[is_b, 0:5] // 2
    after[:, 5] -= after[:, 5] // 10
    # the cell table: every cell with counts and twelve cells without, in
    # another order; four cells with counts have no label
    extra = [f"x{i:02d}" for i in range(12)]
    table_ids = cell_ids + extra
    table_x = x + [float(v) for v in rng.uniform(0, side * 30.0, len(extra)).round(1)]
    table_y = y + [float(v) for v in rng.uniform(0, side * 30.0, len(extra)).round(1)]
    table_labels = labels + ["A" if i % 2 else "B" for i in range(len(extra))]
    order = rng.permutation(len(table_ids)).tolist()
    unlabeled = set(cell_ids[i] for i in (7, 100, 200, 301))
    return dict(
        genes=genes, cells=cell_ids,
        counts=[[int(v) for v in r] for r in counts], counts_after=[[int(v) for v in r] for r in after],
        table=dict(cell_id=[table_ids[i] for i in order], x=[table_x[i] for i in order],
                   y=[table_y[i] for i in order]),
        annotation={c: l for c, l in zip(table_ids, table_labels) if c not in unlabeled})


def load_inputs():
    raw = json.loads(INPUTS.read_text())
    genes, cells = raw["genes"], raw["cells"]
    to_matrix = lambda rows: sparse.csc_matrix(np.array(rows, dtype=float).T)
    return dict(genes=genes, cells=cells, counts=to_matrix(raw["counts"]),
                after=to_matrix(raw["counts_after"]), table=pd.DataFrame(raw["table"]),
                annotation=pd.Series(raw["annotation"]))


class MatrixCorrection:
    """A correction known by its count matrix (genes x cells) only."""

    def __init__(self, matrix, genes, cells):
        self._counts = (matrix, list(genes), list(cells))

    def counts(self):
        return self._counts


def audit_tables(audit, correction):
    """Every table of the audit and of its evaluation of the correction."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pairs = audit.pairs()
        first = pairs[pairs["detected"]].iloc[0]
        report = audit.evaluate(correction, yardstick_min_molecules=50)
        markers = audit.markers(first["source"], first["target"])
        out = dict(
            pairs=pairs, skipped_pairs=audit.skipped_pairs(), detection_evidence=audit.detection_evidence(),
            exposure=audit.exposure(), exposure_pair=audit.exposure(first["source"], first["target"]),
            exposure_pair_all_markers=audit.exposure(first["source"], first["target"], strict=False),
            exposure_corrected=audit.exposure(correction=correction),
            exposure_pair_corrected=audit.exposure(first["source"], first["target"], correction=correction),
            remaining=audit.remaining({"corrected": correction}),
            evaluation_pairs=report.pairs(), false_removal=report.false_removal(), yardstick=report.yardstick(),
            yardstick_genes=report.yardstick_genes(),
            summary=pd.DataFrame({k: [v] for k, v in report.summary().items()}),
            markers=pd.DataFrame(dict(
                kind=["pool"] * len(markers["pool"]) + ["strict"] * len(markers["strict"])
                + ["induced"] * len(markers["induced"]),
                gene=list(markers["pool"]) + list(markers["strict"]) + list(markers["induced"]))),
            induced_stats=markers["induced_stats"])
    return out


def plain(frame):
    """A table as lists per column: numbers as numbers, all else as text."""
    out = {}
    for name in frame.columns:
        column = frame[name]
        if pd.api.types.is_bool_dtype(column):
            out[str(name)] = [bool(v) for v in column]
        elif pd.api.types.is_numeric_dtype(column):
            out[str(name)] = [float(v) for v in column]
        else:
            out[str(name)] = [str(v) for v in column]
    return out


def write_tables():
    from celladmix.audit import CellAdmixAudit
    import celladmix

    DATA.mkdir(exist_ok=True)
    if not INPUTS.exists():
        INPUTS.write_text(json.dumps(make_inputs()))
    d = load_inputs()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        audit = CellAdmixAudit((d["counts"], d["genes"], d["cells"]), d["table"], d["annotation"], **AUDIT)
    tables = audit_tables(audit, MatrixCorrection(d["after"], d["genes"], d["cells"]))
    TABLES.write_text(json.dumps({name: plain(t) for name, t in tables.items()}, indent=0))
    print("written", TABLES, "with", celladmix.__file__)


class StoredTablesTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = load_inputs()
        cls.stored = json.loads(TABLES.read_text())

    def assert_tables(self, tables, stored=None, exact=False):
        stored = self.stored if stored is None else stored
        self.assertEqual(sorted(tables), sorted(stored))
        for name, table in tables.items():
            got = plain(table) if isinstance(table, pd.DataFrame) else table
            want = stored[name]
            self.assertEqual(list(got), list(want), name)
            for column in got:
                a, b = got[column], want[column]
                self.assertEqual(len(a), len(b), f"{name}.{column}")
                if a and isinstance(b[0], float) and not isinstance(b[0], bool):
                    if exact:
                        np.testing.assert_array_equal(np.array(a), np.array(b), err_msg=f"{name}.{column}")
                    else:
                        np.testing.assert_allclose(np.array(a), np.array(b), rtol=1e-9, atol=1e-12,
                                                   equal_nan=True, err_msg=f"{name}.{column}")
                else:
                    self.assertEqual(a, b, f"{name}.{column}")

    def held(self, matrix, genes, cells, threads=2):
        from celladmix import _core
        from celladmix.audit import _CoreCounts

        matrix = sparse.csc_matrix(matrix)
        return _CoreCounts(_core.matrix_cell_gene_counts(
            matrix.indptr, matrix.indices, matrix.data, list(genes), list(cells)), threads)

    def test_matrix_audit_and_core_audit_give_the_stored_tables(self):
        from celladmix.audit import CellAdmixAudit, _CoreCounts, _MatrixCounts

        d = self.d
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            on_matrix = CellAdmixAudit((d["counts"], d["genes"], d["cells"]), d["table"], d["annotation"], **AUDIT)
            on_core = CellAdmixAudit(self.held(d["counts"], d["genes"], d["cells"]), d["table"], d["annotation"],
                                     **AUDIT)
        self.assertIsInstance(on_matrix._counts, _MatrixCounts)
        self.assertIsInstance(on_core._counts, _CoreCounts)
        # the rows of the cell table are not the positions among the counts
        ids = d["table"]["cell_id"].tolist()
        self.assertNotEqual([c for c in ids if c in set(d["cells"])], d["cells"])
        self.assertGreater(len(set(ids) - set(d["cells"])), 0)
        self.assertTrue(on_matrix.pairs()["detected"].any())
        # (a gene left out of a panel as induced: its statistics depend on the profile of the interface)
        self.assertGreater(len(self.stored["induced_stats"]["gene"]), 0)

        correction = MatrixCorrection(d["after"], d["genes"], d["cells"])
        from_matrix = audit_tables(on_matrix, correction)
        from_core = audit_tables(on_core, correction)
        self.assert_tables(from_matrix)
        self.assert_tables(from_core)
        self.assert_tables(from_core, {name: plain(t) for name, t in from_matrix.items()}, exact=True)

        # The same correction with its genes and its cells in another order,
        # as a matrix and as counts held in the core.
        gene_order = [3, 0, 6, 10, 5, 9, 1, 4, 8, 2, 7]
        cell_order = np.random.default_rng(3).permutation(len(d["cells"]))
        permuted = sparse.csc_matrix(d["after"].toarray()[gene_order][:, cell_order])
        permuted_genes = [d["genes"][i] for i in gene_order]
        permuted_cells = [d["cells"][i] for i in cell_order]
        other_genes = sparse.csc_matrix(d["after"].toarray()[gene_order])

        class HeldCorrection(MatrixCorrection):
            def __init__(inner, matrix, genes, cells):
                super().__init__(matrix, genes, cells)
                inner.asked = 0

            def _cell_gene_counts(inner, num_threads=1):
                inner.asked += 1
                return self.held(*inner._counts, num_threads).handle

        variants = [
            MatrixCorrection(permuted, permuted_genes, permuted_cells),
            MatrixCorrection(other_genes, permuted_genes, d["cells"]),
            HeldCorrection(d["after"], d["genes"], d["cells"]),
            HeldCorrection(other_genes, permuted_genes, d["cells"]),
            HeldCorrection(permuted, permuted_genes, permuted_cells),
        ]
        for variant in variants:
            for audit in (on_matrix, on_core):
                self.assert_tables(audit_tables(audit, variant), {name: plain(t) for name, t in from_matrix.items()},
                                   exact=True)
        # (the audit on counts in the core asked the held corrections for theirs)
        self.assertGreater(variants[2].asked, 0)
        self.assertIsInstance(on_core._counts_after(variants[2]), _CoreCounts)

    def test_labels_that_are_not_text(self):
        from celladmix.audit import CellAdmixAudit

        d = self.d
        as_text = d["annotation"]
        codes = as_text.map({"A": 1, "B": 2})
        kinds = dict(
            integers=codes.astype(np.int64), floats=codes.astype(float),
            categories=as_text.astype("category"), nullable=codes.astype("Int64"))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            reference = CellAdmixAudit((d["counts"], d["genes"], d["cells"]), d["table"], as_text, **AUDIT).pairs()
            for name, annotation in kinds.items():
                on_matrix = CellAdmixAudit((d["counts"], d["genes"], d["cells"]), d["table"], annotation, **AUDIT)
                on_core = CellAdmixAudit(self.held(d["counts"], d["genes"], d["cells"]), d["table"], annotation,
                                         **AUDIT)
                pairs = on_core.pairs()
                pd.testing.assert_frame_equal(pairs, on_matrix.pairs(), check_exact=True)
                self.assertEqual(sorted(set(pairs["source"])), sorted(str(v) for v in set(annotation.dropna())), name)
                # the same estimates under the other names of the types
                np.testing.assert_array_equal(pairs["admixed_molecules"].to_numpy(),
                                              reference["admixed_molecules"].to_numpy())


if __name__ == "__main__":
    if "--write" in sys.argv:
        write_tables()
    else:
        unittest.main()
