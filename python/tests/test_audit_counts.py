"""The audit on counts held in the core against the audit on the same counts
as a sparse matrix: the compact counts and their sums, every audit table,
the evaluation of a correction stored as a run and of one that exists as a
matrix, the exposure and remaining tables, the audit from the dataset, and
the matrix built on demand. Every comparison is for exact equality."""

import pickle
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).parent))
from test_generative import make_split_bundle  # noqa: E402

AUDIT = dict(neighbor_k=6, min_target_cells=50, min_reference_cells=20, min_excess=50)


def frames_equal(test, a, b):
    pd.testing.assert_frame_equal(a.reset_index(drop=True), b.reset_index(drop=True), check_exact=True)


class MatrixOnly:
    """A correction that offers its counts as a matrix only, as the audit
    took every correction before counts were held in the core."""

    def __init__(self, correction):
        self._correction = correction

    def counts(self):
        return self._correction.counts()


class AuditCountsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix
        from celladmix.audit import CellAdmixAudit

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation, cls.planted = make_split_bundle(root / "bundle")
        cls.annotation = annotation.set_index("cell_id")["cell_type"]
        cls.ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                           annotation=cls.annotation, num_threads=2)
        cls.fit = cls.ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                             nmf_train_max_rows=200, seed=11, verbose=False)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.core = cls.fit.audit_admixture(**AUDIT)
            cls.matrix = CellAdmixAudit(cls.fit.counts(), cls.fit.cell_factors(), cls.ds.annotation, **AUDIT)
            cls.model = cls.core.fit_generative(num_threads=2, verbose=False)
            cls.realized = cls.model.realize(cls.fit, name="realized_for_counts", seed=3)
            cls.count_level = cls.model.correct()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_compact_counts_and_their_sums_equal_the_matrix(self):
        from celladmix import _core

        matrix, genes, cells = self.fit.counts()
        for threads in (1, 3):
            held = _core.run_cell_gene_counts(str(self.fit.run_path), threads)
            self.assertEqual((held.n_genes, held.n_cells, held.n_entries), (*matrix.shape, matrix.nnz))
            self.assertEqual(held.genes(), list(genes))
            self.assertEqual(held.cells(), list(cells))
            arrays = held.to_arrays()
            np.testing.assert_array_equal(arrays["data"], matrix.data)
            np.testing.assert_array_equal(arrays["indices"], matrix.indices)
            np.testing.assert_array_equal(arrays["indptr"], matrix.indptr)
            np.testing.assert_array_equal(held.totals(threads), np.asarray(matrix.sum(axis=0)).ravel())
            some_cells = np.arange(0, matrix.shape[1], 3)
            some_genes = np.array([matrix.shape[0] - 1, 0, 2])
            np.testing.assert_array_equal(held.gene_sums(some_cells, threads),
                                          np.asarray(matrix[:, some_cells].sum(axis=1)).ravel())
            np.testing.assert_array_equal(held.set_sums(some_genes, some_cells, threads),
                                          np.asarray(matrix[some_genes][:, some_cells].sum(axis=0)).ravel())
        with self.assertRaises(RuntimeError):
            held.gene_sums(np.array([matrix.shape[1]]), 1)
        # Positions are taken in any integer width and checked before they
        # are narrowed; a boolean mask, which would read as the positions 0
        # and 1, and numbers that are not whole are refused.
        want = np.asarray(matrix[:, some_cells].sum(axis=1)).ravel()
        for width in (np.int64, np.int32, np.uint8, np.uint64):
            np.testing.assert_array_equal(held.gene_sums(some_cells[some_cells < 200].astype(width), 1),
                                          np.asarray(matrix[:, some_cells[some_cells < 200]].sum(axis=1)).ravel())
        np.testing.assert_array_equal(held.gene_sums(some_cells.astype(np.int64), 1), want)
        np.testing.assert_array_equal(held.set_sums(some_genes.astype(np.int64), some_cells.astype(np.int64), 1),
                                      np.asarray(matrix[some_genes][:, some_cells].sum(axis=0)).ravel())
        np.testing.assert_array_equal(held.gene_sums(np.array([]), 1), np.zeros(matrix.shape[0]))
        mask = np.zeros(matrix.shape[1], dtype=bool)
        mask[some_cells] = True
        with self.assertRaisesRegex(RuntimeError, "cells.*boolean mask"):
            held.gene_sums(mask, 1)
        with self.assertRaisesRegex(RuntimeError, "genes.*boolean mask"):
            held.set_sums(np.array([True, False]), some_cells, 1)
        with self.assertRaisesRegex(RuntimeError, "cells.*boolean mask"):
            held.set_sums(some_genes, mask, 1)
        for beyond in (2**32, 2**32 + 1, -1, matrix.shape[1]):   # 2^32 would narrow to the position 0
            with self.assertRaisesRegex(RuntimeError, f"position {beyond} is outside"):
                held.gene_sums(np.array([0, beyond], dtype=np.int64), 1)
            with self.assertRaisesRegex(RuntimeError, f"position {beyond} is outside"):
                held.set_sums(some_genes, np.array([beyond], dtype=np.int64), 1)
        with self.assertRaisesRegex(RuntimeError, "genes: position 4294967296 is outside"):
            held.set_sums(np.array([2**32], dtype=np.int64), some_cells, 1)
        with self.assertRaisesRegex(RuntimeError, "whole-number positions"):
            held.gene_sums(np.array([0.0, 1.5]), 1)
        # The count accessors give their arrays as numpy arrays.
        raw = _core.collect_counts(str(self.fit.run_path), 2)
        for key in ("data", "indices", "indptr"):
            self.assertIsInstance(raw[key], np.ndarray)
        self.assertEqual(raw["indptr"].dtype, np.int64)
        # The row pointer of the held counts is 64-bit as well, so a matrix
        # built from more than 2^31 - 1 entries keeps its positions.
        self.assertEqual(held.to_arrays()["indptr"].dtype, np.int64)

    def test_audit_tables_are_those_of_the_matrix_audit(self):
        from celladmix.audit import _CoreCounts, _MatrixCounts

        self.assertIsInstance(self.core._counts, _CoreCounts)
        self.assertIsInstance(self.matrix._counts, _MatrixCounts)
        pairs = self.core.pairs()
        self.assertTrue(pairs["detected"].any())
        frames_equal(self, pairs, self.matrix.pairs())
        frames_equal(self, self.core.skipped_pairs(), self.matrix.skipped_pairs())
        frames_equal(self, self.core.detection_evidence(), self.matrix.detection_evidence())
        for source, target in zip(pairs["source"], pairs["target"]):
            a, b = self.core.markers(source, target), self.matrix.markers(source, target)
            self.assertEqual((a["pool"], a["strict"], a["induced"]), (b["pool"], b["strict"], b["induced"]))
            frames_equal(self, a["induced_stats"], b["induced_stats"])
        frames_equal(self, self.core.exposure(), self.matrix.exposure())
        np.testing.assert_array_equal(self.core._totals, self.matrix._totals)
        self.assertTrue(self.core._genes.identical(self.matrix._genes))
        self.assertTrue(self.core._cells.identical(self.matrix._cells))
        np.testing.assert_array_equal(self.core._profiles, self.matrix._profiles)

    def reports_equal(self, a, b):
        frames_equal(self, a.pairs(), b.pairs())
        frames_equal(self, a.false_removal(), b.false_removal())
        frames_equal(self, a.yardstick(), b.yardstick())
        frames_equal(self, a.yardstick_genes(), b.yardstick_genes())
        self.assertEqual({k: repr(v) for k, v in a.summary().items()}, {k: repr(v) for k, v in b.summary().items()})

    def test_evaluation_of_a_stored_correction_and_of_a_matrix_correction(self):
        from celladmix.audit import _CoreCounts, _MatrixCounts

        pair = self.core.pairs(detected_only=True).iloc[0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # A correction stored as a run: its counts are held in the core
            # for the audit of a fit, and taken as a matrix otherwise.
            self.assertIsInstance(self.core._counts_after(self.realized), _CoreCounts)
            self.assertIsInstance(self.core._counts_after(MatrixOnly(self.realized)), _MatrixCounts)
            self.assertIsInstance(self.matrix._counts_after(self.realized), _MatrixCounts)
            # A correction that exists as a matrix of fractional counts.
            self.assertIsInstance(self.core._counts_after(self.count_level), _MatrixCounts)
            self.assertTrue(np.any(self.count_level.counts()[0].data % 1 != 0))
            for correction in (self.realized, self.count_level):
                on_core = self.core.evaluate(correction, yardstick_min_molecules=50)
                self.assertGreater(len(on_core.pairs()), 0)
                self.assertGreater(len(on_core.yardstick_genes()), 0)
                self.reports_equal(on_core, self.matrix.evaluate(correction, yardstick_min_molecules=50))
                self.reports_equal(on_core, self.core.evaluate(MatrixOnly(correction), yardstick_min_molecules=50))
                for audit in (self.matrix,):
                    frames_equal(self, self.core.exposure(correction=correction), audit.exposure(correction=correction))
                    frames_equal(self, self.core.exposure(pair.source, pair.target, correction=correction),
                                 audit.exposure(pair.source, pair.target, correction=correction))
                    frames_equal(self, self.core.exposure(pair.source, pair.target, correction=correction, strict=False),
                                 audit.exposure(pair.source, pair.target, correction=correction, strict=False))
                    frames_equal(self, self.core.remaining({"c": correction}), audit.remaining({"c": correction}))

    def test_matrix_on_demand_and_a_stored_audit(self):
        from celladmix.audit import _MatrixCounts

        matrix, genes, cells = self.fit.counts()
        built = self.core._matrix
        self.assertTrue(sparse.isspmatrix_csc(built))
        self.assertEqual((built != matrix).nnz, 0)
        np.testing.assert_array_equal(built.indices, matrix.indices)
        self.assertIs(self.core._matrix, built)   # built once
        # The generative model of the audit on core counts is that of the matrix audit.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            other = self.matrix.fit_generative(num_threads=2, init="clusters", verbose=False)
            mine = self.core.fit_generative(num_threads=2, init="clusters", verbose=False)
        np.testing.assert_array_equal(np.asarray(mine._removed), np.asarray(other._removed))
        # A stored audit carries its counts as a matrix and gives the same tables.
        restored = pickle.loads(pickle.dumps(self.core))
        self.assertIsInstance(restored._counts, _MatrixCounts)
        frames_equal(self, restored.pairs(), self.core.pairs())
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.reports_equal(restored.evaluate(self.realized, yardstick_min_molecules=50),
                               self.core.evaluate(self.realized, yardstick_min_molecules=50))

    def test_stored_audit_keeps_no_matrix_and_an_earlier_stored_form_is_read(self):
        from celladmix.audit import CellAdmixAudit, _CoreCounts, _MatrixCounts

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fresh = self.fit.audit_admixture(**AUDIT)
        self.assertIsNone(fresh._counts._matrix)
        restored = pickle.loads(pickle.dumps(fresh))
        # storing built the matrix for the stored copy only
        self.assertIsInstance(fresh._counts, _CoreCounts)
        self.assertIsNone(fresh._counts._matrix)
        self.assertIsInstance(restored._counts, _MatrixCounts)
        # a matrix the audit built for a step of its own is used and kept
        built = fresh._matrix
        pickle.dumps(fresh)
        self.assertIs(fresh._counts._matrix, built)

        # The state of an audit stored before the counts were held apart
        # from it: the matrix under ``_matrix`` and no ``_counts``.
        state = dict(self.matrix.__getstate__())
        counts = state.pop("_counts")
        state["_matrix"] = counts.matrix
        self.assertNotIn("_counts", state)
        earlier = CellAdmixAudit.__new__(CellAdmixAudit)
        earlier.__setstate__(state)
        self.assertIsInstance(earlier._counts, _MatrixCounts)
        self.assertEqual((earlier._matrix != self.matrix._matrix).nnz, 0)
        again = pickle.loads(pickle.dumps(earlier))
        for audit in (restored, earlier, again):
            frames_equal(self, audit.pairs(), self.core.pairs())
            frames_equal(self, audit.exposure(), self.core.exposure())
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                self.reports_equal(audit.evaluate(self.realized, yardstick_min_molecules=50),
                                   self.core.evaluate(self.realized, yardstick_min_molecules=50))
                frames_equal(self, audit.remaining({"c": self.realized}), self.core.remaining({"c": self.realized}))

    def test_labels_looked_up_once_and_neighbors_on_several_threads(self):
        from celladmix._score_utils import (
            cell_annotation_labels, source_exposure_counts, source_nearest_distance)

        cells = self.fit.cell_factors()
        ids = cells["cell_id"].astype(str)
        direct = lambda ann: [str(ann.get(str(c), None)) for c in ids]
        series = self.ds.annotation
        partial = series.iloc[::3]                                    # cells without a label
        with_missing = series.astype(object).copy()
        with_missing.iloc[1] = np.nan
        numbers = pd.Series(np.arange(len(series)) % 3, index=series.index)
        repeated = pd.concat([series, series.iloc[:5]])               # an index that is not unique
        codes = pd.Series(np.arange(len(series)) % 3 + 1, index=series.index)
        nullable = codes.astype("Int64").copy()
        nullable.iloc[2] = pd.NA
        by_number = pd.Series(series.to_numpy(), index=np.arange(len(series)))   # ids that are not text
        kinds = (series, partial, with_missing, numbers, repeated, dict(series), dict(partial),
                 codes.astype(np.int64), codes.astype(float), series.astype("category"), nullable,
                 codes.astype(bool), by_number)
        for annotation in kinds:
            self.assertEqual(cell_annotation_labels(ids, annotation), direct(annotation))
        self.assertEqual(set(cell_annotation_labels(ids, by_number)), {"None"})
        self.assertEqual(set(cell_annotation_labels(ids, codes.astype(float))), {"1.0", "2.0", "3.0"})
        labels = cell_annotation_labels(ids, series)
        for k in (6, 30):
            one, types = source_exposure_counts(cells, series, neighbor_k=k)
            self.assertGreater(one.sum(), 0)
            for threads in (2, 5):
                again, again_types = source_exposure_counts(cells, series, neighbor_k=k, labels=labels,
                                                            num_threads=threads)
                np.testing.assert_array_equal(again, one)
                self.assertEqual(again_types, types)
        near, near_types = source_nearest_distance(cells, series)
        np.testing.assert_array_equal(source_nearest_distance(cells, series, labels=labels, num_threads=4)[0], near)

    def test_type_profiles_of_several_audits_are_those_of_their_matrices(self):
        from celladmix.collection import CellAdmixCollectionAudit

        both = CellAdmixCollectionAudit(None, {"s1": self.core, "s2": self.matrix})
        profiles, n_cells = both._type_profiles()
        matrix = self.matrix._matrix.tocsc()
        types = self.matrix._ctypes.reindex(pd.Index(np.asarray(self.matrix._cells).astype(str)))
        self.assertGreater(len(profiles), 2)
        for (sample, t), profile in profiles.items():
            cols = np.flatnonzero((types == t).to_numpy())
            v = np.asarray(matrix[:, cols].sum(axis=1)).ravel()
            np.testing.assert_array_equal(profile.to_numpy(), v / v.sum())
            self.assertEqual(n_cells[(sample, t)], len(cols))
        twice = CellAdmixCollectionAudit(None, {"s1": self.matrix, "s2": self.matrix})
        frames_equal(self, both.sample_distances(), twice.sample_distances())
        frames_equal(self, both.annotation_agreement(), twice.annotation_agreement())

    def test_dataset_audit_is_that_of_the_store_matrix(self):
        from celladmix.audit import CellAdmixAudit, _CoreCounts

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from_dataset = self.ds.audit_admixture(**AUDIT)
            matrix, genes, cells, table = self.ds._store_counts()
            from_matrix = CellAdmixAudit((matrix, genes, cells), table, self.ds.annotation, **AUDIT)
        self.assertIsInstance(from_dataset._counts, _CoreCounts)
        self.assertTrue(from_dataset.pairs()["detected"].any())
        frames_equal(self, from_dataset.pairs(), from_matrix.pairs())
        frames_equal(self, from_dataset.detection_evidence(), from_matrix.detection_evidence())
        frames_equal(self, from_dataset.exposure(), from_matrix.exposure())


if __name__ == "__main__":
    unittest.main()
