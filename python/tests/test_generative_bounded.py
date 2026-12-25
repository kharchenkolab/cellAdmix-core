"""What the generative model holds: the counts stay in the core, where the
audit holds them, the two removals stay in the core as well, and Python
builds a sparse matrix only when a step asks for one.

A model fitted from an audit of a fit builds no matrix, neither for the fit
nor for its cell summary or its correction; its removal is read from the
core's memory without a copy; the sums the bindings receive equal those of
the matrix expressions; a model stored with pickle carries its removal; the
corrected counts written to a file by row groups read back as the matrix;
and an audit built from a matrix is fitted from the arrays of that matrix
in place, whatever their integer and floating-point types."""

import pickle
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
from test_generative_identity import AUDIT, fitted_bundle  # noqa: E402


class GenerativeBoundedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.ds, cls.fit = fitted_bundle(Path(cls.tmp.name), "induced", induced=True, side=26)
        cls.kwargs = dict(neighbor_k=24, induced_z=4.0, num_threads=2, verbose=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def audit(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.fit.audit_admixture(**AUDIT)

    def model(self, audit=None, **kwargs):
        audit = self.audit() if audit is None else audit
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return audit.fit_generative(**dict(self.kwargs, **kwargs))

    def test_the_fit_its_summary_and_its_correction_build_no_matrix(self):
        from celladmix.audit import _CoreCounts

        audit = self.audit()
        self.assertIsInstance(audit._counts, _CoreCounts)
        model = self.model(audit)
        self.assertIsNone(audit._counts._matrix)
        summary = model.cell_summary()
        correction = model.correct()
        model.correct(retain_induced=False).cell_summary()
        repr(model)
        model.programs()
        model.composition()
        model.related_types()
        self.assertIsNone(audit._counts._matrix)
        self.assertFalse(hasattr(correction, "_matrix"))
        # the corrected counts are built on request, and the counts of the audit are still not kept as a matrix
        matrix, genes, cells = correction.counts()
        self.assertIsNone(audit._counts._matrix)
        self.assertEqual(matrix.shape, (len(genes), len(cells)))
        self.assertIsNot(correction.counts()[0], matrix)
        # the same numbers as the matrix expressions give
        counts = audit._counts.build_matrix()
        removed = np.asarray(model._removed)
        expected = sp.csc_matrix((np.maximum(counts.data - removed, 0.0), counts.indices, counts.indptr), shape=counts.shape)
        self.assertEqual(abs(matrix - expected).sum(), 0.0)
        column = np.repeat(np.arange(counts.shape[1]), np.diff(counts.indptr))
        before = np.bincount(column, weights=counts.data, minlength=counts.shape[1])
        taken = np.clip(np.bincount(column, weights=removed, minlength=counts.shape[1]), 0.0, before)
        self.assertTrue(np.array_equal(summary["n_molecules_before"].to_numpy(), before))
        self.assertTrue(np.array_equal(summary["n_removed"].to_numpy(), taken))
        self.assertTrue(np.array_equal(correction.cell_summary()["n_removed"].to_numpy(), taken))

    def test_the_removal_is_read_from_the_core_without_a_copy(self):
        model = self.model()
        removed, again = model._removed, model._removed
        self.assertEqual(removed.dtype, np.float64)
        self.assertEqual(len(removed), model._removal.n_entries)
        self.assertTrue(np.shares_memory(removed, again))
        self.assertFalse(removed.flags.writeable)
        with self.assertRaises(ValueError):
            removed[0] = 1.0
        self.assertFalse(np.shares_memory(removed, model._removed_strict))
        # the array keeps the removal alive after the model is gone
        total = float(removed.sum())
        del model
        self.assertEqual(float(removed.sum()), total)
        # the sums per cell in the two precisions differ at most in the last digits
        model = self.model()
        plain = model._removal.cell_sums(True, False, 1)
        extended = model._removal.cell_sums(True, True, 3)
        self.assertTrue(np.allclose(plain, extended, rtol=1e-12, atol=0.0))
        pointer = np.asarray(model._removal.row_pointer())
        self.assertEqual(pointer[0], 0)
        self.assertEqual(pointer[-1], len(removed))
        self.assertEqual(len(pointer), len(model._cells) + 1)

    def test_a_stored_model_carries_its_removal(self):
        model = self.model()
        back = pickle.loads(pickle.dumps(model))
        self.assertTrue(np.array_equal(np.asarray(back._removed), np.asarray(model._removed)))
        self.assertTrue(np.array_equal(np.asarray(back._removed_strict), np.asarray(model._removed_strict)))
        pd.testing.assert_frame_equal(back.cell_summary(), model.cell_summary())
        self.assertEqual(abs(back.correct().counts()[0] - model.correct().counts()[0]).sum(), 0.0)
        # a correction is stored with its model
        correction = pickle.loads(pickle.dumps(model.correct()))
        self.assertEqual(abs(correction.counts()[0] - model.correct().counts()[0]).sum(), 0.0)

    def test_entry_positions_are_those_of_the_matrix(self):
        audit = self.audit()
        counts = audit._counts.build_matrix()
        position = sp.csc_matrix((np.arange(counts.nnz) + 1, counts.indices, counts.indptr), shape=counts.shape)
        rng = np.random.default_rng(3)
        genes = rng.choice(counts.shape[0], size=5, replace=True)
        cells = rng.choice(counts.shape[1], size=200, replace=True)
        got = audit._counts.handle.entry_positions(genes, cells, 2)
        self.assertEqual(got.dtype, np.int64)
        expected = np.asarray(position[genes][:, cells].todense()) - 1
        self.assertTrue(np.array_equal(got, expected))
        self.assertTrue((got == -1).any())
        self.assertTrue((got >= 0).any())
        with self.assertRaises(Exception):
            audit._counts.handle.entry_positions(np.array([counts.shape[0]]), cells)
        raw = audit._counts.handle.to_arrays(values=False)
        self.assertNotIn("data", raw)
        self.assertTrue(np.array_equal(raw["indices"], counts.indices))
        self.assertTrue(np.array_equal(raw["indptr"], counts.indptr))

    def test_retained_responses_change_the_removal_at_the_entries_of_the_called_genes(self):
        model = self.model()
        target = next(iter(model._components["cells_of"]))
        exposure, types, pos = model._exposure()
        source = next(t for t in types if t != target)
        genes = np.asarray(model._genes).astype(str)
        called = pd.DataFrame(dict(source=source, target=target, gene=[genes[0], genes[2]],
                                   contact_rate=[0.5, 0.25], called=True))
        kept = model.retain_responses(called)
        # the positions taken one gene at a time, and all genes at once, give the same removal
        from unittest import mock

        from celladmix import generative

        more = pd.concat([called, pd.DataFrame(dict(source=source, target=target, gene=[genes[1], genes[3], genes[0]],
                                                    contact_rate=[0.1, 0.2, 0.3], called=True))], ignore_index=True)
        self.assertGreater(generative._POSITION_VALUES, 1 << 20)
        with mock.patch.object(generative, "_POSITION_VALUES", 1):
            two = np.array(model.retain_responses(called)._removed)
            five = np.array(model.retain_responses(more)._removed)
        self.assertTrue(np.array_equal(two, np.asarray(kept._removed)))
        self.assertTrue(np.array_equal(five, np.asarray(model.retain_responses(more)._removed)))
        self.assertLess(float(five.sum()), float(two.sum()))
        # the same change made on the matrix
        counts = model._audit._counts.build_matrix()
        position = sp.csc_matrix((np.arange(counts.nnz) + 1, counts.indices, counts.indptr), shape=counts.shape)
        cols = model._components["cells_of"][target]
        contact = exposure[pos[cols], types.index(source)].astype(float)
        expected = np.array(model._removed)
        for gene, rate in zip(called["gene"], called["contact_rate"]):
            g = list(genes).index(gene)
            p = np.asarray(position[g, cols].todense()).ravel() - 1
            ok = p >= 0
            expected[p[ok]] = np.maximum(expected[p[ok]] - rate * contact[ok], 0.0)
        self.assertTrue(np.array_equal(np.asarray(kept._removed), expected))
        self.assertLess(float(expected.sum()), float(np.asarray(model._removed).sum()))
        # the model it came from is unchanged, and the two share the removal without retention
        self.assertTrue(np.shares_memory(kept._removed_strict, model._removed_strict))
        self.assertFalse(np.shares_memory(kept._removed, model._removed))

    def test_the_corrected_counts_written_by_row_groups_read_back_as_the_matrix(self):
        import pyarrow.parquet as pq
        from celladmix import read_corrected_counts
        from celladmix.audit import CellAdmixAudit

        audit = self.audit()
        model = self.model(audit)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from_matrix = CellAdmixAudit(self.fit.counts(), self.fit.cell_factors(), self.ds.annotation, **AUDIT)
        on_matrix = self.model(from_matrix, init=self.fit)
        # a matrix in which three cells hold no counts
        counts, count_genes, count_cells = self.fit.counts()
        emptied = sp.lil_matrix(counts)
        for column in (0, 17, counts.shape[1] - 1):
            emptied[:, column] = 0
        emptied = sp.csc_matrix(emptied)
        emptied.eliminate_zeros()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from_emptied = CellAdmixAudit((emptied, count_genes, count_cells), self.fit.cell_factors(),
                                          self.ds.annotation, **AUDIT)
        on_emptied = self.model(from_emptied, init=self.fit)
        root = Path(self.tmp.name)
        for name, m in (("core", model), ("matrix", on_matrix), ("emptied", on_emptied)):
            for retain in (True, False):
                correction = m.correct(retain_induced=retain)
                path = correction.write_counts(root / f"corrected_{name}_{retain}.parquet", rows_per_group=250)
                expected, genes, cells = correction.counts()
                matrix, file_genes, file_cells, original = read_corrected_counts(path, original=True)
                self.assertEqual(file_genes, [str(g) for g in genes])
                self.assertEqual(file_cells, [str(c) for c in cells])
                self.assertTrue(np.array_equal(matrix.indptr, expected.indptr))
                self.assertTrue(np.array_equal(matrix.indices, expected.indices))
                self.assertTrue(np.array_equal(matrix.data, expected.data))
                self.assertEqual(abs(original - m._count_matrix()).sum(), 0.0)
                self.assertEqual(len(read_corrected_counts(path)), 3)
                # one row per nonzero count and one per cell without counts, in several row groups
                file = pq.ParquetFile(path)
                without_counts = int((np.diff(expected.indptr) == 0).sum())
                self.assertEqual(without_counts, 3 if name == "emptied" else 0)
                self.assertEqual(file.metadata.num_rows, expected.nnz + without_counts)
                self.assertGreater(file.metadata.num_row_groups, 5)
                self.assertEqual(file.schema_arrow.names, ["cell_idx", "cell_id", "gene_idx", "count", "corrected"])
                # every row names its cell, and the footer holds the gene names but no cell ids
                table = file.read().to_pandas()
                self.assertEqual([str(v) for v in table["cell_id"]], [str(cells[i]) for i in table["cell_idx"]])
                self.assertEqual(int(table["gene_idx"].isna().sum()), without_counts)
                self.assertEqual(int(table["corrected"].isna().sum()), without_counts)
                self.assertNotIn(b"cells", file.metadata.metadata)
                self.assertIn(b"genes", file.metadata.metadata)
        # writing built no matrix of the counts held in the core
        self.assertIsNone(audit._counts._matrix)
        # the two removals give two files
        kept = read_corrected_counts(root / "corrected_core_True.parquet")[0]
        strict = read_corrected_counts(root / "corrected_core_False.parquet")[0]
        self.assertGreater(float(kept.sum()), float(strict.sum()) + 1.0)
        with self.assertRaises(Exception):
            read_corrected_counts(str(Path(self.fit.run_path) / "molecules.parquet"))

    def test_the_public_accessors_of_the_model_equal_its_internals_and_its_corrections(self):
        from celladmix import read_corrected_counts
        from celladmix.audit import CellAdmixAudit

        audit = self.audit()
        model = self.model(audit)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from_matrix = CellAdmixAudit(self.fit.counts(), self.fit.cell_factors(), self.ds.annotation, **AUDIT)
        on_matrix = self.model(from_matrix, init=self.fit)
        root = Path(self.tmp.name)
        for name, m in (("core", model), ("matrix", on_matrix)):
            genes, cells = m.genes(), m.cells()
            self.assertEqual(genes, list(m._genes))
            self.assertEqual(cells, list(m._cells))
            self.assertTrue(np.array_equal(m.removed(), m._removed))
            self.assertTrue(np.array_equal(m.removed(retain_induced=False), m._removed_strict))
            self.assertFalse(m.removed().flags.writeable)
            self.assertGreater(float(m.removed(retain_induced=False).sum()), float(m.removed().sum()) + 1.0)
            for retain in (True, False):
                correction = m.correct(retain_induced=retain)
                expected, correction_genes, correction_cells = correction.counts()
                self.assertEqual(correction_genes, genes)
                self.assertEqual(correction_cells, cells)
                corrected = m.corrected_counts(retain_induced=retain)
                self.assertEqual(corrected.shape, (len(genes), len(cells)))
                self.assertEqual(abs(corrected - expected).sum(), 0.0)
                path = root / f"model_corrected_{name}_{retain}.parquet"
                self.assertEqual(m.write_corrected_counts(path, retain_induced=retain, rows_per_group=250), str(path))
                matrix, file_genes, file_cells = read_corrected_counts(path)
                self.assertEqual(file_genes, [str(g) for g in genes])
                self.assertEqual(file_cells, [str(c) for c in cells])
                self.assertTrue(np.array_equal(matrix.indptr, expected.indptr))
                self.assertTrue(np.array_equal(matrix.indices, expected.indices))
                self.assertTrue(np.array_equal(matrix.data, expected.data))
            # the default keeps the induced share, as the default correction does
            self.assertEqual(abs(m.corrected_counts() - m.correct().counts()[0]).sum(), 0.0)
        # a pickled model gives the same accessors
        back = pickle.loads(pickle.dumps(model))
        self.assertEqual(back.genes(), model.genes())
        self.assertEqual(back.cells(), model.cells())
        self.assertTrue(np.array_equal(back.removed(), model.removed()))
        self.assertEqual(abs(back.corrected_counts() - model.corrected_counts()).sum(), 0.0)

    def test_the_outputs_of_a_correction_do_not_leave_a_count_matrix_with_the_audit(self):
        from celladmix.outputs import output_parts

        audit = self.audit()
        model = self.model(audit)
        correction = model.correct()
        parts = output_parts(correction)
        self.assertIsNone(audit._counts._matrix)
        counts = audit._counts.build_matrix()
        self.assertEqual(abs(parts["counts"] - counts).sum(), 0.0)
        self.assertEqual(abs(parts["corrected"] - correction.counts()[0]).sum(), 0.0)
        report = audit.evaluate(correction, warn_uncovered=False)
        self.assertIsNone(audit._counts._matrix)
        self.assertGreater(len(report.pairs()), 0)

    def test_a_matrix_audit_is_fitted_from_its_arrays_whatever_their_types(self):
        from celladmix.audit import CellAdmixAudit

        matrix, genes, cells = self.fit.counts()
        matrix = matrix.tocsc()
        reference = None
        for index_type, value_type in ((np.int32, np.float64), (np.int64, np.float64), (np.int32, np.int32),
                                       (np.int64, np.float32)):
            given = sp.csc_matrix((matrix.data.astype(value_type), matrix.indices.astype(index_type),
                                   matrix.indptr.astype(index_type)), shape=matrix.shape)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                audit = CellAdmixAudit((given, genes, cells), self.fit.cell_factors(), self.ds.annotation, **AUDIT)
            model = self.model(audit, init=self.fit)
            removed = np.array(model._removed)
            if reference is None:
                reference = removed
                self.assertGreater(float(removed.sum()), 100.0)
            self.assertTrue(np.array_equal(removed, reference))
            self.assertEqual(len(removed), matrix.nnz)
        # the fit from the counts held in the core gives the same removal as the fit from the matrix of the same counts
        self.assertTrue(np.array_equal(np.asarray(self.model()._removed), reference))


if __name__ == "__main__":
    unittest.main()
