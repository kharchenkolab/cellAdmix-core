"""The molecule-level correction drawn from a generative model's removal.

In every cell and gene the realized run loses the integer part of the
model's amount or one more; the same seed gives the same corrected run on
one and on several threads and for a model fitted from a matrix of the same
counts; another seed draws other molecules; and the manifest of the run
names the draw."""

import hashlib
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
from test_generative_identity import AUDIT, fitted_bundle  # noqa: E402


def file_digest(path) -> str:
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


class RealizeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.ds, cls.fit = fitted_bundle(Path(cls.tmp.name), "induced", induced=True, side=26)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.audit = cls.fit.audit_admixture(**AUDIT)
            cls.model = cls.audit.fit_generative(neighbor_k=24, induced_z=4.0, num_threads=2, verbose=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def removed_per_entry(self, realized):
        """Molecules the realized run lost in every nonzero entry of the counts, aligned with the model's removal."""
        before = self.audit._counts.build_matrix().tocsc()
        after, genes, cells = realized.counts()
        self.assertEqual([str(g) for g in genes], [str(g) for g in self.model._genes])
        self.assertEqual([str(c) for c in cells], [str(c) for c in self.model._cells])
        offset = sp.csc_matrix((np.full(before.nnz, 0.25), before.indices, before.indptr), shape=before.shape)
        both = (sp.csc_matrix(after) + offset).tocsc()
        both.sort_indices()
        self.assertTrue(np.array_equal(both.indptr, before.indptr))
        self.assertTrue(np.array_equal(both.indices, before.indices))
        return before.data, before.data - (both.data - 0.25)

    def test_every_cell_and_gene_loses_the_rounded_amount(self):
        realized = self.model.realize(self.fit, name="realized_a", seed=3, removal_file=False)
        counts, gone = self.removed_per_entry(realized)
        amount = np.asarray(self.model._removed)
        low = np.minimum(np.floor(amount), counts)
        high = np.minimum(np.ceil(amount), counts)
        self.assertTrue((gone >= low).all())
        self.assertTrue((gone <= high).all())
        fractional = high > low
        self.assertGreater(int(fractional.sum()), 100)
        up = float((gone[fractional] == high[fractional]).mean())
        self.assertGreater(up, 0.02)
        self.assertLess(up, 0.98)
        self.assertEqual(int(gone.sum()), int(realized.manifest["n_removed"]))
        # the total follows the summed amounts within the rounding
        f = (amount - np.floor(amount))[fractional]
        sd = float(np.sqrt((f * (1 - f)).sum()))
        self.assertLess(abs(float(gone.sum()) - float(np.minimum(amount, counts).sum())), 6 * sd + 1)
        # the manifest names the draw and its seed
        self.assertEqual(realized.manifest["realization_draw"], "cell_gene_sequential/1")
        self.assertEqual(int(realized.manifest["realization_seed"]), 3)
        self.assertEqual(realized.manifest["realization"]["draw"], "cell_gene_sequential/1")
        # the removal without retention takes more
        strict = self.model.realize(self.fit, name="realized_strict", seed=3, retain_induced=False, removal_file=False)
        self.assertGreater(int(strict.manifest["n_removed"]), int(realized.manifest["n_removed"]))

    def test_the_same_seed_gives_the_same_run_on_any_number_of_threads_and_another_seed_another(self):
        runs = {}
        for name, seed, threads in (("t1", 5, 1), ("t3", 5, 3), ("t8", 5, 8), ("other", 6, 2)):
            realized = self.model.realize(self.fit, name=f"realized_{name}", seed=seed, removal_file=False,
                                          num_threads=threads)
            runs[name] = {f: file_digest(Path(realized.run_path) / f)
                          for f in ("molecules.parquet", "cells.parquet", "correction_summary.parquet")}
        self.assertEqual(runs["t1"], runs["t3"])
        self.assertEqual(runs["t1"], runs["t8"])
        self.assertNotEqual(runs["t1"]["molecules.parquet"], runs["other"]["molecules.parquet"])
        # the realization built no sparse matrix of the counts held in the core
        self.assertIsNone(self.audit._counts._matrix)

    def test_a_model_fitted_from_a_matrix_realizes_the_same_run(self):
        from celladmix.audit import CellAdmixAudit

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from_matrix = CellAdmixAudit(self.fit.counts(), self.fit.cell_factors(), self.ds.annotation, **AUDIT)
            on_matrix = from_matrix.fit_generative(neighbor_k=24, induced_z=4.0, num_threads=2, verbose=False, init=self.fit)
        a = self.model.realize(self.fit, name="realized_core", seed=9, removal_file=False)
        digest_a = file_digest(Path(a.run_path) / "molecules.parquet")
        b = on_matrix.realize(self.fit, name="realized_matrix", seed=9, removal_file=False)
        self.assertEqual(digest_a, file_digest(Path(b.run_path) / "molecules.parquet"))

    def test_a_model_of_other_counts_than_the_run_holds_is_refused(self):
        from celladmix.audit import CellAdmixAudit

        counts, genes, cells = self.fit.counts()
        counts = sp.csc_matrix(counts)
        self.assertGreater(int((counts.data > 1).sum()), 100)
        # every count doubled, and every count halved and rounded up
        for label, data in (("doubled", counts.data * 2), ("halved", np.ceil(counts.data / 2))):
            other = sp.csc_matrix((data, counts.indices, counts.indptr), shape=counts.shape)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                audit = CellAdmixAudit((other, genes, cells), self.fit.cell_factors(), self.ds.annotation, **AUDIT)
                model = audit.fit_generative(neighbor_k=24, induced_z=4.0, num_threads=2, verbose=False, init=self.fit)
            self.assertGreater(float(model._removed.sum()), 10.0)
            for threads in (1, 3):
                with self.assertRaisesRegex(RuntimeError, "not the molecule numbers of the run.*of gene '"):
                    model.realize(self.fit, name=f"realized_{label}", seed=3, removal_file=False, num_threads=threads)
            # nothing is written for the refused model
            self.assertFalse((Path(self.fit.run_path) / "corrected" / f"realized_{label}" / "molecules.parquet").exists())
            # the same counts in another order of cells are matched by cell id and refused alike
            order = np.arange(len(cells))[::-1]
            reordered = (sp.csc_matrix(other[:, order]), genes, [cells[i] for i in order])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                audit = CellAdmixAudit(reordered, self.fit.cell_factors(), self.ds.annotation, **AUDIT)
                model = audit.fit_generative(neighbor_k=24, induced_z=4.0, num_threads=2, verbose=False, init=self.fit)
            with self.assertRaisesRegex(RuntimeError, "not the molecule numbers of the run.*of gene '"):
                model.realize(self.fit, name=f"realized_{label}_reordered", seed=3, removal_file=False)


if __name__ == "__main__":
    unittest.main()
