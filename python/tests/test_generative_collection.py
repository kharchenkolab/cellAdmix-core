"""The generative model on several samples: what the collection holds and
the comparison of its samples' removals.

Two samples whose gene lists differ (one expresses a gene the other
lacks) are fitted alike; the tables that compare their removals count a
gene a sample lacks as absent there; and neither the fits of the
collection nor those tables leave a sparse matrix of the counts with the
samples' audits."""

import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from test_generative import make_split_bundle  # noqa: E402
from test_generative_identity import AUDIT  # noqa: E402


class GenerativeCollectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix, CellAdmixCollection

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        datasets = {}
        # the first sample's B cells next to A express r0, a gene the second sample does not hold
        for name, seed, response in (("s1", 11, True), ("s2", 12, False)):
            annotation, _ = make_split_bundle(root / f"bundle_{name}", seed=seed, response=response, side=26)
            datasets[name] = CellAdmix(str(root / f"bundle_{name}"), output_dir=str(root / f"out_{name}"),
                                       annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
        cls.collection = CellAdmixCollection(datasets)
        cls.collection.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1, nmf_train_max_rows=200,
                           seed=11, verbose=False)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cls.audits = cls.collection.audit_admixture(**AUDIT)
            cls.model = cls.audits.fit_generative(num_threads=2, verbose=False, neighbor_k=24, induced_z=4.0)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_removals_of_samples_with_different_gene_lists_are_compared(self):
        genes = {s: set(map(str, m._genes)) for s, m in self.model.models.items()}
        self.assertIn("r0", genes["s1"])
        self.assertNotIn("r0", genes["s2"])
        shares = self.model.removed_shares(min_molecules=10)
        r0 = shares[shares["gene"] == "r0"]
        self.assertGreater(len(r0), 0)
        self.assertTrue(r0["share_s2"].isna().all())
        self.assertTrue(r0["molecules_s1"].notna().all())
        div = self.model.divergence(min_molecules=10)
        self.assertEqual(sorted(div["cell_type"]), ["A", "B"])
        self.assertTrue(np.isfinite(div[["tv_before", "tv_after", "share_difference"]].to_numpy()).all())
        self.assertTrue((div["genes"] > 0).all())
        # the gene only one sample holds moves the distance between the two profiles of B
        b = div.set_index("cell_type").loc["B"]
        self.assertGreater(float(b["tv_before"]), 0.0)

    def test_a_stored_collection_model_carries_its_removals(self):
        import pickle

        import pandas as pd

        back = pickle.loads(pickle.dumps(self.model))
        for s, model in self.model.models.items():
            self.assertTrue(np.array_equal(np.asarray(back.models[s]._removed), np.asarray(model._removed)), s)
            self.assertTrue(np.array_equal(np.asarray(back.models[s]._removed_strict),
                                           np.asarray(model._removed_strict)), s)
        pd.testing.assert_frame_equal(back.cell_summary(), self.model.cell_summary())
        pd.testing.assert_frame_equal(back.correct().cell_summary(), self.model.correct().cell_summary())
        pd.testing.assert_frame_equal(back.removed_shares(min_molecules=10),
                                      self.model.removed_shares(min_molecules=10))

    def test_the_fits_and_tables_of_the_collection_leave_no_count_matrix(self):
        self.assertGreater(len(self.model.pairs), 0)
        self.model.induced
        self.model.cell_summary()
        self.model.decision_support()
        self.model.removed_shares(min_molecules=10)
        self.model.divergence(min_molecules=10)
        correction = self.model.correct()
        correction.cell_summary()
        correction.summary()
        for s, audit in self.audits.audits.items():
            self.assertIsNone(audit._counts._matrix, s)
        # the pooled decisions and the shared programs name every sample's genes
        self.assertIsNotNone(self.model.decisions)
        self.assertGreater(len(self.model.shared_programs), 0)
        report = self.audits.evaluate(correction, warn_uncovered=False)
        self.assertEqual(sorted(report.summary()["sample"]), ["s1", "s2"])
        for s, audit in self.audits.audits.items():
            self.assertIsNone(audit._counts._matrix, s)


if __name__ == "__main__":
    unittest.main()
