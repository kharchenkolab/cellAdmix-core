"""Reading which molecules of the input a stored correction removed: the
states follow the rows of the bundle's transcript file, agree with the
molecules the corrected run holds, and need no recomputation."""
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_ensemble import make_bundle  # noqa: E402


def positions(frame: pd.DataFrame, x: str = "x", y: str = "y") -> list:
    # Compared to 1e-9: the store's text parser and pandas may round the last
    # bit of a decimal coordinate differently.
    return list(zip(np.round(frame[x].to_numpy(), 9), np.round(frame[y].to_numpy(), 9)))


class CorrectionRemovalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation = make_bundle(root / "bundle")
        cls.ds = CellAdmix(
            str(root / "bundle"),
            output_dir=str(root / "out"),
            annotation=annotation.set_index("cell_id")["cell_type"],
            num_threads=2,
        )
        cls.fit = cls.ds.fit(
            rank=2, ncv_k=8, nmf_n_runs=4, nmf_iterations=60,
            nmf_train_max_rows=60, seed=3, verbose=False,
        )
        cls.correction = cls.fit.correct(
            pd.DataFrame({"factor": [1], "target_cell_type": ["B"]}), name="removal_reader")
        with gzip.open(root / "bundle" / "transcripts.csv.gz", "rt") as handle:
            cls.input = pd.read_csv(handle)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def expected(self, rows: list) -> np.ndarray:
        kept = set(positions(pd.read_parquet(self.correction.run_path / "molecules.parquet")))
        return np.array([1 if p in kept else 0 for p in rows], dtype=np.int8)

    def test_states_follow_the_input_file(self):
        from celladmix import read_correction_removal

        removal = self.correction.removed_molecules()
        self.assertEqual(removal["state"].dtype, np.int8)
        self.assertEqual(len(removal["state"]), len(self.input))
        np.testing.assert_array_equal(
            removal["state"], self.expected(positions(self.input, "x_location", "y_location")))
        self.assertEqual(removal["n_removed"], self.correction.manifest["n_removed"])
        self.assertGreater(removal["n_removed"], 0)
        self.assertEqual(removal["n_outside"], 0)
        self.assertEqual(removal["chain_length"], 2)
        self.assertEqual(Path(removal["input_store"]).resolve(), Path(self.ds.store_dir).resolve())
        again = read_correction_removal(self.correction.run_path, input_store=self.ds.store_dir)
        np.testing.assert_array_equal(again["state"], removal["state"])

    def test_states_in_store_order(self):
        removal = self.correction.removed_molecules(order="store")
        store = pd.read_parquet(Path(self.ds.store_dir) / "molecules.parquet")
        np.testing.assert_array_equal(removal["state"], self.expected(positions(store)))

    def test_a_fit_run_is_not_a_correction(self):
        from celladmix import read_correction_removal

        with self.assertRaises(RuntimeError):
            read_correction_removal(self.fit.run_path)


if __name__ == "__main__":
    unittest.main()
