"""Reading which molecules of the input a stored correction removed: the
states follow the rows of the bundle's transcript file, agree with the
molecules the corrected run holds, and need no recomputation."""
import gzip
import json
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

    def test_states_by_row_of_the_source_file(self):
        from celladmix import read_correction_source_rows

        rows = self.correction.removed_source_rows()
        removal = self.correction.removed_molecules()
        self.assertEqual(rows["state"].dtype, np.int8)
        # The mock bundle holds only molecules of genes in cells, so every row
        # of its transcript file is a molecule of the store.
        self.assertEqual(rows["n_source_rows"], len(self.input))
        np.testing.assert_array_equal(rows["state"], removal["state"])
        self.assertEqual(rows["n_kept"], removal["n_kept"])
        self.assertEqual(rows["n_removed"], removal["n_removed"])
        self.assertEqual(rows["n_not_seen"], 0)
        self.assertEqual(rows["origin"], "runs")
        self.assertEqual(rows["source_rows_origin"], "stored")
        self.assertEqual(rows["source_name"], "transcripts.csv.gz")
        transcripts = Path(self.ds.store_dir).parent.parent / "bundle" / "transcripts.csv.gz"
        self.assertEqual(rows["source_size"], transcripts.stat().st_size)
        self.assertEqual(len(rows["correction_id"]), 16)
        described = read_correction_source_rows(self.correction.run_path, states=False)
        self.assertIsNone(described["state"])
        self.assertIsNone(described["n_kept"])
        self.assertEqual(described["correction_id"], rows["correction_id"])
        self.assertEqual(described["n_source_rows"], rows["n_source_rows"])

    def test_removal_file_round_trip(self):
        import pyarrow.parquet as pq
        from celladmix import read_correction_source_rows, write_correction_removal_file

        rows = self.correction.removed_source_rows()
        path = Path(self.tmp.name) / "carried" / "removal.parquet"
        written = self.correction.write_removal_file(path)
        self.assertEqual(written["removal_file"], str(path))
        self.assertEqual(written["state_digest"], rows["state_digest"])
        self.assertNotIn("state", written)
        read = read_correction_source_rows(path, num_threads=2)
        self.assertEqual(read["origin"], "file")
        np.testing.assert_array_equal(read["state"], rows["state"])
        for key in ("correction_id", "correction_name", "source_name", "source_size", "source_signature",
                    "n_source_rows", "n_kept", "n_removed", "n_not_seen", "state_digest", "chain_length"):
            self.assertEqual(read[key], rows[key], key)
        described = read_correction_source_rows(path, states=False)
        self.assertIsNone(described["state"])
        self.assertEqual(described["n_removed"], rows["n_removed"])
        # The file is an ordinary Parquet table: one int8 column, one row per
        # row of the source file, the record in the file's metadata.
        table = pq.read_table(path)
        self.assertEqual(table.column_names, ["state"])
        np.testing.assert_array_equal(table["state"].to_numpy(), rows["state"])
        record = json.loads(pq.read_metadata(path).metadata[b"celladmix_removal"])
        self.assertEqual(record["format"], "celladmix_removal/1")
        self.assertEqual(record["correction_id"], rows["correction_id"])
        # A copy written from the file is the same record.
        copy = Path(self.tmp.name) / "carried" / "copy.parquet"
        write_correction_removal_file(path, copy)
        np.testing.assert_array_equal(read_correction_source_rows(copy)["state"], rows["state"])
        with self.assertRaises(RuntimeError):
            read_correction_source_rows(Path(self.ds.store_dir) / "genes.parquet")

    def test_a_fit_run_is_not_a_correction(self):
        from celladmix import read_correction_removal

        with self.assertRaises(RuntimeError):
            read_correction_removal(self.fit.run_path)
        from celladmix import read_correction_source_rows

        with self.assertRaises(RuntimeError):
            read_correction_source_rows(self.fit.run_path)


if __name__ == "__main__":
    unittest.main()
