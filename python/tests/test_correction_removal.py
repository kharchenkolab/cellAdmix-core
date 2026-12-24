"""Reading which molecules of the input a stored correction removed: the
states follow the rows of the bundle's transcript file, agree with the
molecules the corrected run holds, and need no recomputation."""
import gzip
import json
import shutil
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

        # The parent run given: the states are read from the runs, not from
        # the run's removal file.
        rows = self.correction.removed_source_rows(parent_run=self.fit.run_path)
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
        described = read_correction_source_rows(
            self.correction.run_path, states=False, parent_run=self.fit.run_path)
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

    def runs_states(self, run_path) -> dict:
        from celladmix import read_correction_source_rows

        rows = read_correction_source_rows(run_path, input_store=self.ds.store_dir)
        self.assertEqual(rows["origin"], "runs")
        return rows

    def test_a_correction_writes_its_removal_file(self):
        from celladmix import read_correction_source_rows

        path = self.correction.run_path / "correction_removal.parquet"
        self.assertTrue(path.exists())
        self.assertTrue(self.correction.manifest["removal_file_written"])
        self.assertEqual(self.correction.manifest["removal_file_reason"], "")
        own = read_correction_source_rows(self.correction.run_path)
        self.assertEqual(own["origin"], "file")
        self.assertEqual(Path(own["path"]).resolve(), path.resolve())
        runs = self.runs_states(self.correction.run_path)
        np.testing.assert_array_equal(own["state"], runs["state"])
        self.assertEqual(own["correction_id"], runs["correction_id"])
        self.assertEqual(own["state_digest"], runs["state_digest"])

    def test_without_a_removal_file(self):
        from celladmix import _core, read_correction_source_rows

        rules = pd.DataFrame({"factor": [1], "target_cell_type": ["B"]})
        first = self.fit.correct(rules, name="removal_off")
        path = first.run_path / "correction_removal.parquet"
        self.assertTrue(path.exists())
        # Switched off: the file of the earlier correction of the same name
        # is removed.
        off = self.fit.correct(rules, name="removal_off", removal_file=False)
        self.assertFalse(path.exists())
        self.assertFalse(off.manifest["removal_file_written"])
        self.assertEqual(off.manifest["removal_file_reason"], "not requested")
        self.assertEqual(_core.read_run_manifest(str(off.run_path))["removal_file_reason"], "not requested")
        self.assertEqual(read_correction_source_rows(off.run_path)["origin"], "runs")

        # A store that does not record the rows of its source file: the
        # correction succeeds without a file and records why.
        root = Path(self.tmp.name) / "old_out"
        store = root / "input_store"
        shutil.copytree(self.ds.store_dir, store)
        (store / "source_rows.parquet").unlink()
        manifest = json.loads((store / "store.json").read_text())
        manifest["has_source_rows"] = False
        (store / "store.json").write_text(json.dumps(manifest, indent=2))
        fit_copy = root / "runs" / "fit"
        shutil.copytree(self.fit.run_path, fit_copy)
        run_json = json.loads((fit_copy / "run.json").read_text())
        for entry in run_json["source"]["files"]:
            if entry["role"] == "input_store_manifest":
                entry["path"] = str(store / "store.json")
        (fit_copy / "run.json").write_text(json.dumps(run_json, indent=2))
        result = _core.correct_run(str(fit_copy), str(fit_copy / "corrected" / "c"),
                                   factors=[1], target_cell_types=["B"])
        self.assertGreater(result["n_removed"], 0)
        self.assertFalse(result["removal_file_written"])
        self.assertIn("does not record the rows", result["removal_file_reason"])
        self.assertFalse((fit_copy / "corrected" / "c" / "correction_removal.parquet").exists())

    def test_a_corrected_run_copied_alone_reads_its_file(self):
        from celladmix import read_correction_source_rows

        runs = self.runs_states(self.correction.run_path)
        alone = Path(self.tmp.name) / "alone" / "removal_reader"
        shutil.copytree(self.correction.run_path, alone)
        run_json = json.loads((alone / "run.json").read_text())
        run_json["parent_run"] = str(Path(self.tmp.name) / "absent_fit")
        (alone / "run.json").write_text(json.dumps(run_json, indent=2))
        rows = read_correction_source_rows(alone)
        self.assertEqual(rows["origin"], "file")
        np.testing.assert_array_equal(rows["state"], runs["state"])
        self.assertEqual(rows["correction_id"], runs["correction_id"])

    def test_a_removal_file_of_another_correction_is_ignored(self):
        from celladmix import read_correction_source_rows

        other = self.fit.correct(pd.DataFrame({"factor": [1, 2], "target_cell_type": ["B", "A"]}), name="removal_other")
        other_rows = read_correction_source_rows(other.run_path / "correction_removal.parquet")
        runs = self.runs_states(self.correction.run_path)
        self.assertNotEqual(other_rows["n_kept"], runs["n_kept"])
        copy = self.fit.run_path / "corrected" / "removal_copy"
        shutil.copytree(self.correction.run_path, copy)
        shutil.copyfile(other.run_path / "correction_removal.parquet", copy / "correction_removal.parquet")
        rows = read_correction_source_rows(copy)
        self.assertEqual(rows["origin"], "runs")
        np.testing.assert_array_equal(rows["state"], runs["state"])

    def test_a_fit_run_is_not_a_correction(self):
        from celladmix import read_correction_removal

        with self.assertRaises(RuntimeError):
            read_correction_removal(self.fit.run_path)
        from celladmix import read_correction_source_rows

        with self.assertRaises(RuntimeError):
            read_correction_source_rows(self.fit.run_path)


if __name__ == "__main__":
    unittest.main()
