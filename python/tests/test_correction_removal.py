"""Reading which molecules of the input a stored correction removed: the
states follow the rows of the bundle's transcript file, agree with the
molecules the corrected run holds, and need no recomputation."""
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_ensemble import make_bundle  # noqa: E402


BATCH_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "celladmix_batch.py"


def make_edge_bundle(root: Path, side: int = 24, seed: int = 5, parquet: bool = False) -> Path:
    """A Xenium bundle with type A on the left half of a grid and type B on
    the right; the B cells of the three columns next to A carry A-gene
    molecules at their edge facing A (20, 14 and 8 per cell), which bridge
    scoring calls as admixture from A into B. Three molecules per cell lie
    outside cells, rows of the transcript file that the store does not hold.
    With ``parquet`` the transcript and cell tables are Parquet files.
    Returns the annotation file."""
    rng = np.random.default_rng(seed)
    genes = {"A": [f"GA{i}" for i in range(6)], "B": [f"GB{i}" for i in range(6)]}
    cells, rows = [], []
    for gy in range(side):
        for gx in range(side):
            cell_type = "A" if gx < side // 2 else "B"
            cell_id = f"c{gy * side + gx}"
            cx, cy = gx * 20.0 + 10.0, gy * 20.0 + 10.0
            cells.append((cell_id, cx, cy, cell_type))
            r = 8.0 * np.sqrt(rng.uniform(0, 1, 50))
            a = rng.uniform(0, 2 * np.pi, 50)
            for i in range(50):
                rows.append((cell_id, genes[cell_type][rng.integers(6)],
                             cx + r[i] * np.cos(a[i]), cy + r[i] * np.sin(a[i])))
            column = gx - side // 2
            if cell_type == "B" and column < 3:
                for _ in range(20 - 6 * column):
                    rows.append((cell_id, genes["A"][rng.integers(6)], cx - rng.uniform(7.0, 9.5),
                                 cy + rng.uniform(-4.0, 4.0)))
            for _ in range(3):
                rows.append(("UNASSIGNED", genes[cell_type][rng.integers(6)],
                             cx + rng.uniform(-10, 10), cy + rng.uniform(-10, 10)))
    root.mkdir(parents=True, exist_ok=True)
    (root / "experiment.xenium").write_text(json.dumps({"run_name": "edge", "pixel_size": 0.2125}))
    tx = pd.DataFrame(rows, columns=["cell_id", "feature_name", "x_location", "y_location"])
    tx.insert(0, "transcript_id", np.arange(len(tx)))
    tx["z_location"] = rng.uniform(0, 2, len(tx))
    tx["qv"] = 30.0
    frame = pd.DataFrame(cells, columns=["cell_id", "x_centroid", "y_centroid", "cell_type"])
    if parquet:
        tx.to_parquet(root / "transcripts.parquet", index=False)
        frame[["cell_id", "x_centroid", "y_centroid"]].to_parquet(root / "cells.parquet", index=False)
    else:
        with gzip.open(root / "transcripts.csv.gz", "wt") as handle:
            tx.to_csv(handle, index=False)
        with gzip.open(root / "cells.csv.gz", "wt") as handle:
            frame[["cell_id", "x_centroid", "y_centroid"]].to_csv(handle, index=False)
    annotation = root.parent / "annotation.csv"
    frame[["cell_id", "cell_type"]].to_csv(annotation, index=False)
    return annotation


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
        from celladmix import read_correction_source_rows, write_correction_removal_file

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
        # Every field of the record, from the file and from the runs.
        fields = {"state", "n_kept", "n_removed", "n_not_seen", "state_digest", "source_file",
                  "source_name", "source_size", "source_signature", "n_source_rows", "correction_id",
                  "correction_name", "corrected_run", "fit_run", "input_store", "chain_length",
                  "origin", "path", "source_rows_origin"}
        for record in (own, runs):
            self.assertEqual(set(record), fields)
            self.assertEqual(Path(record["corrected_run"]).resolve(), self.correction.run_path.resolve())
            self.assertEqual(Path(record["fit_run"]).resolve(), Path(self.fit.run_path).resolve())
            self.assertEqual(Path(record["input_store"]).resolve(), Path(self.ds.store_dir).resolve())
            self.assertEqual(record["correction_name"], "removal_reader")
            self.assertEqual(record["chain_length"], 2)
            self.assertEqual(Path(record["source_file"]).name, "transcripts.csv.gz")
            self.assertEqual(record["source_rows_origin"], "stored")
        self.assertEqual(Path(runs["path"]).resolve(), self.correction.run_path.resolve())
        # The writer, with the runs given explicitly and two threads.
        copy = Path(self.tmp.name) / "carried" / "explicit.parquet"
        written = write_correction_removal_file(self.correction.run_path, copy,
                                                parent_run=self.fit.run_path, num_threads=2)
        self.assertEqual(written["removal_file"], str(copy))
        self.assertEqual(written["origin"], "runs")
        self.assertEqual(read_correction_source_rows(copy)["state_digest"], runs["state_digest"])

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

    def test_an_error_while_making_the_removal_file_is_recorded_and_warned(self):
        from celladmix import _core
        from celladmix.fit import CellAdmixFit

        # A store whose record of the source rows is damaged: the correction
        # is written, the file is not, and the reason and a warning say why.
        root = Path(self.tmp.name) / "damaged_out"
        store = root / "input_store"
        shutil.copytree(self.ds.store_dir, store)
        (store / "source_rows.parquet").write_bytes(b"not a parquet file")
        fit_copy = root / "runs" / "fit"
        shutil.copytree(self.fit.run_path, fit_copy)
        run_json = json.loads((fit_copy / "run.json").read_text())
        for entry in run_json["source"]["files"]:
            if entry["role"] == "input_store_manifest":
                entry["path"] = str(store / "store.json")
        (fit_copy / "run.json").write_text(json.dumps(run_json, indent=2))
        damaged = CellAdmixFit(self.ds, str(fit_copy), _core.read_run_manifest(str(fit_copy)))
        rules = pd.DataFrame({"factor": [1], "target_cell_type": ["B"]})
        with self.assertWarnsRegex(UserWarning, "No removal file was written for corrected run c"):
            corrected = damaged.correct(rules, name="c")
        reason = corrected.manifest["removal_file_reason"]
        self.assertTrue(reason.startswith(_core.removal_file_error_prefix))
        self.assertTrue(reason.startswith("error while making the removal file: "))
        self.assertEqual(_core.read_run_manifest(str(corrected.run_path))["removal_file_reason"], reason)
        self.assertFalse(corrected.manifest["removal_file_written"])
        self.assertGreater(int(corrected.manifest["n_removed"]), 0)
        self.assertFalse((fit_copy / "corrected" / "c" / "correction_removal.parquet").exists())

    def test_the_correction_takes_the_default_thread_count_when_none_is_given(self):
        rules = pd.DataFrame({"factor": [1], "target_cell_type": ["B"]})
        one = self.fit._correct_run(rules, name="threads_one", num_threads=1)
        want = (self.fit.run_path / "corrected" / "threads_one" / "molecules.parquet").read_bytes()
        for label, threads in (("none", None), ("zero", 0), ("negative", -3), ("many", 64)):
            got = self.fit._correct_run(rules, name=f"threads_{label}", num_threads=threads)
            self.assertEqual(got["n_removed"], one["n_removed"])
            self.assertEqual(
                (self.fit.run_path / "corrected" / f"threads_{label}" / "molecules.parquet").read_bytes(), want)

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

    def test_a_correction_with_every_rule_vetoed_removes_nothing(self):
        score = self.fit.score_bridge(
            candidate_k=5, crossing_k=5, min_type_pair_contacts=1, min_factor_molecules=1,
            min_pairs=1, null_iterations=1, null_max_iterations=2, compute_null=True, verbose=False)
        vetoed = pd.DataFrame({"factor": [1], "target_cell_type": ["B"], "source_cell_type": ["A"],
                               "keep": [False]})
        correction = score.correct(vetoed, name="removal_vetoed", ensemble=1)
        self.assertEqual(int(correction.manifest["n_removed"]), 0)
        self.assertTrue(correction.manifest["removal_file_written"])
        rows = correction.removed_source_rows()
        self.assertEqual(rows["origin"], "file")
        self.assertEqual(rows["n_removed"], 0)
        off = score.correct(vetoed, name="removal_vetoed", ensemble=1, removal_file=False)
        self.assertFalse(off.manifest["removal_file_written"])
        self.assertFalse((off.run_path / "correction_removal.parquet").exists())

    def test_a_fit_run_is_not_a_correction(self):
        from celladmix import read_correction_removal

        with self.assertRaises(RuntimeError):
            read_correction_removal(self.fit.run_path)
        from celladmix import read_correction_source_rows

        with self.assertRaises(RuntimeError):
            read_correction_source_rows(self.fit.run_path)


class StoreSourceRowsTests(unittest.TestCase):
    """The rows of the transcript file that an input store holds, and the
    store manifest's record of the file."""

    def test_the_store_records_the_rows_it_holds(self):
        from celladmix import CellAdmix, read_input_store_source_rows

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            annotation = make_edge_bundle(root / "bundle", side=8)
            ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                           annotation=pd.read_csv(annotation).set_index("cell_id")["cell_type"],
                           num_threads=2)
            manifest = ds.ensure_store(verbose=False)
            with gzip.open(root / "bundle" / "transcripts.csv.gz", "rt") as handle:
                transcripts = pd.read_csv(handle)
            expected = (transcripts["cell_id"] != "UNASSIGNED").to_numpy()
            self.assertTrue(manifest["has_source_rows"])
            self.assertEqual(manifest["n_source_rows"], len(transcripts))
            self.assertEqual(Path(manifest["molecule_source_file"]).name, "transcripts.csv.gz")
            self.assertEqual(manifest["molecule_source_size"],
                             (root / "bundle" / "transcripts.csv.gz").stat().st_size)
            self.assertTrue(manifest["molecule_source_signature"])
            rows = read_input_store_source_rows(ds.store_dir)
            self.assertEqual(rows["origin"], "stored")
            self.assertEqual(rows["in_store"].dtype, bool)
            np.testing.assert_array_equal(rows["in_store"], expected)
            self.assertEqual(rows["n_molecules"], int(expected.sum()))
            self.assertEqual(rows["n_source_rows"], len(transcripts))
            self.assertEqual(rows["source_signature"], manifest["molecule_source_signature"])
            described = read_input_store_source_rows(ds.store_dir, rows=False)
            self.assertIsNone(described["in_store"])
            self.assertEqual(described["n_source_rows"], len(transcripts))

    def test_rows_are_replayed_from_a_moved_transcript_file(self):
        from celladmix import CellAdmix, read_correction_source_rows, read_input_store_source_rows

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            annotation = make_edge_bundle(root / "bundle", side=8, parquet=True)
            ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                           annotation=pd.read_csv(annotation).set_index("cell_id")["cell_type"],
                           num_threads=2)
            fit = ds.fit(rank=2, ncv_k=8, nmf_n_runs=1, nmf_iterations=30, seed=3, verbose=False)
            rules = pd.DataFrame({"factor": [1], "target_cell_type": ["B"]})
            correction = fit.correct(rules, name="before")
            stored = read_input_store_source_rows(ds.store_dir)
            states = correction.removed_source_rows(parent_run=fit.run_path)
            self.assertEqual(states["source_rows_origin"], "stored")
            # The store as a build without the record of its rows left it, and
            # the transcript file moved.
            store = Path(ds.store_dir)
            (store / "source_rows.parquet").unlink()
            manifest = json.loads((store / "store.json").read_text())
            manifest["has_source_rows"] = False
            (store / "store.json").write_text(json.dumps(manifest, indent=2))
            moved = root / "moved.parquet"
            (root / "bundle" / "transcripts.parquet").rename(moved)
            with self.assertRaises(RuntimeError):
                read_input_store_source_rows(store)
            replayed = read_input_store_source_rows(store, source_file=moved, num_threads=2)
            self.assertEqual(replayed["origin"], "replayed")
            np.testing.assert_array_equal(replayed["in_store"], stored["in_store"])
            rows = read_correction_source_rows(correction.run_path, source_file=moved, num_threads=2)
            self.assertEqual(rows["origin"], "runs")
            self.assertEqual(rows["source_rows_origin"], "replayed")
            np.testing.assert_array_equal(rows["state"], states["state"])
            # A correction on this store writes no removal file and says why.
            after = fit.correct(rules, name="after")
            self.assertFalse(after.manifest["removal_file_written"])
            self.assertIn("does not record the rows", after.manifest["removal_file_reason"])
            self.assertFalse((after.run_path / "correction_removal.parquet").exists())


@unittest.skipUnless(BATCH_SCRIPT.exists(), "the batch script is not next to the tests")
class BatchScriptRemovalTests(unittest.TestCase):
    """The batch script writes the removal file into its corrected run by
    default, reports its path, and leaves it out with --no-removal-file."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.annotation = make_edge_bundle(root / "bundle")
        cls.root = root

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_script(self, output: str, *extra: str):
        command = [
            sys.executable, str(BATCH_SCRIPT), "--input", str(self.root / "bundle"),
            "--output", str(self.root / output), "--annotation", str(self.annotation),
            "--annotation-col", "cell_type", "--rank", "2", "--score", "bridge",
            "--nmf-runs", "3", "--threads", "2", "--seed", "1", *extra]
        done = subprocess.run(command, capture_output=True, text=True, timeout=900)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        summary = json.loads((self.root / output / "batch_summary.json").read_text())
        csv = pd.read_csv(self.root / output / "batch_summary.csv")
        runs = list((self.root / output / "runs").glob("*/corrected/bridge_clean"))
        self.assertEqual(len(runs), 1, done.stdout)
        return done.stdout + done.stderr, summary, csv, runs[0]

    def test_the_script_writes_and_reports_the_removal_file(self):
        from celladmix import read_correction_source_rows

        log, summary, csv, run = self.run_script("on")
        path = run / "correction_removal.parquet"
        self.assertTrue(path.exists())
        self.assertEqual(Path(summary["removal_file"]), path)
        self.assertEqual(Path(csv["removal_file"].iloc[0]), path)
        self.assertIn(f"Removal file {path}", log)
        rows = read_correction_source_rows(run)
        self.assertEqual(rows["origin"], "file")
        self.assertGreater(rows["n_removed"], 0)
        self.assertGreater(rows["n_not_seen"], 0)
        runs = read_correction_source_rows(run, parent_run=run.parent.parent)
        self.assertEqual(runs["state_digest"], rows["state_digest"])

        log_off, summary_off, csv_off, run_off = self.run_script("off", "--no-removal-file")
        self.assertFalse((run_off / "correction_removal.parquet").exists())
        self.assertIsNone(summary_off["removal_file"])
        self.assertTrue(pd.isna(csv_off["removal_file"].iloc[0]))
        self.assertIn("No removal file: not requested", log_off)
        rows_off = read_correction_source_rows(run_off)
        self.assertEqual(rows_off["origin"], "runs")
        # The switch changes only the file, not the correction.
        self.assertEqual(rows_off["state_digest"], rows["state_digest"])


if __name__ == "__main__":
    unittest.main()
