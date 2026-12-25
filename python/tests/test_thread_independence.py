"""The files of an input store, of a fit and of a correction do not depend
on the number of threads: a Xenium bundle with its transcripts as a Parquet
file of several row groups is processed on one, three and eight threads and
every Parquet file written is compared byte for byte."""

import hashlib
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from test_generative import make_split_bundle  # noqa: E402


def file_digests(*dirs):
    """A digest of every Parquet file under the directories: of the bytes
    of the file, and for a removal file of its table (the file records the
    directory of its corrected run, which differs between the runs here)."""
    import pyarrow.parquet as pq

    out = {}
    for base in dirs:
        for path in sorted(Path(base).rglob("*.parquet")):
            if path.name == "correction_removal.parquet":
                table = pq.read_table(path)
                content = b"".join(pd.util.hash_pandas_object(table.to_pandas(), index=False).to_numpy().tobytes()
                                   for _ in (0,)) + str(table.schema.remove_metadata()).encode()
            else:
                content = path.read_bytes()
            out[f"{Path(base).name}/{path.relative_to(base)}"] = hashlib.md5(content).hexdigest()
    return out


class ThreadIndependenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import pyarrow as pa
        import pyarrow.parquet as pq

        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        annotation, _ = make_split_bundle(cls.root / "bundle")
        cls.annotation = annotation.set_index("cell_id")["cell_type"]
        # The transcripts as a Parquet file in row groups of 700 rows, the
        # form the store builder parses on several threads.
        text = cls.root / "bundle" / "transcripts.csv.gz"
        table = pd.read_csv(text)
        pq.write_table(pa.Table.from_pandas(table, preserve_index=False),
                       cls.root / "bundle" / "transcripts.parquet", row_group_size=700)
        text.unlink()
        cls.n_row_groups = pq.ParquetFile(cls.root / "bundle" / "transcripts.parquet").metadata.num_row_groups

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def process(self, threads):
        from celladmix import CellAdmix, _core

        out = self.root / f"out_{threads}"
        ds = CellAdmix(str(self.root / "bundle"), output_dir=str(out), annotation=self.annotation,
                       num_threads=threads)
        manifest = ds.ensure_store(verbose=False)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=25, nmf_n_runs=3,
                         nmf_train_max_rows=300, seed=11, run_id="fit", verbose=False)
            # a correction by the run's own labels, and one by the vote of
            # three restarts
            rules = pd.DataFrame({"factor": [1, 2], "target_cell_type": ["B", "A"]})
            own = fit.correct(rules, name="own")
            self.assertEqual(_core.ensemble_prepare(str(fit.run_path), threads, 3), 3)
            voted = fit.correct(pd.concat([rules] * 3, ignore_index=True), name="voted",
                                rule_members=[0, 0, 1, 1, 2, 2], min_votes=2)
        digests = file_digests(out / "input_store", fit.run_path)
        return digests, manifest, int(own.manifest["n_removed"]), int(voted.manifest["n_removed"])

    def test_store_fit_and_correction_files_are_the_same_on_any_number_of_threads(self):
        self.assertGreater(self.n_row_groups, 5)
        first, manifest, removed_own, removed_voted = self.process(1)
        self.assertGreater(manifest["n_molecules"], 5000)
        self.assertGreater(removed_own, 0)
        for name in ("input_store/molecules.parquet", "input_store/cell_gene_counts.parquet",
                     "input_store/source_rows.parquet", "fit/molecules.parquet", "fit/cells.parquet",
                     "fit/factors.parquet", "fit/ensemble_labels_m1.parquet",
                     "fit/corrected/own/molecules.parquet", "fit/corrected/voted/molecules.parquet",
                     "fit/corrected/voted/correction_removal.parquet"):
            self.assertIn(name, first)
        for threads in (3, 8):
            digests, _, own, voted = self.process(threads)
            self.assertEqual(sorted(digests), sorted(first))
            different = [name for name in first if digests[name] != first[name]]
            self.assertEqual(different, [], f"files that differ between 1 and {threads} threads")
            self.assertEqual((own, voted), (removed_own, removed_voted))


if __name__ == "__main__":
    unittest.main()
