"""The files of an input store, of a fit and of a correction do not depend
on the number of threads, and they are the files the package wrote before
its store build, fit and correction ran on several threads.

A Xenium bundle with its transcripts as a Parquet file of several row
groups is processed on one, three and eight threads: the fit in small
molecule blocks and small row groups, so that several blocks are labeled at
a time and the correction reads several row groups at a time. Every Parquet
file written is compared byte for byte, and the manifests, the diagnostics
of the restarts and the training loss are compared as numbers.

The second test compares the outputs of a fit with three restarts of the
inverse-square-root KL factorization and two corrections with digests of
the files the package wrote on one thread before the threaded store build,
fit and correction (``data/base_identity_python.tsv``, made with the build
before the threads by ``python make_base_identity.py``). On one thread a single
KL restart and the training loss had their sums in the order the threaded
code now keeps on every number of threads; with several threads they
differed in the last digits, so the digests are made on one thread."""

import hashlib
import json
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from test_generative import make_split_bundle  # noqa: E402

BASE_IDENTITY = Path(__file__).parent / "data" / "base_identity_python.tsv"


def removal_states_digest(path) -> str:
    """The digest of the states of a removal file (one byte per row of the
    source file): the file itself records the directory of its corrected
    run, which differs between runs."""
    import numpy as np
    import pyarrow.parquet as pq

    states = pq.read_table(path, columns=["state"]).column("state").to_numpy().astype(np.int8)
    return hashlib.md5(states.tobytes()).hexdigest()


def file_digests(root):
    """A digest of every Parquet file under root: of the bytes of the file,
    and for a removal file of its states."""
    out = {}
    for path in sorted(Path(root).rglob("*.parquet")):
        if path.name == "correction_removal.parquet":
            digest = removal_states_digest(path)
        else:
            digest = hashlib.md5(path.read_bytes()).hexdigest()
        out[str(path.relative_to(root))] = digest
    return out


def comparable_manifest(manifest: dict, root) -> str:
    """A run manifest without what names the output directory or the
    number of threads."""
    kept = json.loads(json.dumps(manifest, default=str))
    kept.get("pipeline_options", {}).pop("num_threads", None)
    return json.dumps(kept, sort_keys=True).replace(str(root), "<root>")


def parquet_bundle(root: Path):
    """The bundle of make_split_bundle with its transcripts as a Parquet file
    in row groups of 700 rows, the form the store builder parses on several
    threads; returns the annotation (cell id to cell type)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    annotation, _ = make_split_bundle(root)
    text = root / "transcripts.csv.gz"
    table = pd.read_csv(text)
    pq.write_table(pa.Table.from_pandas(table, preserve_index=False), root / "transcripts.parquet",
                   row_group_size=700)
    text.unlink()
    return annotation.set_index("cell_id")["cell_type"]


def base_identity_outputs(bundle, annotation, out, threads):
    """The store, a fit with three restarts of the inverse-square-root KL
    factorization and two corrections (by the run's own labels and by the
    vote of the three restarts), on the given number of threads; with the
    package of the build before the threads as with the present one. Returns the digests of the
    files and the final objectives of the restarts."""
    from celladmix import CellAdmix, _core

    ds = CellAdmix(str(bundle), output_dir=str(out), annotation=annotation, num_threads=threads)
    ds.ensure_store(verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=25, nmf_n_runs=3, nmf_variant="invsqrt_kl",
                     nmf_train_max_rows=300, seed=11, run_id="fit", verbose=False)
        rules = pd.DataFrame({"factor": [1, 2], "target_cell_type": ["B", "A"]})
        fit.correct(rules, name="own")
        _core.ensemble_prepare(str(fit.run_path), threads, 3)
        fit.correct(pd.concat([rules] * 3, ignore_index=True), name="voted",
                    rule_members=[0, 0, 1, 1, 2, 2], min_votes=2)
    digests = file_digests(out)
    objectives = fit.manifest["nmf_diagnostics"]["candidate_final_objectives"]
    digests["nmf_diagnostics/candidate_final_objectives"] = " ".join(f"{float(v):.17g}" for v in objectives)
    return digests


class ThreadIndependenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.annotation = parquet_bundle(cls.root / "bundle")
        import pyarrow.parquet as pq

        cls.n_row_groups = pq.ParquetFile(cls.root / "bundle" / "transcripts.parquet").metadata.num_row_groups

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def process(self, threads):
        from celladmix import CellAdmix, _core
        from celladmix.collection import _fit_profiles_raw, _training_loss

        out = self.root / f"out_{threads}"
        ds = CellAdmix(str(self.root / "bundle"), output_dir=str(out), annotation=self.annotation,
                       num_threads=threads)
        manifest = ds.ensure_store(verbose=False)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # Blocks of 1,500 molecules and row groups of 1,000 rows: several
            # blocks are labeled at a time, and the correction reads several
            # row groups at a time.
            fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=25, nmf_n_runs=3,
                         nmf_train_max_rows=300, seed=11, run_id="fit", verbose=False,
                         molecule_block_rows=1500, parquet_row_group_size=1000)
            # a correction by the run's own labels, and one by the vote of
            # three restarts
            rules = pd.DataFrame({"factor": [1, 2], "target_cell_type": ["B", "A"]})
            own = fit.correct(rules, name="own")
            self.assertEqual(_core.ensemble_prepare(str(fit.run_path), threads, 3), 3)
            voted = fit.correct(pd.concat([rules] * 3, ignore_index=True), name="voted",
                                rule_members=[0, 0, 1, 1, 2, 2], min_votes=2)
        digests = {**file_digests(out / "input_store"),
                   **{f"fit/{k}": v for k, v in file_digests(fit.run_path).items()}}
        manifests = {
            "fit": comparable_manifest(_core.read_run_manifest(str(fit.run_path)), out),
            "own": comparable_manifest(_core.read_run_manifest(str(own.run_path)), out),
            "voted": comparable_manifest(_core.read_run_manifest(str(voted.run_path)), out),
        }
        diagnostics = fit.manifest["nmf_diagnostics"]
        loss = _training_loss(str(fit.run_path), _fit_profiles_raw(fit), num_threads=threads)
        return dict(digests=digests, store=manifest, manifests=manifests, diagnostics=diagnostics, loss=loss,
                    removed=(int(own.manifest["n_removed"]), int(voted.manifest["n_removed"])),
                    run_path=Path(fit.run_path))

    def test_store_fit_and_correction_are_the_same_on_any_number_of_threads(self):
        import pyarrow.parquet as pq

        self.assertGreater(self.n_row_groups, 5)
        first = self.process(1)
        self.assertGreater(first["store"]["n_molecules"], 5000)
        self.assertGreater(first["removed"][0], 0)
        for name in ("molecules.parquet", "cell_gene_counts.parquet", "source_rows.parquet", "fit/molecules.parquet",
                     "fit/cells.parquet", "fit/factors.parquet", "fit/ensemble_labels_m1.parquet",
                     "fit/corrected/own/molecules.parquet", "fit/corrected/voted/molecules.parquet",
                     "fit/corrected/voted/correction_removal.parquet"):
            self.assertIn(name, first["digests"])
        # Several molecule blocks: a row group ends before the size of the
        # row groups wherever a block ends; and several row groups for the
        # correction to read side by side.
        sizes = [pq.ParquetFile(first["run_path"] / "molecules.parquet").metadata.row_group(i).num_rows
                 for i in range(pq.ParquetFile(first["run_path"] / "molecules.parquet").metadata.num_row_groups)]
        self.assertGreater(len(sizes), 8)
        self.assertGreater(sum(1 for s in sizes[:-1] if s < 1000), 2)
        self.assertEqual(len(first["diagnostics"]["candidate_final_objectives"]), 3)
        self.assertGreater(first["loss"], 0)
        for threads in (3, 8):
            again = self.process(threads)
            self.assertEqual(sorted(again["digests"]), sorted(first["digests"]))
            different = [name for name in first["digests"] if again["digests"][name] != first["digests"][name]]
            self.assertEqual(different, [], f"files that differ between 1 and {threads} threads")
            self.assertEqual(again["removed"], first["removed"])
            for name in first["manifests"]:
                self.assertEqual(again["manifests"][name], first["manifests"][name], f"run.json of {name}")
            # the diagnostics of the restarts and the training loss, exactly
            self.assertEqual(again["diagnostics"], first["diagnostics"])
            self.assertEqual(again["loss"], first["loss"])

    def test_a_corrected_run_shorter_than_one_row_group_is_written_as_one_row_group(self):
        import pyarrow.parquet as pq

        out = self.root / "short_runs"
        base_identity_outputs(self.root / "bundle", self.annotation, out, 2)
        fit_rows = pq.ParquetFile(out / "runs" / "fit" / "molecules.parquet").metadata.num_rows
        for name in ("own", "voted"):
            meta = pq.ParquetFile(out / "runs" / "fit" / "corrected" / name / "molecules.parquet").metadata
            # some molecules are removed, and those kept are fewer than the rows of one row group (65,536)
            self.assertGreater(meta.num_rows, 1000)
            self.assertLess(meta.num_rows, fit_rows)
            self.assertLess(fit_rows, 65536)
            self.assertEqual(meta.num_row_groups, 1, name)

    def test_outputs_equal_those_of_the_package_before_the_threaded_steps(self):
        lines = [line.split("\t") for line in BASE_IDENTITY.read_text().splitlines()
                 if line and not line.startswith("#")]
        recorded = {name: value for name, value in lines}
        created_by = recorded.pop("created_by")
        for threads in (1, 4):
            out = self.root / f"base_identity_{threads}"
            got = base_identity_outputs(self.root / "bundle", self.annotation, out, threads)
            store = out / "input_store" / "molecules.parquet"
            if created_by.encode() not in store.read_bytes()[-4096:]:
                self.skipTest(f"the Parquet files are written by another Arrow than the recorded "
                              f"{created_by!r}: their bytes cannot be compared")
            self.assertEqual(sorted(got), sorted(recorded))
            different = [name for name in recorded if got[name] != recorded[name]]
            self.assertEqual(different, [], f"outputs on {threads} threads that differ from those of the build before the threads")


if __name__ == "__main__":
    unittest.main()
