"""Reuse of an input store after its bundle and output directory are moved or copied."""

import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

N_CELLS = 40
GENES = ["GA", "GB", "GC", "GD", "GE", "GF"]


def make_bundle(root: Path) -> pd.Series:
    """A Xenium-layout bundle of 40 cells on a line, two cell types with
    different gene profiles; returns the annotation."""
    rng = np.random.default_rng(3)
    rows = []
    labels = {}
    for i in range(N_CELLS):
        kind = "A" if i % 2 == 0 else "B"
        labels[f"c{i}"] = kind
        weights = np.array([4, 4, 2, 1, 1, 1] if kind == "A" else [1, 1, 1, 2, 4, 4], dtype=float)
        genes = rng.choice(GENES, size=40, p=weights / weights.sum())
        for k, gene in enumerate(genes):
            rows.append((f"c{i}", gene, 20.0 * i + rng.uniform(0, 8), rng.uniform(0, 8), 30.0))
    tx = pd.DataFrame(rows, columns=["cell_id", "feature_name", "x_location", "y_location", "qv"])
    tx.insert(0, "transcript_id", np.arange(len(tx), dtype=np.uint64))
    tx["z_location"] = 0.0
    root.mkdir(parents=True, exist_ok=True)
    tx.to_parquet(root / "transcripts.parquet", index=False)
    pd.DataFrame(dict(cell_id=[f"c{i}" for i in range(N_CELLS)], x_centroid=[20.0 * i + 4 for i in range(N_CELLS)],
                      y_centroid=4.0)).to_parquet(root / "cells.parquet", index=False)
    (root / "experiment.xenium").write_text(json.dumps({"run_name": "mock", "pixel_size": 0.2125}))
    return pd.Series(labels)


def build_time(ds) -> int:
    return (ds.store_dir / "molecules.parquet").stat().st_mtime_ns


def ensure(ds, **kwargs) -> str:
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        ds.ensure_store(verbose=False, **kwargs)
    return out.getvalue()


def copy_tree(src: Path, dst: Path) -> None:
    # Plain copies get new modification times, as on another machine.
    shutil.copytree(src, dst, copy_function=shutil.copy)


class StoreRelocationTests(unittest.TestCase):
    def setUp(self):
        from celladmix import CellAdmix

        self.CellAdmix = CellAdmix
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.annotation = make_bundle(self.root / "a" / "bundle")
        self.ds = CellAdmix(self.root / "a" / "bundle", output_dir=self.root / "a" / "out", num_threads=1)
        self.assertEqual(ensure(self.ds), "")
        self.built = build_time(self.ds)

    def tearDown(self):
        self.tmp.cleanup()

    def store_json(self, ds) -> dict:
        return json.loads((ds.store_dir / "store.json").read_text())

    def test_copied_bundle_and_output_reuse_the_store(self):
        copy_tree(self.root / "a", self.root / "b")
        ds = self.CellAdmix(self.root / "b" / "bundle", output_dir=self.root / "b" / "out", num_threads=1)
        before = build_time(ds)
        printed = ensure(ds)
        self.assertEqual(build_time(ds), before)
        self.assertIn("match the input store's recorded content", printed)
        recorded = self.store_json(ds)
        self.assertTrue(recorded["source_path"].startswith(str((self.root / "b").resolve())))
        self.assertEqual(recorded["source_signature"], self.store_json(self.ds)["source_signature"])
        # The source record now names the copy: the next check matches by path and time.
        self.assertEqual(ensure(ds), "")

    def test_changed_modification_time_only_reuses_the_store(self):
        manifest = self.root / "a" / "bundle" / "experiment.xenium"
        stamp = manifest.stat().st_mtime + 100
        os.utime(manifest, (stamp, stamp))
        printed = ensure(self.ds)
        self.assertEqual(build_time(self.ds), self.built)
        self.assertIn("match the input store's recorded content", printed)

    def test_changed_manifest_content_of_equal_size_rebuilds_with_the_reason(self):
        manifest = self.root / "a" / "bundle" / "experiment.xenium"
        size = manifest.stat().st_size
        manifest.write_text(manifest.read_text().replace("0.2125", "0.2126"))
        self.assertEqual(manifest.stat().st_size, size)
        printed = ensure(self.ds)
        self.assertNotEqual(build_time(self.ds), self.built)
        self.assertIn("Rebuilding the input store", printed)
        self.assertIn("experiment.xenium", printed)
        self.assertEqual(len(printed.strip().splitlines()), 1)

    def test_store_is_used_without_its_source(self):
        copy_tree(self.root / "a" / "out", self.root / "moved_out")
        shutil.rmtree(self.root / "a")
        ds = self.CellAdmix.attach_existing(self.root / "moved_out", annotation=self.annotation, num_threads=1)
        printed = ensure(ds)
        self.assertIn("as it is", printed)
        self.assertEqual(len(printed.strip().splitlines()), 1)
        matrix, genes, cells = ds.counts()
        self.assertEqual(sorted(genes), GENES)
        self.assertEqual(len(cells), N_CELLS)
        with contextlib.redirect_stdout(io.StringIO()):
            fit = ds.fit(rank=2, nmf_n_runs=2, nmf_iterations=20, verbose=False)
        self.assertTrue((fit.run_path / "run.json").exists())
        # Without a source a store cannot be rebuilt.
        with self.assertRaises(Exception):
            ds.ensure_store(force=True, verbose=False)

    def test_force_rebuilds(self):
        printed = ensure(self.ds, force=True)
        self.assertNotEqual(build_time(self.ds), self.built)
        self.assertIn("force requested", printed)

    def test_store_recorded_without_signature_is_reused_and_upgraded(self):
        copy_tree(self.root / "a", self.root / "c")
        ds = self.CellAdmix(self.root / "c" / "bundle", output_dir=self.root / "c" / "out", num_threads=1)
        recorded = self.store_json(ds)
        del recorded["source_signature"]
        (ds.store_dir / "store.json").write_text(json.dumps(recorded, indent=2))
        before = build_time(ds)
        printed = ensure(ds)
        self.assertEqual(build_time(ds), before)
        self.assertIn("without a content signature", printed)
        self.assertEqual(self.store_json(ds)["source_signature"], self.store_json(self.ds)["source_signature"])

    def test_store_recorded_without_signature_and_other_sizes_is_rebuilt(self):
        copy_tree(self.root / "a", self.root / "d")
        ds = self.CellAdmix(self.root / "d" / "bundle", output_dir=self.root / "d" / "out", num_threads=1)
        recorded = self.store_json(ds)
        del recorded["source_signature"]
        (ds.store_dir / "store.json").write_text(json.dumps(recorded, indent=2))
        manifest = self.root / "d" / "bundle" / "experiment.xenium"
        manifest.write_text(manifest.read_text().replace("0.2125", "0.21251"))
        printed = ensure(ds)
        self.assertIn("Rebuilding the input store", printed)
        self.assertIn("source path", printed)


if __name__ == "__main__":
    unittest.main()
