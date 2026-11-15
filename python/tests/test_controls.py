"""Control features of a Xenium-layout bundle: counted per cell, never in the gene matrix."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


def make_bundle(root: Path, *, categories: bool, panel: bool = False) -> None:
    """Four cells with gene molecules, and control molecules in three of them:
    two negative-probe molecules and one blank codeword in c0 (one of the
    probes below QV 20), one negative codeword in c1, and one unassigned
    negative probe. With ``panel``, c2 also holds two molecules of
    antisense_GX, a negative-control probe only the gene panel names."""
    rows = []
    for i in range(4):
        for k in range(6):
            rows.append((f"c{i}", "GA" if k % 2 else "GB", 10.0 * i + k, 5.0, 30.0))
    rows += [("c0", "NegControlProbe_00001", 1.0, 5.0, 30.0), ("c0", "NegControlProbe_00002", 2.0, 5.0, 10.0),
             ("c0", "BLANK_0001", 3.0, 5.0, 30.0), ("c1", "NegControlCodeword_0500", 12.0, 5.0, 30.0),
             ("UNASSIGNED", "NegControlProbe_00001", 50.0, 5.0, 30.0)]
    if panel:
        rows += [("c2", "antisense_GX", 21.0, 5.0, 30.0), ("c2", "antisense_GX", 22.0, 5.0, 30.0)]
    tx = pd.DataFrame(rows, columns=["cell_id", "feature_name", "x_location", "y_location", "qv"])
    tx.insert(0, "transcript_id", np.arange(len(tx), dtype=np.uint64))
    tx["z_location"] = 0.0
    if categories:
        names = {"NegControlProbe": "negative_control_probe", "NegControlCodeword": "negative_control_codeword",
                 "BLANK": "unassigned_codeword"}
        tx["codeword_category"] = [next((v for p, v in names.items() if f.startswith(p)), "predesigned_gene")
                                   for f in tx.feature_name]
    root.mkdir(parents=True, exist_ok=True)
    tx.to_parquet(root / "transcripts.parquet", index=False)
    pd.DataFrame(dict(cell_id=[f"c{i}" for i in range(4)], x_centroid=[10.0 * i + 2.5 for i in range(4)],
                      y_centroid=5.0, cell_area=[40.0, 50.0, 60.0, 70.0], nucleus_area=[10.0, 12.0, 14.0, 16.0])
                 ).to_parquet(root / "cells.parquet", index=False)
    (root / "experiment.xenium").write_text(json.dumps({"run_name": "mock", "pixel_size": 0.2125}))
    if panel:
        targets = [{"type": {"descriptor": "gene", "data": {"name": g}}} for g in ("GA", "GB")]
        targets += [{"type": {"descriptor": "negative_control", "data": {"name": n}}}
                    for n in ("NegControlProbe_00001", "antisense_GX")]
        (root / "gene_panel.json").write_text(json.dumps({"payload": {"targets": targets}}))


class ControlCountTests(unittest.TestCase):
    def test_controls_are_counted_per_cell_by_class_and_left_out_of_the_genes(self):
        from celladmix import CellAdmix

        with tempfile.TemporaryDirectory() as tmp:
            for categories in (False, True):
                root = Path(tmp) / f"bundle_{categories}"
                make_bundle(root, categories=categories)
                ds = CellAdmix(root, output_dir=Path(tmp) / f"out_{categories}", num_threads=1)
                _, genes, _ = ds.counts()
                self.assertEqual(sorted(genes), ["GA", "GB"])
                c = ds.controls().set_index("cell_id")
                blank = "control_unassigned_codeword" if categories else "control_blank_codeword"
                self.assertEqual(sorted(c.columns), sorted(["control_negative_control_codeword",
                                                            "control_negative_control_probe", blank,
                                                            "cell_area", "nucleus_area"]))
                self.assertEqual(list(c.index), ["c0", "c1", "c2", "c3"])
                self.assertEqual(list(c["control_negative_control_probe"]), [2, 0, 0, 0])
                self.assertEqual(list(c[blank]), [1, 0, 0, 0])
                self.assertEqual(list(c["control_negative_control_codeword"]), [0, 1, 0, 0])
                self.assertEqual(list(c["cell_area"]), [40.0, 50.0, 60.0, 70.0])
                self.assertEqual(list(c["nucleus_area"]), [10.0, 12.0, 14.0, 16.0])
            # the minimum QV applies to control molecules as to genes
            strict = CellAdmix(Path(tmp) / "bundle_True", output_dir=Path(tmp) / "out_qv", num_threads=1, min_qv=20)
            self.assertEqual(int(strict.controls().set_index("cell_id").loc["c0", "control_negative_control_probe"]), 1)

    def test_the_gene_panel_and_the_users_classes_decide_which_features_are_controls(self):
        from celladmix import CellAdmix

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "bundle"
            make_bundle(root, categories=False, panel=True)
            ds = CellAdmix(root, output_dir=Path(tmp) / "out", num_threads=1)
            _, genes, _ = ds.counts()
            self.assertEqual(sorted(genes), ["GA", "GB"])
            self.assertEqual(list(ds.controls().set_index("cell_id")["control_negative_control_probe"]), [2, 0, 2, 0])
            f = ds.features().set_index("feature")
            self.assertEqual(f.loc["antisense_GX", "class"], "negative_control_probe")
            self.assertEqual(f.loc["antisense_GX", "source"], "gene panel")
            self.assertEqual(int(f.loc["antisense_GX", "molecules"]), 2)
            self.assertEqual(f.loc["NegControlProbe_00001", "source"], "bundle")
            self.assertEqual(int(f.loc["GA", "molecules"]), 12)
            self.assertEqual(list(f["class"])[:2], ["gene", "gene"])
            # the user's classes take precedence in both directions
            user = CellAdmix(root, output_dir=Path(tmp) / "out_user", num_threads=1,
                             feature_classes={"antisense_GX": "gene", "GB": "my_control"})
            _, genes, _ = user.counts()
            self.assertEqual(sorted(genes), ["GA", "antisense_GX"])
            c = user.controls().set_index("cell_id")
            self.assertEqual(list(c["control_my_control"]), [3, 3, 3, 3])
            self.assertEqual(list(c["control_negative_control_probe"]), [2, 0, 0, 0])
            f = user.features().set_index("feature")
            self.assertEqual(f.loc["GB", "source"], "user")
            self.assertEqual(f.loc["antisense_GX", "class"], "gene")


if __name__ == "__main__":
    unittest.main()
