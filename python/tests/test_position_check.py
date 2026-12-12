"""The position check on removal rules: statistics, vetoes, ensemble members."""
import gzip
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

GENES = {
    "A": [f"GA{i}" for i in range(5)],
    "B": [f"GB{i}" for i in range(5)],
    "N": [f"GN{i}" for i in range(5)],
}


def make_bundle(root: Path, seed: int = 5):
    """A Xenium bundle of a block of A cells next to a block of B cells.

    A cells carry A genes and B cells B genes, spread over the cell. The A
    cells next to the B block also carry B genes at their edge facing the B
    block (admixture) and genes of a nuclear program N near their centroid;
    B cells carry N near their centroid as well. Molecules within 3 um of the
    centroid are flagged over the nucleus.
    """
    rng = np.random.default_rng(seed)
    cells, molecules = [], []

    def disk(radius, n):
        r = radius * np.sqrt(rng.uniform(0, 1, n))
        a = rng.uniform(0, 2 * np.pi, n)
        return r * np.cos(a), r * np.sin(a)

    def add(cell_id, gene, x, y, cx, cy):
        molecules.append((f"t{len(molecules)}", cell_id, gene, x, y, rng.uniform(0, 2),
                          int(np.hypot(x - cx, y - cy) < 3.0)))

    idx = 0
    for gx in range(16):
        for gy in range(6):
            cell_type = "A" if gx < 10 else "B"
            cell_id = f"c{idx}"
            idx += 1
            cx, cy = gx * 20.0 + 10.0, gy * 20.0 + 10.0
            cells.append((cell_id, cx, cy, 0.0, cell_type))
            dx, dy = disk(8.0, 40)
            for i in range(40):
                add(cell_id, GENES[cell_type][i % 5], cx + dx[i], cy + dy[i], cx, cy)
            if cell_type == "B" or gx >= 8:
                dx, dy = disk(1.5, 12)
                for i in range(12):
                    add(cell_id, GENES["N"][i % 5], cx + dx[i], cy + dy[i], cx, cy)
            if cell_type == "A" and gx >= 8:
                for i in range(12):
                    add(cell_id, GENES["B"][i % 5], cx + rng.uniform(7.0, 8.0),
                        cy + rng.uniform(-3.0, 3.0), cx, cy)
    root.mkdir(parents=True, exist_ok=True)
    (root / "experiment.xenium").write_text(json.dumps({
        "run_name": "Mock Xenium", "pixel_size": 0.2125, "z_step_size": 3.0,
    }))
    tx = pd.DataFrame(molecules, columns=[
        "transcript_id", "cell_id", "feature_name", "x_location", "y_location",
        "z_location", "overlaps_nucleus"])
    tx["qv"] = 30.0
    with gzip.open(root / "transcripts.csv.gz", "wt") as handle:
        tx.to_csv(handle, index=False)
    cell_df = pd.DataFrame(cells, columns=[
        "cell_id", "x_centroid", "y_centroid", "z_centroid", "cell_type"])
    with gzip.open(root / "cells.csv.gz", "wt") as handle:
        cell_df.to_csv(handle, index=False)
    return cell_df.set_index("cell_id")["cell_type"], tx


def profiles(order):
    """Fixed factor profiles, one factor per gene group in the given order."""
    genes = GENES["A"] + GENES["B"] + GENES["N"]
    frame = pd.DataFrame(0.0, index=range(len(order)), columns=genes)
    for k, group in enumerate(order):
        frame.loc[k, GENES[group]] = 1.0
    return frame


def summary_rows(factors):
    """A score summary calling the given factors as admixture from B into A."""
    return [
        {"target_cell_type": "A", "source_cell_type": "B", "factor": f,
         "p_value": 0.001, "neg_log10_p": 3.0}
        for f in factors
    ]


class PositionCheckTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation, cls.tx = make_bundle(root / "bundle")
        cls.ds = CellAdmix(
            str(root / "bundle"), output_dir=str(root / "out"),
            annotation=annotation, num_threads=2)
        # Member 0 (selected): factors A, B, N; member 1: A, N, B.
        cls.fit = cls.ds.fit(
            ncv_k=8, graph_k=6, seed=3, verbose=False,
            nmf_fixed_h=profiles(["A", "B", "N"]),
            nmf_fixed_h_members=[profiles(["A", "N", "B"])])
        from celladmix import _core

        _core.ensemble_prepare(str(cls.fit.run_path), 2)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def score(self):
        from celladmix.score import CellAdmixScore

        return CellAdmixScore(self.fit, "bridge", {"summary": summary_rows([2, 3])})

    def test_statistics_follow_the_molecule_positions(self):
        from celladmix._score_utils import factor_position_stats

        stats = factor_position_stats(self.fit)
        self.assertTrue(stats.attrs["has_overlaps_nucleus"])
        row = stats.set_index(["cell_type", "factor"])
        # Own labels: factor 2 = B genes, factor 3 = N genes.
        edge, nuclear = row.loc[("A", 2)], row.loc[("A", 3)]
        self.assertGreater(edge["relative_distance"], 1.2)
        self.assertLess(edge["nuclear_fraction"], 0.05)
        self.assertLess(nuclear["relative_distance"], 0.5)
        self.assertGreater(nuclear["nuclear_fraction"], 0.9)
        type_share = edge["type_nuclear_fraction"]
        self.assertGreater(type_share, 0.1)
        self.assertLess(type_share, 0.5)
        # The member with N and B exchanged has the statistics exchanged.
        member = factor_position_stats(self.fit, member=1).set_index(["cell_type", "factor"])
        for column in ("n_molecules", "nuclear_fraction", "relative_distance"):
            self.assertAlmostEqual(member.loc[("A", 3), column], edge[column])
            self.assertAlmostEqual(member.loc[("A", 2), column], nuclear[column])
        cache = Path(self.fit.run_path) / "scores"
        self.assertTrue((cache / "position_stats_own.parquet").exists())
        self.assertTrue((cache / "position_stats_m1.parquet").exists())

    def test_check_off_leaves_rules_and_correction_unchanged(self):
        score = self.score()
        default = score.rules()
        off = score.rules(position_check=False)
        pd.testing.assert_frame_equal(default, off)
        self.assertFalse(any(c.startswith("position_") for c in default.columns))
        a = score.correct(name="off_default", ensemble=1)
        b = score.correct(name="off_explicit", ensemble=1, position_check=False)
        self.assertEqual(a.manifest["n_removed"], b.manifest["n_removed"])
        self.assertGreater(a.manifest["n_removed"], 0)

    def test_nuclear_rule_is_vetoed_and_edge_rule_passes(self):
        score = self.score()
        rules = score.rules(position_check=True, position_min_molecules=10)
        by_factor = rules.set_index("factor")
        self.assertEqual(by_factor.loc[2, "native_check"], "pass")
        self.assertEqual(by_factor.loc[3, "native_check"], "pass")
        self.assertEqual(by_factor.loc[2, "position_check"], "pass")
        self.assertTrue(bool(by_factor.loc[2, "keep"]))
        self.assertEqual(by_factor.loc[3, "position_check"], "over_nucleus")
        self.assertFalse(bool(by_factor.loc[3, "keep"]))
        self.assertGreater(by_factor.loc[3, "position_nuclear_ratio"], 0.9)
        self.assertGreater(by_factor.loc[2, "position_relative_distance"], 1.0)

        # Without the nuclear criterion the same rule fails on distance.
        loose = score.rules(position_check=True, position_min_molecules=10,
                            position_max_nuclear_ratio=1e6).set_index("factor")
        self.assertEqual(loose.loc[3, "position_check"], "not_at_edge")
        self.assertEqual(loose.loc[2, "position_check"], "pass")

        # The default minimum count makes both unverifiable in this sample.
        few = score.rules(position_check=True).set_index("factor")
        self.assertEqual(set(few["position_check"]), {"too_few_molecules"})
        self.assertFalse(few["keep"].any())

        # Without the native-factor check the position check alone decides.
        alone = score.rules(native_check=False, position_check=True,
                            position_min_molecules=10).set_index("factor")
        self.assertNotIn("native_check", alone.columns)
        self.assertEqual(list(alone.loc[[2, 3], "keep"]), [True, False])

    def test_ensemble_applies_the_check_per_member(self):
        from celladmix import _core

        def run_ensemble(name, **kwargs):
            score = self.score()
            # Every member is scored with the same summary: factors 2 and 3
            # are called in both, but are B genes in one member and N genes
            # in the other.
            from celladmix.score import CellAdmixScore

            score._score_member = lambda member: CellAdmixScore(
                self.fit, "bridge", {"summary": summary_rows([2, 3])})
            correction = score.correct(name=name, ensemble=2, vote=0.5, **kwargs)
            return score, correction

        self.assertEqual(_core.ensemble_prepare(str(self.fit.run_path), 2), 2)
        position = dict(position_check=True, position_min_molecules=10)
        score, checked = run_ensemble("ens_checked", **position)
        member_rules = score._ensemble_member_rules(
            [0, 1], 0, score.rules(**position)[lambda d: d["keep"]],
            p_thresh=0.1, position=dict(max_nuclear_ratio=0.9,
                                        min_relative_distance=1.0, min_molecules=10))
        kept = {}
        for factor, member in zip(member_rules["rules"]["factor"], member_rules["member"]):
            kept.setdefault(member, []).append(int(factor))
        # Member 0 keeps factor 2 (B genes); member 1 keeps factor 3 (B genes).
        self.assertEqual(kept, {0: [2], 1: [3]})

        _, unchecked = run_ensemble("ens_unchecked")
        self.assertGreater(unchecked.manifest["n_removed"], checked.manifest["n_removed"])

        # With the check, only B-gene molecules are removed from A cells (one
        # vote suffices); without it the nuclear N molecules go as well.
        def removed_genes(correction):
            before = pd.read_parquet(Path(self.fit.run_path) / "molecules.parquet")
            after = pd.read_parquet(Path(correction.run_path) / "molecules.parquet")
            gone = before[~before["obs_id"].isin(after["obs_id"])]
            genes = np.asarray(self.fit.manifest["genes"])
            return set(genes[gone["gene_idx"].to_numpy()])

        checked_genes = removed_genes(checked)
        self.assertTrue(checked_genes)
        self.assertTrue(all(g.startswith("GB") for g in checked_genes))
        self.assertTrue(any(g.startswith("GN") for g in removed_genes(unchecked)))


if __name__ == "__main__":
    unittest.main()
