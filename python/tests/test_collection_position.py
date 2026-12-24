"""The position check on the pooled rules of a collection, and the collection
route by blocks against the route on tables of all molecules."""
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_bounded_memory import BRIDGE, environment, frames_equal  # noqa: E402
from test_position_check import make_bundle, profiles  # noqa: E402

POSITION = dict(position_check=True, position_min_molecules=10)


def called(factors):
    """A score summary calling the given factors as admixture from B into A."""
    return pd.DataFrame([
        {"target_cell_type": "A", "source_cell_type": "B", "factor": f, "n_pairs": 10,
         "mean_score": 0.2, "p_value": 0.001, "neg_log10_p": 3.0}
        for f in factors
    ])


def stats_frame(rows, flagged):
    frame = pd.DataFrame(rows, columns=["cell_type", "factor", "n_molecules", "nuclear_fraction",
                                        "type_n_molecules", "type_nuclear_fraction", "relative_distance"])
    frame.attrs["has_overlaps_nucleus"] = flagged
    return frame


class PoolPositionStatsTests(unittest.TestCase):
    def test_counts_are_summed_and_shares_taken_over_the_summed_molecules(self):
        from celladmix.collection import _pool_position_stats

        nan = float("nan")
        # Sample 1 carries nucleus flags; factor 2 is absent from type A there.
        one = stats_frame([
            ("A", 1, 80.0, 0.25, 100.0, 0.30, 1.0),
            ("A", 3, 20.0, 0.50, 100.0, 0.30, 0.5),
            ("B", 1, 40.0, 0.10, 40.0, 0.10, 1.2),
        ], True)
        # Sample 2 carries them too.
        two = stats_frame([
            ("A", 1, 120.0, 0.50, 200.0, 0.40, 1.5),
            ("A", 2, 80.0, 0.25, 200.0, 0.40, 2.0),
        ], True)
        # Sample 3 has no nucleus flags, and a cell whose molecules all sit
        # at the centroid gives no relative distance for (B, 2).
        three = stats_frame([
            ("A", 1, 100.0, nan, 100.0, nan, 0.9),
            ("B", 2, 10.0, nan, 10.0, nan, nan),
        ], False)
        pooled = _pool_position_stats([one, two, three])
        self.assertTrue(pooled.attrs["has_overlaps_nucleus"])
        self.assertEqual(list(zip(pooled["cell_type"], pooled["factor"])),
                         [("A", 1), ("A", 2), ("A", 3), ("B", 1), ("B", 2)])
        by = pooled.set_index(["cell_type", "factor"])
        self.assertEqual(list(by["n_molecules"]), [300.0, 80.0, 20.0, 40.0, 10.0])
        # Type totals over every sample with cells of the type, whether or
        # not the factor occurs there.
        self.assertEqual(list(by["type_n_molecules"]), [400.0, 400.0, 400.0, 50.0, 50.0])
        # Shares over the nucleus over the flagged samples only.
        self.assertEqual(by.loc[("A", 1), "nuclear_fraction"], (20.0 + 60.0) / 200.0)
        self.assertEqual(by.loc[("A", 2), "nuclear_fraction"], 20.0 / 80.0)
        self.assertEqual(by.loc[("A", 3), "nuclear_fraction"], 10.0 / 20.0)
        self.assertTrue(np.isnan(by.loc[("B", 2), "nuclear_fraction"]))
        self.assertEqual(by.loc[("A", 2), "type_nuclear_fraction"], (30.0 + 80.0) / 300.0)
        self.assertEqual(by.loc[("B", 2), "type_nuclear_fraction"], 4.0 / 40.0)
        # Relative distance weighted by the factor's molecules.
        self.assertEqual(by.loc[("A", 1), "relative_distance"],
                         (1.0 * 80.0 + 1.5 * 120.0 + 0.9 * 100.0) / 300.0)
        self.assertTrue(np.isnan(by.loc[("B", 2), "relative_distance"]))
        # No sample with flags: no shares.
        unflagged = _pool_position_stats([three])
        self.assertFalse(unflagged.attrs["has_overlaps_nucleus"])
        self.assertTrue(unflagged["nuclear_fraction"].isna().all())
        self.assertEqual(len(_pool_position_stats([])), 0)


class CollectionPositionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix, CellAdmixCollection

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.datasets, cls.tx = {}, {}
        for name, seed in (("a", 5), ("b", 6)):
            annotation, cls.tx[name] = make_bundle(root / name, seed)
            cls.datasets[name] = CellAdmix(str(root / name), output_dir=str(root / f"out_{name}"),
                                           annotation=annotation, num_threads=2)
        cls.collection = CellAdmixCollection(cls.datasets)
        cls.collection.fit(rank=3, ncv_k=8, graph_k=6, nmf_n_runs=3, nmf_iterations=60,
                           nmf_train_max_rows=400, seed=3, verbose=False)
        # Factors A, B, N in every sample; a pool of the profiles and two
        # rescaled copies as members.
        shared = profiles(["A", "B", "N"])
        cls.consensus = cls.collection.fit_profiles(
            shared, members=[shared * 1.1, shared * 0.9], name="position",
            ncv_k=8, graph_k=6, seed=3, verbose=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def score(self, factors=(2, 3)):
        """A collection score calling the given factors in every sample, the
        members included."""
        from celladmix.collection import CellAdmixCollectionScore
        from celladmix.score import CellAdmixScore

        sample_scores = {s: CellAdmixScore(fit, "bridge", {"summary": called(factors).to_dict("records")})
                         for s, fit in self.consensus.fits.items()}
        score = CellAdmixCollectionScore(self.consensus, "bridge", "called", sample_scores)
        score._member_summary = lambda sample, member: called(factors)
        return score

    def reset(self):
        """Remove member labels and score caches of the samples' runs."""
        for fit in self.consensus.fits.values():
            for path in Path(fit.run_path).glob("ensemble_labels_m*.parquet"):
                path.unlink()
            shutil.rmtree(Path(fit.run_path) / "scores", ignore_errors=True)

    def direct_stats(self, member):
        """The statistics from the molecules of both samples in one table."""
        from celladmix import _core

        parts = []
        for sample, fit in self.consensus.fits.items():
            run = Path(fit.run_path)
            _core.ensemble_prepare(str(run), 2)
            molecules = pd.read_parquet(run / "molecules.parquet")
            cells = pd.read_parquet(run / "cells.parquet")
            cell = molecules["cell_idx"].to_numpy()
            dx = molecules["x"].to_numpy() - cells["x"].to_numpy()[cell]
            dy = molecules["y"].to_numpy() - cells["y"].to_numpy()[cell]
            distance = np.sqrt(dx * dx + dy * dy)
            mean = np.bincount(cell, weights=distance, minlength=len(cells)) / np.bincount(cell, minlength=len(cells))
            labels = (molecules["factor_label"].to_numpy() if member < 0 else
                      pd.read_parquet(run / f"ensemble_labels_m{member}.parquet")["label"].to_numpy())
            parts.append(pd.DataFrame({
                "cell_type": cells["cell_id"].astype(str).map(fit.dataset.annotation).to_numpy()[cell],
                "factor": labels + 1,
                "nuclear": molecules["overlaps_nucleus"].to_numpy() > 0,
                "relative": distance / mean[cell],
            }))
        table = pd.concat(parts, ignore_index=True)
        type_share = table.groupby("cell_type")["nuclear"].agg(["size", "mean"])
        out = table.groupby(["cell_type", "factor"]).agg(
            n_molecules=("nuclear", "size"), nuclear_fraction=("nuclear", "mean"),
            relative_distance=("relative", "mean")).reset_index()
        out["type_n_molecules"] = out["cell_type"].map(type_share["size"])
        out["type_nuclear_fraction"] = out["cell_type"].map(type_share["mean"])
        return out

    def test_pooled_statistics_are_those_of_all_samples_together(self):
        self.reset()
        score = self.score()
        for member in (-1, 2):
            # The pooled statistics of a member label the members first.
            pooled = score.position_stats(member=member)
            want = self.direct_stats(member)
            self.assertTrue(pooled.attrs["has_overlaps_nucleus"])
            self.assertEqual(list(zip(pooled["cell_type"], pooled["factor"])),
                             list(zip(want["cell_type"], want["factor"])))
            np.testing.assert_array_equal(pooled["n_molecules"], want["n_molecules"])
            np.testing.assert_array_equal(pooled["type_n_molecules"], want["type_n_molecules"])
            for column in ("nuclear_fraction", "type_nuclear_fraction", "relative_distance"):
                np.testing.assert_allclose(pooled[column], want[column], rtol=1e-12, atol=0)
        # Twice the molecules of one sample's statistics.
        from celladmix._score_utils import factor_position_stats

        single = factor_position_stats(self.consensus.fits["a"]).set_index(["cell_type", "factor"])
        both = score.position_stats().set_index(["cell_type", "factor"])
        self.assertEqual(single.loc[("A", 2), "n_molecules"], 144)
        self.assertEqual(both.loc[("A", 2), "n_molecules"], 288)

    def test_pooled_check_vetoes_the_nuclear_rule_in_every_sample(self):
        from celladmix._score_utils import apply_position_check

        score = self.score()
        default = score.rules()
        frames_equal(self, default, score.rules(position_check=False))
        self.assertFalse(any(c.startswith("position_") for c in default.columns))

        rules = score.rules(**POSITION).set_index("factor")
        self.assertEqual(list(rules.loc[[2, 3], "native_check"]), ["pass", "pass"])
        self.assertEqual(rules.loc[2, "position_check"], "pass")
        self.assertTrue(bool(rules.loc[2, "keep"]))
        self.assertEqual(rules.loc[3, "position_check"], "over_nucleus")
        self.assertFalse(bool(rules.loc[3, "keep"]))
        self.assertEqual(rules.loc[2, "position_n_molecules"], 288)
        self.assertGreater(rules.loc[3, "position_nuclear_ratio"], 0.9)
        self.assertGreater(rules.loc[2, "position_relative_distance"], 1.0)
        self.assertEqual(rules.loc[2, "sample_support"], 1.0)

        loose = score.rules(position_max_nuclear_ratio=1e6, **POSITION).set_index("factor")
        self.assertEqual(loose.loc[3, "position_check"], "not_at_edge")
        few = score.rules(position_check=True)
        self.assertEqual(set(few["position_check"]), {"too_few_molecules"})
        self.assertFalse(few["keep"].any())
        alone = score.rules(native_check=False, **POSITION).set_index("factor")
        self.assertNotIn("native_check", alone.columns)
        self.assertEqual(list(alone.loc[[2, 3], "keep"]), [True, False])

        # The molecules of all samples count together: 144 per sample, 288
        # pooled, against a minimum of 200.
        pooled = score.rules(position_check=True, position_min_molecules=200).set_index("factor")
        self.assertEqual(pooled.loc[2, "position_check"], "pass")
        single = apply_position_check(default, self.consensus.fits["a"], min_molecules=200).set_index("factor")
        self.assertEqual(single.loc[2, "position_check"], "too_few_molecules")

    def test_shared_ensemble_applies_the_check_to_every_member(self):
        self.reset()
        score = self.score()
        checked = score.correct(name="pos_checked", ensemble=3, vote=0.5, **POSITION)
        unchecked = self.score().correct(name="pos_unchecked", ensemble=3, vote=0.5)
        self.assertEqual(list(checked.rules["position_check"]), ["pass", "over_nucleus"])
        self.assertEqual(set(checked.rules["support"]), {1.0})
        self.assertNotIn("position_check", unchecked.rules.columns)
        self.assertEqual(list(unchecked.rules["support"]), [1.0, 1.0])
        member_rules = score._pooled_member_rules(
            [0, 1, 2], 0, checked.rules[checked.rules["keep"]], p_thresh=0.1, adjust_p=False, targets=None,
            position=dict(max_nuclear_ratio=0.9, min_relative_distance=1.0, min_molecules=10))
        self.assertEqual(list(member_rules["rules"]["factor"].astype(int)), [2, 2, 2])
        self.assertEqual(member_rules["member"], [0, 1, 2])

        def removed_genes(correction, sample):
            fit = self.consensus.fits[sample]
            before = pd.read_parquet(Path(fit.run_path) / "molecules.parquet")
            after = pd.read_parquet(Path(correction.corrections[sample].run_path) / "molecules.parquet")
            gone = before[~before["obs_id"].isin(after["obs_id"])]
            return set(np.asarray(fit.manifest["genes"])[gone["gene_idx"].to_numpy()])

        for sample in ("a", "b"):
            self.assertGreater(unchecked.corrections[sample].manifest["n_removed"],
                               checked.corrections[sample].manifest["n_removed"])
            genes = removed_genes(checked, sample)
            self.assertTrue(genes)
            self.assertTrue(all(g.startswith("GB") for g in genes))
            self.assertTrue(any(g.startswith("GN") for g in removed_genes(unchecked, sample)))

    def collection_correction(self, name, **switches):
        """Bridge scores, pooled rules with both checks and the shared
        ensemble correction, from runs without member labels or caches."""
        from celladmix import _core

        self.reset()
        with environment(**switches):
            score = self.consensus.score_bridge(**BRIDGE)
            rules = score.rules(p_thresh=0.9, **POSITION)
            correction = score.correct(p_thresh=0.9, ensemble=3, vote=0.5, name=name, **POSITION)
        digests = {s: _core.read_correction_source_rows(str(c.run_path))["state_digest"]
                   for s, c in correction.corrections.items()}
        # Every sample's corrected run holds its removal file, with the
        # states the runs and the store give.
        for s, c in correction.corrections.items():
            run = Path(c.run_path)
            fit_run = run.parent.parent
            self.assertTrue(c.manifest["removal_file_written"], s)
            from_file = _core.read_correction_source_rows(str(run / "correction_removal.parquet"))
            from_runs = _core.read_correction_source_rows(
                str(run), parent_run=str(fit_run), input_store=str(fit_run.parent.parent / "input_store"))
            self.assertEqual(from_file["state_digest"], digests[s])
            np.testing.assert_array_equal(from_file["state"], from_runs["state"])
        removed = {s: c.manifest["n_removed"] for s, c in correction.corrections.items()}
        return dict(summary=score.summary, rules=rules, final=correction.rules, digests=digests,
                    removed=removed, stats=score.position_stats(member=1),
                    histograms={s: c.manifest["vote_histogram"] for s, c in correction.corrections.items()})

    def test_collection_route_is_the_same_by_blocks_and_on_all_molecules(self):
        streamed = self.collection_correction("blocks")
        reference = self.collection_correction(
            "tables", CELLADMIX_LABEL_BLOCK_ROWS=9, CELLADMIX_SCORE_WHOLE_TABLE=1)
        frames_equal(self, streamed["summary"], reference["summary"])
        frames_equal(self, streamed["rules"], reference["rules"])
        frames_equal(self, streamed["final"], reference["final"])
        frames_equal(self, streamed["stats"], reference["stats"])
        self.assertEqual(streamed["digests"], reference["digests"])
        self.assertEqual(streamed["removed"], reference["removed"])
        self.assertEqual(streamed["histograms"], reference["histograms"])
        self.assertTrue(streamed["rules"]["keep"].any())
        self.assertTrue(all(n > 0 for n in streamed["removed"].values()))
        self.reset()


if __name__ == "__main__":
    unittest.main()
