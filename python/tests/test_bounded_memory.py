"""The steps after a fit read the run block by block: member labels, scores
on the molecules of the sampled cells, position statistics and cell factor
fractions give what one table of all molecules gives.

Two internal switches select the paths compared here:
``CELLADMIX_LABEL_BLOCK_ROWS`` (rows per block when member labels are
computed; a few rows instead of four million) and
``CELLADMIX_SCORE_WHOLE_TABLE`` (scores load every molecule of the run
instead of the molecules of the sampled cells).
"""
import contextlib
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_position_check import make_bundle  # noqa: E402

FIT = dict(rank=3, ncv_k=8, graph_k=6, nmf_n_runs=4, nmf_iterations=60,
           nmf_train_max_rows=400, seed=3, verbose=False)
BRIDGE = dict(min_type_pair_contacts=1, min_factor_molecules=1, min_pairs=1, verbose=False)
MEMBRANE = dict(min_factor_molecules=1, min_pairs=1, verbose=False)
POSITION = dict(position_check=True, position_min_molecules=10)


@contextlib.contextmanager
def environment(**values):
    """Set environment variables for the duration of a block."""
    previous = {key: os.environ.get(key) for key in values}
    try:
        for key, value in values.items():
            os.environ[key] = str(value)
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def write_stain(path: Path) -> float:
    """A membrane-like stain over the bundle: bright lines along the cell
    grid (20 um) on a textured background. Returns the pixel size."""
    import tifffile

    pixel = 0.5
    yy, xx = np.mgrid[0:260, 0:660]
    to_line = np.minimum((xx * pixel) % 20.0, (yy * pixel) % 20.0)
    image = np.where(to_line < 1.0, 900, 100) + (xx * 7919 + yy * 104729) % 97
    tifffile.imwrite(path, image.astype(np.uint16))
    return pixel


def frames_equal(test, left: pd.DataFrame, right: pd.DataFrame):
    """Exact equality of two result tables, missing values included."""
    test.assertEqual(list(left.columns), list(right.columns))
    test.assertEqual(len(left), len(right))
    pd.testing.assert_frame_equal(
        left.reset_index(drop=True), right.reset_index(drop=True), check_exact=True)


class BoundedMemoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        cls.annotation, cls.tx = make_bundle(cls.root / "bundle")
        cls.pixel = write_stain(cls.root / "stain.tif")
        ds = CellAdmix(str(cls.root / "bundle"), output_dir=str(cls.root / "out"),
                       annotation=cls.annotation, num_threads=2)
        cls.run_id = Path(ds.fit(**FIT).run_path).name
        cls.copies = 0

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def fresh_fit(self):
        """The fit attached to a copy of the output directory, so that the
        label files and score caches of one comparison do not serve another."""
        from celladmix import CellAdmix

        type(self).copies += 1
        out = self.root / f"copy{self.copies}"
        shutil.copytree(self.root / "out", out)
        ds = CellAdmix(str(self.root / "bundle"), output_dir=str(out),
                       annotation=self.annotation, num_threads=2)
        fit = ds.fit(**FIT)
        self.assertEqual(Path(fit.run_path).name, self.run_id)
        self.assertEqual(Path(fit.run_path).parent.parent, out)
        self.assertFalse(list(Path(fit.run_path).glob("ensemble_labels_m*.parquet")))
        return fit

    def test_member_labels_do_not_depend_on_the_block_size(self):
        from celladmix import _core

        default = self.fresh_fit()
        self.assertEqual(_core.ensemble_prepare(str(default.run_path), 2), 4)
        molecules = pd.read_parquet(Path(default.run_path) / "molecules.parquet")
        selected = int(default.manifest["nmf_diagnostics"]["selected_run"]) - 1
        own = pd.read_parquet(Path(default.run_path) / f"ensemble_labels_m{selected}.parquet")
        np.testing.assert_array_equal(own["label"].to_numpy(), molecules["factor_label"].to_numpy())
        for rows in (1, 7, 300):
            blocked = self.fresh_fit()
            with environment(CELLADMIX_LABEL_BLOCK_ROWS=rows):
                self.assertEqual(_core.ensemble_prepare(str(blocked.run_path), 2), 4)
            for member in range(4):
                name = f"ensemble_labels_m{member}.parquet"
                self.assertEqual((Path(blocked.run_path) / name).read_bytes(),
                                 (Path(default.run_path) / name).read_bytes())
            self.assertFalse(list(Path(blocked.run_path).glob("*.tmp*")))
        # The members differ from one another, so the comparison is not of
        # four copies of the run's own labels.
        labels = [pd.read_parquet(Path(default.run_path) / f"ensemble_labels_m{m}.parquet")["label"].to_numpy()
                  for m in range(4)]
        self.assertTrue(any(not np.array_equal(labels[selected], other) for other in labels))
        # Two members only: the selected restart and the first other one.
        limited = self.fresh_fit()
        with environment(CELLADMIX_LABEL_BLOCK_ROWS=5):
            self.assertEqual(_core.ensemble_prepare(str(limited.run_path), 2, 2), 4)
        written = sorted(p.name for p in Path(limited.run_path).glob("ensemble_labels_m*.parquet"))
        first_other = 1 if selected == 0 else 0
        self.assertEqual(written, sorted(f"ensemble_labels_m{m}.parquet" for m in (selected, first_other)))

    def test_scores_on_sampled_cells_equal_scores_on_all_molecules(self):
        from celladmix import _core

        fit = self.fresh_fit()
        _core.ensemble_prepare(str(fit.run_path), 2)
        image = dict(image_path=str(self.root / "stain.tif"), pixel_size=self.pixel)
        cases = [
            ("bridge", fit.score_bridge, dict(BRIDGE)),
            ("bridge", fit.score_bridge, dict(BRIDGE, candidate_pairs_per_type_pair=6,
                                              max_cells_per_type_pair=4, cell_candidate_k=5)),
            ("membrane", fit.score_membrane, dict(MEMBRANE, **image)),
            ("membrane", fit.score_membrane, dict(MEMBRANE, candidate_pairs_per_type_pair=6,
                                                  max_cells_per_type_pair=4, **image)),
        ]
        for method, score, kwargs in cases:
            for member in (-1, 0, 1, 2, 3):
                sampled = score(ensemble_member=member, **kwargs)
                with environment(CELLADMIX_SCORE_WHOLE_TABLE=1):
                    whole = score(ensemble_member=member, **kwargs)
                self.assertEqual(sampled.method, method)
                self.assertGreater(len(whole.pairs), 0)
                self.assertGreater(len(whole.summary), 0)
                frames_equal(self, sampled.pairs, whole.pairs)
                frames_equal(self, sampled.summary, whole.summary)
        self.assertTrue((Path(fit.run_path) / "scores" / "cell_molecule_summary.parquet").exists())
        # The filter-free default is the sampled path; molecule-level bridge
        # candidates use the table of all molecules in either setting.
        a = fit.score_bridge(candidate_mode="molecule_global", candidate_k=5, **BRIDGE)
        with environment(CELLADMIX_SCORE_WHOLE_TABLE=1):
            b = fit.score_bridge(candidate_mode="molecule_global", candidate_k=5, **BRIDGE)
        frames_equal(self, a.summary, b.summary)

    def test_position_statistics_and_cell_fractions_equal_a_direct_computation(self):
        from celladmix import _core
        from celladmix._score_utils import factor_position_stats

        fit = self.fresh_fit()
        _core.ensemble_prepare(str(fit.run_path), 2)
        run = Path(fit.run_path)
        molecules = pd.read_parquet(run / "molecules.parquet")
        cells = pd.read_parquet(run / "cells.parquet")
        cell = molecules["cell_idx"].to_numpy()
        n_cells = len(cells)
        types = cells["cell_id"].astype(str).map(self.annotation).to_numpy()
        dx = molecules["x"].to_numpy() - cells["x"].to_numpy()[cell]
        dy = molecules["y"].to_numpy() - cells["y"].to_numpy()[cell]
        distance = np.sqrt(dx * dx + dy * dy)
        # Sums in row order, as a pass over the molecule table accumulates them.
        total = np.zeros(n_cells)
        np.add.at(total, cell, distance)
        count = np.bincount(cell, minlength=n_cells)
        mean = total / np.maximum(count, 1)
        relative = distance / mean[cell]
        nuclear = molecules["overlaps_nucleus"].to_numpy() > 0
        rank = int(fit.manifest["n_factors"])
        for member in (-1, 0, 1, 2, 3):
            labels = (molecules["factor_label"].to_numpy() if member < 0 else
                      pd.read_parquet(run / f"ensemble_labels_m{member}.parquet")["label"].to_numpy())
            stats = factor_position_stats(fit, member=member)
            self.assertGreater(len(stats), 0)
            for row in stats.itertuples():
                pick = (types[cell] == row.cell_type) & (labels == row.factor - 1)
                of_type = types[cell] == row.cell_type
                self.assertEqual(int(row.n_molecules), int(pick.sum()))
                self.assertEqual(int(row.type_n_molecules), int(of_type.sum()))
                self.assertEqual(row.nuclear_fraction, nuclear[pick].sum() / pick.sum())
                self.assertEqual(row.type_nuclear_fraction, nuclear[of_type].sum() / of_type.sum())
                running = 0.0
                for value in relative[pick]:
                    running += value
                self.assertEqual(row.relative_distance, running / pick.sum())
            self.assertEqual(len(stats), len({(t, k) for t, k in zip(types[cell], labels)}))
            if member < 0:
                continue
            raw = _core.ensemble_member_fractions(str(run), member, num_threads=2)
            got = np.asarray(raw["fractions"]["data"], dtype=float).reshape(
                raw["fractions"]["rows"], raw["fractions"]["cols"])
            want = np.zeros((n_cells, rank))
            np.add.at(want, (cell, labels), 1.0)
            want = want / np.maximum(count, 1)[:, None]
            np.testing.assert_array_equal(got, want)
            np.testing.assert_array_equal(
                got, np.asarray(_core.ensemble_member_fractions(str(run), member)["fractions"]["data"]
                                ).reshape(got.shape))
        # One pass served every labeling: all tables are cached after the
        # first request.
        for stem in ("own", "m0", "m1", "m2", "m3"):
            self.assertTrue((run / "scores" / f"position_stats_{stem}.parquet").exists())

    def ensemble_correction(self, method, block_rows=None, whole_table=False):
        """Score, derive rules with both checks, and correct by the vote of
        four members, on a fresh copy of the fit."""
        from celladmix import _core

        fit = self.fresh_fit()
        switches = {}
        if block_rows is not None:
            switches["CELLADMIX_LABEL_BLOCK_ROWS"] = block_rows
        if whole_table:
            switches["CELLADMIX_SCORE_WHOLE_TABLE"] = 1
        with environment(**switches):
            if method == "bridge":
                score = fit.score_bridge(**BRIDGE)
            else:
                score = fit.score_membrane(image_path=str(self.root / "stain.tif"),
                                           pixel_size=self.pixel, **MEMBRANE)
            rules = score.rules(p_thresh=0.9, **POSITION)
            correction = score.correct(p_thresh=0.9, ensemble=4, vote=0.25,
                                       name="ens_position", **POSITION)
        member_rules = {
            path.name: pd.read_pickle(path)["rules"]
            for path in sorted((Path(fit.run_path) / "scores").glob(f"ensemble_rules_{method}_m*.pkl"))
        }
        removal = _core.read_correction_source_rows(str(correction.run_path), num_threads=2)
        return dict(score=score, rules=rules, correction=correction, member_rules=member_rules,
                    removal=removal, fit=fit)

    def test_ensemble_correction_is_the_same_by_blocks_and_on_all_molecules(self):
        for method in ("bridge", "membrane"):
            streamed = self.ensemble_correction(method)
            reference = self.ensemble_correction(method, block_rows=9, whole_table=True)
            frames_equal(self, streamed["score"].summary, reference["score"].summary)
            frames_equal(self, streamed["rules"], reference["rules"])
            frames_equal(self, streamed["correction"].rules, reference["correction"].rules)
            self.assertEqual(sorted(streamed["member_rules"]), sorted(reference["member_rules"]))
            self.assertEqual(len(streamed["member_rules"]), 3)
            for name, table in streamed["member_rules"].items():
                frames_equal(self, table, reference["member_rules"][name])
            a, b = streamed["correction"].manifest, reference["correction"].manifest
            self.assertEqual(a["n_removed"], b["n_removed"])
            self.assertEqual(a["vote_histogram"], b["vote_histogram"])
            self.assertEqual(a["n_members"], 4)
            self.assertEqual(streamed["removal"]["state_digest"], reference["removal"]["state_digest"])
            self.assertEqual(streamed["removal"]["n_removed"], a["n_removed"])
            np.testing.assert_array_equal(streamed["removal"]["state"], reference["removal"]["state"])
            # The comparison is of a correction that removes molecules.
            self.assertGreater(a["n_removed"], 0, method)
            self.assertTrue(streamed["rules"]["keep"].any(), method)
            frames_equal(self, streamed["correction"].summary(), reference["correction"].summary())
            # Each corrected run holds its removal file: the states read
            # from the runs and the store are the file's, whether the
            # molecules were read by blocks or as one table.
            from celladmix import _core

            for made in (streamed, reference):
                run = Path(made["correction"].run_path)
                fit_run = run.parent.parent
                self.assertTrue(made["correction"].manifest["removal_file_written"], method)
                from_file = _core.read_correction_source_rows(str(run / "correction_removal.parquet"))
                from_runs = _core.read_correction_source_rows(
                    str(run), parent_run=str(fit_run), input_store=str(fit_run.parent.parent / "input_store"))
                self.assertEqual(from_file["state_digest"], from_runs["state_digest"])
                np.testing.assert_array_equal(from_file["state"], from_runs["state"])
                np.testing.assert_array_equal(from_file["state"], streamed["removal"]["state"])
                self.assertEqual(from_file["n_removed"], a["n_removed"])

    def test_molecule_totals_above_2_31_in_a_correction_summary_do_not_overflow(self):
        # Three cells of one type with 1.5 billion molecules each, in the
        # 32-bit columns of correction_summary.parquet: the totals pass 2^31.
        from celladmix.correction import _compact_correction_summary

        cells = pd.DataFrame({
            "cell_id": ["a", "b", "c", "d"], "cell_type": ["T", "T", "T", "B"],
            "n_molecules_before": np.array([1500000000, 1500000000, 1500000000, 10], dtype=np.int32),
            "n_molecules_after": np.array([1400000000, 1500000000, 1300000000, 8], dtype=np.int32),
            "n_removed": np.array([100000000, 0, 200000000, 2], dtype=np.int32),
            "fraction_removed": [1 / 15, 0.0, 2 / 15, 0.2],
        })
        out = _compact_correction_summary(cells).set_index("cell_type")
        self.assertEqual(float(out.loc["all", "molecules_before"]), 4500000010.0)
        self.assertEqual(float(out.loc["all", "molecules_after"]), 4200000008.0)
        self.assertEqual(float(out.loc["all", "molecules_removed"]), 300000002.0)
        self.assertEqual(float(out.loc["all", "fraction_molecules_removed"]), 300000002 / 4500000010)
        self.assertEqual(float(out.loc["T", "molecules_before"]), 4500000000.0)


if __name__ == "__main__":
    unittest.main()
