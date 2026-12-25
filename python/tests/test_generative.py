"""End-to-end test of the generative admixture correction."""
import gzip
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import warnings

import numpy as np
import scipy.sparse as sp
import pandas as pd


def make_split_bundle(root: Path, seed: int = 11, patchy: bool = False,
                      shared: bool = False, response: bool = False,
                      compartment: str = None, side: int = 18,
                      induced: bool = False):
    """A split grid: type A on the left, type B on the right, with A-marker
    molecules planted into B cells in proportion to boundary proximity.
    With ``patchy`` the planted amount varies from cell to cell around the
    same mean (none in half the cells, twice the amount in the other
    half). With ``shared`` both types express s0 (half of A's molecules and
    a little more of B's) and twice the A material is planted, carrying s0
    at A's rate; with ``response`` the
    B cells of the two columns next to A express r0, which neither type
    expresses otherwise (8 and 4 molecules). With ``compartment`` the
    molecules of a0 in A cells lie inside the nucleus and all other
    molecules outside it; the material planted into B cells is then drawn
    from a1 and a2 only (``"cytoplasm"``) or from all three A genes at A's
    rates (``"whole"``), and the planted amount is tripled. With
    ``induced`` the B cells of the two columns next to A carry extra a2
    beyond the planted material (16 and 8 molecules), an exposure-linked
    excess of a source-owned gene out of proportion to A's profile, which
    the induced-expression screen selects."""
    rng = np.random.default_rng(seed)
    genes_a = [f"a{i}" for i in range(3)]
    genes_b = [f"b{i}" for i in range(3)]
    cells = []
    molecules = []
    idx = 0
    for gy in range(side):
        for gx in range(side):
            cell_type = "A" if gx < side // 2 else "B"
            cell_id = f"c{idx:03d}"
            cx, cy = gx * 30.0 + 15.0, gy * 30.0 + 15.0
            cells.append((cell_id, cx, cy, 0.0, cell_type))
            own = genes_a if cell_type == "A" else genes_b
            if shared:
                own_p = [0.5 / 3] * 3 + [0.5] if cell_type == "A" else [0.15] * 3 + [0.55]
                pool = list(rng.choice(own + ["s0"], 60, p=own_p)) + ["h1"] * 10
            else:
                pool = list(rng.choice(own, 60)) + ["h1"] * 10
            if cell_type == "B":
                n_adm = max(0, 12 - 6 * (gx - side // 2))
                if patchy:
                    n_adm = 2 * n_adm if rng.random() < 0.5 else 0
                if compartment == "cytoplasm":
                    pool += list(rng.choice(genes_a[1:], 3 * n_adm))
                elif compartment == "whole":
                    pool += list(rng.choice(genes_a, 3 * n_adm))
                elif shared:
                    pool += list(rng.choice(genes_a + ["s0"], 2 * n_adm, p=[0.5 / 3] * 3 + [0.5]))
                else:
                    pool += list(rng.choice(genes_a, n_adm))
                if response:
                    pool += ["r0"] * max(0, 8 - 4 * (gx - side // 2))
                if induced:
                    pool += ["a2"] * max(0, 16 - 8 * (gx - side // 2))
            for gene in pool:
                molecules.append((
                    f"t{len(molecules)}", cell_id, gene,
                    cx + rng.uniform(-10, 10), cy + rng.uniform(-10, 10),
                    rng.uniform(0, 2)))
            idx += 1
    root.mkdir(parents=True, exist_ok=True)
    (root / "experiment.xenium").write_text(json.dumps({
        "run_name": "Mock Xenium", "pixel_size": 0.2125, "z_step_size": 3.0,
    }))
    tx = pd.DataFrame(molecules, columns=[
        "transcript_id", "cell_id", "feature_name", "x_location", "y_location",
        "z_location"])
    tx["qv"] = 30.0
    tx["overlaps_nucleus"] = (np.arange(len(tx)) % 3 == 0).astype(int)
    if compartment:
        tx["overlaps_nucleus"] = (tx.feature_name == "a0").astype(int)
    tx["nucleus_distance"] = (np.arange(len(tx)) % 11).astype(float)
    with gzip.open(root / "transcripts.csv.gz", "wt") as handle:
        tx.to_csv(handle, index=False)
    cell_df = pd.DataFrame(cells, columns=[
        "cell_id", "x_centroid", "y_centroid", "z_centroid", "cell_type"])
    with gzip.open(root / "cells.csv.gz", "wt") as handle:
        cell_df.to_csv(handle, index=False)
    planted = int(sum(1 for m in molecules
                      if m[1].startswith("c") and m[2].startswith("a")
                      and cell_df.set_index("cell_id").cell_type[m[1]] == "B"))
    return cell_df[["cell_id", "cell_type"]], planted


def _dense_poisson_terms(Y, fixed, terms, covariates, n_iter=200, tol=1e-6):
    """The dense estimator the association test ran in Python before it
    moved to the C++ core, kept as the reference: multiplicative updates of
    every gene at once and the expected Fisher information."""
    C = np.asarray(covariates, dtype=float)
    K, m = len(terms), C.shape[1]
    coef = np.full((K + m, Y.shape[1]), 0.1)
    col_t = [T.sum(axis=0) for T in terms]
    col_c = C.sum(axis=0)

    def predict(coef):
        mu = fixed + C @ coef[K:]
        for k, T in enumerate(terms):
            mu = mu + T * coef[k]
        return mu

    for _ in range(n_iter):
        ratio = Y / np.maximum(predict(coef), 1e-12)
        new = np.zeros_like(coef)
        for k, T in enumerate(terms):
            new[k] = np.where(col_t[k] > 0, coef[k] * (T * ratio).sum(axis=0) / np.maximum(col_t[k], 1e-12), 0.0)
        new[K:] = np.where(col_c[:, None] > 0, coef[K:] * (C.T @ ratio) / np.maximum(col_c[:, None], 1e-12), 0.0)
        change = np.max(np.abs(new - coef) / np.maximum(coef, 1e-8))
        coef = new
        if change < tol:
            break
    w = 1.0 / np.maximum(predict(coef), 1e-12)
    k = K + m
    cols = list(terms) + [C[:, [j]] for j in range(m)]
    info = np.zeros((Y.shape[1], k, k))
    for a in range(k):
        for b in range(a, k):
            v = (np.broadcast_to(cols[a], Y.shape) * np.broadcast_to(cols[b], Y.shape) * w).sum(axis=0)
            info[:, a, b] = info[:, b, a] = v
    se = np.sqrt(np.maximum(np.stack([np.diag(np.linalg.pinv(info[g], rcond=1e-15)) for g in range(Y.shape[1])], axis=1), 0.0))
    return coef, se


class GenerativeCorrectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation, cls.planted = make_split_bundle(root / "bundle")
        cls.ds = CellAdmix(
            str(root / "bundle"),
            output_dir=str(root / "out"),
            annotation=annotation.set_index("cell_id")["cell_type"],
            num_threads=2,
        )
        cls.fit = cls.ds.fit(
            rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
            nmf_train_max_rows=200, seed=11, verbose=False,
        )
        cls.audit = cls.fit.audit_admixture(
            neighbor_k=6, min_target_cells=50, min_reference_cells=20,
            min_excess=50)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_every_pair_is_estimated_or_skipped_with_a_reason(self):
        pairs, skipped = self.audit.pairs(), self.audit.skipped_pairs()
        types = sorted(set(pairs.source) | set(pairs.target) | set(skipped.source) | set(skipped.target))
        listed = [f"{s} {t}" for s, t in zip(pairs.source, pairs.target)]
        listed += [f"{s} {t}" for s, t in zip(skipped.source, skipped.target)]
        self.assertEqual(sorted(listed), sorted(f"{s} {t}" for s in types for t in types if s != t))
        few = self.fit.audit_admixture(neighbor_k=6, min_target_cells=10_000)
        self.assertEqual(len(few.pairs()), 0)
        self.assertEqual(set(few.skipped_pairs().reason), {"few target cells"})

    def test_a_pair_evaluated_without_its_detection_is_shown_in_parentheses(self):
        import matplotlib
        matplotlib.use("Agg")
        correction = self.audit.fit_generative(num_threads=2).correct()
        # an audit that detects nothing evaluates the pairs it is given as extra
        quiet = self.fit.audit_admixture(neighbor_k=6, min_target_cells=50, min_reference_cells=20,
                                         min_excess=1e9)
        estimated = quiet.pairs()[["source", "target"]]
        self.assertFalse(quiet.pairs()["detected"].any())
        report = quiet.evaluate(correction, extra_pairs=estimated)
        self.assertEqual(len(report.pairs()), len(estimated))
        self.assertFalse(report.pairs()["detected"].any())
        self.assertEqual(report.summary()["detected_pairs"], 0)
        axes = report.plot_map()
        labels = [t.get_text() for t in axes[0, 0].texts]
        self.assertTrue(labels and all(t.startswith("(") for t in labels))
        # without extra pairs only the detected ones are evaluated
        self.assertEqual(len(self.audit.evaluate(correction).pairs()),
                         int(self.audit.pairs()["detected"].sum()))

    def test_fit_generative_model_and_init_modes(self):
        model = self.audit.fit_generative(num_threads=2)
        self.assertGreater(len(model.composition("A", "B")), 0)
        c_default = model.correct()
        c_again = self.audit.correct_generative(num_threads=2)
        m1, _, _ = c_default.counts()
        m2, _, _ = c_again.counts()
        self.assertAlmostEqual(abs(m1 - m2).sum(), 0.0, delta=1e-6)
        # alternative initializations run and remove comparable amounts
        removed_default = float(self.audit._matrix.sum() - m1.sum())
        for init in ("pseudobulk", "clusters"):
            mod = self.audit.fit_generative(init=init, num_threads=2)
            mi, _, _ = mod.correct().counts()
            removed = float(self.audit._matrix.sum() - mi.sum())
            self.assertGreater(removed, 0.5 * removed_default)
            self.assertLess(removed, 2.0 * removed_default)
        # explicit programs: the B pseudobulk profile
        before, genes, cells = self.fit.counts()
        b_cols = np.array([self.audit._ctypes.get(c) == "B" for c in cells])
        prof = np.asarray(before[:, b_cols].sum(axis=1)).ravel()
        mod = self.audit.fit_generative(init={"B": prof, "A": np.asarray(
            before[:, ~b_cols].sum(axis=1)).ravel()}, num_threads=2)
        self.assertEqual(mod.init, "explicit")
        mi, _, _ = mod.correct().counts()
        self.assertGreater(float(self.audit._matrix.sum() - mi.sum()),
                           0.5 * removed_default)

    def test_the_correction_as_anndata_carries_the_model_and_the_test(self):
        import anndata as ad
        from output_checks import check_output_layout
        from celladmix import add_to_anndata

        model = self.audit.fit_generative(num_threads=2)
        correction = model.correct()
        det = model.detect_responses(verbose=False)
        adata = correction.to_anndata(det)
        back = check_output_layout(self, adata, "generative")
        matrix, genes, cells = correction.counts()
        self.assertEqual(list(adata.obs_names), [str(c) for c in cells])
        self.assertAlmostEqual(abs(adata.X - matrix.T).sum(), 0.0, delta=1e-9)
        # the contamination fractions by source and their sum
        contamination = adata.obsm["celladmix_contamination"]
        self.assertIn("A", contamination.columns)
        np.testing.assert_allclose(contamination.sum(axis=1).to_numpy(),
                                   adata.obs["contamination_fraction"].to_numpy(dtype=float))
        comp = model.composition("A", "B").set_index("cell_id")
        np.testing.assert_allclose(contamination.loc[comp.index.astype(str), "A"].to_numpy(),
                                   comp["contamination"].to_numpy())
        self.assertEqual(list(adata.obsm["celladmix_neighbors"].columns),
                         list(model.neighbor_counts().columns))
        self.assertIn("owner", adata.var.columns)
        for key in ("pairs", "induced", "responses", "influence_summary"):
            self.assertIn(key, back.uns["celladmix"])
        self.assertEqual(len(back.uns["celladmix"]["responses"]), len(det))
        # added to an existing object whose cells come in another order, with
        # one cell the correction does not hold
        before, _, _ = self.fit.counts()
        order = np.random.default_rng(1).permutation(len(cells))
        own = ad.AnnData(X=before.T.tocsr()[order], obs=pd.DataFrame(index=[str(cells[i]) for i in order]),
                         var=pd.DataFrame(index=[str(g) for g in genes]))
        own = ad.concat([own, ad.AnnData(X=np.ones((1, len(genes))), obs=pd.DataFrame(index=["extra"]),
                                        var=pd.DataFrame(index=[str(g) for g in genes]))])
        add_to_anndata(own, correction)
        ref = adata[own.obs_names[:-1]]
        self.assertAlmostEqual(abs(own.layers["celladmix_corrected"][:-1] - ref.X).sum(), 0.0, delta=1e-9)
        self.assertEqual(own.layers["celladmix_corrected"][-1].sum(), 0.0)
        np.testing.assert_allclose(own.obs["celladmix_n_removed"].to_numpy(dtype=float)[:-1],
                                   ref.obs["n_removed"].to_numpy(dtype=float))
        self.assertTrue(np.isnan(own.obs["celladmix_n_removed"].iloc[-1]))
        self.assertIn("celladmix_contamination", own.obsm)

    def test_dose_options_run_and_the_covariate_control_collapses(self):
        before, genes, cells = self.fit.counts()
        b_cells = np.array([self.audit._ctypes.get(c) == "B" for c in cells])
        a_genes = [i for i, g in enumerate(genes) if str(g).startswith("a")]
        def removed_a(model):
            after, _, _ = model.correct().counts()
            return float(before[a_genes][:, b_cells].sum()
                         - after[a_genes][:, b_cells].sum())
        plain = self.audit.fit_generative(num_threads=2)
        joint = self.audit.fit_generative(
            num_threads=2, dose_mode="joint", dose_ladder=[12, 24],
            dose_reference_min_molecules=500.0)
        self.assertIn("prior_unexposed_molecules", joint.pairs.columns)
        self.assertIn("cross_attributed_molecules", joint.pairs.columns)
        self.assertGreater(removed_a(joint), 0.5 * removed_a(plain))
        control = self.audit.fit_generative(
            num_threads=2, dose_mode="joint", dose_ladder=[12, 24],
            dose_reference_min_molecules=500.0, use_ambient=False,
            permute_covariates_seed=3)
        self.assertLess(removed_a(control), 0.1 * removed_a(plain))
        with self.assertRaises(Exception):
            self.audit.fit_generative(num_threads=2, dose_mode="bogus")

    def test_evaluate_reports_the_excess_yardstick(self):
        model = self.audit.fit_generative(num_threads=2)
        report = self.audit.evaluate(model.correct(), yardstick_min_molecules=50)
        genes = report.yardstick_genes()
        # the A-marker molecules planted into B cells near the boundary lie
        # entirely above their level in B cells far from A, and the
        # generative correction removes most of them
        a_in_b = genes[(genes.cell_type == "B") & genes.gene.str.startswith("a")]
        self.assertEqual(len(a_in_b), 3)
        self.assertTrue((a_in_b.shedding_type == "A").all())
        self.assertTrue((a_in_b.excess_share > 0.5).all())
        self.assertTrue((a_in_b.removed_share > 0.5).all())
        by_type = report.yardstick()
        self.assertIn("all", set(by_type.cell_type))
        for key in ("yardstick_excess_share", "yardstick_removed_share",
                    "yardstick_deviation"):
            self.assertIn(key, report.summary())
        # a correction that removes nothing has a removed share of zero
        audit = self.audit

        class Identity:
            def counts(self):
                return audit._matrix, audit._genes, audit._cells
        y0 = audit.evaluate(Identity(), warn_uncovered=False,
                            yardstick_min_molecules=50).yardstick()
        self.assertAlmostEqual(
            float(y0[y0.cell_type == "all"].removed_share.iloc[0]), 0.0)

    def test_expectation_and_contact_detection(self):
        model = self.audit.fit_generative(num_threads=2)
        before, genes, cells = self.fit.counts()
        E = model.expectation("B")
        self.assertEqual(E["own"].shape, (len(E["cells"]), len(genes)))
        self.assertIn("A", E["admixed"])
        # the components add up to the cells' molecules, as the fit's
        # expectation of each cell's total
        total = E["own"] + E["ambient"] + E["floor"] + sum(E["admixed"].values())
        for I in E["induced"].values():
            total = total + I
        self.assertLess(abs(total.sum() - E["totals"].sum()) / E["totals"].sum(), 0.2)
        with self.assertRaises(ValueError):
            model.expectation("no such type")
        det = model.detect_responses(source="A", target="B")
        self.assertEqual(len(det), len(genes))
        self.assertTrue({"z", "response_share", "called", "screen_flagged", "owner",
                         "joint_z", "joint_called"} <= set(det.columns))
        # the planted A molecules in B cells are admixture carried by the
        # admixed expectation, not a response on the contact term
        a = det[det.gene.str.startswith("a")]
        self.assertGreater(float(a.admixed_fit.sum()), 0.0)
        self.assertFalse(bool(a.called.any()))
        # the joint test leaves out the owner's terms: A's genes are not tested against A
        self.assertTrue((a.owner == "A").all())
        self.assertFalse(bool(a.joint_called.any()))
        # two kernels: the range term's columns are reported and a declared
        # response on both terms is retained through both
        det2 = model.detect_responses(source="A", target="B", kernels="both",
                                      range_um=(20.0, 60.0))
        self.assertTrue({"range_rate", "range_z", "range_share"} <= set(det2.columns))
        forced = det2[det2.gene == "a1"].copy()
        forced["called"] = True
        forced["contact_rate"] = 0.2
        forced["range_rate"] = 0.1
        kept = model.retain_responses(forced)
        self.assertLess(float(kept._removed.sum()), float(model._removed.sum()))

    def test_retained_responses_reduce_the_removal_of_the_called_genes_only(self):
        model = self.audit.fit_generative(num_threads=2)
        det = model.detect_responses(source="A", target="B")
        # no response is planted, so the retention of what was called changes nothing
        same = model.retain_responses(det)
        self.assertAlmostEqual(float(np.abs(same._removed - model._removed).sum()), 0.0)
        # a response declared on a0 takes its molecules out of a0's removal in
        # the exposed B cells and leaves every other gene's removal as it was
        forced = det[det.gene == "a0"].copy()
        forced["called"] = True
        forced["contact_rate"] = 0.5
        kept = model.retain_responses(forced)
        before, genes, cells = self.fit.counts()
        rem_before = (before - model.correct().counts()[0]).toarray()
        rem_after = (before - kept.correct().counts()[0]).toarray()
        a0 = list(genes).index("a0")
        self.assertLess(rem_after[a0].sum(), rem_before[a0].sum())
        others = [i for i in range(len(genes)) if i != a0]
        self.assertAlmostEqual(float(np.abs(rem_after[others] - rem_before[others]).sum()), 0.0)
        self.assertTrue((rem_after >= -1e-9).all())
        self.assertEqual(len(kept.retained_responses), 1)

    def test_realized_molecule_correction_follows_the_count_level_removal(self):
        model = self.audit.fit_generative(num_threads=2)
        expected, genes, cells = model.correct().counts()
        before, _, _ = self.fit.counts()
        realized = model.realize(self.fit, name="generative_molecules", seed=3)
        self.assertIn("realization", realized.manifest)
        got, g2, c2 = realized.counts()
        self.assertEqual(list(g2), list(genes))
        gi = pd.Index(c2).get_indexer(cells)
        self.assertTrue((gi >= 0).all())
        got = got[:, gi]
        # per cell and gene the realized removal is the expected one up to
        # the rounding of a fraction, and the totals agree within it
        diff = np.abs((before - got).toarray() - (before - expected).toarray())
        self.assertLessEqual(diff.max(), 1.0 + 1e-9)
        removed_expected = float((before - expected).sum())
        removed_got = float((before - got).sum())
        self.assertLess(abs(removed_got - removed_expected), 0.1 * removed_expected + 5)
        self.assertEqual(realized.manifest["n_removed"], int(round(removed_got)))
        # The realized run carries its removal file, and the switch leaves it out.
        path = Path(realized.run_path) / "correction_removal.parquet"
        self.assertTrue(realized.manifest["removal_file_written"])
        self.assertTrue(path.exists())
        rows = realized.removed_source_rows()
        self.assertEqual(rows["origin"], "file")
        self.assertEqual(rows["n_removed"], realized.manifest["n_removed"])
        off = model.realize(self.fit, name="generative_molecules", seed=3, removal_file=False)
        self.assertFalse(path.exists())
        self.assertEqual(off.manifest["removal_file_reason"], "not requested")
        rows_off = off.removed_source_rows()
        self.assertEqual(rows_off["origin"], "runs")
        self.assertEqual(rows_off["state_digest"], rows["state_digest"])

    def test_prior_strength_is_estimated_per_pair(self):
        model = self.audit.fit_generative(num_threads=2, alpha_prior_strength=0)
        strength = model.pairs.set_index(["source", "target"]).prior_strength
        self.assertTrue(((strength >= 5.0) & (strength <= 1000.0)).all())
        fixed = self.audit.fit_generative(num_threads=2, alpha_prior_strength=300)
        self.assertTrue((fixed.pairs.prior_strength == 300.0).all())
        default = self.audit.fit_generative(num_threads=2)
        self.assertTrue(np.allclose(default.pairs.prior_strength, model.pairs.prior_strength))
        # a section where the planted amount varies from cell to cell gets a
        # weaker prior for the same pair than one where it is uniform
        from celladmix import CellAdmix
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            annotation, _ = make_split_bundle(root / "bundle", patchy=True)
            ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                           annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
            fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                         nmf_train_max_rows=200, seed=11, verbose=False)
            audit = fit.audit_admixture(neighbor_k=6, min_target_cells=50,
                                        min_reference_cells=20, min_excess=50)
            patchy = audit.fit_generative(num_threads=2, alpha_prior_strength=0)
            s_patchy = patchy.pairs.set_index(["source", "target"]).prior_strength[("A", "B")]
        self.assertLess(s_patchy, strength[("A", "B")])
        with self.assertRaises(Exception):
            self.audit.fit_generative(num_threads=2, alpha_prior_strength=-1)

    def test_progress_messages_follow_verbose(self):
        # The core writes progress to the process's standard output, so it
        # is captured at the file-descriptor level.
        def captured(**kwargs):
            sys.stdout.flush()
            sys.stderr.flush()
            saved = os.dup(1), os.dup(2)
            with tempfile.TemporaryFile(mode="w+") as out:
                os.dup2(out.fileno(), 1)
                os.dup2(out.fileno(), 2)
                try:
                    self.audit.fit_generative(num_threads=2, **kwargs)
                finally:
                    os.dup2(saved[0], 1)
                    os.dup2(saved[1], 2)
                    os.close(saved[0])
                    os.close(saved[1])
                out.seek(0)
                return out.read()

        quiet = captured(verbose=False)
        self.assertNotIn("[INFO", quiet)
        log = captured(verbose=True)
        lines = [ln for ln in log.splitlines() if ln.startswith("[INFO ")]
        self.assertTrue(lines[0].endswith("s)"))
        self.assertIn("Generative fit:", lines[0])
        self.assertIn("2 types", lines[0])
        self.assertIn("Read the molecule table", log)
        self.assertIn("Fitting round 1/2, target B (1/2)", log)
        self.assertIn("expectation-maximization:", log)
        self.assertIn("log-likelihood", log)
        self.assertIn("Generative fit finished", lines[-1])
        # with no minimum interval, the loops report every item
        every = captured(verbose=True, progress_interval_sec=0.0)
        self.assertIn("expectation-maximization: iteration 2/", every)
        self.assertIn("Interface-local source profiles: pair 1/", every)

    def test_correct_generative_removes_planted_admixture(self):
        correction = self.audit.correct_generative(num_threads=2)
        before, genes, cells = self.fit.counts()
        after, genes_a, cells_a = correction.counts()
        self.assertEqual(list(genes), list(genes_a))
        gi = {g: i for i, g in enumerate(genes)}
        b_cells = np.array([self.audit._ctypes.get(c) == "B" for c in cells_a])
        a_genes = [gi[g] for g in genes if str(g).startswith("a")]
        b_genes = [gi[g] for g in genes if str(g).startswith("b")]
        removed_a = (before[a_genes][:, b_cells].sum()
                     - after[a_genes][:, b_cells].sum())
        removed_b = (before[b_genes][:, b_cells].sum()
                     - after[b_genes][:, b_cells].sum())
        self.assertGreater(removed_a, 0.5 * self.planted)
        # target-owned genes are structurally untouchable
        self.assertAlmostEqual(removed_b, 0.0, delta=1e-6)
        report = self.audit.evaluate(correction)
        pairs = report.pairs()
        row = pairs[(pairs["source"] == "A") & (pairs["target"] == "B")]
        self.assertGreater(float(row["sensitivity"].iloc[0]), 0.5)


class ProfileCompartmentTests(unittest.TestCase):
    """The source profile's compartments: a0 is nuclear in A cells, a1 and a2
    cytoplasmic. Material planted into B cells is cytoplasmic in one bundle
    and whole-cell in the other, and the fitted nuclear share should follow."""

    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        cls.audits = {}
        for compartment in ("cytoplasm", "whole"):
            root = Path(cls.tmp.name) / compartment
            # a larger grid, so that each pair has the 50 exposed and 50 unexposed target
            # cells the compartment estimate and the screen require
            annotation, _ = make_split_bundle(root / "bundle", compartment=compartment, side=52)
            ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                           annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
            fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                         nmf_train_max_rows=200, seed=11, verbose=False)
            cls.audits[compartment] = fit.audit_admixture(
                neighbor_k=6, min_target_cells=50, min_reference_cells=20, min_excess=50)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_fitted_nuclear_share_follows_the_transferred_compartment(self):
        shares = {}
        for compartment, audit in self.audits.items():
            model = audit.fit_generative(num_threads=2, profile_compartment="fitted")
            self.assertFalse(model.whole_cell_profiles)
            self.assertIn("nuclear_share", model.pairs.columns)
            shares[compartment] = float(model.pairs.set_index(["source", "target"]).nuclear_share[("A", "B")])
        # cytoplasmic material: no nuclear part; whole-cell material: a0 is a third of A's molecules
        self.assertLessEqual(shares["cytoplasm"], 0.1)
        self.assertGreater(shares["whole"], 0.2)
        self.assertLess(shares["whole"], 0.5)

    def test_the_fitted_profile_removes_the_nuclear_gene_the_outside_profile_cannot(self):
        audit = self.audits["whole"]
        before, genes, cells = audit._matrix, audit._genes, audit._cells
        gi = list(map(str, genes)).index("a0")
        b_cells = np.array([audit._ctypes.get(c) == "B" for c in cells])

        def removed_a0(model):
            after, _, _ = model.correct().counts()
            return float(before[gi][:, b_cells].sum() - after[gi][:, b_cells].sum())
        outside = audit.fit_generative(num_threads=2, profile_compartment="outside")
        fitted = audit.fit_generative(num_threads=2)   # the default mixes the two compartments
        whole = audit.fit_generative(num_threads=2, profile_compartment="whole")
        self.assertTrue(whole.whole_cell_profiles)
        # the outside-nuclei profile has no a0, so the planted a0 molecules stay in the B cells
        self.assertLess(removed_a0(outside), 0.2 * removed_a0(fitted))
        self.assertGreater(removed_a0(fitted), 0.7 * removed_a0(whole))
        with self.assertRaises(Exception):
            audit.fit_generative(num_threads=2, profile_compartment="inside")
        with self.assertRaises(Exception):
            audit.fit_generative(num_threads=2, profile_update="always")

    def test_a_state_named_like_its_type_does_not_hide_the_other_states(self):
        audit = self.audits["cytoplasm"]
        cells = np.asarray(audit._cells).astype(str)
        is_b = np.array([audit._ctypes.get(c) == "B" for c in cells])
        half = np.random.default_rng(1).random(len(cells)) < 0.5
        # the unsplit B cells keep the type's own name as their state label
        fine = pd.Series(np.where(is_b, np.where(half, "B", "B 2"), "A"), index=cells)
        split = audit.fit_generative(num_threads=2, program_types=fine)
        self.assertEqual(sorted(set(split.pairs.target)), ["B", "B 2"])
        self.assertEqual(sorted(split.n_programs.index), ["A", "B", "B 2"])

    def test_a_finer_target_annotation_under_the_audit_types_keeps_the_correction(self):
        audit = self.audits["cytoplasm"]
        cells = np.asarray(audit._cells).astype(str)
        is_b = np.array([audit._ctypes.get(c) == "B" for c in cells])
        # the B cells get one of two labels at random; A stays one label
        half = np.random.default_rng(0).random(len(cells)) < 0.5
        fine = pd.Series(np.where(is_b, np.where(half, "B 1", "B 2"), "A"), index=cells)
        plain = audit.fit_generative(num_threads=2)
        split = audit.fit_generative(num_threads=2, program_types=fine)
        self.assertEqual(sorted(set(split.pairs.target)), ["B 1", "B 2"])
        self.assertEqual(set(split.pairs.source), {"A"})
        before, genes = audit._matrix, list(map(str, audit._genes))
        a_genes = [genes.index(g) for g in ("a0", "a1", "a2")]
        b_genes = [genes.index(g) for g in ("b0", "b1", "b2")]

        def removed(model, rows):
            after, _, _ = model.correct().counts()
            return float(before[rows][:, is_b].sum() - after[rows][:, is_b].sum())
        self.assertAlmostEqual(removed(split, a_genes), removed(plain, a_genes), delta=0.1 * removed(plain, a_genes))
        self.assertAlmostEqual(removed(split, b_genes), 0.0, delta=1e-6)
        self.assertEqual(sorted(split.n_programs.index), ["A", "B 1", "B 2"])
        related = split.related_types()
        self.assertEqual(set(zip(related.owner, related.other)), {("A", "B"), ("B", "A")})
        ab = related.set_index(["owner", "other"]).loc[("A", "B")]
        self.assertGreater(float(ab.tv_distance), 0.3)          # A and B express different genes
        self.assertGreater(float(ab.attributed_molecules), 0.0)  # A's material in B, summed over B 1 and B 2
        self.assertLessEqual(int(ab.n_shared), 1)                # at most the gene both types express
        # the screen's selections kept per cluster instead of shared within the group (the
        # default): the same correction here, where no response is planted; an unknown
        # setting is refused
        per_cluster = audit.fit_generative(num_threads=2, program_types=fine, induced_share="cluster")
        self.assertAlmostEqual(removed(per_cluster, a_genes), removed(split, a_genes), delta=0.1 * removed(split, a_genes))
        with self.assertRaises(RuntimeError):
            audit.fit_generative(num_threads=2, program_types=fine, induced_share="all")
        # a label that spans two audit types is refused
        bad = fine.copy()
        bad[~is_b] = "B 1"
        with self.assertRaises(ValueError):
            audit.fit_generative(num_threads=2, program_types=bad)
        # the per-cell removal summary: the removal per cell adds up to the model's, the
        # main source of every B cell is A, and the label column carries the finer labels
        s = split.cell_summary()
        after, _, _ = split.correct().counts()
        self.assertEqual(list(s.cell_id), list(cells))
        self.assertAlmostEqual(float(s.n_removed.sum()), float(before.sum() - after.sum()), delta=1e-6)
        self.assertTrue(((s.fraction_removed >= 0) & (s.fraction_removed <= 1)).all())
        np.testing.assert_allclose(s.n_molecules_before - s.n_removed, s.n_molecules_after)
        self.assertTrue((s.n_removed[~is_b] == 0).all())
        self.assertTrue((s.main_source[is_b] == "A").all())
        self.assertTrue(s.main_source[~is_b].isna().all())
        self.assertEqual(list(s.label[is_b]), list(fine[is_b]))
        self.assertEqual(set(s.cell_type[is_b]), {"B"})
        np.testing.assert_allclose(split.correct().cell_summary().n_removed, s.n_removed)
        import matplotlib
        matplotlib.use("Agg")
        fig = split.plot_removed_fraction(by="label", threshold=0.5)
        self.assertEqual(len(fig.axes), 1)
        from celladmix.plotting import plot_removed_fraction
        self.assertEqual(len(plot_removed_fraction(s).axes), 1)

    def test_profiles_from_kept_counts_run_and_match_one_round(self):
        audit = self.audits["cytoplasm"]
        kept = audit.fit_generative(num_threads=2, profile_update="kept_counts")
        plain = audit.fit_generative(num_threads=2)
        rk, rp = kept.correct().counts()[0], plain.correct().counts()[0]
        self.assertGreater(float(audit._matrix.sum() - rk.sum()), 0.5 * float(audit._matrix.sum() - rp.sum()))
        one_kept = audit.fit_generative(num_threads=2, profile_update="kept_counts", outer_rounds=1)
        one_plain = audit.fit_generative(num_threads=2, outer_rounds=1)
        self.assertAlmostEqual(abs(one_kept.correct().counts()[0] - one_plain.correct().counts()[0]).sum(), 0.0, delta=1e-6)


class CloseSourceTypesTests(unittest.TestCase):
    """A split grid whose A cells carry two labels at random: two source types
    with the same expression profile."""

    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation, _ = make_split_bundle(root / "bundle", side=52)
        rng = np.random.default_rng(3)
        is_a = annotation.cell_type.to_numpy() == "A"
        annotation["split"] = np.where(is_a, np.where(rng.random(len(annotation)) < 0.5, "A 1", "A 2"), "B")
        ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                       annotation=annotation.set_index("cell_id")["split"], num_threads=2)
        fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                     nmf_train_max_rows=200, seed=11, verbose=False)
        cls.audit = fit.audit_admixture(neighbor_k=6, min_target_cells=50,
                                        min_reference_cells=20, min_excess=50)
        cls.merged = annotation.set_index("cell_id")["cell_type"]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_close_source_types_are_reported_and_the_report_can_be_turned_off(self):
        with self.assertWarns(UserWarning) as w:
            model = self.audit.fit_generative(num_threads=2)
        self.assertIn("nearly the same expression profile", str(w.warning))
        self.assertEqual(len(model.close_types), 1)
        row = model.close_types.iloc[0]
        self.assertEqual({row.type_a, row.type_b}, {"A 1", "A 2"})
        self.assertLess(float(row.tv_distance), 0.1)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            off = self.audit.fit_generative(num_threads=2, close_types_tv=0.0)
        self.assertEqual(len(off.close_types), 0)

    def test_the_annotation_tree_marks_the_split_labels_as_one_set(self):
        import matplotlib
        matplotlib.use("Agg")
        from celladmix.plotting import _label_distances, plot_annotation_tree

        counts = (self.audit._matrix, self.audit._genes, self.audit._cells)
        labels = self.audit._ctypes[self.audit._ctypes != "None"]
        types = sorted(labels.unique())
        codes = np.array([types.index(labels.get(c, None)) if labels.get(c, None) in types else -1
                          for c in self.audit._cells])
        D, split = _label_distances(self.audit._matrix, codes, len(types))
        self.assertLess(D[types.index("A 1"), types.index("A 2")], 0.1)
        self.assertGreater(D[types.index("A 1"), types.index("B")], 0.15)
        self.assertTrue(np.all(split < D[types.index("A 1"), types.index("B")]))
        fig = plot_annotation_tree(counts, labels, levels={"merged": self.merged})
        self.assertIn("1 set(s)", fig.axes[0].get_title(loc="left"))
        self.assertEqual(self.audit.plot_annotation_tree().axes[0].get_title(loc="left"),
                         fig.axes[0].get_title(loc="left"))
        with self.assertRaises(ValueError):
            plot_annotation_tree(counts, labels[labels == "B"])

    def test_genes_owned_at_the_merged_level_are_left_to_both_labels(self):
        # with the two A labels owning genes separately, each label's share of the
        # a genes in the other's cells may be removed; owned at the merged level,
        # the a genes are never removed from A cells
        before, genes = self.audit._matrix, list(map(str, self.audit._genes))
        cells = np.asarray(self.audit._cells).astype(str)
        is_a = np.array([self.audit._ctypes.get(c) in ("A 1", "A 2") for c in cells])
        a_rows = [genes.index(g) for g in ("a0", "a1", "a2")]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            merged_owner = self.audit.fit_generative(num_threads=2, owner_types=self.merged)
        after, _, _ = merged_owner.correct().counts()
        self.assertAlmostEqual(float(before[a_rows][:, is_a].sum() - after[a_rows][:, is_a].sum()), 0.0, delta=1e-6)
        with self.assertRaises(ValueError):
            self.audit.fit_generative(num_threads=2, owner_types=self.merged.iloc[:10])


class ResponseDetectionTests(unittest.TestCase):
    """Detection on a split grid where both types express s0 (B more) and B
    cells next to A express r0 in response to A."""

    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        annotation, _ = make_split_bundle(root / "bundle", shared=True, response=True)
        ds = CellAdmix(str(root / "bundle"), output_dir=str(root / "out"),
                       annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
        fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                     nmf_train_max_rows=200, seed=11, verbose=False)
        audit = fit.audit_admixture(neighbor_k=6, min_target_cells=50,
                                    min_reference_cells=20, min_excess=50)
        cls.audit = audit
        cls.model = audit.fit_generative(num_threads=2)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _removed_from_b(self, model, gene):
        after, genes, cells = model.correct().counts()
        b_cols = np.flatnonzero([self.audit._ctypes.get(c) == "B" for c in cells])
        gi = list(genes).index(gene)
        return float(self.audit._matrix[gi][:, b_cols].sum() - after[gi][:, b_cols].sum())

    def test_the_owned_gene_profile_setting_governs_the_removal_of_the_target_owned_shared_gene(self):
        # s0 is owned by B and carried into B cells by A's material: zeroed in the
        # profile it is never removed; at the unexposed A level it is removed
        # alongside the A genes, and the A genes' removal stays
        zero = self._removed_from_b(self.model, "s0")
        self.assertAlmostEqual(zero, 0.0, delta=1e-6)
        unexposed = self.audit.fit_generative(num_threads=2, owned_gene_profile="unexposed")
        self.assertGreater(self._removed_from_b(unexposed, "s0"), 20.0)
        self.assertGreater(self._removed_from_b(unexposed, "a0"), 0.7 * self._removed_from_b(self.model, "a0"))
        measured = self.audit.fit_generative(num_threads=2, owned_gene_profile="measured")
        self.assertGreater(self._removed_from_b(measured, "s0"), 20.0)
        with self.assertRaises(RuntimeError):
            self.audit.fit_generative(num_threads=2, owned_gene_profile="never")

    def test_the_influence_summary_and_overview_follow_the_test(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from celladmix import influence_summary, plot_influence_overview

        det = self.model.detect_responses(target="B", verbose=False)
        self.assertTrue({"n_cells", "exposed_fraction", "mean_neighbors"} <= set(det.columns))
        n_b = int((self.model._cell_types == "B").sum())
        self.assertEqual(int(det.n_cells.iloc[0]), n_b)
        # the dose in the table is the mean of the model's per-cell neighbor counts
        nc = self.model.neighbor_counts()
        self.assertEqual(nc.shape[0], len(self.model._cell_types))
        b_cells = self.model._cell_types[self.model._cell_types == "B"].index.astype(str)
        self.assertAlmostEqual(float(nc.loc[b_cells, "A"].mean()), float(det.mean_neighbors.iloc[0]), places=9)
        summ = influence_summary(det)
        row = summ.set_index(["target", "source"]).loc[("B", "A")]
        self.assertEqual(int(row.n_cells), n_b)
        self.assertTrue(0 < row.exposed_fraction < 1 and row.mean_neighbors > 0)
        # r0 rises with A: in the row's own gene set, with a firm effect
        self.assertGreaterEqual(int(row.n_genes), 1)
        self.assertEqual(int(row.n_set), int(row.n_genes))
        self.assertTrue(0 < row.molecule_fraction < 1)
        self.assertGreater(row.effect, 2 * row.effect_se)
        self.assertTrue(bool(row.testable) and not bool(row.low_dose))
        one = influence_summary(det, gene_set=["r0"]).set_index(["target", "source"]).loc[("B", "A")]
        self.assertEqual(int(one.n_set), 1)
        self.assertLessEqual(one.effect, row.effect + 1e-12)
        with self.assertRaises(ValueError):
            influence_summary(det, gene_set="genes")
        with self.assertRaises(ValueError):
            influence_summary(det.drop(columns=["n_cells"]))
        fig = plot_influence_overview(det)
        self.assertGreaterEqual(len(fig.axes), 2)
        plt.close(fig)
        fig = plot_influence_overview(summ, target="B")
        self.assertGreaterEqual(len(fig.axes), 2)
        plt.close(fig)

    def test_the_area_term_takes_up_expression_that_follows_the_cell_area(self):
        cells = self.model._cell_types.index.astype(str)
        nc = self.model.neighbor_counts().reindex(cells)
        rng = np.random.default_rng(3)
        plain = self.model.detect_responses(target="B", source="A", verbose=False).set_index("gene")
        # an area unrelated to the neighbors leaves the response to A
        free = pd.Series(rng.uniform(40, 60, len(cells)), index=cells)
        det = self.model.detect_responses(target="B", source="A", cell_area=free, verbose=False).set_index("gene")
        self.assertIn("area_fit", det.columns)
        self.assertTrue(bool(det.loc["r0", "called"]))
        # an area in proportion to the A neighbors explains the response as
        # well as they do, and the two terms share it
        tied = 0.01 + 30.0 * nc["A"].fillna(0.0)
        det = self.model.detect_responses(target="B", source="A", cell_area=tied, verbose=False).set_index("gene")
        self.assertLess(det.loc["r0", "z"], 0.5 * plain.loc["r0", "z"])
        self.assertGreater(det.loc["r0", "area_fit"], 0.0)
        with self.assertRaises(ValueError):
            self.model.detect_responses(target="B", cell_area=free.iloc[:10], verbose=False)

    def test_programs_held_at_their_initialization_are_not_updated(self):
        genes = list(self.model.correct().counts()[1])
        prof = np.ones(len(genes))
        held = self.audit.fit_generative(num_threads=2, init={"B": prof}, update_programs=False)
        pb = np.asarray(held._components["programs"]["B"])
        self.assertEqual(pb.shape, (1, len(genes)))
        # the program stays uniform over the genes it may hold (the strict genes
        # of the pair are zeroed in every program)
        kept = pb[0] > 0
        self.assertGreaterEqual(int(kept.sum()), 3)
        self.assertAlmostEqual(float(pb[0][kept].max() - pb[0][kept].min()), 0.0, delta=1e-9)
        updated = self.audit.fit_generative(num_threads=2, init={"B": prof})
        pu = np.asarray(updated._components["programs"]["B"])[0]
        self.assertGreater(float(pu[kept].max()), 3.0 * float(pu[kept].min()))

    def test_a_response_is_called_and_admixture_on_a_shared_gene_is_not(self):
        det = self.model.detect_responses(target="B", verbose=False).set_index(["source", "gene"])
        r0 = det.loc[("A", "r0")]
        self.assertTrue(bool(r0.called))
        self.assertTrue(bool(r0.joint_called))
        self.assertGreater(float(r0.response_share), 0.5)
        # s0 is B's gene, carried into B cells by A's material: the admixed
        # term extended to genes both types express takes it, so it is no response
        s0 = det.loc[("A", "s0")]
        self.assertEqual(s0.owner, "B")
        self.assertGreater(float(s0.admixed_fit), 0.0)
        self.assertFalse(bool(s0.called))
        self.assertFalse(bool(s0.joint_called))
        # with the type's pooled own profile as the own term the response is
        # still called, the shared gene still goes to the admixed term, and
        # the rows and columns are the same
        typed = self.model.detect_responses(target="B", own="type", verbose=False).set_index(["source", "gene"])
        self.assertEqual(list(typed.columns), list(det.columns))
        self.assertEqual(len(typed), len(det))
        self.assertTrue(bool(typed.loc[("A", "r0")].called))
        self.assertGreater(float(typed.loc[("A", "r0")].contact_rate), 0.0)
        self.assertFalse(bool(typed.loc[("A", "s0")].called))
        with self.assertRaises(ValueError):
            self.model.detect_responses(target="B", own="cells", verbose=False)
        # the caveats: r0 rises with A alone, and A carries it at less than twice
        # B's rate; A's own gene a0 is carried at many times B's rate; rows below
        # flag_z carry no mark
        cav = {"n_sources", "source_level_ratio", "several_sources", "source_carries_gene", "caveats"}
        self.assertTrue(cav <= set(det.columns))
        self.assertEqual(int(r0.n_sources), 1)
        self.assertFalse(bool(r0.several_sources) or bool(r0.source_carries_gene))
        self.assertEqual(r0["caveats"], "")
        self.assertLess(float(r0.source_level_ratio), 2.0)
        self.assertGreater(float(det.loc[("A", "a0")].source_level_ratio), 2.0)
        below = det[~(det.z >= 3.0)]
        self.assertFalse(below.several_sources.any() or below.source_carries_gene.any())
        self.assertTrue((below["caveats"] == "").all())
        marked = det[det.source_carries_gene]
        self.assertTrue((marked["caveats"].str.contains("source carries the gene")).all())
        self.assertTrue(((marked.z >= 3.0) & (marked.source_level_ratio >= 2.0)).all())
        strict = self.model.detect_responses(target="B", flag_z=1e9, verbose=False)
        self.assertTrue((strict["caveats"] == "").all())

    def test_a_pair_whose_markers_the_target_shares_is_marked_unreliable_and_outlined(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
        from celladmix import audit as audit_module

        pairs = self.audit.pairs(detected_only=True)
        self.assertTrue({"n_specific_markers", "reliable"} <= set(pairs.columns))
        ab = pairs.set_index(["source", "target"]).loc[("A", "B")]
        # A's markers are absent from B cells away from A: specific, reliable
        self.assertGreaterEqual(int(ab.n_specific_markers), 3)
        self.assertTrue(bool(ab.reliable))
        ax = self.audit.plot_map()
        self.assertFalse(any(isinstance(p, Rectangle) for p in ax.patches))
        plt.close(ax.figure)
        # with a specificity no marker reaches, every pair is unreliable: the
        # estimate is kept and its cell drawn as an outline
        ratio = audit_module.SPECIFIC_RATIO
        try:
            audit_module.SPECIFIC_RATIO = 1e12
            strict = self.audit.pairs(detected_only=True)
            self.assertFalse(strict.reliable.any())
            self.assertTrue(np.allclose(strict.rate, pairs.rate))
            ax = self.audit.plot_map()
            self.assertEqual(sum(isinstance(p, Rectangle) for p in ax.patches), len(strict))
            plt.close(ax.figure)
        finally:
            audit_module.SPECIFIC_RATIO = ratio

    def test_the_joint_test_finds_an_association_shared_by_co_occurring_terms(self):
        from celladmix import _core
        from scipy import stats

        rng = np.random.default_rng(3)
        n = 4000
        region = rng.uniform(0, 1, n)
        # two neighbor counts that rise together, a response to their sum
        c1 = rng.poisson(3 * region)
        c2 = rng.poisson(3 * region)
        y = rng.poisson(2.0 + 0.15 * (c1 + c2))
        counts = sp.csc_matrix(y[None, :].astype(float))
        fit = _core.fit_association_terms(
            counts.indptr.astype(np.int32), counts.indices.astype(np.int32), counts.data, 1,
            [(1, np.full((n, 1), 2.0), np.ones((1, 1)))], (1, np.zeros((n, 1)), np.zeros((1, 1))),
            np.column_stack([c1, c2]).astype(float), 2, np.array([0, 1], dtype=np.int32),
            np.array([-1], dtype=np.int32), 200, 1e-6, 2)
        b = np.asarray(fit["coef"])[1:]
        z = b / np.asarray(fit["se"])[1:]
        self.assertEqual(int(fit["joint_df"][0]), 2)
        self.assertGreater(stats.norm.isf(stats.chi2.sf(float(fit["joint_stat"][0]), 2)), z.max() + 1.0)
        self.assertAlmostEqual(float(b.sum()), 0.3, delta=0.08)

    def test_the_core_regression_matches_the_dense_estimator_on_the_model_terms(self):
        from celladmix import _core

        for own in ("fitted", "type"):
            design = self.model._association_design("B", own=own)
            E = self.model.expectation("B")
            dense = [u @ v for _, u, v in design["terms"]]
            # the low-rank terms are the model's expectation
            if own == "fitted":
                np.testing.assert_allclose(dense[0], E["own"], rtol=1e-10, atol=1e-12)
            for k, s in enumerate(design["sources"]):
                ext = dense[1 + k]
                kept = np.asarray(self.model._components["pair_profile"][(s, "B")]) > 0
                np.testing.assert_allclose(ext[:, kept], E["admixed"][s][:, kept], rtol=1e-10, atol=1e-12)
            fixed = design["fixed"][1] @ design["fixed"][2]
            np.testing.assert_allclose(fixed, E["ambient"] + E["floor"], rtol=1e-10, atol=1e-12)
            # the core's sparse, gene-by-gene fit equals the dense estimator
            Y = np.asarray(design["counts"].todense()).T.astype(float)
            C = design["covariates"]
            ref_coef, ref_se = _dense_poisson_terms(Y, fixed, dense, C)
            sub = design["counts"]
            G = Y.shape[1]
            fit = _core.fit_association_terms(
                sub.indptr.astype(np.int32), sub.indices.astype(np.int32), sub.data.astype(float), G,
                [(int(r), np.ascontiguousarray(u, dtype=float), np.ascontiguousarray(v, dtype=float)) for r, u, v in design["terms"]],
                (2, np.ascontiguousarray(design["fixed"][1]), np.ascontiguousarray(design["fixed"][2])),
                np.ascontiguousarray(C), C.shape[1], np.zeros(C.shape[1], dtype=np.int32), np.full(G, -1, dtype=np.int32),
                200, 1e-6, 2)
            coef = np.asarray(fit["coef"]).reshape(-1, G)
            se = np.asarray(fit["se"]).reshape(-1, G)
            np.testing.assert_allclose(coef, ref_coef, rtol=1e-7, atol=1e-10)
            free = coef > 1e-6
            np.testing.assert_allclose(se[free], ref_se[free], rtol=1e-5)


class DatasetLevelAuditTests(unittest.TestCase):
    def test_dataset_audit_matches_fit_audit_and_runs_nmf_free(self):
        from celladmix import CellAdmix

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            annotation, planted = make_split_bundle(root / "bundle")
            ds = CellAdmix(
                str(root / "bundle"), output_dir=str(root / "out"),
                annotation=annotation.set_index("cell_id")["cell_type"],
                num_threads=2)
            # dataset-level audit: no fit is ever created
            audit = ds.audit_admixture(
                neighbor_k=6, min_target_cells=50, min_reference_cells=20,
                min_excess=50)
            pairs = audit.pairs(detected_only=True)
            row = pairs[(pairs["source"] == "A") & (pairs["target"] == "B")]
            self.assertEqual(len(row), 1)
            self.assertGreater(float(row["excess"].iloc[0]), 0.5 * planted)
            # the full NMF-free chain through correction and verification
            model = audit.fit_generative(num_threads=2)
            self.assertEqual(model.init, "clusters")
            report = audit.evaluate(model.correct())
            rp = report.pairs()
            ab = rp[(rp["source"] == "A") & (rp["target"] == "B")]
            self.assertGreater(float(ab["sensitivity"].iloc[0]), 0.5)
            self.assertFalse((root / "out" / "runs").exists()
                             and any((root / "out" / "runs").iterdir()))


if __name__ == "__main__":
    unittest.main()


class AnnotationAgreementTests(unittest.TestCase):
    def test_a_label_nearer_to_another_type_than_to_its_counterparts_is_marked(self):
        from types import SimpleNamespace
        import scipy.sparse as sp
        from celladmix.collection import CellAdmixCollectionAudit

        def stub(profiles):
            # one cell per type with the given counts over genes g1..g3
            types = list(profiles)
            m = sp.csr_matrix(np.array([profiles[t] for t in types], dtype=float).T)
            cells = [f"c{i}" for i in range(len(types))]
            from celladmix.audit import _MatrixCounts
            return SimpleNamespace(_genes=["g1", "g2", "g3"], _cells=cells, _matrix=m,
                                   _counts=_MatrixCounts(m, ["g1", "g2", "g3"], cells),
                                   _ctypes=pd.Series(types, index=cells))

        audits = {"p1a": stub({"A": [90, 5, 5], "B": [5, 90, 5]}),
                  "p1b": stub({"A": [85, 10, 5], "B": [10, 85, 5]}),
                  # patient 2 assigns A to cells with B's expression
                  "p2": stub({"A": [10, 80, 10], "B": [5, 90, 5]})}
        agree = CellAdmixCollectionAudit(None, audits).annotation_agreement(
            groups={"p1a": "p1", "p1b": "p1", "p2": "p2"}).set_index(["sample", "type"])
        self.assertEqual(int(agree.nearer_to_another_type.sum()), 1)
        self.assertTrue(agree.loc[("p2", "A"), "nearer_to_another_type"])
        self.assertEqual(agree.loc[("p2", "A"), "nearest_type"], "B")
        self.assertTrue(np.isnan(agree.loc[("p2", "A"), "within_group_distance"]))
        self.assertEqual(agree.loc[("p1a", "A"), "nearest_in_group"], "p1b")
        self.assertAlmostEqual(agree.loc[("p1a", "A"), "within_group_distance"], 0.05)
        self.assertFalse(agree.loc[("p1a", "A"), "nearer_to_another_type"])


class PooledDecisionTests(unittest.TestCase):
    """Two samples of the split grid fitted alike: the decisions of the
    independent fits pooled and given back to each sample's fit, on their
    own and through a collection."""

    @classmethod
    def setUpClass(cls):
        from celladmix import CellAdmix, CellAdmixCollection

        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.datasets, cls.planted = {}, {}
        # an induced excess of a2 planted in the first sample only, so that
        # its screen selects a gene the second sample's screen cannot
        # a wider grid, so that the two exposed columns hold the 50 cells the screen needs
        for name, seed, induced in (("s1", 11, True), ("s2", 12, False)):
            annotation, planted = make_split_bundle(root / name, seed=seed, induced=induced, side=26)
            cls.datasets[name] = CellAdmix(str(root / name), output_dir=str(root / f"out_{name}"),
                                           annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
            # the planted count includes the induced a2 molecules of the first
            # sample (16 and 8 per cell in two columns), which are not admixture
            cls.planted[name] = planted - (24 * 26 if induced else 0)
        cls.collection = CellAdmixCollection(cls.datasets)
        cls.collection.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1,
                           nmf_train_max_rows=200, seed=11, verbose=False)
        cls.audits = cls.collection.audit_admixture(neighbor_k=6, min_target_cells=50,
                                                    min_reference_cells=20, min_excess=50)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    # the neighbor count widened so that two columns of B cells count as
    # exposed (the screen needs 50), and the screen's threshold lowered:
    # three source genes leave the proportional fit little to lean on, and
    # the test is about the grant, not the threshold
    FIT = dict(num_threads=2, neighbor_k=24, induced_z=4.0)

    def _removed(self, audit, model, prefix):
        after, genes, cells = model.correct().counts()
        b_cols = np.flatnonzero([audit._ctypes.get(c) == "B" for c in cells])
        rows = [i for i, g in enumerate(genes) if str(g).startswith(prefix)]
        return float(audit._matrix[rows][:, b_cols].sum() - after[rows][:, b_cols].sum())

    def test_pooled_decisions_are_the_union_and_the_refit_follows_them(self):
        from celladmix import GenerativeDecisions, pool_decisions

        own = {s: audit.fit_generative(**self.FIT) for s, audit in self.audits.audits.items()}
        for s, m in own.items():
            self.assertIsInstance(m.decisions, GenerativeDecisions)
            self.assertEqual(m.decisions.owners["a0"], "A")
            self.assertEqual(m.decisions.owners["b0"], "B")
            self.assertIn(("A", "B"), set(zip(m.decisions.pairs.source, m.decisions.pairs.target)))
        self.assertIn("a2", set(own["s1"].decisions.induced.gene))
        self.assertNotIn("a2", set(own["s2"].decisions.induced.gene))
        pooled = pool_decisions(own)
        self.assertEqual(set(zip(pooled.pairs.source, pooled.pairs.target)),
                         set(zip(own["s1"].decisions.pairs.source, own["s1"].decisions.pairs.target))
                         | set(zip(own["s2"].decisions.pairs.source, own["s2"].decisions.pairs.target)))
        grant = pooled.induced[pooled.induced.gene == "a2"]
        self.assertEqual(len(grant), 1)
        self.assertEqual(grant["samples"].iloc[0], ["s1"])
        self.assertEqual(pooled.owners["a0"], "A")
        self.assertEqual(pooled.owners["b0"], "B")
        summary = pooled.summary()
        self.assertEqual(list(summary["decision"]), ["pairs", "owned genes", "contested genes", "induced grants"])
        # the refit uses the pooled decisions and still removes the planted material
        refit = {s: audit.fit_generative(decisions=pooled, **self.FIT) for s, audit in self.audits.audits.items()}
        for s, m in refit.items():
            self.assertEqual(set(zip(m.decisions.pairs.source, m.decisions.pairs.target)),
                             set(zip(pooled.pairs.source, pooled.pairs.target)))
            named = pooled.owners.dropna()
            self.assertTrue((m.decisions.owners.reindex(named.index) == named).all())
            self.assertGreater(self._removed(self.audits.audits[s], m, "a"), 0.5 * self.planted[s])
            self.assertAlmostEqual(self._removed(self.audits.audits[s], m, "b"), 0.0, delta=1e-6)
        # the granted gene keeps its excess beyond the transfer expectation in the
        # sample that has it, and the grant retains nothing where there is no excess:
        # the second sample's removal of a2 stays what its own fit removed
        self.assertIn("a2", set(refit["s1"].induced.gene))
        self.assertLess(self._removed(self.audits.audits["s1"], refit["s1"], "a2"),
                        0.7 * self._removed(self.audits.audits["s1"], own["s1"], "a0") * 3)
        self.assertAlmostEqual(self._removed(self.audits.audits["s2"], refit["s2"], "a2"),
                               self._removed(self.audits.audits["s2"], own["s2"], "a2"),
                               delta=0.1 * max(self._removed(self.audits.audits["s2"], own["s2"], "a2"), 1.0))

    def test_pooled_profiles_are_fitted_as_given(self):
        from celladmix import pool_decisions

        own = {s: audit.fit_generative(**self.FIT) for s, audit in self.audits.audits.items()}
        pooled = pool_decisions(own, profiles=True)
        self.assertIn(("A", "B"), pooled.profiles)
        prof = pooled.profiles[("A", "B")]
        self.assertAlmostEqual(float(prof.sum()), 1.0, places=6)
        # the pooled profile lies between the samples' own
        for g in ("a0", "a1", "a2"):
            lo = min(float(m._components["pair_profile"][("A", "B")][list(m._genes).index(g)]) for m in own.values())
            hi = max(float(m._components["pair_profile"][("A", "B")][list(m._genes).index(g)]) for m in own.values())
            self.assertGreaterEqual(float(prof[g]) + 1e-9, lo)
            self.assertLessEqual(float(prof[g]) - 1e-9, hi)
        for s, audit in self.audits.audits.items():
            m = audit.fit_generative(decisions=pooled, **self.FIT)
            used = pd.Series(m._components["pair_profile"][("A", "B")], index=[str(g) for g in m._genes])
            # the given profile, zeroed on the target-owned genes, is the one the fit used
            expected = prof.reindex(used.index).fillna(0.0)
            expected[[g for g in used.index if g.startswith("b")]] = 0.0
            np.testing.assert_allclose(used.to_numpy(), expected.to_numpy(), atol=1e-9)
            self.assertGreater(self._removed(audit, m, "a"), 0.5 * self.planted[s])
            self.assertAlmostEqual(self._removed(audit, m, "b"), 0.0, delta=1e-6)
        model = self.audits.fit_generative(profiles=True, **self.FIT)
        self.assertIn(("A", "B"), model.decisions.profiles)

    def test_a_contested_gene_is_owned_by_both_types_and_untouchable_in_both(self):
        from celladmix import pool_decisions

        # h1 sits at the same level in both types: one owner without a margin,
        # two with one, and then untouchable in B cells
        audit = self.audits.audits["s1"]
        single = audit.fit_generative(**self.FIT)
        self.assertTrue(single.decisions.contested().empty)
        self.assertIn(single.decisions.owners["h1"], ("A", "B"))
        both = audit.fit_generative(owner_margin=1.5, **self.FIT)
        contested = both.decisions.contested()
        self.assertIn("h1", set(contested.gene))
        self.assertEqual({contested.set_index("gene").loc["h1", "owner"], contested.set_index("gene").loc["h1", "co_owner"]}, {"A", "B"})
        self.assertNotIn("a0", set(contested.gene))
        self.assertAlmostEqual(self._removed(audit, both, "h1"), 0.0, delta=1e-6)
        self.assertGreater(self._removed(audit, both, "a"), 0.5 * self.planted["s1"])
        # the admixture left in the contested gene follows A's neighbors; the
        # test's admixed term, extended to the genes the profile leaves at
        # zero, takes it, so it is no response
        det = both.detect_responses(target="B", verbose=False).set_index(["source", "gene"])
        h1 = det.loc[("A", "h1")]
        self.assertGreater(float(h1.admixed_fit), 0.0)
        self.assertFalse(bool(h1.called))
        # pooled with the margin: the contested gene is carried and respected by a refit
        own = {s: a.fit_generative(owner_margin=1.5, **self.FIT) for s, a in self.audits.audits.items()}
        pooled = pool_decisions(own, owner_margin=1.5)
        self.assertIn("h1", set(pooled.contested().gene))
        self.assertEqual(int(pooled.summary().set_index("decision").loc["contested genes", "n"]), len(pooled.contested()))
        refit = self.audits.audits["s2"].fit_generative(decisions=pooled, **self.FIT)
        self.assertIn("h1", set(refit.decisions.contested().gene))
        self.assertAlmostEqual(self._removed(self.audits.audits["s2"], refit, "h1"), 0.0, delta=1e-6)
        model = self.audits.fit_generative(owner_margin=1.5, **self.FIT)
        self.assertIn("h1", set(model.decisions.contested().gene))
        # contested by disagreement: the samples' own fits name different owners
        plain = {s: a.fit_generative(**self.FIT) for s, a in self.audits.audits.items()}
        agreed = pool_decisions(plain, owner_margin="samples")
        self.assertTrue(agreed.contested().empty)
        other = {"A": "B", "B": "A"}[plain["s2"].decisions.owners["h1"]]
        plain["s2"].decisions.owners["h1"] = other
        disagreed = pool_decisions(plain, owner_margin="samples")
        self.assertEqual(list(disagreed.contested().gene), ["h1"])
        self.assertEqual({disagreed.owners["h1"], disagreed.owners2["h1"]}, {"A", "B"})

    def test_a_pair_no_sample_detects_is_found_on_the_pooled_evidence(self):
        evidence = {s: a.detection_evidence().set_index(["source", "target"]) for s, a in self.audits.audits.items()}
        excess = [float(e.loc[("A", "B"), "excess"]) for e in evidence.values()]
        self.assertTrue(all(e.loc[("A", "B"), "pool"] for e in evidence.values()))
        # a minimum excess above each sample's own and below their sum
        threshold = (max(excess) + sum(excess)) / 2
        audits = self.collection.audit_admixture(neighbor_k=6, min_target_cells=50, min_reference_cells=20,
                                                 min_excess=threshold)
        for a in audits.audits.values():
            self.assertFalse(bool(a.pairs().set_index(["source", "target"]).loc[("A", "B"), "detected"]))
        model = audits.fit_generative(**self.FIT)
        pairs = model.decisions.pairs.set_index(["source", "target"])
        self.assertIn(("A", "B"), pairs.index)
        self.assertEqual(sorted(pairs.loc[("A", "B"), "samples"]), ["s1", "s2"])
        for s, m in model.models.items():
            self.assertIn(("A", "B"), set(zip(m.decisions.pairs.source, m.decisions.pairs.target)))
            self.assertGreater(self._removed(audits.audits[s], m, "a"), 0)
        # the evaluation shows the pair in each sample, as not detected there
        report = audits.evaluate(model.correct())
        for s in ("s1", "s2"):
            r = report.reports[s].pairs().set_index(["source", "target"])
            self.assertFalse(bool(r.loc[("A", "B"), "detected"]))
            self.assertGreater(float(r.loc[("A", "B"), "sensitivity"]), 0.5)

    def test_the_collection_fits_every_sample_alike(self):
        from celladmix import CellAdmixCollectionGenerativeModel

        model = self.audits.fit_generative(**self.FIT)
        self.assertIsInstance(model, CellAdmixCollectionGenerativeModel)
        self.assertEqual(model.samples(), ["s1", "s2"])
        self.assertIsNotNone(model.decisions)
        support = model.decision_support()
        self.assertIn("pair", set(support["decision"]))
        self.assertEqual(int(support[(support["decision"] == "induced grant") & (support["gene"] == "a2")]["n_samples"].iloc[0]), 1)
        self.assertEqual(sorted(set(model.pairs["sample"])), ["s1", "s2"])
        for s, m in model.models.items():
            self.assertEqual(set(zip(m.decisions.pairs.source, m.decisions.pairs.target)),
                             set(zip(model.decisions.pairs.source, model.decisions.pairs.target)))
        correction = model.correct()
        counts, genes, cells = correction.counts()
        self.assertTrue(all(c.startswith(("s1_", "s2_")) for c in cells))
        self.assertEqual(counts.shape[1], len(cells))
        m1, _, cells1 = correction.counts(sample="s1")
        self.assertFalse(any(str(c).startswith("s1_") for c in cells1))
        summary = correction.summary()
        self.assertEqual(sorted(set(summary["sample"])), ["s1", "s2"])
        self.assertTrue((summary["removed_fraction"] <= 1).all())
        report = self.audits.evaluate(correction)
        self.assertEqual(sorted(report.samples()), ["s1", "s2"])
        # independent fits on request, and the measures of how far they diverge
        alone = self.audits.fit_generative(decisions_over="sample", programs_over="sample", **self.FIT)
        self.assertIsNone(alone.decisions)
        shares = alone.removed_shares(min_molecules=10)
        self.assertEqual(set(shares.columns), {"cell_type", "gene", "molecules_s1", "share_s1", "molecules_s2", "share_s2"})
        b_a = shares[(shares.cell_type == "B") & shares.gene.isin(["a0", "a1"])]
        self.assertTrue((b_a[["share_s1", "share_s2"]] > 0.9).all().all())
        # a2 keeps its induced excess in the first sample only
        a2 = shares[(shares.cell_type == "B") & (shares.gene == "a2")].iloc[0]
        self.assertLess(a2.share_s1, 0.5)
        self.assertGreater(a2.share_s2, 0.9)
        div = alone.divergence(min_molecules=10)
        self.assertEqual(list(div.sample_a.unique()), ["s1"])
        self.assertTrue((div.share_difference >= 0).all() and (div.tv_after >= 0).all())
        agreement = alone.decision_agreement()
        self.assertEqual(list(agreement.decision), ["pairs", "gene ownership", "screened genes"])
        self.assertGreaterEqual(int(agreement.set_index("decision").loc["pairs", "in_every_sample"]), 1)
        # the pooled fits agree on every decision
        same = model.decision_agreement()
        self.assertEqual(int(same.set_index("decision").loc["gene ownership", "in_some_samples"]), 0)
        self.assertEqual(int(same.set_index("decision").loc["pairs", "in_some_samples"]), 0)
        # the annotation tree across samples, and the distances behind it
        import matplotlib
        matplotlib.use("Agg")
        fig = self.audits.plot_annotation_tree()
        self.assertIn("4 labels", fig.axes[0].get_title(loc="left"))
        dist = self.audits.sample_distances()
        self.assertEqual(len(dist), 1)
        self.assertEqual(int(dist.types.iloc[0]), 2)
        self.assertEqual(int(dist.types_within_close.iloc[0]), 2)
        self.assertEqual(int(dist.types_nearer_to_another_type.iloc[0]), 0)
        agree = self.audits.annotation_agreement(groups={"s1": "p", "s2": "p"})
        self.assertEqual(len(agree), 4)
        self.assertTrue(agree.within_group_distance.notna().all() and agree.between_group_distance.isna().all())
        self.assertFalse(agree.nearer_to_another_type.any())

    def test_replicates_share_programs_and_separate_groups_keep_their_own(self):
        from celladmix import share_programs

        # one group of replicates: every sample is fitted with the same programs
        model = self.audits.fit_generative(**self.FIT)
        self.assertEqual(set(model.shared_programs), {"all"})
        shared = model.shared_programs["all"]
        p1, p2 = model.models["s1"].programs(), model.models["s2"].programs()
        self.assertEqual(set(p1), set(p2))
        for t in p1:
            genes = p1[t].columns.intersection(p2[t].columns)
            self.assertEqual(p1[t].shape[0], shared[t].shape[0])
            self.assertTrue(np.allclose(p1[t][genes].to_numpy(), p2[t][genes].to_numpy(), atol=1e-6))
            self.assertTrue(np.allclose(p1[t].sum(axis=1), 1.0))
        # each sample's own programs on request: the samples' programs then differ
        own = self.audits.fit_generative(programs_over="sample", **self.FIT)
        self.assertEqual(own.shared_programs, {})
        o1, o2 = own.models["s1"].programs(), own.models["s2"].programs()
        self.assertTrue(any(o1[t].shape != o2[t].shape
                            or not np.allclose(o1[t].to_numpy(), o2[t][o1[t].columns].to_numpy(), atol=1e-6)
                            for t in o1))
        # the shared set is the union of the pooled fits' programs, merged down to max_programs
        union = share_programs(own.models)
        for t in union:
            self.assertEqual(union[t].shape[0], o1[t].shape[0] + o2[t].shape[0])
        one = share_programs(own.models, max_programs=1)
        for t, P in one.items():
            self.assertEqual(P.shape[0], 1)
            self.assertAlmostEqual(float(P.to_numpy().sum()), 1.0, places=6)
        # samples in separate groups are not replicates of each other: nothing is shared
        separate = self.audits.fit_generative(groups={"s1": "p1", "s2": "p2"}, **self.FIT)
        self.assertEqual(separate.shared_programs, {})
        # or one set over the whole collection, the decisions still each group's own
        mixed = self.audits.fit_generative(groups={"s1": "p1", "s2": "p2"}, programs_over="collection", **self.FIT)
        self.assertEqual(set(mixed.shared_programs), {"all"})
        self.assertEqual(set(mixed.decisions), {"p1", "p2"})
        m1, m2 = mixed.models["s1"].programs(), mixed.models["s2"].programs()
        for t in m1:
            genes = m1[t].columns.intersection(m2[t].columns)
            self.assertTrue(np.allclose(m1[t][genes].to_numpy(), m2[t][genes].to_numpy(), atol=1e-6))
        # the decisions are scoped the same way: over the collection across groups, or each sample's own
        across = self.audits.fit_generative(groups={"s1": "p1", "s2": "p2"}, decisions_over="collection", **self.FIT)
        self.assertNotIsInstance(across.decisions, dict)
        self.assertEqual(across.shared_programs, {})
        for m in across.models.values():
            self.assertEqual(set(zip(m.decisions.pairs.source, m.decisions.pairs.target)),
                             set(zip(across.decisions.pairs.source, across.decisions.pairs.target)))
        own_decisions = self.audits.fit_generative(decisions_over="sample", **self.FIT)
        self.assertIsNone(own_decisions.decisions)
        self.assertEqual(set(own_decisions.shared_programs), {"all"})
        d1, d2 = own_decisions.models["s1"].programs(), own_decisions.models["s2"].programs()
        for t in d1:
            genes = d1[t].columns.intersection(d2[t].columns)
            self.assertTrue(np.allclose(d1[t][genes].to_numpy(), d2[t][genes].to_numpy(), atol=1e-6))
        for bad in (dict(programs_over="pooled"), dict(decisions_over="patient")):
            with self.assertRaises(ValueError):
                self.audits.fit_generative(**bad, **self.FIT)

    def test_groups_pool_within_and_the_responses_table_covers_every_sample(self):
        # two groups of one sample each: no pooling, each model keeps its own decisions
        separate = self.audits.fit_generative(groups={"s1": "p1", "s2": "p2"}, **self.FIT)
        self.assertIsInstance(separate.decisions, dict)
        self.assertEqual(set(separate.decisions), {"p1", "p2"})
        self.assertEqual(separate.groups, {"s1": "p1", "s2": "p2"})
        support = separate.decision_support()
        self.assertEqual(set(support.group), {"p1", "p2"})
        with self.assertRaises(ValueError):
            self.audits.fit_generative(groups={"s1": "p1"}, **self.FIT)
        # one group: as without groups
        together = self.audits.fit_generative(groups={"s1": "p", "s2": "p"}, **self.FIT)
        self.assertNotIsInstance(together.decisions, dict)
        # the association test over both samples under one design
        resp = together.responses(targets=["B"], z_min=4.0)
        # the test runs with the type's own profile by default; the fitted own
        # term is a choice, with the same rows
        fitted = together.responses(targets=["B"], z_min=4.0, own="fitted")
        self.assertEqual(len(fitted), len(resp))
        self.assertEqual(list(fitted.columns), list(resp.columns))
        self.assertEqual(set(resp["sample"]), {"s1", "s2"})
        self.assertTrue({"contact_rate", "contact_se", "z", "exposed_fraction", "mean_neighbors",
                         "removed_fraction", "pair_fitted", "reason"} <= set(resp.columns))
        rows = resp[(resp.source == "A") & (resp.gene == "a0")]
        self.assertEqual(len(rows), 2)
        self.assertTrue(rows.pair_fitted.all())
        self.assertTrue((rows.removed_fraction > 0).all())
        self.assertTrue((rows.exposed_fraction > 0).all() and (rows.exposed_fraction < 1).all())
        self.assertTrue(rows.reason.isna().all())
        wide = together.influence_table(resp)
        self.assertEqual(list(wide.columns), ["s1", "s2"])
        self.assertIn(("B", "A", "a2"), wide.index)
        # the corrections of both samples and the test as one AnnData object
        from output_checks import check_output_layout
        adata = together.correct().to_anndata(resp)
        back = check_output_layout(self, adata, "generative")
        self.assertEqual(list(adata.obs["sample"].unique()), ["s1", "s2"])
        self.assertTrue(all(c.startswith(("s1_", "s2_")) for c in adata.obs_names))
        self.assertEqual(set(back.uns["celladmix"]["pairs"]["sample"]), {"s1", "s2"})
        self.assertEqual(len(back.uns["celladmix"]["responses"]), len(resp))
        per = together.correct().to_anndata(resp, by_sample=True)
        self.assertEqual(set(per), {"s1", "s2"})
        self.assertEqual(len(per["s1"].uns["celladmix"]["responses"]), int((resp["sample"] == "s1").sum()))
        # a target too small for the test carries a reason in every row
        tiny = together.responses(targets=["B"], min_cells=10 ** 6)
        self.assertTrue((tiny.reason.astype(str).str.startswith("fewer than")).all())
        # the summary sums one gene set across the samples, and the overview draws it
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from celladmix import influence_summary, plot_influence_overview
        summ = influence_summary(resp).set_index(["sample", "target", "source"])
        self.assertEqual(int(summ.loc[("s1", "B", "A"), "n_set"]), int(summ.loc[("s2", "B", "A"), "n_set"]))
        self.assertTrue(summ["testable"].all())
        self.assertTrue((summ["effect"] >= 0).all() and (summ["n_cells"] > 0).all())
        own = influence_summary(resp, gene_set="own")
        self.assertTrue((own["n_set"] == own["n_genes"]).all())
        small = influence_summary(tiny)
        self.assertFalse(small["testable"].any())
        self.assertTrue(small["reason"].astype(str).str.startswith("fewer than").all())
        fig = plot_influence_overview(resp, columns="sample", target="B")
        self.assertGreaterEqual(len(fig.axes), 2)
        plt.close(fig)
        fig = plot_influence_overview(resp)
        self.assertGreaterEqual(len(fig.axes), 4)
        plt.close(fig)
        fig = plot_influence_overview(resp, columns="sample", target="B", samples=["s2", "s1"])
        self.assertEqual([t.get_text() for t in fig.axes[0].get_xticklabels()], ["s2", "s1"])
        plt.close(fig)
        with self.assertRaises(ValueError):
            plot_influence_overview(resp, columns="sample")
