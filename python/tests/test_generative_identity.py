"""The generative model of a small fitted bundle against the results stored
from the build that read the whole molecule table into memory and fitted
from a sparse matrix held in Python (``data/generative_identity_python.tsv``,
written by ``python make_generative_identity.py`` with that build).

Every vector and table of the route is compared through a digest of its
bytes: the two removals, the pair, induced and composition tables, the
programs, cell weights, profiles and ambient fractions, the count-level
corrections with their cell summaries, and the audit's evaluation of the
correction; for an audit of a fit (programs from the factor-labeled
molecules, source profiles mixed from the molecules inside and outside
nuclei), an audit of the dataset (clustered programs, no molecule file), an
audit built from a matrix, and a fit whose transfer comes from one
compartment. The fits run on one, three and eight threads."""

import hashlib
import os
import platform
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from test_generative import make_split_bundle  # noqa: E402

GENERATIVE_IDENTITY = Path(__file__).parent / "data" / "generative_identity_python.tsv"
AUDIT = dict(neighbor_k=6, min_target_cells=50, min_reference_cells=20, min_excess=50)


def digest_platform() -> str:
    """The machine and C library the digests depend on: the fits use the
    library's exp and log, whose last digits another library may round
    differently."""
    try:
        libc = os.confstr("CS_GNU_LIBC_VERSION")
    except (ValueError, OSError, AttributeError):
        libc = "another C library"
    return f"{platform.machine()} {libc}"


def _bytes(values) -> bytes:
    a = np.asarray(values)
    if a.dtype.kind == "f":
        a = np.ascontiguousarray(a, dtype=np.float64).copy()
        a[np.isnan(a)] = np.nan
        return a.tobytes()
    if a.dtype.kind in "iu":
        return np.ascontiguousarray(a, dtype=np.int64).tobytes()
    if a.dtype.kind == "b":
        return np.ascontiguousarray(a, dtype=np.uint8).tobytes()
    return "\x1f".join("" if v is None or (isinstance(v, float) and np.isnan(v)) else
                       ("; ".join(map(str, v)) if isinstance(v, (list, tuple, set, np.ndarray)) else str(v))
                       for v in a.ravel().tolist()).encode()


def digest(*arrays) -> str:
    h = hashlib.md5()
    for a in arrays:
        h.update(_bytes(a))
    return h.hexdigest()


def table_digest(table) -> str:
    table = pd.DataFrame(table)
    return digest(np.asarray([str(c) for c in table.columns], dtype=object), *[table[c].to_numpy() for c in table.columns])


def model_digests(prefix, audit, model) -> dict:
    """Digests of a fitted model, its two corrections and the audit's
    evaluation of the first."""
    out = {}
    out["removed"] = digest(model._removed)
    out["removed_without_retention"] = digest(model._removed_strict)
    out["pairs"] = table_digest(model.pairs)
    out["induced"] = table_digest(model.induced)
    out["composition"] = table_digest(model.composition())
    out["close_types"] = table_digest(model.close_types)
    comp = model._components
    out["programs"] = digest(*[np.asarray(comp["programs"][t]) for t in sorted(comp["programs"])])
    out["weights"] = digest(*[np.asarray(comp["weights"][t]) for t in sorted(comp["weights"])])
    out["cells_of"] = digest(*[np.asarray(comp["cells_of"][t]) for t in sorted(comp["cells_of"])])
    out["pair_profile"] = digest(*[np.asarray(comp["pair_profile"][k]) for k in sorted(comp["pair_profile"])])
    out["pair_induced_profile"] = digest(*[np.asarray(comp["pair_induced_profile"][k])
                                           for k in sorted(comp["pair_induced_profile"])])
    out["ambient_profile"] = digest(*[np.asarray(comp["ambient_profile"][t]) for t in sorted(comp["ambient_profile"])])
    out["ambient_scale"] = digest(model._ambient_scale)
    out["n_programs"] = digest(np.asarray(model.n_programs))
    out["decisions"] = digest(table_digest(model.decisions.pairs), table_digest(model.decisions.induced),
                              model.decisions.owners.index.to_numpy(), model.decisions.owners.to_numpy(),
                              model.decisions.owners2.to_numpy())
    out["cell_summary"] = table_digest(model.cell_summary())
    out["cell_summary_without_retention"] = table_digest(model.cell_summary(retain_induced=False))
    for name, retain in (("corrected", True), ("corrected_without_retention", False)):
        correction = model.correct(retain_induced=retain)
        matrix, genes, cells = correction.counts()
        matrix = matrix.tocsc()
        out[name] = digest(matrix.data, matrix.indices, matrix.indptr, np.asarray(genes, dtype=object),
                           np.asarray(cells, dtype=object))
        out[name + "_cell_summary"] = table_digest(correction.cell_summary())
        if retain:
            report = audit.evaluate(correction, warn_uncovered=False)
            out["evaluation_pairs"] = table_digest(report.pairs())
            out["evaluation_false_removal"] = table_digest(report.false_removal())
            out["evaluation_yardstick"] = table_digest(report.yardstick())
            out["evaluation_yardstick_genes"] = table_digest(report.yardstick_genes())
    return {f"{prefix}/{k}": v for k, v in out.items()}


def fitted_bundle(root: Path, name: str, **bundle):
    """The bundle of make_split_bundle fitted as the generative tests fit it:
    the dataset and its fit."""
    from celladmix import CellAdmix

    annotation, _ = make_split_bundle(root / f"bundle_{name}", **bundle)
    ds = CellAdmix(str(root / f"bundle_{name}"), output_dir=str(root / f"out_{name}"),
                   annotation=annotation.set_index("cell_id")["cell_type"], num_threads=2)
    fit = ds.fit(rank=2, ncv_k=6, graph_k=4, nmf_iterations=20, nmf_n_runs=1, nmf_train_max_rows=200, seed=11,
                 verbose=False)
    return ds, fit


def generative_identity_audits(root: Path) -> dict:
    """The audits of the scenario by name, each with the keyword arguments
    of its fit. The first bundle plants an exposure-linked excess that the
    induced-expression screen selects (with the screen's settings of the
    generative tests); in the second the transferred material comes from
    the whole source cell, one of whose genes lies inside the nuclei, so
    that the source profile mixes the two compartments."""
    from celladmix.audit import CellAdmixAudit

    ds, fit = fitted_bundle(root, "induced", induced=True, side=26)
    ds_w, fit_w = fitted_bundle(root, "whole", compartment="whole", side=52)
    screen = dict(neighbor_k=24, induced_z=4.0)
    audits = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        audits["fit"] = (fit.audit_admixture(**AUDIT), screen)
        audits["dataset"] = (ds.audit_admixture(**AUDIT), screen)
        audits["matrix"] = (CellAdmixAudit(fit.counts(), fit.cell_factors(), ds.annotation, **AUDIT),
                            dict(screen, init=fit))
        audits["matrix_pseudobulk"] = (audits["matrix"][0], dict(screen, init="pseudobulk"))
        audits["compartments"] = (fit_w.audit_admixture(**AUDIT), {})
        audits["compartments_outside"] = (audits["compartments"][0], dict(profile_compartment="outside"))
        audits["compartments_kept_counts"] = (audits["compartments"][0], dict(
            profile_update="kept_counts", owned_gene_profile="unexposed", outer_rounds=3))
    return audits


def generative_identity_outputs(audits: dict, threads: int) -> dict:
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, (audit, kwargs) in audits.items():
            model = audit.fit_generative(num_threads=threads, verbose=False, **kwargs)
            out.update(model_digests(name, audit, model))
    return out


def read_stored(path=None):
    """The stored digests by name, and the platform they were made on."""
    stored = {}
    for line in (GENERATIVE_IDENTITY if path is None else path).read_text().splitlines():
        if line and not line.startswith("#"):
            name, value = line.split("\t")
            stored[name] = value
    return stored, stored.pop("platform", "")


class GenerativeIdentityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.audits = generative_identity_audits(Path(cls.tmp.name))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_route_reproduces_the_stored_results_on_one_three_and_eight_threads(self):
        stored, made_on = read_stored()
        results = {threads: generative_identity_outputs(self.audits, threads) for threads in (1, 3, 8)}
        # whatever the platform: the same results on every number of threads
        for threads in (3, 8):
            different = sorted(name for name in results[1] if results[threads][name] != results[1][name])
            self.assertEqual(different, [], f"{threads} threads against one")
        self.assertEqual(sorted(results[1]), sorted(stored))
        if made_on != digest_platform():
            self.skipTest(f"the stored digests were made on {made_on!r}, this is {digest_platform()!r}: the last "
                          "digits of the library's exp and log may differ")
        different = sorted(name for name in stored if results[1][name] != stored[name])
        self.assertEqual(different, [])

    def test_the_scenario_exercises_the_model(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fits = {name: self.audits[name][0].fit_generative(num_threads=2, verbose=False, **self.audits[name][1])
                    for name in ("fit", "compartments", "compartments_outside")}
        removed = {name: float(np.asarray(m._removed).sum()) for name, m in fits.items()}
        self.assertGreater(removed["fit"], 100.0)
        # the screen selects the planted excess, and its share is kept by one removal and taken by the other
        self.assertGreater(len(fits["fit"].induced), 0)
        self.assertGreater(float(np.asarray(fits["fit"]._removed_strict).sum()), removed["fit"] + 1.0)
        # the source profile mixes the molecules inside and outside nuclei, and the settings change the removal
        self.assertFalse(fits["compartments"].whole_cell_profiles)
        share = float(fits["compartments"].pairs["nuclear_share"].max())
        self.assertGreater(share, 0.0)
        self.assertLess(share, 1.0)
        self.assertNotAlmostEqual(removed["compartments"], removed["compartments_outside"], delta=1.0)


if __name__ == "__main__":
    unittest.main()
