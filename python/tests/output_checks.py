"""Checks of the output layout shared by every correction's AnnData object."""

import tempfile
from pathlib import Path

import numpy as np


def check_output_layout(test, adata, method):
    """The corrected counts in X, the original in layers["counts"], the
    removal columns consistent with the two, coordinates for every cell,
    and the object surviving a write to h5ad and back."""
    import anndata as ad

    counts = adata.layers["counts"]
    X = adata.X
    test.assertEqual(counts.shape, X.shape)
    test.assertGreaterEqual(float(X.min()), 0.0)
    test.assertLessEqual(float((X - counts).max()), 1e-9)
    removed = np.asarray((counts - X).sum(axis=1)).ravel()
    np.testing.assert_allclose(adata.obs["n_removed"].to_numpy(dtype=float), removed, atol=1e-6)
    np.testing.assert_allclose(adata.obs["n_molecules"].to_numpy(dtype=float),
                               np.asarray(counts.sum(axis=1)).ravel(), atol=1e-9)
    test.assertTrue(adata.obs["removed_fraction"].between(0, 1).all())
    test.assertTrue(adata.var["removed_fraction"].between(0, 1).all())
    test.assertEqual(adata.obsm["spatial"].shape, (adata.n_obs, 2))
    test.assertTrue(np.isfinite(adata.obsm["spatial"]).all())
    test.assertEqual(adata.uns["celladmix"]["method"], method)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "out.h5ad"
        adata.write_h5ad(path)
        back = ad.read_h5ad(path)
    test.assertEqual(list(back.obs_names), list(adata.obs_names))
    test.assertAlmostEqual(abs(back.X - adata.X).sum(), 0.0)
    test.assertEqual(set(back.uns["celladmix"]), set(adata.uns["celladmix"]))
    for key, value in adata.uns["celladmix"].items():
        if hasattr(value, "shape") and hasattr(value, "columns"):
            test.assertEqual(back.uns["celladmix"][key].shape, value.shape)
    return back
