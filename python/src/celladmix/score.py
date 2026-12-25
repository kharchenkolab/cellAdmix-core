"""Score result objects."""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._score_utils import rules_from_annotation, score_annotation


def _rule_support(rules: pd.DataFrame, pair_sets: dict) -> list:
    """Fraction of ensemble members keeping a rule for each pair."""
    n = max(len(pair_sets), 1)
    keys = zip(rules["source_cell_type"].astype(str), rules["target_cell_type"].astype(str))
    return [sum(key in kept for kept in pair_sets.values()) / n for key in keys]


class CellAdmixScore:
    """Membrane or bridge scoring result."""

    def __init__(self, fit, method: str, result: dict, params: dict | None = None):
        self.fit = fit
        self.method = method
        self.result = result
        # Scoring parameters are kept so ensemble members can be scored with
        # the exact same settings.
        self.params = dict(params or {})
        # Per-member kept-rule cache for the ensemble correction.
        self._member_rules_cache: dict = {}
        # Native bindings return row-wise dicts; convert once for plotting and
        # rule helpers while keeping the raw result available.
        self.pairs = pd.DataFrame(result.get("scores", []))
        self.summary = pd.DataFrame(result.get("summary", []))

    def __repr__(self) -> str:
        return f"CellAdmixScore(method={self.method!r}, n_summary={len(self.summary)})"

    def annotation(self, *, p_thresh: float = 0.1, adjust_p: bool = False) -> dict:
        """Return source and target calls by factor."""
        return score_annotation(self.summary, p_thresh=p_thresh, adjust_p=adjust_p)

    def rules(
        self,
        *,
        p_thresh: float = 0.1,
        adjust_p: bool = False,
        targets=None,
        max_rules: int | None = None,
        native_check: bool = True,
        native_median_thresh: float = 0.1,
        native_expr_thresh: float = 0.05,
        native_outlier_min_frac: float = 0.1,
        neighbor_k: int = 15,
        position_check: bool = False,
        position_max_nuclear_ratio: float = 0.9,
        position_min_relative_distance: float = 1.0,
        position_min_molecules: int = 2000,
    ) -> pd.DataFrame:
        """Return factor/target correction rules using the strongest source per factor.

        With ``native_check`` (the default), each rule is tested against
        target cells that have no source-type cells among their nearest
        neighbors; rules whose factor persists in those source-distant cells
        are flagged ``keep=False`` (with the reason in ``native_check``) and
        skipped by :meth:`correct`.

        With ``position_check``, each rule is also tested by where the
        factor's molecules lie in the target cells: it is flagged
        ``keep=False`` (with the reason in ``position_check``) when fewer
        than ``position_min_molecules`` of them lie in cells of the target
        type (``too_few_molecules``), when their share over the nucleus is
        at least ``position_max_nuclear_ratio`` times the share of all
        molecules of the type (``over_nucleus``; only for runs with
        nucleus-overlap flags), or when their mean distance from the cell
        centroid, relative to the mean distance of all molecules of the
        same cell, is at most ``position_min_relative_distance``
        (``not_at_edge``). Use it on samples with rich intracellular
        structure, such as whole-transcriptome panels, where factors of
        intracellular compartments can be called as admixture.
        """
        if self.summary.empty:
            return pd.DataFrame(
                columns=["factor", "source_cell_type", "target_cell_type", "p_value", "neg_log10_p", "rule_id"]
            )
        # Rules are derived from summary-level calls, not individual pair rows.
        rules = rules_from_annotation(
            self.annotation(p_thresh=p_thresh, adjust_p=adjust_p),
            target_cell_types=targets,
        )
        rules = rules.sort_values(["p_value", "factor", "target_cell_type"])
        if max_rules is not None:
            rules = rules.head(int(max_rules))
        if native_check and not rules.empty:
            from ._score_utils import apply_native_check

            rules = apply_native_check(
                rules,
                self.fit,
                median_thresh=native_median_thresh,
                expr_thresh=native_expr_thresh,
                outlier_min_frac=native_outlier_min_frac,
                neighbor_k=neighbor_k,
            )
        if position_check:
            from ._score_utils import apply_position_check

            rules = apply_position_check(
                rules,
                self.fit,
                max_nuclear_ratio=position_max_nuclear_ratio,
                min_relative_distance=position_min_relative_distance,
                min_molecules=position_min_molecules,
            )
        return rules

    def correct(
        self,
        rules: pd.DataFrame | None = None,
        *,
        p_thresh: float = 0.1,
        name: str | None = None,
        ensemble: int | None = None,
        vote: float = 0.3,
        cap=None,
        cap_seed: int = 0,
        cap_scale: float = 1.0,
        position_check: bool = False,
        position_max_nuclear_ratio: float = 0.9,
        position_min_relative_distance: float = 1.0,
        position_min_molecules: int = 2000,
        removal_file: bool = True,
    ):
        """Apply score-derived correction rules to the parent fit.

        By default the correction is a molecule-vote ensemble: every NMF
        restart retained by the fit is scored and vetted independently, and
        a molecule is removed when at least ``vote`` of the members remove
        it. Pass ``ensemble=1`` for a single-fit correction using the
        selected restart only. Rules flagged ``keep=False`` by the
        native-factor or position check are skipped; when ``rules`` is passed
        explicitly, its source→target pairs restrict every member.

        ``cap`` limits the removal in every cell and gene to a count-level
        amount: a fitted generative model (``audit.fit_generative()``) or a
        ``(removed_matrix, genes, cell_ids)`` triple in genes x cells
        orientation. The vote still decides which molecules go; where it
        removes more of a gene from a cell than ``cap_scale`` times the
        amount (rounded stochastically with ``cap_seed``), the surplus molecules are
        restored, those with the fewest votes first. This keeps the
        factor-based choice of molecules while the removed quantity per
        cell and gene follows the count-level model, which is what
        protects a type's own markers from whole-factor removal.

        ``position_check`` and its thresholds are those of :meth:`rules`;
        the check is applied to the rules derived here and to every
        ensemble member's rules, each with the positions of that member's
        own labels.

        ``removal_file`` writes the corrected run's removal file
        (``correction_removal.parquet``) as in :meth:`CellAdmixFit.correct`.
        When no rule is left to apply, the corrected run is written
        unchanged and removes nothing.
        """
        import math

        from . import _core
        from .correction import removal_amounts

        position = (
            dict(max_nuclear_ratio=position_max_nuclear_ratio,
                 min_relative_distance=position_min_relative_distance,
                 min_molecules=position_min_molecules)
            if position_check else None
        )
        user_rules = rules is not None
        if rules is None:
            rules = (
                self.rules(p_thresh=p_thresh)
                if position is None
                else self.rules(
                    p_thresh=p_thresh,
                    position_check=True,
                    position_max_nuclear_ratio=position["max_nuclear_ratio"],
                    position_min_relative_distance=position["min_relative_distance"],
                    position_min_molecules=position["min_molecules"],
                )
            )
        if "keep" in getattr(rules, "columns", ()):
            rules = rules[rules["keep"].fillna(True).astype(bool)]
        name = name or f"{self.method}_clean"

        ensemble = 10 if ensemble is None else max(1, int(ensemble))
        members: list[int] = []
        member_rules = None
        if ensemble > 1:
            # Labels are computed only for the members the vote uses.
            available = _core.ensemble_prepare(
                str(self.fit.run_path), int(self.fit.dataset.num_threads), int(ensemble)
            )
            if available < 2:
                print(
                    "Run carries no ensemble member pool (single-restart fit, or a "
                    "run cached before member pools were stored; refit with "
                    "overwrite=True to enable it); applying a single-fit correction."
                )
            else:
                selected = int(self.fit.manifest["nmf_diagnostics"]["selected_run"]) - 1
                members = [selected] + [m for m in range(available) if m != selected]
                members = members[: min(ensemble, len(members))]
                restrict = (
                    rules[["source_cell_type", "target_cell_type"]].drop_duplicates()
                    if user_rules and len(rules)
                    else None
                )
                member_rules = self._ensemble_member_rules(
                    members, selected, rules, p_thresh=p_thresh, restrict_pairs=restrict,
                    position=position,
                )

        limit = removal_amounts(cap) if cap is not None else None

        def apply(table, **kwargs):
            # With no rule left to apply (every rule vetoed), the corrected
            # run is written unchanged and removes nothing.
            if table.empty:
                none = pd.DataFrame({"factor": pd.Series(dtype=int), "target_cell_type": pd.Series(dtype=str)})
                manifest = self.fit._correct_run(
                    none, name=name, removal_file=removal_file,
                    num_threads=int(getattr(self.fit.dataset, "num_threads", 1) or 1), **kwargs)
                return self.fit._make_correction(name, manifest, table)
            return self.fit.correct(table, name=name, removal_file=removal_file, **kwargs)

        if member_rules is None:
            correction = apply(rules, limit=limit, limit_scale=cap_scale, limit_seed=cap_seed)
            if cap is not None:
                print(f"Capped at the count-level amount: {correction.manifest['cap']['restored']:,} "
                      f"molecules restored ({correction.manifest['n_removed']:,} removed).")
            return correction

        min_votes = max(1, math.ceil(vote * len(members)))
        correction = apply(
            member_rules["rules"],
            rule_members=member_rules["member"],
            min_votes=min_votes,
            limit=limit,
            limit_scale=cap_scale,
            limit_seed=cap_seed,
        )
        rules = rules.copy()
        rules["support"] = _rule_support(rules, member_rules["pair_sets"])
        correction.rules = rules
        print(
            f"Ensemble correction over {len(members)} members: molecules removed "
            f"by >= {min_votes} members (vote >= {vote:.2f}) are dropped "
            f"({correction.manifest.get('n_removed', 0):,} molecules)."
        )
        if cap is not None:
            print(f"Capped at the count-level amount: {correction.manifest['cap']['restored']:,} "
                  f"molecules restored ({correction.manifest['n_removed']:,} removed).")
        return correction

    def _score_member(self, member: int) -> "CellAdmixScore":
        """Score one ensemble member with this score's method and parameters."""
        fn = self.fit.score_membrane if self.method == "membrane" else self.fit.score_bridge
        return fn(ensemble_member=int(member), **self.params)

    def _ensemble_member_rules(
        self,
        members,
        selected,
        primary_rules: pd.DataFrame,
        *,
        p_thresh: float,
        restrict_pairs: pd.DataFrame | None = None,
        position: dict | None = None,
    ) -> dict:
        """Per-member kept rules, mirroring the primary rule derivation.

        ``position`` (the position-check thresholds) vets every member's
        rules with the positions of that member's own labels.
        """
        from . import _core
        from ._score_utils import apply_native_check, apply_position_check

        def pair_keys(df):
            return set(zip(df["source_cell_type"].astype(str), df["target_cell_type"].astype(str)))

        # Member scoring dominates ensemble cost, so kept member rules are
        # also persisted in the run's scores directory, keyed by everything
        # that could change them; re-corrections and re-renders reuse them
        # instead of re-scoring.
        cache_dir = self.fit.run_path / "scores"
        cache_dir.mkdir(exist_ok=True)

        def disk_key(member):
            from .dataset import _annotation_hash

            return "|".join([
                self.method, str(member), str(p_thresh),
                _annotation_hash(self.fit.dataset.annotation),
                repr(sorted(self.params.items())),
            ])

        def disk_path(member):
            return cache_dir / f"ensemble_rules_{self.method}_m{member}.pkl"

        frames = []
        frame_members: list[int] = []
        pair_sets: dict[int, set] = {}
        for member in members:
            if member == selected:
                member_df = primary_rules
            else:
                cache_key = (member, p_thresh)
                member_df = self._member_rules_cache.get(cache_key)
                if member_df is None and disk_path(member).exists():
                    try:
                        stored = pd.read_pickle(disk_path(member))
                    except Exception:
                        stored = None
                    if stored is not None and stored.get("key") == disk_key(member):
                        member_df = stored["rules"]
                if member_df is None:
                    member_score = self._score_member(member)
                    member_df = member_score.rules(p_thresh=p_thresh, native_check=False)
                    if not member_df.empty:
                        raw = _core.ensemble_member_fractions(
                            str(self.fit.run_path), int(member),
                            num_threads=int(self.fit.dataset.num_threads))
                        fr = raw["fractions"]
                        cells = self.fit.cell_factors()
                        frame = pd.DataFrame(
                            np.asarray(fr["data"], dtype=float).reshape(fr["rows"], fr["cols"]),
                            columns=[f"factor_{k + 1}_fraction" for k in range(fr["cols"])],
                        )
                        frame["cell_id"] = [str(c) for c in raw["cell_id"]]
                        merged = cells.drop(
                            columns=[c for c in cells.columns if c.endswith("_fraction")]
                        ).merge(frame, on="cell_id", how="left")
                        member_df = apply_native_check(member_df, self.fit, cell_factors=merged)
                    if "keep" in member_df.columns:
                        member_df = member_df[member_df["keep"].fillna(True).astype(bool)]
                    pd.to_pickle({"key": disk_key(member), "rules": member_df},
                        disk_path(member))
                self._member_rules_cache[cache_key] = member_df
                # The cached rules are those kept by the native-factor
                # check; the position check is applied after them.
                if position is not None and len(member_df):
                    member_df = apply_position_check(
                        member_df, self.fit, member=int(member), **position)
                    member_df = member_df[member_df["keep"].fillna(True).astype(bool)]
            if restrict_pairs is not None and len(member_df):
                allowed = pair_keys(restrict_pairs)
                keys = list(
                    zip(
                        member_df["source_cell_type"].astype(str),
                        member_df["target_cell_type"].astype(str),
                    )
                )
                member_df = member_df[[k in allowed for k in keys]]
            pair_sets[member] = pair_keys(member_df) if len(member_df) else set()
            if len(member_df):
                frames.append(member_df[["factor", "target_cell_type"]])
                frame_members.extend([int(member)] * len(member_df))
        rules = (
            pd.concat(frames, ignore_index=True)
            if frames
            else pd.DataFrame(columns=["factor", "target_cell_type"])
        )
        return {"rules": rules, "member": frame_members, "pair_sets": pair_sets}

    def plot_heatmap(self, *, p_thresh: float = 0.1, adjust_p: bool = False,
                     native_check: bool = True, **kwargs):
        """Plot the factor-annotation heatmap.

        With ``native_check`` (the default), removal calls that the
        native-factor check rejects are marked ``(*)`` instead of ``*``,
        so the heatmap shows what the correction will actually apply.
        """
        from ._score_utils import vetoed_calls_from_rules
        from .plotting import plot_score_heatmap

        vetoed = None
        if native_check:
            try:
                flagged = self.rules(p_thresh=p_thresh, adjust_p=adjust_p)
            except Exception:
                flagged = None
            vetoed = vetoed_calls_from_rules(flagged)
        return plot_score_heatmap(self.summary, p_thresh=p_thresh, adjust_p=adjust_p,
                                  vetoed_calls=vetoed, **kwargs)

    def plot_pairs(self, *, factors=None, factor=None, **kwargs):
        from .plotting import plot_score_pairs

        if factors is None and factor is not None:
            factors = factor
        if factors is None:
            factors = sorted(self.summary["factor"].dropna().unique().astype(int).tolist())
        if np.isscalar(factors):
            factors = [int(factors)]
        return plot_score_pairs(self.summary, factors=[int(x) for x in factors], **kwargs)

    def examples(self, **kwargs) -> pd.DataFrame:
        """Select target-cell examples with strong non-native factor evidence."""
        from .examples import select_example_cells

        return select_example_cells(self, **kwargs)

    def plot_example(self, example, *, p_thresh: float = 0.1, adjust_p: bool = False, **kwargs):
        """Plot one score-selected example cell, or a cell given by its ID."""
        from .examples import plot_cell_example, prepare_cell_example, select_example_cells

        score_annotation = kwargs.pop("score_annotation", None)
        score_annotation = score_annotation or self.annotation(p_thresh=p_thresh, adjust_p=adjust_p)
        if isinstance(example, str):
            example = select_example_cells(
                self, score_annotation=score_annotation, p_thresh=p_thresh,
                adjust_p=adjust_p, cells=example)
        prepare_keys = {
            "cell_data", "boundaries", "stains", "cell_types", "markers",
            "padding", "min_side", "max_pixels",
        }
        prepare_kwargs = {k: kwargs.pop(k) for k in list(kwargs) if k in prepare_keys}
        prepared = prepare_cell_example(
            self.fit, example, score_annotation=score_annotation, **prepare_kwargs)
        return plot_cell_example(prepared, **kwargs)

    def plot_examples(self, examples=None, *, p_thresh: float = 0.1, adjust_p: bool = False, cells=None, **kwargs):
        """Plot a grid of score-selected example cells.

        Pass ``cells`` (or a list of cell IDs as ``examples``) to plot specific
        cells instead of the automatically selected ones.
        """
        from .examples import plot_examples

        score_annotation = kwargs.pop("score_annotation", None)
        score_annotation = score_annotation or self.annotation(p_thresh=p_thresh, adjust_p=adjust_p)
        if cells is None and examples is not None and not hasattr(examples, "columns"):
            cells = examples
            examples = None
        if examples is None:
            examples = self.examples(
                score_annotation=score_annotation, p_thresh=p_thresh,
                adjust_p=adjust_p, cells=cells)
        return plot_examples(examples, fit=self.fit, score_annotation=score_annotation, **kwargs)
