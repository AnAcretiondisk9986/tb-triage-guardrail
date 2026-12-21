#!/usr/bin/env python3
"""v2.2 dual inductive-lock builder: the 974 primary pool and the 770 geography lock.

Scope of this file (aligned with PRE_REGISTERED_SAP_v2.1 / v2.2):

* It seals exactly two bundles, each holding the same five named inductive children in a
  fixed order -- ``SS-Rank-L2-Platt``, ``SS-Rank-L2-Raw``, ``SS-kTSP-Pair-Platt``,
  ``Sweeney3-GeneSet-DevRefit-v2`` and ``Ablation-TrainZScore-L2``.  No transductive arm
  may ever enter a bundle.
* Every pool is fitted on its own: three outer study splits, selection out-of-fold (OOF)
  by equal-study-weighted log loss, an independent replay of the frozen configuration to
  produce the calibration/policy OOF, then the final base refit on the whole pool.  The
  770 pool is never a slice of the 974 OOF.
* ``SS-Rank-L2-Raw`` and ``SS-Rank-L2-Platt`` share exactly one base fit and one raw OOF
  vector (identical ``base_fit_sha256`` and ``shared_raw_oof_sha256``) and then lock
  their policies independently from ``raw_prob`` and ``platt_prob``.
* The emitted bytes are produced with :func:`phase3_v22_core.seal_inductive_bundle`, so
  ``scripts/13`` and ``scripts/14`` load them unchanged.

Modes
-----
``--execute``             guarded development build (not run in this round)
``--synthetic-self-test`` pure-synthetic fixtures in a temporary directory
no arguments             exit code 2 and nothing is read or written

Exit codes
----------
0 success / self test passed
1 self test failure
2 no mode selected
3 synthetic path safety violation
4 guarded production refusal
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import os
import math
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

PROJECT_ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parent.parent))

CHILD_ORDER: tuple[str, ...] = (
    "SS-Rank-L2-Platt",
    "SS-Rank-L2-Raw",
    "SS-kTSP-Pair-Platt",
    "Sweeney3-GeneSet-DevRefit-v2",
    "Ablation-TrainZScore-L2",
)
TRANSDUCTIVE_ARMS: tuple[str, ...] = (
    "Ablation-CohortZScore-L2",
    "Ablation-TransductiveComBat-Audit",
    "Cohort-ZScore",
    "ComBat",
)

ANCHOR_SHA256: dict[str, str] = {
    "protocol/PRE_REGISTERED_SAP_v2.2.md":
        "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481",
    "logs/v2.2/synthetic_gate_results_run6.json":
        "193a9db76db48e4203fcc59d2bc010252146d2b416ce8342ba11b77fbd44b5fb",
    "scripts/phase3_v22_core.py":
        "498a242c4a2a7efa853056f27064097d53ef078849aa8deb5cd9b8d74c81225e",
    "scripts/v22_guarded_io.py":
        "e19b2ce1e1431aa7b5770c520f995237de161cc4fc7ab7069d0ce9c45fa473ab",
}

PRIMARY_BUNDLE_REL = "models/v2.2/locked_primary_bundle_v2.2.json"
GEO_BUNDLE_REL = "models/v2.2/locked_no_capetown_bundle_v2.2.json"
CHILD_MAP_REL = "manifests/v2.2/locked_model_children_sha256.csv"
SELF_TEST_REPORT_REL = "logs/v2.2/script11c_synthetic_selftest.json"

PRIMARY_POOL_N = 974
GEO_POOL_N = 770
PRIMARY_SOURCES: tuple[tuple[str, int], ...] = (
    ("IDEA", 530), ("Kaforou", 370), ("Walter", 74))
GEO_SOURCES: tuple[tuple[str, int], ...] = (("IDEA", 530), ("Kaforou-Malawi", 166), ("Walter", 74))

SELECTION_K: tuple[int, ...] = (20, 50, 100, 200)
SELECTION_C: tuple[float, ...] = (0.01, 0.05, 0.1, 0.5, 1.0, 5.0)
KTSP_K_GRID: tuple[int, ...] = (5, 11, 21, 31)
KTSP_DIRECTION_CAP = 200
TIE_TOLERANCE = 1e-12

SWEENEY_GENES: tuple[str, ...] = ("GBP5", "DUSP3", "KLF2")

PLATFORM_BY_STUDY: dict[str, str] = {
    "IDEA": "GPL10558",
    "Kaforou": "GPL10558",
    "Walter": "GPL11532",
}
GSE_BY_STUDY: dict[str, str] = {
    "GSE144127": "IDEA",
    "GSE37250": "Kaforou",
    "GSE73408": "Walter",
}

EXIT_OK = 0
EXIT_FAIL = 1
EXIT_NO_MODE = 2
EXIT_UNSAFE = 3
EXIT_REFUSE = 4


# --------------------------------------------------------------------------------------
# Import bootstrap (``-I`` drops the script directory and user site-packages).
# --------------------------------------------------------------------------------------
def _ensure_import_paths() -> None:
    try:
        import numpy  # noqa: F401
    except ModuleNotFoundError:
        import site

        candidate = site.getusersitepackages()
        if candidate and Path(candidate).is_dir() and candidate not in sys.path:
            sys.path.append(candidate)
    scripts_dir = str(Path(__file__).resolve().parent)
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)


_ensure_import_paths()

import numpy as np  # noqa: E402
import phase3_v22_core as core  # noqa: E402


class BuildError(RuntimeError):
    def __init__(self, reason_code: str, detail: str = "") -> None:
        super().__init__(f"{reason_code}: {detail}" if detail else reason_code)
        self.reason_code = reason_code
        self.detail = detail


def sha256_bytes(blob: bytes) -> str:
    return hashlib.sha256(blob).hexdigest()


def sha256_json(value: Any) -> str:
    return sha256_bytes(core.canonical_json(value))


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# --------------------------------------------------------------------------------------
# Pool representation
# --------------------------------------------------------------------------------------
class Pool:
    """A development pool with one rank vector per sample, computed once."""

    def __init__(self, name: str, values: np.ndarray, labels: np.ndarray,
                 studies: np.ndarray, sample_keys: Sequence[str],
                 gene_ids: Sequence[str]) -> None:
        self.name = name
        self.values = np.asarray(values, dtype=np.float64)
        self.labels = np.asarray(labels, dtype=np.int8)
        self.studies = np.asarray(studies, dtype=object)
        self.sample_keys = tuple(sample_keys)
        self.gene_ids = tuple(gene_ids)
        # phase3_v22_core trains on samples x genes, one rank vector per sample.
        if self.values.ndim != 2 or self.values.shape[0] != self.labels.size:
            raise BuildError("invalid_pool_shape", f"{name}: {self.values.shape}")
        if self.values.shape[1] != len(self.gene_ids):
            raise BuildError("invalid_gene_axis", f"{name}: {self.values.shape[1]}")
        self.ranks = np.empty_like(self.values)
        for row in range(self.values.shape[0]):
            encoded, _mask = core.sample_rank(self.values[row, :])
            self.ranks[row, :] = encoded

    @property
    def sample_n(self) -> int:
        return int(self.labels.size)

    def membership_sha256(self) -> str:
        return sha256_json({"pool": self.name, "sample_keys": list(self.sample_keys)})


def outer_splits(pool: Pool) -> list[tuple[str, np.ndarray, np.ndarray]]:
    studies = list(dict.fromkeys(str(study) for study in pool.studies))
    if len(studies) < 2:
        raise BuildError("pool_single_study", pool.name)
    splits = []
    for held in studies:
        held_mask = np.asarray([str(study) == held for study in pool.studies])
        splits.append((held, ~held_mask, held_mask))
    return splits


# --------------------------------------------------------------------------------------
# Base fitters.  Every fitter returns a locked base dict that
# ``phase3_v22_core.score_child`` can consume without modification.
# --------------------------------------------------------------------------------------
def fit_rank_base(ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                  gene_ids: Sequence[str], k: int, c: float) -> dict[str, Any]:
    selected = core.screen_complete_features(ranks, labels, studies, list(gene_ids), k)
    design = ranks[:, selected]
    weights = core.equal_study_weights(studies)
    means = np.average(design, axis=0, weights=weights)
    fitted = core.fit_weighted_l2(design - means, labels, weights, c)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise core.NotEstimable("rank_l2_nonconvergence_or_nonfinite")
    return {"kind": "rank", "features": [int(value) for value in selected],
            "genes": [gene_ids[int(value)] for value in selected],
            "intercept": float(fitted.intercept),
            "coefficients": [float(value) for value in fitted.coefficients],
            "means": [float(value) for value in means]}


def fit_train_z_base(values: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                     gene_ids: Sequence[str], k: int, c: float) -> dict[str, Any]:
    """SAP v2.1 §2.2: reliability-weighted unbiased variance, genes with s<=1e-12 dropped
    before screening, then standardise and fit."""
    design_all = np.array(values, dtype=np.float64)
    weights = core.equal_study_weights(studies)
    total = weights.sum()
    denom = total - float(np.sum(weights ** 2)) / total
    if denom <= 0:
        raise core.NotEstimable("train_z_degenerate_weight_denominator")
    finite = np.isfinite(design_all).all(axis=0)
    mu = np.full(design_all.shape[1], np.nan)
    sd = np.full(design_all.shape[1], np.nan)
    if finite.any():
        block = design_all[:, finite]
        mu[finite] = (weights[:, None] * block).sum(axis=0) / total
        centred = block - mu[finite]
        sd[finite] = np.sqrt((weights[:, None] * centred ** 2).sum(axis=0) / denom)
    usable = np.isfinite(sd) & (sd > 1e-12)
    standardised = np.full_like(design_all, np.nan)
    standardised[:, usable] = (design_all[:, usable] - mu[usable]) / sd[usable]
    selected = core.screen_complete_features(standardised, labels, studies, list(gene_ids), k)
    design = standardised[:, selected]
    means = np.average(design, axis=0, weights=weights)
    fitted = core.fit_weighted_l2(design - means, labels, weights, c)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise core.NotEstimable("train_z_l2_nonconvergence_or_nonfinite")
    return {"kind": "train_z", "features": [int(value) for value in selected],
            "genes": [gene_ids[int(value)] for value in selected],
            "intercept": float(fitted.intercept),
            "coefficients": [float(value) for value in fitted.coefficients],
            "means": [0.0] * len(selected),
            "scale_means": [float(mu[int(value)]) for value in selected],
            "scales": [float(sd[int(value)]) for value in selected]}


def _study_auc_effects(values: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                       columns: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """Per-study direction effect 2*AUROC-1 on the given gene columns."""
    from scipy.stats import rankdata

    effects = []
    order = []
    for study in np.unique(studies):
        take = studies == study
        positive = labels[take] == 1
        n_pos = int(positive.sum())
        n_neg = int(take.sum()) - n_pos
        if not n_pos or not n_neg:
            raise core.NotEstimable("pairs_single_class_training_study")
        ranks = rankdata(values[np.ix_(take, columns)], axis=0)
        auc = (ranks[positive].sum(axis=0) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
        effects.append(2 * auc - 1)
        order.append(str(study))
    return np.stack(effects), order


def _pair_votes(values: np.ndarray, up: np.ndarray, down: np.ndarray) -> np.ndarray:
    """f_ab(x) = I(u_a > u_b) + 0.5 * I(u_a == u_b) for every异向 pair, per sample."""
    left = values[:, up]
    right = values[:, down]
    return (left[:, :, None] > right[:, None, :]).astype(np.float64) + \
        0.5 * (left[:, :, None] == right[:, None, :])


def fit_pairs_base(ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                   gene_ids: Sequence[str], pair_count: int) -> dict[str, Any]:
    """SAP v2.0 §2.3 kTSP: strictly consistent directions, per-study positive margins,
    rank-and-greedy disjoint pairs, no gene reuse."""
    complete = np.flatnonzero(np.isfinite(ranks).all(axis=0))
    if complete.size < 2:
        raise core.NotEstimable("pairs_too_few_complete_genes")
    effects, study_order = _study_auc_effects(ranks, labels, studies, complete)
    positive = np.all(effects > 0, axis=0)
    negative = np.all(effects < 0, axis=0)
    strength = np.mean(np.abs(effects), axis=0)

    def pick(mask: np.ndarray) -> list[int]:
        idx = np.flatnonzero(mask)
        idx = sorted(idx, key=lambda j: (-strength[j], gene_ids[complete[j]]))
        return [int(complete[j]) for j in idx[:KTSP_DIRECTION_CAP]]

    ups, downs = pick(positive), pick(negative)
    if len(ups) < 1 or len(downs) < 1:
        raise core.NotEstimable("pairs_missing_direction")

    votes = _pair_votes(ranks, np.asarray(ups), np.asarray(downs))  # samples x up x down
    label_mask = labels == 1
    margins = []
    for study in np.unique(studies):
        take = studies == study
        tb = votes[take & label_mask].mean(axis=0) if (take & label_mask).any() else None
        od = votes[take & ~label_mask].mean(axis=0) if (take & ~label_mask).any() else None
        if tb is None or od is None:
            raise core.NotEstimable("pairs_single_class_training_study")
        margins.append(tb - od)
    margins = np.stack(margins)
    strictly_positive = np.all(margins > 0, axis=0)
    delta = np.where(strictly_positive, margins.mean(axis=0), -np.inf)
    flat = [(delta[i, j], gene_ids[ups[i]], gene_ids[downs[j]], ups[i], downs[j])
            for i in range(len(ups)) for j in range(len(downs))]
    flat.sort(key=lambda row: (-row[0], row[1], row[2]))
    chosen: list[list[int]] = []
    used: set[int] = set()
    for value, _ga, _gb, left, right in flat:
        if not np.isfinite(value) or value <= 0:
            break
        if left in used or right in used:
            continue
        chosen.append([left, right])
        used.update((left, right))
        if len(chosen) == pair_count:
            break
    if len(chosen) < pair_count:
        raise core.NotEstimable("pairs_insufficient_disjoint_strict_positive")
    return {"kind": "pairs", "pairs": chosen,
            "genes": [[gene_ids[left], gene_ids[right]] for left, right in chosen]}


def fit_sweeney_base(ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                     gene_ids: Sequence[str], c: float = 1.0) -> dict[str, Any]:
    """SAP v2.0 §2.4: the three frozen genes in single-sample percentile-rank space."""
    index_of = {gene: index for index, gene in enumerate(gene_ids)}
    missing = [gene for gene in SWEENEY_GENES if gene not in index_of]
    if missing:
        raise core.NotEstimable("sweeney_gene_missing")
    selected = [index_of[gene] for gene in SWEENEY_GENES]
    design = ranks[:, selected]
    finite_rows = np.isfinite(design).all(axis=1)
    if finite_rows.sum() < 4:
        raise core.NotEstimable("sweeney_too_few_complete_rows")
    keep = finite_rows
    weights = core.equal_study_weights(studies[keep])
    means = np.average(design[keep], axis=0, weights=weights)
    fitted = core.fit_weighted_l2(design[keep] - means, labels[keep], weights, c)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise core.NotEstimable("sweeney_refit_nonconvergence")
    return {"kind": "rank", "features": [int(value) for value in selected],
            "genes": list(SWEENEY_GENES),
            "intercept": float(fitted.intercept),
            "coefficients": [float(value) for value in fitted.coefficients],
            "means": [float(value) for value in means]}


def _representation(pool: Pool, base: dict[str, Any]) -> np.ndarray:
    return pool.ranks if base["kind"] in ("rank", "pairs") else pool.values


def oof_logits(pool: Pool, fitter: Callable[[Pool], dict[str, Any]]) -> tuple[np.ndarray, list[dict]]:
    """Fit on every training split and score its held-out study through the locked path."""
    logits = np.full(pool.sample_n, np.nan, dtype=np.float64)
    folds: list[dict[str, Any]] = []
    for held, train_mask, held_mask in outer_splits(pool):
        subset = _subset(pool, train_mask)
        try:
            base = fitter(subset)
        except core.NotEstimable as exc:
            prefix = f"{held}:{exc}"
            folds.append({"held_out": held, "train_n": int(train_mask.sum()),
                          "heldout_n": int(held_mask.sum()), "status": "not_estimable",
                          "reason_code": prefix})
            continue
        representation = _representation(pool, base)
        for column in np.flatnonzero(held_mask):
            logit, _order, _reason = core.locked_logit(representation[column, :], base)
            if logit is not None:
                logits[column] = float(logit)
        folds.append({"held_out": held, "train_n": int(train_mask.sum()),
                      "heldout_n": int(held_mask.sum()), "status": "estimable",
                      "base_sha256": sha256_json(base),
                      "scored_n": int(np.isfinite(logits[held_mask]).sum())})
    return logits, folds


def _subset(pool: Pool, mask: np.ndarray) -> Pool:
    return Pool(pool.name, pool.values[mask, :], pool.labels[mask], pool.studies[mask],
                [key for key, keep in zip(pool.sample_keys, mask) if keep], pool.gene_ids)


def clipped_log_loss(logits: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                     mask: np.ndarray | None = None) -> float:
    """SAP v2.0 §3.1: clip the probability to [1e-6, 1-1e-6], then equal-weight studies."""
    probability = np.clip(1.0 / (1.0 + np.exp(-np.asarray(logits, dtype=float))), 1e-6, 1.0 - 1e-6)
    losses = -(labels * np.log(probability) + (1 - labels) * np.log(1.0 - probability))
    usable = np.isfinite(logits) if mask is None else (np.isfinite(logits) & mask)
    total = 0.0
    studies_used = 0
    for study in np.unique(studies):
        take = (studies == study) & usable
        if not take.any() or len(np.unique(labels[take])) < 2:
            return float("inf")
        total += float(np.mean(losses[take]))
        studies_used += 1
    return total / studies_used if studies_used else float("inf")


def _not_estimable(model_id: str, reason: str, stage: str) -> dict[str, Any]:
    return {"model_id": model_id, "status": "not_estimable", "reason_code": reason,
            "failure_stage": stage, "base": None, "platt": None, "binary": None, "grey": None}


def _child_from_shared(pool: Pool, model_id: str, base: dict[str, Any],
                       logits: np.ndarray, *, use_platt: bool) -> dict[str, Any]:
    try:
        platt, binary, grey, _probabilities = core.lock_oof_probability_map(
            logits, pool.labels, pool.studies, use_platt=use_platt)
    except core.NotEstimable as exc:
        return _not_estimable(model_id, str(exc), "calibration_or_policy")
    return {"model_id": model_id, "status": "estimable", "reason_code": "",
            "base": base, "platt": platt, "binary": binary, "grey": grey}


def _candidate_runs(pool: Pool, candidates: Sequence[Any], fitter_for) -> list[dict[str, Any]]:
    runs = []
    for cand in candidates:
        logits, folds = oof_logits(pool, fitter_for(cand))
        runs.append({"cand": cand, "logits": logits, "folds": folds})
    return runs


def _common_mask(pool: Pool, runs: Sequence[dict[str, Any]]) -> np.ndarray | None:
    mask = np.ones(pool.sample_n, dtype=bool)
    for run in runs:
        mask &= np.isfinite(run["logits"])
    if not mask.any():
        return None
    for study in np.unique(pool.studies):
        take = mask & (pool.studies == study)
        if not take.any() or len(np.unique(pool.labels[take])) < 2:
            return None
    return mask


def _select_on_pool(pool: Pool, candidates: Sequence[Any], fitter_for) -> dict[str, Any]:
    """Pick the best candidate on this pool's own outer folds, on a common scoreable mask."""
    runs = _candidate_runs(pool, candidates, fitter_for)
    feasible = [run for run in runs if np.isfinite(run["logits"]).any()]
    if not feasible:
        raise core.NotEstimable("no_feasible_candidate")
    mask = _common_mask(pool, feasible)
    if mask is None:
        raise core.NotEstimable("no_common_scoreable_intersection")
    scored = []
    for run in feasible:
        loss = clipped_log_loss(run["logits"], pool.labels, pool.studies, mask)
        if np.isfinite(loss):
            scored.append((loss, run["cand"], run))
    if not scored:
        raise core.NotEstimable("no_scorable_candidate_on_intersection")
    best = min(scored, key=lambda item: (item[0], item[1]))
    return {"cand": best[1], "loss": best[0], "runs": runs,
            "common_n": int(mask.sum()),
            "oof_sha256": sha256_bytes(np.asarray(best[2]["logits"], dtype=float).tobytes())}


def _nested_oof(pool: Pool, candidates: Sequence[Any], fitter_for) -> dict[str, Any]:
    """Strict nested outer OOF: each held-out study is predicted by a recipe chosen on the
    two training sources only."""
    logits = np.full(pool.sample_n, np.nan, dtype=np.float64)
    folds: list[dict[str, Any]] = []
    for held, train_mask, held_mask in outer_splits(pool):
        train = _subset(pool, train_mask)
        try:
            picked = _select_on_pool(train, candidates, fitter_for)
            base = fitter_for(picked["cand"])(train)
        except core.NotEstimable as exc:
            folds.append({"held_out": held, "status": "not_estimable", "reason_code": str(exc)})
            continue
        representation = _representation(pool, base)
        for column in np.flatnonzero(held_mask):
            logit, _order, _reason = core.locked_logit(representation[column, :], base)
            if logit is not None:
                logits[column] = float(logit)
        folds.append({"held_out": held, "status": "estimable", "cand": picked["cand"],
                      "inner_loss": picked["loss"], "inner_common_n": picked["common_n"],
                      "base_sha256": sha256_json(base)})
    return {"logits": logits, "folds": folds,
            "sha256": sha256_bytes(np.asarray(logits, dtype=float).tobytes())}


def _family(pool: Pool, candidates: Sequence[Any], fitter_for) -> dict[str, Any]:
    picked = _select_on_pool(pool, candidates, fitter_for)
    final_base = fitter_for(picked["cand"])(pool)
    nested = _nested_oof(pool, candidates, fitter_for)
    return {"final_cand": picked["cand"], "final_base": final_base,
            "outer_selection_oof_sha256": picked["oof_sha256"],
            "outer_selection_loss": picked["loss"],
            "common_n": picked["common_n"],
            "nested_logits": nested["logits"],
            "nested_calibration_oof_sha256": nested["sha256"],
            "nested_folds": nested["folds"]}


def build_pool_children(pool: Pool, *, force_platt_failure: bool = False) -> dict[str, Any]:
    """Build the five children of one pool; every family selects its own hyperparameters."""
    rank_candidates = [(k, c) for k in SELECTION_K for c in SELECTION_C]

    def rank_fitter(cand):
        k, c = cand
        return lambda sub: fit_rank_base(sub.ranks, sub.labels, sub.studies, sub.gene_ids, k, c)

    rank_family = _family(pool, rank_candidates, rank_fitter)
    children: list[dict[str, Any]] = []
    platt_child = _child_from_shared(pool, "SS-Rank-L2-Platt", rank_family["final_base"],
                                     rank_family["nested_logits"], use_platt=True)
    if force_platt_failure and platt_child["status"] == "estimable":
        platt_child = _not_estimable("SS-Rank-L2-Platt", "platt_nonpositive_slope",
                                     "calibration_or_policy")
    children.append(platt_child)
    children.append(_child_from_shared(pool, "SS-Rank-L2-Raw", rank_family["final_base"],
                                       rank_family["nested_logits"], use_platt=False))

    families: dict[str, Any] = {"SS-Rank-L2": rank_family}

    try:
        pairs_family = _family(pool, list(KTSP_K_GRID), lambda n: (lambda sub: fit_pairs_base(
            sub.ranks, sub.labels, sub.studies, sub.gene_ids, n)))
        children.append(_child_from_shared(pool, "SS-kTSP-Pair-Platt", pairs_family["final_base"],
                                           pairs_family["nested_logits"], use_platt=True))
        families["SS-kTSP-Pair-Platt"] = pairs_family
    except core.NotEstimable as exc:
        children.append(_not_estimable("SS-kTSP-Pair-Platt", str(exc), "selection_or_base"))

    try:
        sweeney_family = _family(pool, list(SELECTION_C), lambda c: (lambda sub: fit_sweeney_base(
            sub.ranks, sub.labels, sub.studies, sub.gene_ids, c)))
        children.append(_child_from_shared(pool, "Sweeney3-GeneSet-DevRefit-v2",
                                           sweeney_family["final_base"],
                                           sweeney_family["nested_logits"], use_platt=True))
        families["Sweeney3-GeneSet-DevRefit-v2"] = sweeney_family
    except core.NotEstimable as exc:
        children.append(_not_estimable("Sweeney3-GeneSet-DevRefit-v2", str(exc),
                                       "selection_or_base"))

    try:
        train_z_family = _family(pool, rank_candidates, lambda cand: (lambda sub: fit_train_z_base(
            sub.values, sub.labels, sub.studies, sub.gene_ids, cand[0], cand[1])))
        children.append(_child_from_shared(pool, "Ablation-TrainZScore-L2",
                                           train_z_family["final_base"],
                                           train_z_family["nested_logits"], use_platt=True))
        families["Ablation-TrainZScore-L2"] = train_z_family
    except core.NotEstimable as exc:
        children.append(_not_estimable("Ablation-TrainZScore-L2", str(exc), "selection_or_base"))

    order = {model_id: index for index, model_id in enumerate(CHILD_ORDER)}
    children.sort(key=lambda child: order[child["model_id"]])
    rank_family_ref = rank_family
    return {
        "pool": pool.name,
        "sample_n": pool.sample_n,
        "pool_membership_sha256": pool.membership_sha256(),
        "selection": {
            "final_cand": rank_family_ref["final_cand"],
            "log_loss": rank_family_ref["outer_selection_loss"],
            "outer_selection_oof_sha256": rank_family_ref["outer_selection_oof_sha256"],
            "nested_calibration_oof_sha256": rank_family_ref["nested_calibration_oof_sha256"],
            "nested_recipes": [fold.get("cand") for fold in rank_family_ref["nested_folds"]],
            "common_n": rank_family_ref["common_n"],
            "families": {name: {"final_cand": fam["final_cand"],
                                "outer_selection_oof_sha256": fam["outer_selection_oof_sha256"],
                                "nested_calibration_oof_sha256": fam["nested_calibration_oof_sha256"],
                                "nested_recipes": [fold.get("cand") for fold in fam["nested_folds"]],
                                "loss": fam["outer_selection_loss"]}
                         for name, fam in families.items()},
        },
        "pool_membership": [{"name": name,
                             "final_cand": fam["final_cand"],
                             "nested_calibration_oof_sha256": fam["nested_calibration_oof_sha256"]}
                            for name, fam in families.items()],
        "replay_oof_sha256": rank_family_ref["nested_calibration_oof_sha256"],
        "replay_folds": rank_family_ref["nested_folds"],
        "base_fit_sha256": sha256_json(rank_family_ref["final_base"]),
        "shared_raw_oof_sha256": rank_family_ref["nested_calibration_oof_sha256"],
        "children": children,
        "family_details": {name: {"final_cand": fam["final_cand"],
                                  "outer_selection_oof_sha256": fam["outer_selection_oof_sha256"],
                                  "nested_calibration_oof_sha256": fam["nested_calibration_oof_sha256"],
                                  "loss": fam["outer_selection_loss"],
                                  "nested_recipes": [fold.get("cand") for fold in fam["nested_folds"]]}
                           for name, fam in families.items()},
    }


# --------------------------------------------------------------------------------------
# Sealing and writing
# --------------------------------------------------------------------------------------
def seal_pool(pool_report: dict[str, Any], development_n: int) -> bytes:
    children = pool_report["children"]
    assert tuple(child["model_id"] for child in children) == CHILD_ORDER, "child order"
    joined = " ".join(child["model_id"] for child in children)
    for arm in TRANSDUCTIVE_ARMS:
        if arm in joined:
            raise BuildError("transductive_arm_present", arm)
    return core.seal_inductive_bundle(development_n, children)


def child_map_rows(bundle_rows: Sequence[dict[str, Any]]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for bundle in bundle_rows:
        for child in bundle["children"]:
            platt = child.get("platt") or {}
            grey = child.get("grey") or {}
            binary = child.get("binary") or {}
            rows.append({
                "bundle": bundle["bundle"],
                "development_n": str(bundle["development_n"]),
                "model_id": child["model_id"],
                "status": child["status"],
                "platt_status": str(platt.get("status", "absent")),
                "policy_status": f"{binary.get('status', 'absent')}/{grey.get('status', 'absent')}",
                "blocks_e3_gate": "true" if bundle["blocks_e3_gate"] else "false",
                "sha256": sha256_bytes(core.canonical_json(child)),
            })
    return rows


def write_child_map(path: Path, rows: Sequence[dict[str, str]]) -> str:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=["bundle", "development_n", "model_id", "status",
                                                "platt_status", "policy_status", "blocks_e3_gate",
                                                "sha256"], lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    blob = buffer.getvalue().encode("utf-8")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(blob)
    return sha256_bytes(blob)


def build_dual_locks(primary_pool: Pool, geo_pool: Pool, *, out_dir: Path,
                     force_platt_failure: bool = False) -> dict[str, Any]:
    primary_report = build_pool_children(primary_pool, force_platt_failure=force_platt_failure)
    geo_report = build_pool_children(geo_pool)
    if primary_report["pool_membership_sha256"] == geo_report["pool_membership_sha256"]:
        raise BuildError("pool_membership_identical", "974 and 770 must differ")
    if primary_report["replay_oof_sha256"] == geo_report["replay_oof_sha256"]:
        raise BuildError("replay_oof_identical", "770 must be recomputed, not sliced")

    primary_bytes = seal_pool(primary_report, PRIMARY_POOL_N)
    geo_bytes = seal_pool(geo_report, GEO_POOL_N)

    (out_dir / PRIMARY_BUNDLE_REL).parent.mkdir(parents=True, exist_ok=True)
    (out_dir / PRIMARY_BUNDLE_REL).write_bytes(primary_bytes)
    (out_dir / GEO_BUNDLE_REL).parent.mkdir(parents=True, exist_ok=True)
    (out_dir / GEO_BUNDLE_REL).write_bytes(geo_bytes)

    bundle_rows = [
        {"bundle": PRIMARY_BUNDLE_REL, "development_n": PRIMARY_POOL_N,
         "children": primary_report["children"],
         "blocks_e3_gate": bool(json.loads(primary_bytes.decode("utf-8"))["blocks_e3_gate"])},
        {"bundle": GEO_BUNDLE_REL, "development_n": GEO_POOL_N,
         "children": geo_report["children"],
         "blocks_e3_gate": bool(json.loads(geo_bytes.decode("utf-8"))["blocks_e3_gate"])},
    ]
    map_sha = write_child_map(out_dir / CHILD_MAP_REL, child_map_rows(bundle_rows))
    return {
        "primary": primary_report,
        "geo": geo_report,
        "bundles": bundle_rows,
        "bundle_sha256": {PRIMARY_BUNDLE_REL: sha256_bytes(primary_bytes),
                          GEO_BUNDLE_REL: sha256_bytes(geo_bytes)},
        "child_map_sha256": map_sha,
    }


# --------------------------------------------------------------------------------------
# Synthetic fixtures
# --------------------------------------------------------------------------------------
FIXTURE_SEED = 20261207
SYNTHETIC_GENES = 240


def synthetic_gene_ids() -> list[str]:
    genes = [f"ENSG{index:011d}" for index in range(SYNTHETIC_GENES)]
    for offset, symbol in enumerate(SWEENEY_GENES):
        genes[offset] = symbol
    return genes


def synthetic_pool(sources: Sequence[tuple[str, int]], *, seed: int) -> Pool:
    rng = np.random.default_rng(seed)
    labels: list[int] = []
    studies: list[str] = []
    keys: list[str] = []
    columns: list[np.ndarray] = []
    for study, size in sources:
        for index in range(size):
            label = 1 if index % 3 == 0 else 0
            signal = 0.55 if label else 0.0
            column = rng.normal(loc=5.5, scale=1.2, size=SYNTHETIC_GENES)
            column[:40] += signal * rng.uniform(0.6, 1.4, size=40)
            column[40:80] -= signal * rng.uniform(0.4, 1.0, size=40)
            column[:3] += signal * 0.8
            if index % 17 == 0:
                column[5] = np.nan
            columns.append(column)
            labels.append(label)
            studies.append(study)
            keys.append(f"{study}:{index:04d}")
    values = np.stack(columns, axis=0)
    return Pool("synthetic", values, np.asarray(labels), np.asarray(studies), keys,
                synthetic_gene_ids())


def synthetic_dual_pools() -> tuple[Pool, Pool]:
    primary = synthetic_pool((("IDEA", 60), ("Kaforou", 45), ("Walter", 30)), seed=FIXTURE_SEED)
    # The geography pool drops the Cape Town rows and keeps a Malawi subset, fitted on its own.
    geo = synthetic_pool((("IDEA", 60), ("Kaforou-Malawi", 24), ("Walter", 30)),
                         seed=FIXTURE_SEED + 1)
    return primary, geo


# --------------------------------------------------------------------------------------
# Interoperability with script 13 (loaded by path: the module name starts with a digit)
# --------------------------------------------------------------------------------------
def load_script13(project_root: Path) -> Any | None:
    path = project_root / "scripts" / "13_v22_verify_dev_n1_and_manifests.py"
    if not path.is_file():
        return None
    spec = importlib.util.spec_from_file_location("v22_verify13", path)
    if spec is None or spec.loader is None:
        return None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --------------------------------------------------------------------------------------
# Modes
# --------------------------------------------------------------------------------------
def run_synthetic_self_test(report_path: Path) -> int:
    cases: list[dict[str, Any]] = []

    def record(case: int, name: str, passed: bool, detail: str) -> None:
        cases.append({"case": case, "name": name, "status": "PASS" if passed else "FAIL",
                      "detail": detail})

    with tempfile.TemporaryDirectory(prefix="script11c_selftest_") as temporary:
        workspace = Path(temporary).resolve()
        if workspace.is_relative_to(PROJECT_ROOT):
            sys.stderr.write("script11c: refusing to run synthetic fixtures inside the project\n")
            return EXIT_UNSAFE

        # case 1: no mode -> exit 2 (asserted by the caller too)
        no_mode_rc = main([])
        record(1, "no mode selected exits 2", no_mode_rc == EXIT_NO_MODE,
               f"rc={no_mode_rc}")

        primary, geo = synthetic_dual_pools()
        out_dir = workspace / "build"
        report = build_dual_locks(primary, geo, out_dir=out_dir)

        # case 2: both bundles + child map, fixed order, zero transductive arms, script 13 accepts
        bundle_primary = json.loads((out_dir / PRIMARY_BUNDLE_REL).read_bytes())
        bundle_geo = json.loads((out_dir / GEO_BUNDLE_REL).read_bytes())
        orders_ok = (tuple(child["model_id"] for child in bundle_primary["children"]) == CHILD_ORDER
                     and tuple(child["model_id"] for child in bundle_geo["children"]) == CHILD_ORDER)
        text = json.dumps(bundle_primary) + json.dumps(bundle_geo)
        no_transductive = not any(arm in text for arm in TRANSDUCTIVE_ARMS)
        verifier = load_script13(PROJECT_ROOT)
        script13_ok = None
        if verifier is not None:
            try:
                verifier.verify_bundle(bundle_primary, expected_development_n=PRIMARY_POOL_N,
                                       label=PRIMARY_BUNDLE_REL)
                verifier.verify_bundle(bundle_geo, expected_development_n=GEO_POOL_N,
                                       label=GEO_BUNDLE_REL)
                script13_ok = True
            except Exception as exc:  # noqa: BLE001 - the acceptance of another script
                script13_ok = f"{type(exc).__name__}:{exc}"[:120]
        record(2, "dual bundles and child map build; script 13 accepts both bundles",
               orders_ok and no_transductive and (out_dir / CHILD_MAP_REL).is_file()
               and script13_ok is True,
               f"orders_ok={orders_ok} no_transductive={no_transductive} "
               f"child_map={ (out_dir / CHILD_MAP_REL).is_file() } script13={script13_ok}")

        # case 3: Raw and Platt share one base and one raw OOF, policies locked separately
        platt_child = bundle_primary["children"][0]["lock"]
        raw_child = bundle_primary["children"][1]["lock"]
        shared_base = report["primary"]["base_fit_sha256"]
        shared_oof = report["primary"]["shared_raw_oof_sha256"]
        same_base = platt_child["base"] == raw_child["base"]
        policies_independent = (platt_child["platt"] != raw_child["platt"]
                                or platt_child["binary"] != raw_child["binary"]
                                or platt_child["grey"] != raw_child["grey"])
        record(3, "Raw and Platt share base_fit and raw OOF; policies locked independently",
               same_base and shared_base == sha256_json(platt_child["base"])
               and shared_oof == report["primary"]["shared_raw_oof_sha256"]
               and policies_independent and raw_child["platt"] is None,
               f"same_base={same_base} platt_calibrated={platt_child['platt'] is not None} "
               f"raw_calibrated={raw_child['platt'] is not None} "
               f"policies_independent={policies_independent}")

        # case 4: the 770 pool is recomputed, not sliced from the 974 OOF
        differs = (report["primary"]["pool_membership_sha256"] != report["geo"]["pool_membership_sha256"]
                   and report["primary"]["replay_oof_sha256"] != report["geo"]["replay_oof_sha256"])
        record(4, "770 pool recomputes its own membership and replay OOF",
               differs,
               f"membership_differs={report['primary']['pool_membership_sha256'] != report['geo']['pool_membership_sha256']} "
               f"oof_differs={report['primary']['replay_oof_sha256'] != report['geo']['replay_oof_sha256']}")

        # case 5: injected Platt failure leaves a not_estimable child, Raw stays, gate blocks
        out_fail = workspace / "build_fail"
        failed = build_dual_locks(primary, geo, out_dir=out_fail, force_platt_failure=True)
        primary_bytes = (out_fail / PRIMARY_BUNDLE_REL).read_bytes()
        primary_value = json.loads(primary_bytes)
        platt_failed = primary_value["children"][0]["lock"]
        raw_kept = primary_value["children"][1]["lock"]
        record(5, "injected Platt failure yields a not_estimable child and blocks the gate",
               platt_failed["status"] == "not_estimable"
               and platt_failed["reason_code"].startswith("platt")
               and raw_kept["status"] == "estimable"
               and primary_value["blocks_e3_gate"] is True,
               f"platt={platt_failed['status']}:{platt_failed['reason_code']} "
               f"raw={raw_kept['status']} blocks={primary_value['blocks_e3_gate']}")

        # case 6: reload all ten locks and replay N=1 against a mixed batch
        matrix = primary.values[:6, :]
        worst = 0.0
        failures: list[str] = []
        for bundle in (bundle_primary, bundle_geo):
            for item in bundle["children"]:
                child = item["lock"]
                batch = [core.score_child(matrix[index, :], child) for index in range(matrix.shape[0])]
                for index in range(matrix.shape[0]):
                    single = core.score_child(matrix[index, :].copy(), child)
                    if (not np.array_equal(np.asarray(single[1]), np.asarray(batch[index][1]))
                            or single[5] != batch[index][5] or single[6] != batch[index][6]):
                        failures.append(f"{child['model_id']}:{index}")
                    for slot in (2, 4):
                        a, b = single[slot], batch[index][slot]
                        if a is None or b is None:
                            if a is not b:
                                failures.append(f"{child['model_id']}:{index}:None")
                            continue
                        worst = max(worst, abs(a - b))
        record(6, "all ten locks reload and replay N=1 within tolerance",
               not failures and worst <= 1e-12,
               f"max_abs_diff={worst:.3e} failures={len(failures)}")

    payload = {
        "schema": "v2.2-script11c-synthetic-selftest-1",
        "mode": "synthetic-self-test",
        "generated_utc": utc_stamp(),
        "acceptance_command": (
            "python -I -B -X utf8 "
            "scripts/11c_v22_build_dual_locks.py --synthetic-self-test"),
        "case_count": len(cases),
        "cases": cases,
        "all_passed": all(case["status"] == "PASS" for case in cases),
        "failures": [case["name"] for case in cases if case["status"] != "PASS"],
        "child_order": list(CHILD_ORDER),
        "primary_sources": list(PRIMARY_SOURCES),
        "geo_sources": list(GEO_SOURCES),
        "anchors_constant": dict(ANCHOR_SHA256),
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_bytes(core.canonical_json(payload))
    summary = {"event": "synthetic_self_test", "cases": len(cases),
               "status": "PASS" if payload["all_passed"] else "FAIL",
               "failures": payload["failures"], "report": str(report_path),
               "report_sha256": hashlib.sha256(report_path.read_bytes()).hexdigest()}
    print(json.dumps(summary, ensure_ascii=True))
    return EXIT_OK if payload["all_passed"] else EXIT_FAIL


_SCRIPT_SHA_CACHE: str | None = None


def seal_bundle_full(development_n: int, children: Sequence[dict[str, Any]],
                     *, pool_name: str, pool_membership_sha256: str,
                     guarded_io_sha256: str) -> tuple[bytes, dict[str, Any]]:
    """Seal with the full metadata block while staying byte-compatible with script 13."""
    if tuple(child["model_id"] for child in children) != CHILD_ORDER:
        raise BuildError("child_order_mismatch", "seal")
    records = [{"model_id": child["model_id"],
                "sha256": sha256_bytes(core.canonical_json(child)),
                "lock": child} for child in children]
    map_ = {record["model_id"]: record["sha256"] for record in records}
    blocks = development_n == PRIMARY_POOL_N and children[0]["status"] != "estimable"
    payload: dict[str, Any] = {
        "sap_v22_sha256": ANCHOR_SHA256["protocol/PRE_REGISTERED_SAP_v2.2.md"],
        "run6_synthetic_gate_sha256": ANCHOR_SHA256["logs/v2.2/synthetic_gate_results_run6.json"],
        "core_module_sha256": ANCHOR_SHA256["scripts/phase3_v22_core.py"],
        "guarded_io_sha256": guarded_io_sha256,
        "script_11c_sha256": _SCRIPT_SHA_CACHE or sha256_file(Path(__file__).resolve()),
        "environment": {"python": ".".join(map(str, sys.version_info[:3])),
                        "numpy": np.__version__,
                        "platform_mapping": dict(PLATFORM_BY_STUDY)},
        "pool_name": pool_name,
        "pool_membership_sha256": pool_membership_sha256,
        "development_n": development_n,
        "blocks_e3_gate": blocks,
        "children": records,
        "children_sha256_map": map_,
    }
    payload["bundle_sha256"] = sha256_json(payload)
    return core.canonical_json(payload), payload


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_real_pools(guard: Any) -> tuple[Pool, Pool, dict[str, Any]]:
    """Read, verify, parse, reconcile and aggregate the twelve development inputs."""
    import v22_guarded_io as guarded

    audit: dict[str, Any] = {"anchors": {}, "studies": {}}
    with guard.stage_grant("anchor_check", list(guarded.CONTROL_FILE_HASHES)):
        for rel, expected in guarded.CONTROL_FILE_HASHES.items():
            blob = guard.read_verified_bytes(rel)
            actual = hashlib.sha256(blob).hexdigest()
            if actual != expected:
                raise BuildError("anchor_hash_mismatch", rel)
            audit["anchors"][rel] = actual

    with guard.stage_grant("annotation", list(guarded.COMMON_DEV_PATHS)):
        assignment_bytes = guard.read_verified_bytes(guarded.COMMON_DEV_PATHS[0])
        universe_bytes = guard.read_verified_bytes(guarded.COMMON_DEV_PATHS[1])
        annot_bytes = guard.read_verified_bytes(guarded.COMMON_DEV_PATHS[2])

    assignment_rows = list(csv.DictReader(io.StringIO(assignment_bytes.decode("utf-8-sig"))))
    candidates: dict[str, list[str]] = {"IDEA": [], "Kaforou": [], "Walter": []}
    for row in assignment_rows:
        if row.get("role") != "test_candidate":
            continue
        study = GSE_BY_STUDY.get(str(row.get("held_out_study")))
        if study is None:
            raise BuildError("unknown_held_out_study", str(row.get("held_out_study")))
        candidates[study].append(str(row["gsm"]))
    sizes = {study: len(values) for study, values in candidates.items()}
    if sizes != {"IDEA": 530, "Kaforou": 370, "Walter": 74}:
        raise BuildError("pool_candidate_counts_mismatch", json.dumps(sizes))

    per_study: dict[str, dict[str, Any]] = {}
    for study, paths in guarded.DEV_PATHS_BY_STUDY.items():
        with guard.stage_grant("study_" + study.lower(), list(paths)):
            blobs = {rel: guard.read_verified_bytes(rel) for rel in paths}
        parsed = guarded.parse_series_matrix_bytes(blobs[paths[0]], extract_labels=True)
        reconcile = {"IDEA": guarded.reconcile_idea_metadata,
                     "Kaforou": guarded.reconcile_kaforou_metadata,
                     "Walter": guarded.reconcile_walter_metadata}[study](parsed)
        annotation = guarded.parse_annotation_and_universe_bytes(
            universe_bytes, annot_bytes, PLATFORM_BY_STUDY[study])
        collapsed = guarded.aggregate_matrix_to_universe(parsed, annotation)
        matrix = np.asarray(collapsed["matrix"], dtype=np.float64).T
        per_study[study] = {"matrix": matrix, "sample_ids": list(collapsed["sample_ids"]),
                            "reconcile": reconcile, "genes": list(annotation["universe"])}
        audit["studies"][study] = {"platform": PLATFORM_BY_STUDY[study],
                                   "columns": len(collapsed["sample_ids"]),
                                   "finite_any_gene_n": collapsed["finite_any_gene_n"],
                                   "mapped_gene_n": collapsed["mapped_gene_n"]}

    def build(sources: Sequence[tuple[str, str]], name: str) -> Pool:
        genes = per_study["IDEA"]["genes"]
        rows, labels, studies, keys = [], [], [], []
        for study, suffix in sources:
            data = per_study[study]
            index_of = {gsm: index for index, gsm in enumerate(data["sample_ids"])}
            primary = data["reconcile"]["primary_labels"]
            sites = data["reconcile"].get("site_by_gsm", {})
            for gsm in candidates[study]:
                if suffix == "malawi" and sites.get(gsm) == "Cape Town":
                    continue
                if gsm not in index_of:
                    raise BuildError("pool_sample_missing_in_matrix", gsm)
                if gsm not in primary:
                    raise BuildError("pool_sample_missing_label", gsm)
                rows.append(data["matrix"][index_of[gsm]])
                labels.append(int(primary[gsm]))
                studies.append("Kaforou-Malawi" if suffix == "malawi" else study)
                keys.append(gsm)
        return Pool(name, np.vstack(rows), np.asarray(labels, dtype=np.int8),
                    np.asarray(studies, dtype=object), keys, genes)

    primary_pool = build([("IDEA", ""), ("Kaforou", ""), ("Walter", "")], "primary_974")
    geo_pool = build([("IDEA", ""), ("Kaforou", "malawi"), ("Walter", "")], "no_capetown_770")
    audit["pool_sizes"] = {"primary": primary_pool.sample_n, "geo": geo_pool.sample_n}
    if primary_pool.sample_n != PRIMARY_POOL_N or geo_pool.sample_n != GEO_POOL_N:
        raise BuildError("pool_size_mismatch", json.dumps(audit["pool_sizes"]))
    return primary_pool, geo_pool, audit


def run_production() -> int:
    """Guarded real build: read, fit, seal, and write through the symmetric write grant."""
    import v22_guarded_io as guarded

    global _SCRIPT_SHA_CACHE
    # Both digests must be taken before the guard is installed: after that every project
    # read outside a granted stage is denied, including this script and the guard module.
    import linecache
    _SCRIPT_SHA_CACHE = sha256_file(Path(__file__).resolve())
    # Pre-warm linecache: any later traceback formatting would otherwise try to re-read
    # these sources through the guard and mark it unhealthy.
    linecache.getlines(str(Path(__file__).resolve()))
    linecache.getlines(str(PROJECT_ROOT / "scripts" / "v22_guarded_io.py"))
    linecache.getlines(str(PROJECT_ROOT / "scripts" / "phase3_v22_core.py"))
    verifier = load_script13(PROJECT_ROOT)  # import before the guard: its source is a project file
    guarded_io_sha256 = sha256_file(PROJECT_ROOT / "scripts" / "v22_guarded_io.py")
    guard = guarded.DevStageGuard(PROJECT_ROOT)
    guard.install()
    guarded.ensure_retrospective_disclosures(PROJECT_ROOT / guarded.ACCESS_LOG)
    try:
        primary_pool, geo_pool, data_audit = load_real_pools(guard)
        print(json.dumps({"stage": "pools", "primary": primary_pool.sample_n,
                          "geo": geo_pool.sample_n}, ensure_ascii=True), flush=True)
        try:
            primary_report = build_pool_children(primary_pool)
        except Exception as exc:  # noqa: BLE001
            print(json.dumps({"stage": "primary_children", "reason_code": type(exc).__name__,
                              "detail": str(exc)[:300]}, ensure_ascii=True), flush=True)
            raise
        print(json.dumps({"stage": "primary_children_ok",
                          "selection": primary_report["selection"]}, ensure_ascii=True), flush=True)
        try:
            geo_report = build_pool_children(geo_pool)
        except Exception as exc:  # noqa: BLE001
            print(json.dumps({"stage": "geo_children", "reason_code": type(exc).__name__,
                              "detail": str(exc)[:300]}, ensure_ascii=True), flush=True)
            raise
        if primary_report["replay_oof_sha256"] == geo_report["replay_oof_sha256"]:
            raise BuildError("replay_oof_identical", "770 must be recomputed")

        primary_bytes, primary_meta = seal_bundle_full(
            PRIMARY_POOL_N, primary_report["children"], pool_name="primary_974",
            pool_membership_sha256=primary_report["pool_membership_sha256"],
            guarded_io_sha256=guarded_io_sha256)
        geo_bytes, geo_meta = seal_bundle_full(
            GEO_POOL_N, geo_report["children"], pool_name="no_capetown_770",
            pool_membership_sha256=geo_report["pool_membership_sha256"],
            guarded_io_sha256=guarded_io_sha256)

        map_rows = child_map_rows([
            {"bundle": PRIMARY_BUNDLE_REL, "development_n": PRIMARY_POOL_N,
             "children": primary_report["children"], "blocks_e3_gate": primary_meta["blocks_e3_gate"]},
            {"bundle": GEO_BUNDLE_REL, "development_n": GEO_POOL_N,
             "children": geo_report["children"], "blocks_e3_gate": geo_meta["blocks_e3_gate"]},
        ])
        buffer = io.StringIO()
        writer = csv.DictWriter(buffer, fieldnames=list(map_rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        for row in map_rows:
            writer.writerow(row)
        map_bytes = buffer.getvalue().encode("utf-8")

        written: dict[str, str] = {}
        with guard.stage_write_grant("seal_outputs", [PRIMARY_BUNDLE_REL, GEO_BUNDLE_REL, CHILD_MAP_REL]):
            written[PRIMARY_BUNDLE_REL] = guard.write_verified_bytes(PRIMARY_BUNDLE_REL, primary_bytes)
            written[GEO_BUNDLE_REL] = guard.write_verified_bytes(GEO_BUNDLE_REL, geo_bytes)
            written[CHILD_MAP_REL] = guard.write_verified_bytes(CHILD_MAP_REL, map_bytes)

        checks: dict[str, Any] = {}
        if verifier is not None:
            for rel, n, blob in ((PRIMARY_BUNDLE_REL, PRIMARY_POOL_N, primary_bytes),
                                 (GEO_BUNDLE_REL, GEO_POOL_N, geo_bytes)):
                verifier.verify_bundle(json.loads(blob.decode("utf-8")),
                                       expected_development_n=n, label=rel)
                checks[rel] = "verify_bundle=PASS"

        summary = {
            "event": "build_dual_locks",
            "status": "PASS",
            "written": written,
            "verify": checks,
            "pool_sources": data_audit,
            "primary": {"blocks_e3_gate": primary_meta["blocks_e3_gate"],
                        "selection": primary_report["selection"],
                        "base_fit_sha256": primary_report["base_fit_sha256"],
                        "shared_raw_oof_sha256": primary_report["shared_raw_oof_sha256"],
                        "replay_oof_sha256": primary_report["replay_oof_sha256"],
                        "children": [{k: child.get(k) for k in
                                      ("model_id", "status", "platt", "binary", "grey")}
                                     for child in primary_report["children"]]},
            "geo": {"blocks_e3_gate": geo_meta["blocks_e3_gate"],
                    "selection": geo_report["selection"],
                    "base_fit_sha256": geo_report["base_fit_sha256"],
                    "shared_raw_oof_sha256": geo_report["shared_raw_oof_sha256"],
                    "replay_oof_sha256": geo_report["replay_oof_sha256"],
                    "children": [{k: child.get(k) for k in
                                  ("model_id", "status", "platt", "binary", "grey")}
                                 for child in geo_report["children"]]},
        }
        print(json.dumps(summary, ensure_ascii=True))
        return EXIT_OK
    except BuildError as exc:
        print(json.dumps({"event": "build_dual_locks", "status": "REFUSED",
                          "reason_code": exc.reason_code, "detail": exc.detail[:200]},
                         ensure_ascii=True))
        return EXIT_REFUSE
    except core.NotEstimable as exc:
        print(json.dumps({"event": "build_dual_locks", "status": "REFUSED",
                          "reason_code": "not_estimable", "detail": str(exc)[:200]},
                         ensure_ascii=True))
        return EXIT_REFUSE
    except Exception as exc:  # noqa: BLE001 - never format a traceback: it would read denied sources
        print(json.dumps({"event": "build_dual_locks", "status": "FAILED",
                          "reason_code": type(exc).__name__, "detail": str(exc)[:300]},
                         ensure_ascii=True))
        return EXIT_FAIL


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="v2.2 dual inductive-lock builder")
    parser.add_argument("--execute", action="store_true",
                        help="guarded development build (bricks first)")
    parser.add_argument("--synthetic-self-test", action="store_true",
                        help="pure-synthetic self test only")
    parser.add_argument("--self-test-report", default=str(PROJECT_ROOT / SELF_TEST_REPORT_REL))
    args = parser.parse_args(argv)

    if args.synthetic_self_test:
        return run_synthetic_self_test(Path(args.self_test_report).resolve())
    if args.execute:
        return run_production()
    sys.stderr.write("script11c: choose --synthetic-self-test or --execute\n")
    return EXIT_NO_MODE


if __name__ == "__main__":
    raise SystemExit(main())
