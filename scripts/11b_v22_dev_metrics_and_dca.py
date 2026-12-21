#!/usr/bin/env python3
"""11b_v22_dev_metrics_and_dca.py — SAP v2.2 offline development metrics calculator.

Brick 3/6 of the v2.2 development pipeline (planner card P2). This script is a
pure OFFLINE summary calculator: it never reads raw expression matrices. It reads
the two development-only artifacts produced by brick 2 (`11a_v22_dev_loso_fit.py`):

  * results/v2.2/loso/outer_predictions_development_only.csv
  * results/v2.2/loso/inner_selection.csv

and writes the four exact SAP v2.1 §4.3 tables (mapped to v2.2 paths per SAP v2.2 §3):

  * results/v2.2/loso/outer_metrics.csv
  * results/v2.2/loso/outer_actions_aggregate.csv
  * results/v2.2/loso/ablation_metrics.csv
  * results/v2.2/loso/dca.csv

Math authority: `scripts/phase3_v22_core.py` (SHA-256 pinned by the task card). All
point estimates of AUROC (unclipped continuous `raw_ranking_score`), unique-score-block
AP, Brier, 10-bin ECE and calibration slope/CITL (on named probability `prob`) are
computed by direct reuse of that module's accepted functions. The 3x2 action tables
keep every reference-eligible row in N (unscoreable rows stay in `A` and are never
dropped). DCA follows SAP v2.2 §2: both locked policies use `Refer = H + A` and
`Defer = L`; `NB_policy = TP_refer/N - (FP_refer/N) * p_t/(1-p_t)`;
`NB_all = (n_tb/N) - (n_od/N) * p_t/(1-p_t)`; `NB_none = 0`; the locked primary column
is `net_reduction_per_100 = 100 * (NB_policy - NB_all) / (p_t/(1-p_t))`; the raw OD
count contrast is emitted separately under its exact v2.1 label. A three-way
`c_A = 0.5` sensitivity block is emitted with cost_assumption
`hypothetical_cA_0.5_sensitivity_not_primary`.

Uncertainty: within-study stratified bootstrap, B = 2000, seed = 20261203, resampling
TB and OD rows independently with replacement inside one study (stratum), preserving
observed class counts, recomputing each metric with locked actions/thresholds;
percentile 2.5/97.5 endpoints; intervals with fewer than 90% valid replicates are
`not_estimable`; every interval row carries
`uncertainty_scope = "within_study_not_cross_study"`. Proportions additionally carry
Wilson 95% and exact Clopper-Pearson 95% intervals per SAP v2.0 §6.

Modes
-----
Real mode (default): reads the two input CSVs and writes the four output CSVs to
--output-dir (default `results/v2.2/loso/`). No runtime file guard is installed in
real mode; real mode is only to be invoked under its own separate authorization card.

Synthetic self-test mode (`--synthetic-self-test`): builds a 3-fold x 7-arm synthetic
prediction table (zero real data) inside `tempfile.TemporaryDirectory()`, runs the
complete pipeline twice for byte-level determinism, asserts the full SAP/task-card
checklist (row/column completeness, no silent NaN, DCA<->3x2 exact reconciliation,
`NA: zero_denominator` edges, not_estimable arm retention, all-positive AP=1.0 with
AUROC not_estimable, vectorized-kernel == core-function equivalence, bootstrap speed,
guard trace with zero protected-path access), and writes the self-test receipt to
logs/v2.2/script11b_synthetic_selftest.json. A runtime file guard (audit hook) denies
any access to data/, manifests/, results/, E3 paths, dev_access.jsonl, gse/gsm paths,
network and subprocess, and any write outside the temp dir or the receipt path.

Red lines honoured by this file's self-test mode: no read of any real data/,
manifests/, results/ or logs/v2.2/dev_access.jsonl; E3 strictly off (no
results/v2.2/e3_amended/, no logs/v2.2/e3_amended_access_aggregate.jsonl); no touch of
<external-workspace>; no git operations; results/v2.2/loso/ is never written in self-test mode.

Usage (exact card command):
  python -I -B -X utf8 scripts/11b_v22_dev_metrics_and_dca.py --synthetic-self-test

Isolated-mode note: `-I` disables the user site-packages where this machine's scipy
1.18.0 lives. This module detects a missing scipy and explicitly appends the
documented user site directory back to sys.path (recorded in the self-test receipt as
`scipy_user_site_added`) so that the mandated import of `phase3_v22_core.py` works
under the exact card command.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
import site as _site_module
import sys
import tempfile
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True  # never create __pycache__ artifacts (write-scope hygiene)

_SCRIPT_PATH = Path(__file__).resolve()
_SCRIPT_DIR = _SCRIPT_PATH.parent
PROJECT_ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", _SCRIPT_DIR.parent))

# ---------------------------------------------------------------------------
# Isolated-mode scipy availability fix (documented in the module docstring).
# ---------------------------------------------------------------------------
SCIPY_USER_SITE_ADDED: str | None = None
try:
    if importlib.util.find_spec("scipy") is None:
        _user_site = _site_module.getusersitepackages()
        if _user_site and Path(_user_site).is_dir():
            sys.path.append(str(Path(_user_site)))
            SCIPY_USER_SITE_ADDED = str(Path(_user_site))
except Exception:  # pragma: no cover - defensive; find_spec should not fail
    pass

sys.path.insert(0, str(_SCRIPT_DIR))
import numpy as np
from scipy.special import expit as _expit
from scipy.stats import beta as _beta_dist
from scipy.stats import norm as _norm_dist

import phase3_v22_core as core  # read-only reuse; SHA-256 is asserted in self-test

# ---------------------------------------------------------------------------
# Constants (SAP v2.0 §6, v2.1 §3, v2.2 §2-§3 and planner card P2).
# ---------------------------------------------------------------------------
BOOT_B = 2000
BOOT_SEED = 20261203
UNCERTAINTY_SCOPE = "within_study_not_cross_study"
NOT_ESTIMABLE = "not_estimable"
NA_ZERO_DENOM = "NA: zero_denominator"
PRIMARY_MODEL_ID = "SS-Rank-L2-Platt"
TRANSDUCTIVE_MODEL_IDS = frozenset({"Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit"})
INDUCTIVE_MODEL_IDS = frozenset({"SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
                                 "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2"})
MODEL_ORDER = (PRIMARY_MODEL_ID, "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
               "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2",
               "Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
DCA_PT_GRID = tuple(i / 100.0 for i in range(5, 51))  # 0.05 .. 0.50, 46 points
GREY_COST = 0.5
Z_975 = 1.959963984540054  # scipy.stats.norm.ppf(0.975)
CORE_SHA256_EXPECTED_PREFIX = "498a242c"

PREDICTIONS_COLUMNS = (
    "fold_held_out", "gsm", "study_id", "site", "hiv_status", "y_true", "model_id",
    "arm_type", "model_status", "scoreable", "raw_ranking_score", "prob",
    "binary_action", "binary_reason", "greyzone_action", "greyzone_reason",
    "binary_threshold", "gz_t_low", "gz_t_high", "binary_policy_status",
    "greyzone_policy_status", "greyzone_failure_reasons", "universe_valid_n",
    "feature_valid_frac", "fold_lock_sha256",
)
INNER_REQUIRED_COLUMNS = ("fold_held_out", "model_id")

OUTER_METRICS_COLUMNS = (
    "fold_held_out", "stratum_type", "stratum", "model_id", "arm_type", "model_role",
    "deployment_scope", "model_status", "fold_lock_sha256",
    "n_total", "n_tb", "n_od", "scoreable_n", "scoreable_n_tb", "scoreable_n_od",
    "prob_valid_n", "pos_rate",
    "auroc", "auroc_status", "auroc_reason", "auroc_ci_low", "auroc_ci_high",
    "ap", "ap_status", "ap_reason", "ap_ci_low", "ap_ci_high",
    "brier", "brier_status", "brier_reason", "brier_ci_low", "brier_ci_high",
    "ece", "ece_status", "ece_reason", "ece_ci_low", "ece_ci_high",
    "calibration_slope", "calibration_slope_status", "calibration_slope_reason",
    "calibration_slope_ci_low", "calibration_slope_ci_high",
    "citl", "citl_status", "citl_reason", "citl_ci_low", "citl_ci_high",
    "n_boot_valid", "n_boot_valid_calibration", "boot_B", "boot_seed", "uncertainty_scope",
)

OUTER_ACTIONS_COLUMNS = (
    "fold_held_out", "stratum_type", "stratum", "model_id", "arm_type", "model_role",
    "deployment_scope", "model_status", "fold_lock_sha256", "policy_id", "policy_status",
    "greyzone_failure_reasons", "binary_threshold", "gz_t_low", "gz_t_high",
    "n_total", "n_tb", "n_od", "scoreable_n", "scoreable_n_tb", "scoreable_n_od",
    "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L",
    "sens_full", "sens_full_status", "sens_full_boot_ci_low", "sens_full_boot_ci_high",
    "spec_full", "spec_full_status", "spec_full_boot_ci_low", "spec_full_boot_ci_high",
    "refer_rate", "refer_rate_status", "refer_rate_boot_ci_low", "refer_rate_boot_ci_high",
    "abstain_rate", "abstain_rate_status", "abstain_rate_boot_ci_low", "abstain_rate_boot_ci_high",
    "decided_coverage", "decided_coverage_status", "decided_coverage_boot_ci_low", "decided_coverage_boot_ci_high",
    "ppv_h", "ppv_h_status", "npv_l", "npv_l_status",
    "sens_full_wilson_low", "sens_full_wilson_high",
    "spec_full_wilson_low", "spec_full_wilson_high",
    "refer_rate_wilson_low", "refer_rate_wilson_high",
    "abstain_rate_wilson_low", "abstain_rate_wilson_high",
    "decided_coverage_wilson_low", "decided_coverage_wilson_high",
    "ppv_h_wilson_low", "ppv_h_wilson_high", "npv_l_wilson_low", "npv_l_wilson_high",
    "sens_full_cp_low", "sens_full_cp_high", "spec_full_cp_low", "spec_full_cp_high",
    "refer_rate_cp_low", "refer_rate_cp_high", "abstain_rate_cp_low", "abstain_rate_cp_high",
    "decided_coverage_cp_low", "decided_coverage_cp_high",
    "ppv_h_cp_low", "ppv_h_cp_high", "npv_l_cp_low", "npv_l_cp_high",
    "decided_n", "decided_tb", "decided_od",
    "sens_decided", "sens_decided_status", "spec_decided", "spec_decided_status",
    "ppv_decided", "ppv_decided_status", "npv_decided", "npv_decided_status",
    "sens_decided_wilson_low", "sens_decided_wilson_high",
    "spec_decided_wilson_low", "spec_decided_wilson_high",
    "ppv_decided_wilson_low", "ppv_decided_wilson_high",
    "npv_decided_wilson_low", "npv_decided_wilson_high",
    "sens_decided_cp_low", "sens_decided_cp_high",
    "spec_decided_cp_low", "spec_decided_cp_high",
    "ppv_decided_cp_low", "ppv_decided_cp_high",
    "npv_decided_cp_low", "npv_decided_cp_high",
    "conditional_scope", "n_boot_valid", "boot_B", "boot_seed", "uncertainty_scope",
)

ABLATION_COLUMNS = (
    "fold_held_out", "model_id", "arm_type", "model_role", "deployment_scope", "model_status",
    "reference_model_id", "fold_lock_sha256_primary", "fold_lock_sha256_comparator",
    "paired_n", "paired_n_tb", "paired_n_od",
    "primary_scoreable_n", "primary_scoreable_n_tb", "primary_scoreable_n_od",
    "comparator_scoreable_n", "comparator_scoreable_n_tb", "comparator_scoreable_n_od",
    "delta_definition",
    "auroc_primary_on_intersection", "auroc_comparator_on_intersection",
    "delta_auroc", "delta_auroc_status", "delta_auroc_reason",
    "delta_auroc_ci_low", "delta_auroc_ci_high", "n_boot_valid_delta_auroc",
    "brier_primary_on_intersection", "brier_comparator_on_intersection",
    "delta_brier", "delta_brier_status", "delta_brier_reason",
    "delta_brier_ci_low", "delta_brier_ci_high", "n_boot_valid_delta_brier",
    "boot_B", "boot_seed", "uncertainty_scope",
)

DCA_COLUMNS = (
    "fold_held_out", "model_id", "arm_type", "model_role", "deployment_scope", "model_status",
    "fold_lock_sha256", "policy_id", "policy_status", "cost_assumption", "cost_label",
    "p_t", "n_total", "n_tb", "n_od",
    "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L", "tp_refer", "fp_refer",
    "nb_policy", "nb_all", "nb_none", "net_reduction_per_100", "raw_od_referrals_spared_per_100",
    "nb_policy_boot_ci_low", "nb_policy_boot_ci_high",
    "net_reduction_per_100_boot_ci_low", "net_reduction_per_100_boot_ci_high",
    "n_boot_valid", "boot_B", "boot_seed", "uncertainty_scope", "reconciliation",
)

TABLE_FILENAMES = {
    "outer_metrics": "outer_metrics.csv",
    "outer_actions_aggregate": "outer_actions_aggregate.csv",
    "ablation_metrics": "ablation_metrics.csv",
    "dca": "dca.csv",
}


class DataIntegrityError(ValueError):
    """Raised when the input prediction table violates the locked schema/rules."""


# ---------------------------------------------------------------------------
# Small formatting / statistics helpers.
# ---------------------------------------------------------------------------

def fmt(x: Any) -> str:
    """Deterministic cell formatting. Floats -> '.12g'; markers pass through."""
    if isinstance(x, str):
        return x
    if x is None:
        return ""
    v = float(x)
    if not math.isfinite(v):
        raise ValueError(f"nonfinite_value_leak:{v}")
    if v == 0.0:
        v = 0.0  # normalize -0.0
    return format(v, ".12g")


def fmt_ci(pair: tuple[Any, Any]) -> tuple[str, str]:
    return fmt(pair[0]), fmt(pair[1])


def sha256_of_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def join_distinct(values: list[str]) -> str:
    seen: list[str] = []
    for v in values:
        if v and v not in seen:
            seen.append(v)
    return "|".join(seen)


def wilson_interval(x: int, n: int) -> tuple[str, str]:
    if n <= 0 or x < 0 or x > n:
        return NA_ZERO_DENOM, NA_ZERO_DENOM
    p = x / n
    denom = 1.0 + Z_975 * Z_975 / n
    centre = p + Z_975 * Z_975 / (2.0 * n)
    half = Z_975 * math.sqrt(p * (1.0 - p) / n + Z_975 * Z_975 / (4.0 * n * n))
    return fmt((centre - half) / denom), fmt((centre + half) / denom)


def clopper_pearson_interval(x: int, n: int) -> tuple[str, str]:
    if n <= 0 or x < 0 or x > n:
        return NA_ZERO_DENOM, NA_ZERO_DENOM
    lo = 0.0 if x == 0 else float(_beta_dist.ppf(0.025, x, n - x + 1))
    hi = 1.0 if x == n else float(_beta_dist.ppf(0.975, x + 1, n - x))
    return fmt(lo), fmt(hi)


def percentile_ci(values: np.ndarray, b_total: int) -> tuple[str, str, int, str]:
    """Percentile 2.5/97.5 on valid replicates with the SAP v2.0 §6 90% rule."""
    finite = values[np.isfinite(values)]
    n_valid = int(finite.size)
    if n_valid * 10 < 9 * b_total:
        return NOT_ESTIMABLE, NOT_ESTIMABLE, n_valid, "bootstrap_valid_below_90pct"
    lo, hi = np.percentile(finite, (2.5, 97.5))
    return fmt(float(lo)), fmt(float(hi)), n_valid, ""


def stratified_indices(n_pos: int, n_neg: int, b: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    pos_idx = rng.integers(0, n_pos, size=(b, n_pos)) if n_pos else np.zeros((b, 0), dtype=np.int64)
    neg_idx = rng.integers(0, n_neg, size=(b, n_neg)) if n_neg else np.zeros((b, 0), dtype=np.int64)
    return pos_idx, neg_idx


def model_role_of(model_id: str) -> str:
    if model_id == PRIMARY_MODEL_ID:
        return "primary"
    if model_id in INDUCTIVE_MODEL_IDS:
        return "inductive_comparator"
    if model_id in TRANSDUCTIVE_MODEL_IDS:
        return "transductive_audit"
    return "unclassified"


def deployment_scope_of(model_id: str) -> str:
    role = model_role_of(model_id)
    return {
        "primary": "primary_development_model",
        "inductive_comparator": "inductive_development_comparator",
        "transductive_audit": "transductive_development_audit_not_deployable",
        "unclassified": "unclassified_development_arm",
    }[role]


# ---------------------------------------------------------------------------
# Vectorized within-study stratified bootstrap kernels.
# Point estimates always come from phase3_v22_core; these kernels only produce
# replicate distributions and are asserted against the core functions in the
# synthetic self-test.
# ---------------------------------------------------------------------------

def batch_average_ranks(x: np.ndarray) -> np.ndarray:
    """Row-wise ascending midpoint (average-tie) ranks, 1-based. x: (B, n)."""
    b, n = x.shape
    order = np.argsort(x, axis=1, kind="stable")
    xs = np.take_along_axis(x, order, axis=1)
    ar = np.arange(n)
    new_block = np.ones((b, n), dtype=bool)
    if n > 1:
        new_block[:, 1:] = xs[:, 1:] != xs[:, :-1]
    starts = np.maximum.accumulate(np.where(new_block, ar, -1), axis=1)
    last = np.ones((b, n), dtype=bool)
    if n > 1:
        last[:, :-1] = new_block[:, 1:]
    ends = np.minimum.accumulate(np.where(last, ar, n)[:, ::-1], axis=1)[:, ::-1]
    avg_sorted = (starts.astype(np.float64) + ends) / 2.0 + 1.0
    ranks = np.empty_like(x)
    np.put_along_axis(ranks, order, avg_sorted, axis=1)
    return ranks


def batch_auroc(pos_scores: np.ndarray, neg_scores: np.ndarray) -> np.ndarray:
    """pos_scores: (B, P) gathered TB scores; neg_scores: (B, Q) gathered OD scores."""
    p_n = pos_scores.shape[1]
    q_n = neg_scores.shape[1]
    x = np.concatenate((pos_scores, neg_scores), axis=1)
    ranks = batch_average_ranks(x)
    return (ranks[:, :p_n].sum(axis=1) - p_n * (p_n + 1) / 2.0) / float(p_n * q_n)


def batch_ap(pos_scores: np.ndarray, neg_scores: np.ndarray) -> np.ndarray:
    """Unique-descending-score-block average precision per replicate (SAP v2.1 §3.1)."""
    p_n = pos_scores.shape[1]
    x = np.concatenate((pos_scores, neg_scores), axis=1)
    b, n = x.shape
    order = np.argsort(-x, axis=1, kind="stable")
    xs = np.take_along_axis(x, order, axis=1)
    y_const = np.concatenate((np.ones(p_n), np.zeros(n - p_n)))
    y_desc = np.take_along_axis(np.broadcast_to(y_const, x.shape), order, axis=1)
    ctp = np.cumsum(y_desc, axis=1)
    ar = np.arange(n)
    new_block = np.ones((b, n), dtype=bool)
    if n > 1:
        new_block[:, 1:] = xs[:, 1:] != xs[:, :-1]
    starts = np.maximum.accumulate(np.where(new_block, ar, -1), axis=1)
    last = np.ones((b, n), dtype=bool)
    if n > 1:
        last[:, :-1] = new_block[:, 1:]
    prev_start = np.where(starts > 0, np.take_along_axis(ctp, np.maximum(starts - 1, 0), axis=1), 0.0)
    block_tp = ctp - prev_start
    precision = ctp / (ar + 1.0)
    contrib = np.where(last, block_tp * precision, 0.0)
    return contrib.sum(axis=1) / float(p_n)


def batch_brier(pos_prob: np.ndarray, neg_prob: np.ndarray) -> np.ndarray:
    p_n = pos_prob.shape[1]
    q_n = neg_prob.shape[1]
    return (np.sum((pos_prob - 1.0) ** 2, axis=1) + np.sum(neg_prob ** 2, axis=1)) / float(p_n + q_n)


def batch_ece(pos_prob: np.ndarray, neg_prob: np.ndarray) -> np.ndarray:
    """Ten equal-width bins; empty bins omitted; n_b/N weighted |mean_conf - mean_y|."""
    x = np.concatenate((pos_prob, neg_prob), axis=1)
    b, n = x.shape
    y_const = np.concatenate((np.ones(pos_prob.shape[1]), np.zeros(neg_prob.shape[1])))
    yb = np.broadcast_to(y_const, x.shape)
    ece = np.zeros(b)
    for k in range(10):
        lo = k / 10.0
        hi = (k + 1) / 10.0
        m = (x >= lo) & ((x < hi) if k < 9 else (x <= 1.0))
        cnt = m.sum(axis=1)
        safe = np.maximum(cnt, 1)
        sp = np.where(m, x, 0.0).sum(axis=1)
        sy = np.where(m, yb, 0.0).sum(axis=1)
        diff = np.abs(sp / safe - sy / safe)
        ece += np.where(cnt > 0, (cnt / n) * diff, 0.0)
    return ece


def batch_calibration(pos_prob: np.ndarray, neg_prob: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """Vectorized calibration slope (MLE, y ~ a + b*logit(p)) and CITL (b fixed 1).

    Mirrors core.calibration_slope_citl semantics: constant-prediction, separation,
    singular Hessian, failed line search and nonconvergence make a replicate
    invalid; CITL is solved to the within-class-preserving target count.
    Returns (slope, citl, valid_mask, reasons_for_invalid).
    """
    b_size = pos_prob.shape[0]
    p_n = pos_prob.shape[1]
    q_n = neg_prob.shape[1]
    pp = np.concatenate((pos_prob, neg_prob), axis=1)
    n = pp.shape[1]
    clipped = np.clip(pp, 1e-6, 1.0 - 1e-6)
    z = np.log(clipped) - np.log1p(-clipped)
    slope = np.full(b_size, np.nan)
    citl = np.full(b_size, np.nan)
    valid = np.ones(b_size, dtype=bool)
    reasons: list[str] = []

    zpos = z[:, :p_n]
    zneg = z[:, p_n:]
    bad_const = ~(z.max(axis=1) > z.min(axis=1))
    valid &= ~bad_const
    if bad_const.any():
        reasons.append(f"calibration_constant_probability:{int(bad_const.sum())}")
    if p_n and q_n:
        sep = (zpos.max(axis=1) <= zneg.min(axis=1)) | (zneg.max(axis=1) <= zpos.min(axis=1))
    else:
        sep = np.ones(b_size, dtype=bool)
    valid &= ~sep
    if sep.any():
        reasons.append(f"calibration_separation_or_single_class:{int(sep.sum())}")

    act = np.flatnonzero(valid)
    if act.size:
        z_a = z[act]
        y_const = np.concatenate((np.ones(p_n), np.zeros(q_n)))
        yb = np.broadcast_to(y_const, z_a.shape)
        beta = np.zeros((act.size, 2))
        finished = np.zeros(act.size, dtype=bool)
        exhausted = True
        for _iteration in range(100):
            live = np.flatnonzero(~finished)
            if live.size == 0:
                exhausted = False
                break
            zl = z_a[live]
            yl = yb[live]
            eta = beta[live, 0:1] + beta[live, 1:2] * zl
            mu = _expit(eta)
            g0 = (mu - yl).sum(axis=1)
            g1 = ((mu - yl) * zl).sum(axis=1)
            conv = (np.abs(g0) < 1e-9) & (np.abs(g1) < 1e-9)
            finished[live[conv]] = True
            live = live[~conv]
            if live.size == 0:
                exhausted = False
                break
            zl = z_a[live]
            yl = yb[live]
            eta = beta[live, 0:1] + beta[live, 1:2] * zl
            mu = _expit(eta)
            w = mu * (1.0 - mu)
            h11 = w.sum(axis=1)
            h12 = (w * zl).sum(axis=1)
            h22 = (w * zl * zl).sum(axis=1)
            det = h11 * h22 - h12 * h12
            ok = det > 1e-18
            if not ok.all():
                bad_rows = live[~ok]
                valid[act[bad_rows]] = False
                reasons.append(f"calibration_slope_singular_or_separated:{int(bad_rows.size)}")
                finished[bad_rows] = True
                live = live[ok]
                if live.size == 0:
                    break
                zl = z_a[live]
                yl = yb[live]
                eta = beta[live, 0:1] + beta[live, 1:2] * zl
                mu = _expit(eta)
                w = mu * (1.0 - mu)
                h11 = w.sum(axis=1)
                h12 = (w * zl).sum(axis=1)
                h22 = (w * zl * zl).sum(axis=1)
                det = h11 * h22 - h12 * h12
            g0l = (mu - yl).sum(axis=1)
            g1l = ((mu - yl) * zl).sum(axis=1)
            step0 = (h22 * g0l - h12 * g1l) / det
            step1 = (h11 * g1l - h12 * g0l) / det
            obj = (np.logaddexp(0.0, eta) - yl * eta).sum(axis=1)
            directional = g0l * step0 + g1l * step1
            frac = np.ones(live.size)
            chosen0 = np.empty(live.size)
            chosen1 = np.empty(live.size)
            done = np.zeros(live.size, dtype=bool)
            for _trial in range(61):
                pend = np.flatnonzero(~done)
                if pend.size == 0:
                    break
                cand0 = beta[live[pend], 0] - frac[pend] * step0[pend]
                cand1 = beta[live[pend], 1] - frac[pend] * step1[pend]
                eta_c = cand0[:, None] + cand1[:, None] * zl[pend]
                obj_c = (np.logaddexp(0.0, eta_c) - yl[pend] * eta_c).sum(axis=1)
                acc = obj_c <= obj[pend] - 1e-4 * frac[pend] * directional[pend]
                chosen0[pend[acc]] = cand0[acc]
                chosen1[pend[acc]] = cand1[acc]
                done[pend[acc]] = True
                frac[pend[~acc]] *= 0.5
            failed = live[~done]
            if failed.size:
                valid[act[failed]] = False
                reasons.append(f"calibration_slope_linesearch_failed:{int(failed.size)}")
                finished[failed] = True
            upd = live[done]
            if upd.size:
                beta[upd, 0] = chosen0[done]
                beta[upd, 1] = chosen1[done]
        if exhausted:
            # final tolerance check mirrors core's post-loop < 1e-8 rule
            stale = np.flatnonzero(~finished)
            if stale.size:
                eta_s = beta[stale, 0:1] + beta[stale, 1:2] * z_a[stale]
                mu_s = _expit(eta_s)
                g0s = (mu_s - yb[stale]).sum(axis=1)
                g1s = ((mu_s - yb[stale]) * z_a[stale]).sum(axis=1)
                conv_s = (np.abs(g0s) < 1e-8) & (np.abs(g1s) < 1e-8)
                bad = stale[~conv_s]
                if bad.size:
                    valid[act[bad]] = False
                    reasons.append(f"calibration_slope_nonconvergence_or_separation:{int(bad.size)}")
                finished[stale] = True
        ok_rows = act[valid[act]]
        if ok_rows.size:
            # beta rows correspond to act positions; invalid rows are masked below
            slope[act] = beta[:, 1]
            citl_target = float(p_n)
            zc = z[act]
            c = np.log(citl_target / float(q_n)) - zc.mean(axis=1) if q_n else np.zeros(act.size)
            c = np.clip(c, -60.0, 60.0)
            for _newton in range(100):
                mu_c = _expit(c[:, None] + zc)
                s = mu_c.sum(axis=1)
                d = (mu_c * (1.0 - mu_c)).sum(axis=1)
                if np.all(np.abs(s - citl_target) <= 1e-10 * max(1.0, n)):
                    break
                step = (s - citl_target) / np.maximum(d, 1e-300)
                c = np.clip(c - step, -60.0, 60.0)
            mu_c = _expit(c[:, None] + zc)
            s = mu_c.sum(axis=1)
            unresolved = np.abs(s - citl_target) > 1e-10 * max(1.0, n)
            if unresolved.any():
                lo_b = np.full(act.size, -60.0)
                hi_b = np.full(act.size, 60.0)
                for _bisect in range(100):
                    mid = (lo_b + hi_b) / 2.0
                    sm = _expit(mid[:, None] + zc).sum(axis=1)
                    go_low = sm < citl_target
                    lo_b = np.where(go_low, mid, lo_b)
                    hi_b = np.where(go_low, hi_b, mid)
                c = (lo_b + hi_b) / 2.0
                sm = _expit(c[:, None] + zc).sum(axis=1)
                unresolved = np.abs(sm - citl_target) > 1e-6 * max(1.0, n)
                if unresolved.any():
                    valid[act[unresolved]] = False
                    reasons.append(f"calibration_citl_nonfinite:{int(unresolved.sum())}")
            citl[act] = c
    # invalid rows keep NaN; valid mask returned for percentile filtering
    slope_out = np.where(valid, slope, np.nan)
    citl_out = np.where(valid, citl, np.nan)
    return slope_out, citl_out, valid, reasons


def batch_action_counts(pos_idx: np.ndarray, neg_idx: np.ndarray,
                        tb_act: np.ndarray, od_act: np.ndarray) -> dict[str, np.ndarray]:
    """Per-replicate 3x2 counts with locked action assignments (SAP v2.0 §6/§7.1)."""
    out: dict[str, np.ndarray] = {}
    for prefix, idx, act in (("tb", pos_idx, tb_act), ("od", neg_idx, od_act)):
        for letter in ("H", "A", "L"):
            ind = (act == letter)[idx]
            out[f"{prefix}_{letter}"] = ind.sum(axis=1)
    return out


# ---------------------------------------------------------------------------
# Input loading and integrity validation.
# ---------------------------------------------------------------------------

def _parse_bool(cell: str, row_no: int, column: str) -> bool:
    token = cell.strip().casefold()
    if token in ("true", "t", "1", "yes"):
        return True
    if token in ("false", "f", "0", "no"):
        return False
    raise DataIntegrityError(f"INPUT_INTEGRITY: row {row_no}: column {column}: cannot parse scoreable value {cell!r}")


def _parse_float_or_none(cell: str, row_no: int, column: str) -> float | None:
    token = cell.strip()
    if token == "":
        return None
    try:
        v = float(token)
    except ValueError:
        raise DataIntegrityError(f"INPUT_INTEGRITY: row {row_no}: column {column}: cannot parse float {cell!r}")
    if not math.isfinite(v):
        raise DataIntegrityError(f"INPUT_INTEGRITY: row {row_no}: column {column}: nonfinite value {cell!r}")
    return v


def load_predictions(path: Path, warnings: list[str]) -> list[dict[str, Any]]:
    if not path.is_file():
        raise DataIntegrityError(f"INPUT_INTEGRITY: predictions file missing: {path}")
    with open(path, "r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        header = [h.strip() for h in (reader.fieldnames or [])]
        missing = [c for c in PREDICTIONS_COLUMNS if c not in header]
        if missing:
            raise DataIntegrityError(f"INPUT_INTEGRITY: {path}: missing required columns: {missing}")
        rows: list[dict[str, Any]] = []
        for row_no, raw in enumerate(reader, start=2):
            g = lambda c: (raw.get(c) or "").strip()
            y_cell = g("y_true")
            if y_cell not in ("0", "1"):
                raise DataIntegrityError(f"INPUT_INTEGRITY: row {row_no}: y_true must be 0/1, got {y_cell!r}")
            scoreable = _parse_bool(g("scoreable"), row_no, "scoreable")
            bact = g("binary_action")
            gact = g("greyzone_action")
            if bact not in ("H", "A", "L") or gact not in ("H", "A", "L"):
                raise DataIntegrityError(
                    f"INPUT_INTEGRITY: row {row_no}: actions must be H/A/L, got binary={bact!r} grey={gact!r}")
            if not scoreable and (bact != "A" or gact != "A"):
                raise DataIntegrityError(
                    f"INPUT_INTEGRITY: row {row_no}: unscoreable row must map to A/A (SAP v2.0 §5.1/§5.2)")
            raw_score = _parse_float_or_none(g("raw_ranking_score"), row_no, "raw_ranking_score")
            prob = _parse_float_or_none(g("prob"), row_no, "prob")
            if scoreable and raw_score is None:
                raise DataIntegrityError(
                    f"INPUT_INTEGRITY: row {row_no}: scoreable row lacks raw_ranking_score")
            if scoreable and prob is None:
                warnings.append(f"row {row_no}: scoreable row lacks prob; probability metrics limited to prob-valid subset")
            rows.append({
                "row_no": row_no,
                "fold_held_out": g("fold_held_out"),
                "gsm": g("gsm"),
                "study_id": g("study_id"),
                "site": g("site"),
                "hiv_status": g("hiv_status"),
                "y_true": int(y_cell),
                "model_id": g("model_id"),
                "arm_type": g("arm_type"),
                "model_status": g("model_status"),
                "scoreable": scoreable,
                "raw": raw_score,
                "prob": prob,
                "binary_action": bact,
                "binary_reason": g("binary_reason"),
                "greyzone_action": gact,
                "greyzone_reason": g("greyzone_reason"),
                "binary_threshold": g("binary_threshold"),
                "gz_t_low": g("gz_t_low"),
                "gz_t_high": g("gz_t_high"),
                "binary_policy_status": g("binary_policy_status"),
                "greyzone_policy_status": g("greyzone_policy_status"),
                "greyzone_failure_reasons": g("greyzone_failure_reasons"),
                "universe_valid_n": g("universe_valid_n"),
                "feature_valid_frac": g("feature_valid_frac"),
                "fold_lock_sha256": g("fold_lock_sha256"),
            })
    if not rows:
        raise DataIntegrityError(f"INPUT_INTEGRITY: {path}: empty predictions table")

    # Integrity gate: study_id must equal fold_held_out (outer predictions are held-out rows).
    mism = [r["row_no"] for r in rows if r["study_id"] != r["fold_held_out"]]
    if mism:
        raise DataIntegrityError(
            f"INPUT_INTEGRITY: {len(mism)} rows have study_id != fold_held_out (first row numbers {mism[:5]})")

    # Integrity gate: (fold, model, gsm) uniqueness.
    seen: set[tuple[str, str, str]] = set()
    for r in rows:
        key = (r["fold_held_out"], r["model_id"], r["gsm"])
        if key in seen:
            raise DataIntegrityError(f"INPUT_INTEGRITY: duplicate (fold, model, gsm) at row {r['row_no']}: {key}")
        seen.add(key)

    # Integrity gate: within each fold, the gsm set must be identical across models.
    by_fold_model: dict[tuple[str, str], set[str]] = {}
    for r in rows:
        by_fold_model.setdefault((r["fold_held_out"], r["model_id"]), set()).add(r["gsm"])
    folds = sorted({r["fold_held_out"] for r in rows})
    for fold in folds:
        models_in_fold = sorted(m for (f, m) in by_fold_model if f == fold)
        if not models_in_fold:
            continue
        reference = by_fold_model[(fold, models_in_fold[0])]
        for m in models_in_fold[1:]:
            other = by_fold_model[(fold, m)]
            if other != reference:
                raise DataIntegrityError(
                    f"INPUT_INTEGRITY: fold {fold}: model {m} gsm set differs from {models_in_fold[0]} "
                    f"(missing {sorted(reference - other)[:3]}, extra {sorted(other - reference)[:3]}); "
                    "all reference-eligible rows must be present for every arm (SAP v2.1 §3.1)")
    return rows


def load_inner_selection(path: Path, pred_rows: list[dict[str, Any]], warnings: list[str]) -> dict[str, Any]:
    if not path.is_file():
        raise DataIntegrityError(f"INPUT_INTEGRITY: inner selection file missing: {path}")
    with open(path, "r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        header = [h.strip() for h in (reader.fieldnames or [])]
        missing = [c for c in INNER_REQUIRED_COLUMNS if c not in header]
        if missing:
            raise DataIntegrityError(f"INPUT_INTEGRITY: {path}: missing required columns: {missing}")
        pairs: set[tuple[str, str]] = set()
        n_rows = 0
        for raw in reader:
            n_rows += 1
            pairs.add(((raw.get("fold_held_out") or "").strip(), (raw.get("model_id") or "").strip()))
    pred_pairs = {(r["fold_held_out"], r["model_id"]) for r in pred_rows}
    missing_pairs = sorted(pred_pairs - pairs)
    if missing_pairs:
        warnings.append(
            f"inner_selection.csv does not cover {len(missing_pairs)} (fold, model) pair(s) present in predictions: "
            f"{missing_pairs[:5]}")
    return {"rows": n_rows, "covered_pairs": len(pred_pairs & pairs),
            "missing_pairs": len(missing_pairs), "missing_pair_list": missing_pairs[:10]}


# ---------------------------------------------------------------------------
# Table computation.
# ---------------------------------------------------------------------------

def _metric_point(fn, *args) -> tuple[str, str, str]:
    try:
        return fmt(fn(*args)), "estimable", ""
    except core.NotEstimable as exc:
        return NOT_ESTIMABLE, NOT_ESTIMABLE, str(exc)
    except ValueError as exc:  # core guards (e.g. invalid shapes) — surface, never fabricate
        return NOT_ESTIMABLE, NOT_ESTIMABLE, f"core_rejection:{exc}"


def _group_arrays(sub: list[dict[str, Any]]) -> dict[str, Any]:
    y = np.array([r["y_true"] for r in sub], dtype=np.int8)
    sc = np.array([r["scoreable"] for r in sub], dtype=bool)
    raw = np.array([r["raw"] if r["raw"] is not None else np.nan for r in sub], dtype=np.float64)
    prob = np.array([r["prob"] if r["prob"] is not None else np.nan for r in sub], dtype=np.float64)
    bact = np.array([r["binary_action"] for r in sub], dtype="<U1")
    gact = np.array([r["greyzone_action"] for r in sub], dtype="<U1")
    return {"y": y, "sc": sc, "raw": raw, "prob": prob, "bact": bact, "gact": gact}


def _strata_for_fold(rows: list[dict[str, Any]], fold: str) -> list[tuple[str, str, list[int]]]:
    """(stratum_type, stratum, row_indexes). Kaforou site/HIV subgroups only (card)."""
    idx_fold = [i for i, r in enumerate(rows) if r["fold_held_out"] == fold]
    strata: list[tuple[str, str, list[int]]] = [("study_overall", "overall", idx_fold)]
    if "kaforou" in fold.casefold():
        sites = sorted({rows[i]["site"] for i in idx_fold if rows[i]["site"]})
        for s in sites:
            strata.append(("kaforou_site", s, [i for i in idx_fold if rows[i]["site"] == s]))
        hivs = sorted({rows[i]["hiv_status"] for i in idx_fold if rows[i]["hiv_status"]})
        for h in hivs:
            strata.append(("kaforou_hiv", h, [i for i in idx_fold if rows[i]["hiv_status"] == h]))
    return strata


def compute_metrics_row(fold: str, stratum_type: str, stratum: str, model_id: str,
                        sub: list[dict[str, Any]], timing: dict[str, float]) -> dict[str, str]:
    t0 = time.perf_counter()
    arr = _group_arrays(sub)
    y = arr["y"]
    raw = arr["raw"]
    prob = arr["prob"]
    n_total = len(sub)
    n_tb = int((y == 1).sum())
    n_od = int((y == 0).sum())
    sc_mask = arr["sc"] & np.isfinite(raw)
    pv_mask = arr["sc"] & np.isfinite(prob)
    sc_n = int(sc_mask.sum())
    sc_tb = int((sc_mask & (y == 1)).sum())
    sc_od = sc_n - sc_tb
    pv_n = int(pv_mask.sum())
    pos_rate = fmt(sc_tb / sc_n) if sc_n else NA_ZERO_DENOM

    s_sc = raw[sc_mask]
    y_sc = y[sc_mask]
    auroc, auroc_status, auroc_reason = _metric_point(core.ranking_auc, s_sc, y_sc)
    ap, ap_status, ap_reason = _metric_point(core.average_precision_tie_blocks, s_sc, y_sc.astype(np.int8))
    p_pv = prob[pv_mask]
    y_pv = y[pv_mask]
    brier, brier_status, brier_reason = _metric_point(core.brier_score, p_pv, y_pv.astype(np.float64))
    ece, ece_status, ece_reason = _metric_point(core.ece_10, p_pv, y_pv.astype(np.float64))
    slope_v, citl_v = None, None
    slope_status = slope_reason = citl_status = citl_reason = ""
    try:
        slope_v, citl_v = core.calibration_slope_citl(p_pv, y_pv.astype(np.float64))
        slope_status = citl_status = "estimable"
    except core.NotEstimable as exc:
        slope_status = citl_status = NOT_ESTIMABLE
        slope_reason = citl_reason = str(exc)
    except ValueError as exc:
        slope_status = citl_status = NOT_ESTIMABLE
        slope_reason = citl_reason = f"core_rejection:{exc}"

    # ---- bootstrap ----
    n_boot_valid = 0
    boot_notes = ""
    if sc_n and auroc_status == "estimable":
        s_pos = raw[sc_mask & (y == 1)]
        s_neg = raw[sc_mask & (y == 0)]
        pos_idx, neg_idx = stratified_indices(len(s_pos), len(s_neg), BOOT_B, BOOT_SEED)
        auroc_lo, auroc_hi, nv, note = percentile_ci(batch_auroc(s_pos[pos_idx], s_neg[neg_idx]), BOOT_B)
        n_boot_valid = nv
        if note:
            boot_notes = note
    else:
        auroc_lo = auroc_hi = NOT_ESTIMABLE
    if sc_n and ap_status == "estimable":
        s_pos = raw[sc_mask & (y == 1)]
        s_neg = raw[sc_mask & (y == 0)]
        pos_idx, neg_idx = stratified_indices(len(s_pos), len(s_neg), BOOT_B, BOOT_SEED)
        ap_lo, ap_hi, nv, note = percentile_ci(batch_ap(s_pos[pos_idx], s_neg[neg_idx]), BOOT_B)
        if not n_boot_valid:
            n_boot_valid = nv
        if note and not boot_notes:
            boot_notes = note
    else:
        ap_lo = ap_hi = NOT_ESTIMABLE
    if pv_n and brier_status == "estimable":
        p_pos = prob[pv_mask & (y == 1)]
        p_neg = prob[pv_mask & (y == 0)]
        pos_idx, neg_idx = stratified_indices(len(p_pos), len(p_neg), BOOT_B, BOOT_SEED)
        brier_lo, brier_hi, nv, note = percentile_ci(batch_brier(p_pos[pos_idx], p_neg[neg_idx]), BOOT_B)
        if not n_boot_valid:
            n_boot_valid = nv
        if note and not boot_notes:
            boot_notes = note
    else:
        brier_lo = brier_hi = NOT_ESTIMABLE
    if pv_n and ece_status == "estimable":
        p_pos = prob[pv_mask & (y == 1)]
        p_neg = prob[pv_mask & (y == 0)]
        pos_idx, neg_idx = stratified_indices(len(p_pos), len(p_neg), BOOT_B, BOOT_SEED)
        ece_lo, ece_hi, nv, note = percentile_ci(batch_ece(p_pos[pos_idx], p_neg[neg_idx]), BOOT_B)
        if not n_boot_valid:
            n_boot_valid = nv
        if note and not boot_notes:
            boot_notes = note
    else:
        ece_lo = ece_hi = NOT_ESTIMABLE
    n_boot_valid_cal = 0
    if pv_n and slope_status == "estimable":
        p_pos = prob[pv_mask & (y == 1)]
        p_neg = prob[pv_mask & (y == 0)]
        pos_idx, neg_idx = stratified_indices(len(p_pos), len(p_neg), BOOT_B, BOOT_SEED)
        slopes, citls, valid_mask, _reasons = batch_calibration(p_pos[pos_idx], p_neg[neg_idx])
        slope_lo, slope_hi, n_boot_valid_cal, note = percentile_ci(slopes, BOOT_B)
        citl_lo, citl_hi, nv2, note2 = percentile_ci(citls, BOOT_B)
        if note and not boot_notes:
            boot_notes = note
        if note2 and not boot_notes:
            boot_notes = note2
    else:
        slope_lo = slope_hi = citl_lo = citl_hi = NOT_ESTIMABLE
        if slope_status != "estimable":
            slope_reason = slope_reason or (boot_notes or "point_not_estimable")
            citl_reason = citl_reason or (boot_notes or "point_not_estimable")

    model_row = sub[0]
    timing["metrics_boot"] = timing.get("metrics_boot", 0.0) + (time.perf_counter() - t0)
    return {
        "fold_held_out": fold, "stratum_type": stratum_type, "stratum": stratum,
        "model_id": model_id, "arm_type": model_row["arm_type"],
        "model_role": model_role_of(model_id),
        "deployment_scope": deployment_scope_of(model_id),
        "model_status": join_distinct([r["model_status"] for r in sub]),
        "fold_lock_sha256": join_distinct([r["fold_lock_sha256"] for r in sub]),
        "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
        "scoreable_n": str(sc_n), "scoreable_n_tb": str(sc_tb), "scoreable_n_od": str(sc_od),
        "prob_valid_n": str(pv_n), "pos_rate": pos_rate,
        "auroc": auroc, "auroc_status": auroc_status, "auroc_reason": auroc_reason,
        "auroc_ci_low": auroc_lo, "auroc_ci_high": auroc_hi,
        "ap": ap, "ap_status": ap_status, "ap_reason": ap_reason,
        "ap_ci_low": ap_lo, "ap_ci_high": ap_hi,
        "brier": brier, "brier_status": brier_status, "brier_reason": brier_reason,
        "brier_ci_low": brier_lo, "brier_ci_high": brier_hi,
        "ece": ece, "ece_status": ece_status, "ece_reason": ece_reason,
        "ece_ci_low": ece_lo, "ece_ci_high": ece_hi,
        "calibration_slope": fmt(slope_v) if slope_v is not None else NOT_ESTIMABLE,
        "calibration_slope_status": slope_status,
        "calibration_slope_reason": slope_reason,
        "calibration_slope_ci_low": slope_lo, "calibration_slope_ci_high": slope_hi,
        "citl": fmt(citl_v) if citl_v is not None else NOT_ESTIMABLE,
        "citl_status": citl_status, "citl_reason": citl_reason,
        "citl_ci_low": citl_lo, "citl_ci_high": citl_hi,
        "n_boot_valid": str(n_boot_valid),
        "n_boot_valid_calibration": str(n_boot_valid_cal),
        "boot_B": str(BOOT_B), "boot_seed": str(BOOT_SEED),
        "uncertainty_scope": UNCERTAINTY_SCOPE,
    }


def compute_actions_rows(fold: str, stratum_type: str, stratum: str, model_id: str,
                         sub: list[dict[str, Any]], timing: dict[str, float]) -> list[dict[str, str]]:
    t0 = time.perf_counter()
    arr = _group_arrays(sub)
    y = arr["y"]
    n_total = len(sub)
    n_tb = int((y == 1).sum())
    n_od = int((y == 0).sum())
    sc = arr["sc"]
    sc_n = int(sc.sum())
    sc_tb = int((sc & (y == 1)).sum())
    sc_od = sc_n - sc_tb
    tb_rows = [i for i in range(n_total) if y[i] == 1]
    od_rows = [i for i in range(n_total) if y[i] == 0]
    model_row = sub[0]
    common = {
        "fold_held_out": fold, "stratum_type": stratum_type, "stratum": stratum,
        "model_id": model_id, "arm_type": model_row["arm_type"],
        "model_role": model_role_of(model_id),
        "deployment_scope": deployment_scope_of(model_id),
        "model_status": join_distinct([r["model_status"] for r in sub]),
        "fold_lock_sha256": join_distinct([r["fold_lock_sha256"] for r in sub]),
        "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
        "scoreable_n": str(sc_n), "scoreable_n_tb": str(sc_tb), "scoreable_n_od": str(sc_od),
        "boot_B": str(BOOT_B), "boot_seed": str(BOOT_SEED),
        "uncertainty_scope": UNCERTAINTY_SCOPE,
        "conditional_scope": "conditional_on_decided_supplemental_only",
    }
    pos_idx, neg_idx = stratified_indices(len(tb_rows), len(od_rows), BOOT_B, BOOT_SEED)
    out_rows: list[dict[str, str]] = []
    for policy_id, act_key, status_key in (
            ("binary", "bact", "binary_policy_status"), ("empirical_3way", "gact", "greyzone_policy_status")):
        act = arr[act_key]
        tb_act = act[tb_rows]
        od_act = act[od_rows]
        counts = {f"tb_{l}": int((tb_act == l).sum()) for l in ("H", "A", "L")}
        counts.update({f"od_{l}": int((od_act == l).sum()) for l in ("H", "A", "L")})
        row = dict(common)
        row.update({
            "policy_id": policy_id,
            "policy_status": join_distinct([r[status_key] for r in sub]),
            "greyzone_failure_reasons": join_distinct([r["greyzone_failure_reasons"] for r in sub]) if policy_id == "empirical_3way" else "",
            "binary_threshold": join_distinct([r["binary_threshold"] for r in sub]) if policy_id == "binary" else "",
            "gz_t_low": join_distinct([r["gz_t_low"] for r in sub]) if policy_id == "empirical_3way" else "",
            "gz_t_high": join_distinct([r["gz_t_high"] for r in sub]) if policy_id == "empirical_3way" else "",
        })
        for k in ("tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L"):
            row[k] = str(counts[k])
        # full-cohort primary metrics (SAP v2.1 §3.1)
        sens_full = (counts["tb_H"] + counts["tb_A"]) / n_tb if n_tb else NA_ZERO_DENOM
        spec_full = counts["od_L"] / n_od if n_od else NA_ZERO_DENOM
        refer_rate = (counts["tb_H"] + counts["tb_A"] + counts["od_H"] + counts["od_A"]) / n_total if n_total else NA_ZERO_DENOM
        abstain_rate = (counts["tb_A"] + counts["od_A"]) / n_total if n_total else NA_ZERO_DENOM
        decided_cov = (1.0 - ((counts["tb_A"] + counts["od_A"]) / n_total)) if n_total else NA_ZERO_DENOM
        h_total = counts["tb_H"] + counts["od_H"]
        l_total = counts["tb_L"] + counts["od_L"]
        ppv_h = counts["tb_H"] / h_total if h_total else NA_ZERO_DENOM
        npv_l = counts["od_L"] / l_total if l_total else NA_ZERO_DENOM
        row["sens_full"] = fmt(sens_full) if isinstance(sens_full, float) else sens_full
        row["sens_full_status"] = "estimable" if isinstance(sens_full, float) else NOT_ESTIMABLE
        row["spec_full"] = fmt(spec_full) if isinstance(spec_full, float) else spec_full
        row["spec_full_status"] = "estimable" if isinstance(spec_full, float) else NOT_ESTIMABLE
        row["refer_rate"] = fmt(refer_rate) if isinstance(refer_rate, float) else refer_rate
        row["refer_rate_status"] = "estimable" if isinstance(refer_rate, float) else NOT_ESTIMABLE
        row["abstain_rate"] = fmt(abstain_rate) if isinstance(abstain_rate, float) else abstain_rate
        row["abstain_rate_status"] = "estimable" if isinstance(abstain_rate, float) else NOT_ESTIMABLE
        row["decided_coverage"] = fmt(decided_cov) if isinstance(decided_cov, float) else decided_cov
        row["decided_coverage_status"] = "estimable" if isinstance(decided_cov, float) else NOT_ESTIMABLE
        row["ppv_h"] = fmt(ppv_h) if isinstance(ppv_h, float) else ppv_h
        row["ppv_h_status"] = "estimable" if isinstance(ppv_h, float) else NOT_ESTIMABLE
        row["npv_l"] = fmt(npv_l) if isinstance(npv_l, float) else npv_l
        row["npv_l_status"] = "estimable" if isinstance(npv_l, float) else NOT_ESTIMABLE
        # bootstrap CIs for the five full-cohort rates (locked actions)
        boot = batch_action_counts(pos_idx, neg_idx, tb_act, od_act)
        ntb_b = n_tb if n_tb else 1
        nod_b = n_od if n_od else 1
        ntt_b = n_total if n_total else 1
        sens_b = (boot["tb_H"] + boot["tb_A"]) / ntb_b if n_tb else np.full(BOOT_B, np.nan)
        spec_b = boot["od_L"] / nod_b if n_od else np.full(BOOT_B, np.nan)
        ref_b = (boot["tb_H"] + boot["tb_A"] + boot["od_H"] + boot["od_A"]) / ntt_b if n_total else np.full(BOOT_B, np.nan)
        abs_b = (boot["tb_A"] + boot["od_A"]) / ntt_b if n_total else np.full(BOOT_B, np.nan)
        cov_b = 1.0 - abs_b if n_total else np.full(BOOT_B, np.nan)
        row["sens_full_boot_ci_low"], row["sens_full_boot_ci_high"], nv1, _ = percentile_ci(sens_b, BOOT_B)
        row["spec_full_boot_ci_low"], row["spec_full_boot_ci_high"], nv2, _ = percentile_ci(spec_b, BOOT_B)
        row["refer_rate_boot_ci_low"], row["refer_rate_boot_ci_high"], nv3, _ = percentile_ci(ref_b, BOOT_B)
        row["abstain_rate_boot_ci_low"], row["abstain_rate_boot_ci_high"], nv4, _ = percentile_ci(abs_b, BOOT_B)
        row["decided_coverage_boot_ci_low"], row["decided_coverage_boot_ci_high"], nv5, _ = percentile_ci(cov_b, BOOT_B)
        row["n_boot_valid"] = str(max(nv1, nv2, nv3, nv4, nv5))
        # Wilson and exact Clopper-Pearson for all proportions
        row["sens_full_wilson_low"], row["sens_full_wilson_high"] = wilson_interval(counts["tb_H"] + counts["tb_A"], n_tb)
        row["spec_full_wilson_low"], row["spec_full_wilson_high"] = wilson_interval(counts["od_L"], n_od)
        row["refer_rate_wilson_low"], row["refer_rate_wilson_high"] = wilson_interval(counts["tb_H"] + counts["tb_A"] + counts["od_H"] + counts["od_A"], n_total)
        row["abstain_rate_wilson_low"], row["abstain_rate_wilson_high"] = wilson_interval(counts["tb_A"] + counts["od_A"], n_total)
        row["decided_coverage_wilson_low"], row["decided_coverage_wilson_high"] = wilson_interval(counts["tb_H"] + counts["tb_L"] + counts["od_H"] + counts["od_L"], n_total)
        row["ppv_h_wilson_low"], row["ppv_h_wilson_high"] = wilson_interval(counts["tb_H"], h_total)
        row["npv_l_wilson_low"], row["npv_l_wilson_high"] = wilson_interval(counts["od_L"], l_total)
        row["sens_full_cp_low"], row["sens_full_cp_high"] = clopper_pearson_interval(counts["tb_H"] + counts["tb_A"], n_tb)
        row["spec_full_cp_low"], row["spec_full_cp_high"] = clopper_pearson_interval(counts["od_L"], n_od)
        row["refer_rate_cp_low"], row["refer_rate_cp_high"] = clopper_pearson_interval(counts["tb_H"] + counts["tb_A"] + counts["od_H"] + counts["od_A"], n_total)
        row["abstain_rate_cp_low"], row["abstain_rate_cp_high"] = clopper_pearson_interval(counts["tb_A"] + counts["od_A"], n_total)
        row["decided_coverage_cp_low"], row["decided_coverage_cp_high"] = clopper_pearson_interval(counts["tb_H"] + counts["tb_L"] + counts["od_H"] + counts["od_L"], n_total)
        row["ppv_h_cp_low"], row["ppv_h_cp_high"] = clopper_pearson_interval(counts["tb_H"], h_total)
        row["npv_l_cp_low"], row["npv_l_cp_high"] = clopper_pearson_interval(counts["od_L"], l_total)
        # conditional-on-decided supplemental block (never a substitute for full-cohort)
        dec_tb = counts["tb_H"] + counts["tb_L"]
        dec_od = counts["od_H"] + counts["od_L"]
        dec_n = dec_tb + dec_od
        row["decided_n"] = str(dec_n)
        row["decided_tb"] = str(dec_tb)
        row["decided_od"] = str(dec_od)
        sens_d = counts["tb_H"] / dec_tb if dec_tb else NA_ZERO_DENOM
        spec_d = counts["od_L"] / dec_od if dec_od else NA_ZERO_DENOM
        ppv_d = counts["tb_H"] / h_total if h_total else NA_ZERO_DENOM
        npv_d = counts["od_L"] / l_total if l_total else NA_ZERO_DENOM
        row["sens_decided"] = fmt(sens_d) if isinstance(sens_d, float) else sens_d
        row["sens_decided_status"] = "estimable" if isinstance(sens_d, float) else NOT_ESTIMABLE
        row["spec_decided"] = fmt(spec_d) if isinstance(spec_d, float) else spec_d
        row["spec_decided_status"] = "estimable" if isinstance(spec_d, float) else NOT_ESTIMABLE
        row["ppv_decided"] = fmt(ppv_d) if isinstance(ppv_d, float) else ppv_d
        row["ppv_decided_status"] = "estimable" if isinstance(ppv_d, float) else NOT_ESTIMABLE
        row["npv_decided"] = fmt(npv_d) if isinstance(npv_d, float) else npv_d
        row["npv_decided_status"] = "estimable" if isinstance(npv_d, float) else NOT_ESTIMABLE
        row["sens_decided_wilson_low"], row["sens_decided_wilson_high"] = wilson_interval(counts["tb_H"], dec_tb)
        row["spec_decided_wilson_low"], row["spec_decided_wilson_high"] = wilson_interval(counts["od_L"], dec_od)
        row["ppv_decided_wilson_low"], row["ppv_decided_wilson_high"] = wilson_interval(counts["tb_H"], h_total)
        row["npv_decided_wilson_low"], row["npv_decided_wilson_high"] = wilson_interval(counts["od_L"], l_total)
        row["sens_decided_cp_low"], row["sens_decided_cp_high"] = clopper_pearson_interval(counts["tb_H"], dec_tb)
        row["spec_decided_cp_low"], row["spec_decided_cp_high"] = clopper_pearson_interval(counts["od_L"], dec_od)
        row["ppv_decided_cp_low"], row["ppv_decided_cp_high"] = clopper_pearson_interval(counts["tb_H"], h_total)
        row["npv_decided_cp_low"], row["npv_decided_cp_high"] = clopper_pearson_interval(counts["od_L"], l_total)
        out_rows.append(row)
    timing["actions_boot"] = timing.get("actions_boot", 0.0) + (time.perf_counter() - t0)
    return out_rows


def compute_ablation_row(fold: str, comparator_id: str,
                         primary_sub: list[dict[str, Any]], comp_sub: list[dict[str, Any]],
                         timing: dict[str, float]) -> dict[str, str]:
    t0 = time.perf_counter()
    prim = _group_arrays(primary_sub)
    comp = _group_arrays(comp_sub)
    y = prim["y"]
    n_tb = int((y == 1).sum())
    n_od = int((y == 0).sum())
    prim_sc = prim["sc"] & np.isfinite(prim["raw"])
    comp_sc = comp["sc"] & np.isfinite(comp["raw"])
    inter = prim_sc & comp_sc
    paired_n = int(inter.sum())
    paired_tb = int((inter & (y == 1)).sum())
    paired_od = int((inter & (y == 0)).sum())
    prim_sc_n = int(prim_sc.sum())
    comp_sc_n = int(comp_sc.sum())
    prim_sc_tb = int((prim_sc & (y == 1)).sum())
    prim_sc_od = prim_sc_n - prim_sc_tb
    comp_sc_tb = int((comp_sc & (y == 1)).sum())
    comp_sc_od = comp_sc_n - comp_sc_tb

    both_classes = paired_tb > 0 and paired_od > 0
    if paired_n == 0:
        contrast_reason = "paired_intersection_empty"
    elif not both_classes:
        contrast_reason = "paired_intersection_missing_class"
    else:
        contrast_reason = ""

    y_i = y[inter]
    s_p = prim["raw"][inter]
    s_c = comp["raw"][inter]
    if both_classes:
        auc_p, auc_p_st, auc_p_rs = _metric_point(core.ranking_auc, s_p, y_i)
        auc_c, auc_c_st, auc_c_rs = _metric_point(core.ranking_auc, s_c, y_i)
        delta_auroc = fmt(float(auc_c) - float(auc_p)) if (auc_c_st == "estimable" and auc_p_st == "estimable") else NOT_ESTIMABLE
        delta_auroc_status = "estimable" if (auc_c_st == "estimable" and auc_p_st == "estimable") else NOT_ESTIMABLE
        delta_auroc_reason = "" if delta_auroc_status == "estimable" else (auc_c_rs or auc_p_rs or contrast_reason)
    else:
        auc_p = auc_c = NOT_ESTIMABLE
        delta_auroc = NOT_ESTIMABLE
        delta_auroc_status = NOT_ESTIMABLE
        delta_auroc_reason = contrast_reason
    p_p = prim["prob"][inter]
    p_c = comp["prob"][inter]
    p_both = inter & np.isfinite(prim["prob"]) & np.isfinite(comp["prob"])
    p_p = prim["prob"][p_both]
    p_c = comp["prob"][p_both]
    y_p = y[p_both]
    if paired_n > 0:
        b_p, b_p_st, b_p_rs = _metric_point(core.brier_score, p_p, y_p.astype(np.float64))
        b_c, b_c_st, b_c_rs = _metric_point(core.brier_score, p_c, y_p.astype(np.float64))
        if both_classes:
            delta_brier = fmt(float(b_c) - float(b_p)) if (b_c_st == "estimable" and b_p_st == "estimable") else NOT_ESTIMABLE
            delta_brier_status = "estimable" if (b_c_st == "estimable" and b_p_st == "estimable") else NOT_ESTIMABLE
            delta_brier_reason = "" if delta_brier_status == "estimable" else (b_c_rs or b_p_rs or contrast_reason)
        else:
            b_p = b_c = NOT_ESTIMABLE
            delta_brier = delta_brier_status = NOT_ESTIMABLE
            delta_brier_reason = contrast_reason
    else:
        b_p = b_c = NOT_ESTIMABLE
        delta_brier = delta_brier_status = NOT_ESTIMABLE
        delta_brier_reason = contrast_reason

    # paired within-study stratified bootstrap on the common scoreable intersection
    if both_classes:
        pos_idx, neg_idx = stratified_indices(paired_tb, paired_od, BOOT_B, BOOT_SEED)
        s_p_pos, s_p_neg = s_p[y_i == 1], s_p[y_i == 0]
        s_c_pos, s_c_neg = s_c[y_i == 1], s_c[y_i == 0]
        d_auroc = batch_auroc(s_c_pos[pos_idx], s_c_neg[neg_idx]) - batch_auroc(s_p_pos[pos_idx], s_p_neg[neg_idx])
        da_lo, da_hi, nv_a, _ = percentile_ci(d_auroc, BOOT_B)
        p_p_pos, p_p_neg = p_p[y_p == 1], p_p[y_p == 0]
        p_c_pos, p_c_neg = p_c[y_p == 1], p_c[y_p == 0]
        d_brier = batch_brier(p_c_pos[pos_idx], p_c_neg[neg_idx]) - batch_brier(p_p_pos[pos_idx], p_p_neg[neg_idx])
        db_lo, db_hi, nv_b, _ = percentile_ci(d_brier, BOOT_B)
    else:
        da_lo = da_hi = db_lo = db_hi = NOT_ESTIMABLE
        nv_a = nv_b = 0

    model_row = comp_sub[0]
    prim_row = primary_sub[0]
    timing["ablation_boot"] = timing.get("ablation_boot", 0.0) + (time.perf_counter() - t0)
    return {
        "fold_held_out": fold,
        "model_id": comparator_id,
        "arm_type": model_row["arm_type"],
        "model_role": model_role_of(comparator_id),
        "deployment_scope": deployment_scope_of(comparator_id),
        "model_status": join_distinct([r["model_status"] for r in comp_sub]),
        "reference_model_id": PRIMARY_MODEL_ID,
        "fold_lock_sha256_primary": join_distinct([r["fold_lock_sha256"] for r in primary_sub]),
        "fold_lock_sha256_comparator": join_distinct([r["fold_lock_sha256"] for r in comp_sub]),
        "paired_n": str(paired_n), "paired_n_tb": str(paired_tb), "paired_n_od": str(paired_od),
        "primary_scoreable_n": str(prim_sc_n), "primary_scoreable_n_tb": str(prim_sc_tb),
        "primary_scoreable_n_od": str(prim_sc_od),
        "comparator_scoreable_n": str(comp_sc_n), "comparator_scoreable_n_tb": str(comp_sc_tb),
        "comparator_scoreable_n_od": str(comp_sc_od),
        "delta_definition": "comparator_minus_primary_on_common_scoreable_intersection",
        "auroc_primary_on_intersection": auc_p,
        "auroc_comparator_on_intersection": auc_c,
        "delta_auroc": delta_auroc, "delta_auroc_status": delta_auroc_status,
        "delta_auroc_reason": delta_auroc_reason,
        "delta_auroc_ci_low": da_lo, "delta_auroc_ci_high": da_hi,
        "n_boot_valid_delta_auroc": str(nv_a),
        "brier_primary_on_intersection": b_p,
        "brier_comparator_on_intersection": b_c,
        "delta_brier": delta_brier, "delta_brier_status": delta_brier_status,
        "delta_brier_reason": delta_brier_reason,
        "delta_brier_ci_low": db_lo, "delta_brier_ci_high": db_hi,
        "n_boot_valid_delta_brier": str(nv_b),
        "boot_B": str(BOOT_B), "boot_seed": str(BOOT_SEED),
        "uncertainty_scope": UNCERTAINTY_SCOPE,
    }


def compute_dca_rows(fold: str, model_id: str, sub: list[dict[str, Any]],
                     timing: dict[str, float]) -> list[dict[str, str]]:
    t0 = time.perf_counter()
    arr = _group_arrays(sub)
    y = arr["y"].astype(np.int8)
    n_total = len(sub)
    n_tb = int((y == 1).sum())
    n_od = int((y == 0).sum())
    tb_rows = [i for i in range(n_total) if y[i] == 1]
    od_rows = [i for i in range(n_total) if y[i] == 0]
    model_row = sub[0]
    pos_idx, neg_idx = stratified_indices(len(tb_rows), len(od_rows), BOOT_B, BOOT_SEED)
    ratios = np.array([pt / (1.0 - pt) for pt in DCA_PT_GRID])
    nb_all_pts = (n_tb / n_total) - (n_od / n_total) * ratios if n_total else np.full(len(ratios), np.nan)
    rows_out: list[dict[str, str]] = []
    base = {
        "fold_held_out": fold, "model_id": model_id, "arm_type": model_row["arm_type"],
        "model_role": model_role_of(model_id), "deployment_scope": deployment_scope_of(model_id),
        "model_status": join_distinct([r["model_status"] for r in sub]),
        "fold_lock_sha256": join_distinct([r["fold_lock_sha256"] for r in sub]),
        "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
        "boot_B": str(BOOT_B), "boot_seed": str(BOOT_SEED),
        "uncertainty_scope": UNCERTAINTY_SCOPE,
    }
    for policy_id, act_key, status_key in (("binary", "bact", "binary_policy_status"),
                                           ("empirical_3way", "gact", "greyzone_policy_status")):
        act = arr[act_key]
        tb_act = act[tb_rows]
        od_act = act[od_rows]
        counts = {f"tb_{l}": int((tb_act == l).sum()) for l in ("H", "A", "L")}
        counts.update({f"od_{l}": int((od_act == l).sum()) for l in ("H", "A", "L")})
        boot = batch_action_counts(pos_idx, neg_idx, tb_act, od_act)
        tp_b = (boot["tb_H"] + boot["tb_A"]).astype(np.float64)
        fp_b = (boot["od_H"] + boot["od_A"]).astype(np.float64)
        cost_blocks = [("fixed_action_primary", "fixed_action_dca_refer_H_plus_A", False)]
        if policy_id == "empirical_3way":
            cost_blocks.append(("hypothetical_cA_0.5_sensitivity_not_primary",
                                 "hypothetical grey-zone effective referral fraction sensitivity", True))
        for cost_assumption, cost_label, is_grey_cost in cost_blocks:
            if is_grey_cost:
                tp_eff = counts["tb_H"] + GREY_COST * counts["tb_A"]
                fp_eff = counts["od_H"] + GREY_COST * counts["od_A"]
                tp_b_eff = boot["tb_H"] + GREY_COST * boot["tb_A"]
                fp_b_eff = boot["od_H"] + GREY_COST * boot["od_A"]
                tp_col = tp_eff
                fp_col = fp_eff
            else:
                tp_col = float(counts["tb_H"] + counts["tb_A"])
                fp_col = float(counts["od_H"] + counts["od_A"])
                tp_b_eff = tp_b
                fp_b_eff = fp_b
            # point values via core.fixed_action_dca (SAP v2.2 §2 / v2.1 §3.2)
            for k, pt in enumerate(DCA_PT_GRID):
                ratio = ratios[k]
                nb_all_v = float(nb_all_pts[k])
                if is_grey_cost:
                    nb_p_v, net_v = core.fixed_action_dca(y, act, pt, grey_cost=GREY_COST)
                else:
                    nb_p_v, net_v = core.fixed_action_dca(y, act, pt)
                raw_v = 100.0 * (n_od - fp_col) / n_total if n_total else NA_ZERO_DENOM
                row = dict(base)
                row.update({
                    "policy_id": policy_id,
                    "policy_status": join_distinct([r[status_key] for r in sub]),
                    "cost_assumption": cost_assumption,
                    "cost_label": cost_label,
                    "p_t": f"{pt:.2f}",
                    "tb_H": str(counts["tb_H"]), "tb_A": str(counts["tb_A"]), "tb_L": str(counts["tb_L"]),
                    "od_H": str(counts["od_H"]), "od_A": str(counts["od_A"]), "od_L": str(counts["od_L"]),
                    "tp_refer": fmt(tp_col), "fp_refer": fmt(fp_col),
                    "nb_policy": fmt(nb_p_v), "nb_all": fmt(nb_all_v), "nb_none": fmt(0.0),
                    "net_reduction_per_100": fmt(net_v),
                    "raw_od_referrals_spared_per_100": fmt(raw_v) if not isinstance(raw_v, str) else raw_v,
                    "reconciliation": "reconciled_with_outer_actions_aggregate",
                })
                # bootstrap (locked actions, same resampled class counts)
                nb_b = tp_b_eff / n_total - (fp_b_eff / n_total) * ratio
                net_b = 100.0 * (nb_b - nb_all_v) / ratio
                lo, hi, nv, _ = percentile_ci(nb_b, BOOT_B)
                row["nb_policy_boot_ci_low"], row["nb_policy_boot_ci_high"] = lo, hi
                lo2, hi2, nv2, _ = percentile_ci(net_b, BOOT_B)
                row["net_reduction_per_100_boot_ci_low"], row["net_reduction_per_100_boot_ci_high"] = lo2, hi2
                row["n_boot_valid"] = str(max(nv, nv2))
                rows_out.append(row)
    timing["dca_boot"] = timing.get("dca_boot", 0.0) + (time.perf_counter() - t0)
    return rows_out


def compute_all_tables(pred_path: Path, inner_path: Path) -> tuple[dict[str, list[dict[str, str]]], dict[str, Any]]:
    warnings: list[str] = []
    rows = load_predictions(pred_path, warnings)
    inner_info = load_inner_selection(inner_path, rows, warnings)
    timing: dict[str, float] = {}
    folds = sorted({r["fold_held_out"] for r in rows})
    models_present = [m for m in MODEL_ORDER if any(r["model_id"] == m for r in rows)]
    models_present += sorted({r["model_id"] for r in rows} - set(MODEL_ORDER))
    metrics_rows: list[dict[str, str]] = []
    actions_rows: list[dict[str, str]] = []
    ablation_rows: list[dict[str, str]] = []
    dca_rows: list[dict[str, str]] = []
    for fold in folds:
        for stratum_type, stratum, idxs in _strata_for_fold(rows, fold):
            for model_id in models_present:
                sub_idxs = [i for i in idxs if rows[i]["model_id"] == model_id]
                sub = [rows[i] for i in sub_idxs]
                if not sub:
                    continue
                metrics_rows.append(compute_metrics_row(fold, stratum_type, stratum, model_id, sub, timing))
                actions_rows.extend(compute_actions_rows(fold, stratum_type, stratum, model_id, sub, timing))
    # ablation: per fold, each non-primary arm vs SS-Rank-L2-Platt on the study_overall intersection
    for fold in folds:
        study_idxs = [i for i, r in enumerate(rows) if r["fold_held_out"] == fold]
        prim_idx = [i for i in study_idxs if rows[i]["model_id"] == PRIMARY_MODEL_ID]
        prim_sub = [rows[i] for i in prim_idx]
        if not prim_sub:
            warnings.append(f"fold {fold}: primary model {PRIMARY_MODEL_ID} absent; ablation contrasts skipped")
            continue
        for model_id in models_present:
            if model_id == PRIMARY_MODEL_ID:
                continue
            comp_idx = [i for i in study_idxs if rows[i]["model_id"] == model_id]
            comp_sub = [rows[i] for i in comp_idx]
            if not comp_sub:
                continue
            if len(comp_sub) != len(prim_sub):
                raise DataIntegrityError(
                    f"INPUT_INTEGRITY: fold {fold}: arm {model_id} has {len(comp_sub)} rows vs primary {len(prim_sub)}")
            ablation_rows.append(compute_ablation_row(fold, model_id, prim_sub, comp_sub, timing))
    # DCA per fold x model x policy (study_overall only)
    for fold in folds:
        study_idxs = [i for i, r in enumerate(rows) if r["fold_held_out"] == fold]
        for model_id in models_present:
            sub = [rows[i] for i in study_idxs if rows[i]["model_id"] == model_id]
            if sub:
                dca_rows.extend(compute_dca_rows(fold, model_id, sub, timing))
    diagnostics = {
        "folds": folds,
        "models": models_present,
        "prediction_rows": len(rows),
        "inner_selection": inner_info,
        "warnings": warnings,
        "timing": timing,
        "row_counts": {
            "outer_metrics": len(metrics_rows),
            "outer_actions_aggregate": len(actions_rows),
            "ablation_metrics": len(ablation_rows),
            "dca": len(dca_rows),
        },
    }
    tables = {
        "outer_metrics": metrics_rows,
        "outer_actions_aggregate": actions_rows,
        "ablation_metrics": ablation_rows,
        "dca": dca_rows,
    }
    return tables, diagnostics


def write_tables(out_dir: Path, tables: dict[str, list[dict[str, str]]]) -> dict[str, Path]:
    column_map = {
        "outer_metrics": OUTER_METRICS_COLUMNS,
        "outer_actions_aggregate": OUTER_ACTIONS_COLUMNS,
        "ablation_metrics": ABLATION_COLUMNS,
        "dca": DCA_COLUMNS,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    for name, rows in tables.items():
        path = out_dir / TABLE_FILENAMES[name]
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(column_map[name])
            for r in rows:
                writer.writerow([r.get(c, "") for c in column_map[name]])
        paths[name] = path
    return paths


# ---------------------------------------------------------------------------
# Synthetic self-test runtime guard (audit hook).
# ---------------------------------------------------------------------------

def install_selftest_guard(temp_root: Path, json_output: Path) -> dict[str, Any]:
    """Deny protected paths, external reads, and any write outside temp dir + receipt."""
    temp_root = temp_root.resolve()
    json_output = json_output.resolve()
    allowed_read = {_SCRIPT_PATH, _SCRIPT_PATH.with_name("phase3_v22_core.py")}
    runtime_roots = [Path(sys.base_prefix).resolve(), Path(_site_module.getusersitepackages()).resolve()]
    runtime_roots += [Path(p).resolve() for p in _site_module.getsitepackages()]
    trace: dict[str, Any] = {"opened_paths": [], "denied_probes": [], "writes": []}
    forbidden = ("/data/", "/manifests/", "/results/", "/logs/phase3a/", "gse", "gsm",
                 "e3_amended", "e3_locked", "dev_access")

    def validate(raw_path: Any, write: bool) -> None:
        path = Path(os.fsdecode(raw_path)).resolve()
        normalized = str(path).replace("\\", "/").casefold()
        marker = next((tok for tok in forbidden if tok in normalized), None)
        if marker is not None:
            trace["denied_probes"].append({"path": str(raw_path), "marker": marker})
            raise PermissionError(f"selftest runtime guard denied protected path ({marker})")
        if path == json_output:
            if write:
                trace["writes"].append(str(path))
                return
            trace["denied_probes"].append({"path": str(raw_path), "marker": "receipt_read_denied"})
            raise PermissionError("selftest runtime guard denied receipt read")
        if path.is_relative_to(temp_root):
            trace["opened_paths" if not write else "writes"].append(str(path))
            return
        if not write:
            if path in allowed_read:
                trace["opened_paths"].append(str(path))
                return
            if any(path.is_relative_to(root) for root in runtime_roots):
                trace["opened_paths"].append(str(path))
                return
        trace["denied_probes"].append({"path": str(raw_path), "marker": "path_not_allowlisted"})
        raise PermissionError("selftest runtime guard denied unlisted path")

    def fence(event, args):
        if event == "open":
            if not args or isinstance(args[0], int):
                return
            flags = args[2] if len(args) > 2 and isinstance(args[2], int) else 0
            write = bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND))
            try:
                mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
                write = write or any(f in mode for f in ("w", "a", "x", "+"))
            except Exception:
                pass
            validate(args[0], write)
            return
        if event in ("os.mkdir",):
            path = Path(os.fsdecode(args[0])).resolve()
            if not path.is_relative_to(temp_root):
                trace["denied_probes"].append({"path": str(args[0]), "marker": "mkdir_outside_temp"})
                raise PermissionError("selftest runtime guard denied directory creation")
            return
        if event in ("os.rmdir", "os.remove", "os.rename", "os.replace"):
            path = Path(os.fsdecode(args[0])).resolve()
            if not path.is_relative_to(temp_root):
                trace["denied_probes"].append({"path": str(args[0]), "marker": "mutation_outside_temp"})
                raise PermissionError("selftest runtime guard denied mutation outside temp dir")
            return
        if event in ("subprocess.Popen", "socket.connect"):
            trace["denied_probes"].append({"path": "process_or_network", "marker": event})
            raise PermissionError("selftest runtime guard denied process or network use")

    sys.addaudithook(fence)
    return trace


# ---------------------------------------------------------------------------
# Synthetic fixture generator (zero real data; deterministic; edge-case rich).
# ---------------------------------------------------------------------------

SYN_FOLD_SIZES = {"IDEA": (30, 30), "Kaforou": (20, 20), "Walter": (12, 12)}
SYN_MODELS = (
    ("SS-Rank-L2-Platt", "primary", 1.6),
    ("SS-Rank-L2-Raw", "secondary_raw", 1.5),
    ("SS-kTSP-Pair-Platt", "companion_ktsp", 0.9),
    ("Sweeney3-GeneSet-DevRefit-v2", "benchmark_refit", 1.1),
    ("Ablation-TrainZScore-L2", "inductive_ablation", 1.3),
    ("Ablation-CohortZScore-L2", "transductive_ablation", 1.25),
    ("Ablation-TransductiveComBat-Audit", "transductive_ablation", None),
)
SYN_SPRINKLE = {"IDEA": 3, "Kaforou": 2, "Walter": 1}


def build_synthetic_inputs(temp_dir: Path) -> tuple[Path, Path, dict[str, Any]]:
    """Write deterministic synthetic predictions + inner_selection CSVs into temp_dir."""
    pred_path = temp_dir / "outer_predictions_development_only.csv"
    inner_path = temp_dir / "inner_selection.csv"
    fold_locks = {f: hashlib.sha256(f"synthetic-fold-lock:{f}".encode()).hexdigest() for f in SYN_FOLD_SIZES}
    edge = {"combat_not_estimable_rows": 0, "sweeney_kaforou_od_unscoreable": 0,
            "ktsp_walter_no_H": True, "sprinkled_unscoreable": 0}
    with open(pred_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(PREDICTIONS_COLUMNS)
        for fold in ("IDEA", "Kaforou", "Walter"):
            n_tb, n_od = SYN_FOLD_SIZES[fold]
            for m_idx, (model_id, arm_type, shift) in enumerate(SYN_MODELS):
                rng = np.random.default_rng((BOOT_SEED, ("IDEA", "Kaforou", "Walter").index(fold), m_idx))
                n_class_unsc = SYN_SPRINKLE[fold]
                tb_unsc = rng.choice(n_tb, size=n_class_unsc, replace=False) if n_class_unsc else np.array([], dtype=int)
                od_unsc = rng.choice(n_od, size=n_class_unsc, replace=False) if n_class_unsc else np.array([], dtype=int)
                combat = model_id == "Ablation-TransductiveComBat-Audit"
                sweeney_kaforou = model_id == "Sweeney3-GeneSet-DevRefit-v2" and fold == "Kaforou"
                ktsp_walter = model_id == "SS-kTSP-Pair-Platt" and fold == "Walter"
                if sweeney_kaforou:
                    od_unsc = np.arange(n_od)  # ALL OD unscoreable -> all-positive scoreable subset
                    edge["sweeney_kaforou_od_unscoreable"] = n_od
                if combat:
                    tb_unsc = np.arange(n_tb)
                    od_unsc = np.arange(n_od)
                bin_t = 0.90 if ktsp_walter else 0.42
                gz_lo, gz_hi = (0.88, 0.95) if ktsp_walter else (0.25, 0.62)
                for cls, n_cls in (("TB", n_tb), ("OD", n_od)):
                    unsc_set = set(int(v) for v in (tb_unsc if cls == "TB" else od_unsc))
                    for i in range(n_cls):
                        sample_i = i if cls == "TB" else n_tb + i
                        gsm = f"SYN-{fold}-{sample_i:04d}"
                        site = "single_site"
                        hiv = "HIV_neg"
                        if fold == "Kaforou":
                            site = "Cape Town" if i < 12 else "Malawi"
                            hiv = "HIV_pos" if i < n_cls // 2 else "HIV_neg"
                        y_true = 1 if cls == "TB" else 0
                        unscoreable = (i in unsc_set) or combat
                        if unscoreable and not combat:
                            edge["sprinkled_unscoreable"] += 1
                        if combat:
                            raw_s, prob_s = "", ""
                            bact = gact = "A"
                            breason = greason = "ABSTAIN_CHILD_NOT_ESTIMABLE:combat_stage_a_failed"
                            edge["combat_not_estimable_rows"] += 1
                        elif unscoreable:
                            raw_s, prob_s = "", ""
                            bact = gact = "A"
                            breason = greason = "ABSTAIN_LOW_UNIVERSE_COVERAGE"
                        else:
                            if ktsp_walter:
                                latent = float(rng.normal(-1.2, 0.5))
                            else:
                                latent = float(rng.normal(shift if y_true == 1 else 0.0, 1.0))
                            raw_s = f"{latent:.12g}"
                            p_val = float(np.clip(_expit(0.85 * latent - 0.3) + rng.normal(0.0, 0.02), 1e-6, 1 - 1e-6))
                            prob_s = f"{p_val:.12g}"
                            bact = "H" if p_val >= bin_t else "L"
                            if p_val <= gz_lo:
                                gact = "L"
                            elif p_val >= gz_hi:
                                gact = "H"
                            else:
                                gact = "A"
                            breason = greason = "SCORED"
                        writer.writerow([
                            fold, gsm, fold, site, hiv, y_true, model_id, arm_type,
                            "not_estimable" if combat else "estimable",
                            "False" if unscoreable else "True", raw_s, prob_s,
                            bact, breason, gact, greason,
                            f"{bin_t:.12g}", f"{gz_lo:.12g}", f"{gz_hi:.12g}",
                            "not_estimable" if combat else "feasible",
                            "not_estimable" if combat else "feasible",
                            "sens_floor_failed;abstain_cap_failed;ppv_floor_failed" if combat else "",
                            "16000" if not unscoreable else "12000",
                            "1.0" if not unscoreable else "0.32",
                            fold_locks[fold],
                        ])
    with open(inner_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(("fold_held_out", "model_id", "selected_K", "selected_C", "selection_status",
                         "equal_study_loss", "common_denominator_n", "feasibility_reason"))
        for fold in ("IDEA", "Kaforou", "Walter"):
            n_tb, n_od = SYN_FOLD_SIZES[fold]
            for m_idx, (model_id, _arm, _shift) in enumerate(SYN_MODELS):
                combat = model_id == "Ablation-TransductiveComBat-Audit"
                writer.writerow([
                    fold, model_id,
                    (20, 50, 100, 200)[m_idx % 4], (0.01, 0.05, 0.1, 0.5, 1.0, 5.0)[m_idx % 6],
                    "not_estimable" if combat else "estimable",
                    "NA" if combat else f"{0.3 + 0.01 * m_idx:.12g}",
                    n_tb + n_od,
                    "combat_stage_a_failed" if combat else "",
                ])
    return pred_path, inner_path, edge


# ---------------------------------------------------------------------------
# Synthetic self-test.
# ---------------------------------------------------------------------------

def _read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, "r", newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        header = list(reader.fieldnames or [])
        return header, [dict(r) for r in reader]


def _kernel_vs_core_checks(pred_path: Path, checks: list[dict[str, Any]]) -> None:
    """Assert the vectorized replicate kernels equal the accepted core functions."""
    _header, rows = _read_csv_rows(pred_path)
    probe_groups = [("IDEA", "SS-Rank-L2-Platt"), ("Kaforou", "SS-Rank-L2-Platt"), ("Walter", "SS-Rank-L2-Platt")]
    max_diff = {"auroc": 0.0, "ap": 0.0, "brier": 0.0, "ece": 0.0, "slope": 0.0, "citl": 0.0}
    n_rep = 5
    for fold, model_id in probe_groups:
        sub = [r for r in rows if r["fold_held_out"] == fold and r["model_id"] == model_id]
        sc = [(float(r["raw_ranking_score"]), float(r["prob"]), int(r["y_true"])) for r in sub
              if r["scoreable"] == "True" and r["prob"] != ""]
        s_arr = np.array([v[0] for v in sc])
        p_arr = np.array([v[1] for v in sc])
        y_arr = np.array([v[2] for v in sc], dtype=np.int8)
        pos = y_arr == 1
        neg = y_arr == 0
        pi, ni = stratified_indices(int(pos.sum()), int(neg.sum()), n_rep, BOOT_SEED)
        s_pos, s_neg = s_arr[pos], s_arr[neg]
        p_pos, p_neg = p_arr[pos], p_arr[neg]
        y_pos, y_neg = y_arr[pos], y_arr[neg]
        for b in range(n_rep):
            pib = pi[b:b + 1]
            nib = ni[b:b + 1]
            xs = np.concatenate((s_pos[pib[0]], s_neg[nib[0]]))
            ys = np.concatenate((y_pos[pib[0]], y_neg[nib[0]]))
            ps = np.concatenate((p_pos[pib[0]], p_neg[nib[0]]))
            max_diff["auroc"] = max(max_diff["auroc"], abs(float(batch_auroc(s_pos[pib], s_neg[nib])[0]) - float(core.ranking_auc(xs, ys))))
            max_diff["ap"] = max(max_diff["ap"], abs(float(batch_ap(s_pos[pib], s_neg[nib])[0]) - float(core.average_precision_tie_blocks(xs, ys.astype(np.int8)))))
            max_diff["brier"] = max(max_diff["brier"], abs(float(batch_brier(p_pos[pib], p_neg[nib])[0]) - float(core.brier_score(ps, ys.astype(np.float64)))))
            max_diff["ece"] = max(max_diff["ece"], abs(float(batch_ece(p_pos[pib], p_neg[nib])[0]) - float(core.ece_10(ps, ys.astype(np.float64)))))
        slopes, citls, valid, _r = batch_calibration(p_pos[pi], p_neg[ni])
        for b in range(n_rep):
            if not valid[b]:
                continue
            ps = np.concatenate((p_pos[pi[b]], p_neg[ni[b]]))
            ys = np.concatenate((y_pos[pi[b]], y_neg[ni[b]])).astype(np.float64)
            try:
                s_core, c_core = core.calibration_slope_citl(ps, ys)
            except core.NotEstimable:
                continue
            max_diff["slope"] = max(max_diff["slope"], abs(float(slopes[b]) - float(s_core)))
            max_diff["citl"] = max(max_diff["citl"], abs(float(citls[b]) - float(c_core)))
    assert max_diff["auroc"] <= 1e-12, f"kernel auroc mismatch {max_diff['auroc']}"
    assert max_diff["ap"] <= 1e-12, f"kernel ap mismatch {max_diff['ap']}"
    assert max_diff["brier"] <= 1e-12, f"kernel brier mismatch {max_diff['brier']}"
    assert max_diff["ece"] <= 1e-12, f"kernel ece mismatch {max_diff['ece']}"
    assert max_diff["slope"] <= 1e-7, f"kernel slope mismatch {max_diff['slope']}"
    assert max_diff["citl"] <= 1e-6, f"kernel citl mismatch {max_diff['citl']}"
    checks.append({"check": "vectorized_kernels_match_core_functions", "status": "PASS",
                   "detail": {k: f"{v:.3e}" for k, v in max_diff.items()},
                   "replicates_per_group": n_rep, "groups": [list(g) for g in probe_groups]})


def run_synthetic_self_test(args: argparse.Namespace) -> int:
    receipt_path = (Path(args.selftest_json).resolve()
                    if args.selftest_json
                    else PROJECT_ROOT / "logs" / "v2.2" / "script11b_synthetic_selftest.json")
    command = ('sys.executable -I -B -X utf8 '
               'scripts/11b_v22_dev_metrics_and_dca.py --synthetic-self-test')
    receipt: dict[str, Any] = {
        "schema": "script11b_synthetic_selftest",
        "command": command,
        "mode": "synthetic_self_test_only_zero_real_data",
        "script_path": str(_SCRIPT_PATH),
        "selftest_json_path": str(receipt_path),
        "python_version": sys.version.split()[0],
        "python_executable": sys.executable,
        "isolated_mode": bool(sys.flags.isolated),
        "scipy_user_site_added": SCIPY_USER_SITE_ADDED,
        "numpy_version": np.__version__,
        "scipy_version": __import__("scipy").__version__,
        "boot": {"B": BOOT_B, "seed": BOOT_SEED, "uncertainty_scope": UNCERTAINTY_SCOPE},
    }
    checks: list[dict[str, Any]] = []
    receipt["checks"] = checks
    temp_holder: tempfile.TemporaryDirectory | None = None
    try:
        assert sys.flags.optimize == 0, "assertions are disabled (python -O); self-test refuses to run"
        receipt["assertions_enabled"] = True
        assert receipt_path.parent.is_dir(), f"receipt directory missing: {receipt_path.parent}"
        core_sha = sha256_of_file(_SCRIPT_PATH.with_name("phase3_v22_core.py"))
        assert core_sha.startswith(CORE_SHA256_EXPECTED_PREFIX), f"core sha mismatch: {core_sha}"
        receipt["phase3_v22_core_sha256"] = core_sha
        receipt["script_sha256"] = sha256_of_file(_SCRIPT_PATH)

        temp_holder = tempfile.TemporaryDirectory(prefix="p11b_selftest_")
        temp_root = Path(temp_holder.name)
        in_dir = temp_root / "inputs"
        out1 = temp_root / "run1"
        out2 = temp_root / "run2"
        in_dir.mkdir()
        guard = install_selftest_guard(temp_root, receipt_path)

        t_gen = time.perf_counter()
        pred_path, inner_path, edge = build_synthetic_inputs(in_dir)
        receipt["synthetic_generation_seconds"] = round(time.perf_counter() - t_gen, 4)
        receipt["synthetic"] = {
            "folds": list(SYN_FOLD_SIZES),
            "models": [m[0] for m in SYN_MODELS],
            "rows_total": sum(a + b for a, b in SYN_FOLD_SIZES.values()) * len(SYN_MODELS),
            "per_fold_reference_eligible": {k: v[0] + v[1] for k, v in SYN_FOLD_SIZES.items()},
            "edge_cases": edge,
        }

        t1 = time.perf_counter()
        tables1, diag1 = compute_all_tables(pred_path, inner_path)
        run1_seconds = time.perf_counter() - t1
        paths1 = write_tables(out1, tables1)
        t2 = time.perf_counter()
        tables2, diag2 = compute_all_tables(pred_path, inner_path)
        run2_seconds = time.perf_counter() - t2
        paths2 = write_tables(out2, tables2)

        sha1 = {name: sha256_of_file(p) for name, p in paths1.items()}
        sha2 = {name: sha256_of_file(p) for name, p in paths2.items()}
        assert sha1 == sha2, f"determinism failure: {sha1} vs {sha2}"
        checks.append({"check": "determinism_byte_identical_two_runs", "status": "PASS",
                       "detail": "all four output CSVs byte-identical across two full pipeline runs (seed 20261203)",
                       "output_csv_sha256_run1": sha1, "output_csv_sha256_run2": sha2})

        # ---- check 1: files, rows, columns ----
        expected_counts = {"outer_metrics": 49, "outer_actions_aggregate": 98,
                           "ablation_metrics": 18, "dca": 2898}
        assert diag1["row_counts"] == expected_counts, f"row counts {diag1['row_counts']}"
        column_map = {"outer_metrics": OUTER_METRICS_COLUMNS, "outer_actions_aggregate": OUTER_ACTIONS_COLUMNS,
                      "ablation_metrics": ABLATION_COLUMNS, "dca": DCA_COLUMNS}
        headers_ok = True
        for name, path in paths1.items():
            header, _rows = _read_csv_rows(path)
            if tuple(header) != column_map[name]:
                headers_ok = False
        assert headers_ok, "column header mismatch"
        assert all(p.is_file() for p in paths1.values()), "missing output file"
        checks.append({"check": "outputs_generated_rows_columns_complete", "status": "PASS",
                       "detail": {"expected_row_counts": expected_counts, "actual": diag1["row_counts"],
                                  "columns_exact": headers_ok,
                                  "files": {k: p.name for k, p in paths1.items()}}})

        # ---- check: no silent NaN / empty value cells ----
        bad_cells: list[str] = []
        value_like = {"auroc", "ap", "brier", "ece", "calibration_slope", "citl", "pos_rate",
                      "sens_full", "spec_full", "refer_rate", "abstain_rate", "decided_coverage",
                      "ppv_h", "npv_l", "nb_policy", "nb_all", "nb_none", "net_reduction_per_100",
                      "raw_od_referrals_spared_per_100", "tp_refer", "fp_refer",
                      "sens_decided", "spec_decided", "ppv_decided", "npv_decided"}
        required_counts = ("n_total", "n_tb", "n_od", "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L",
                           "scoreable_n", "paired_n", "decided_n")
        for name, path in paths1.items():
            _header, rows_csv = _read_csv_rows(path)
            for r_i, r in enumerate(rows_csv):
                for col, cell in r.items():
                    if col is None:
                        continue
                    token = (cell or "").strip().casefold()
                    if token in ("nan", "-nan", "inf", "-inf", "+inf", "infinity", "-infinity", "1.#ind", "1.#inf"):
                        bad_cells.append(f"{name}[{r_i}].{col}={cell!r}")
                    if col in required_counts and token == "":
                        bad_cells.append(f"{name}[{r_i}].{col}=EMPTY_COUNT")
                    if col in value_like and token == "":
                        bad_cells.append(f"{name}[{r_i}].{col}=EMPTY_VALUE")
        assert not bad_cells, f"silent NaN/empty cells: {bad_cells[:10]}"
        checks.append({"check": "no_silent_nan_or_empty_value_cells", "status": "PASS",
                       "detail": "all cells finite-or-explicit-marker; no empty counts/values"})

        # ---- check 2: DCA <-> actions 3x2 exact reconciliation (read-back) ----
        _h_act, act_rows = _read_csv_rows(paths1["outer_actions_aggregate"])
        _h_dca, dca_rows = _read_csv_rows(paths1["dca"])
        act_index = {(r["fold_held_out"], r["model_id"], r["policy_id"]): r for r in act_rows
                     if r["stratum_type"] == "study_overall"}
        recon_checked = 0
        for r in dca_rows:
            key = (r["fold_held_out"], r["model_id"], r["policy_id"])
            a = act_index.get(key)
            assert a is not None, f"missing actions row for {key}"
            for c in ("tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L"):
                assert r[c] == a[c], f"DCA/actions count mismatch {key} {c}: {r[c]} vs {a[c]}"
            if r["cost_assumption"] == "fixed_action_primary":
                assert float(r["tp_refer"]) == float(a["tb_H"]) + float(a["tb_A"]), f"TP mismatch {key}"
                assert float(r["fp_refer"]) == float(a["od_H"]) + float(a["od_A"]), f"FP mismatch {key}"
                n_t = float(a["n_total"])
                ntb = float(a["n_tb"])
                nod = float(a["n_od"])
                tp = float(r["tp_refer"])
                fp = float(r["fp_refer"])
                ratio = float(r["p_t"]) / (1.0 - float(r["p_t"]))
                assert abs(float(r["nb_policy"]) - (tp / n_t - fp / n_t * ratio)) <= 1e-12, f"NB formula {key}"
                assert abs(float(r["nb_all"]) - (ntb / n_t - nod / n_t * ratio)) <= 1e-12, f"NB_all {key}"
                assert float(r["nb_none"]) == 0.0, "NB_none must be 0"
                assert abs(float(r["net_reduction_per_100"]) - 100.0 * (float(r["nb_policy"]) - float(r["nb_all"])) / ratio) <= 1e-9 * max(1.0, abs(float(r["net_reduction_per_100"]))), f"net formula {key}"
                identity = 100.0 * (tp - ntb) / (n_t * ratio)
                assert abs((float(r["net_reduction_per_100"]) - float(r["raw_od_referrals_spared_per_100"])) - identity) <= 1e-9 * max(1.0, abs(identity), 1e-9), f"raw identity {key}"
            else:
                assert abs(float(r["tp_refer"]) - (float(a["tb_H"]) + GREY_COST * float(a["tb_A"]))) <= 1e-12, f"cA TP {key}"
                assert abs(float(r["fp_refer"]) - (float(a["od_H"]) + GREY_COST * float(a["od_A"]))) <= 1e-12, f"cA FP {key}"
                assert r["cost_assumption"] == "hypothetical_cA_0.5_sensitivity_not_primary"
                assert "hypothetical" in r["cost_label"]
            recon_checked += 1
        assert recon_checked == expected_counts["dca"], f"reconciliation rows {recon_checked}"
        checks.append({"check": "dca_actions_reconciliation_exact", "status": "PASS",
                       "detail": {"rows_reconciled": recon_checked,
                                  "includes": "3x2 counts, TP/FP, NB formulas, locked net_reduction formula, "
                                              "raw-contrast algebraic identity, c_A=0.5 sensitivity rows"}})

        # ---- check 3: zero denominators, not_estimable arm, all-positive subset ----
        for r in act_rows:
            if r["model_id"] == "SS-kTSP-Pair-Platt" and r["fold_held_out"] == "Walter" and r["stratum_type"] == "study_overall":
                assert r["tb_H"] == "0" and r["od_H"] == "0", "kTSP/Walter must have |H| = 0"
                assert r["ppv_h"] == NA_ZERO_DENOM, f"expected {NA_ZERO_DENOM}, got {r['ppv_h']}"
                assert r["npv_l"] != NA_ZERO_DENOM
        zero_den_found = sum(1 for r in act_rows if r["ppv_h"] == NA_ZERO_DENOM)
        assert zero_den_found >= 2, f"expected at least 2 NA: zero_denominator ppv_h cells, got {zero_den_found}"
        checks.append({"check": "zero_denominator_ppv_h_ktsp_walter", "status": "PASS",
                       "detail": {"na_zero_denominator_ppv_h_cells": zero_den_found,
                                  "policy_rows_checked": "binary + empirical_3way for SS-kTSP-Pair-Platt / Walter"}})
        _h_m, met_rows = _read_csv_rows(paths1["outer_metrics"])
        combat_rows = [r for r in met_rows if r["model_id"] == "Ablation-TransductiveComBat-Audit"]
        assert len(combat_rows) == 7, f"expected 7 ComBat metric rows (3 folds + 4 Kaforou strata), got {len(combat_rows)}"
        for r in combat_rows:
            for col in ("auroc", "ap", "brier", "ece", "calibration_slope", "citl"):
                assert r[col] == NOT_ESTIMABLE, f"ComBat {col} must be not_estimable, got {r[col]}"
            assert r["pos_rate"] == NA_ZERO_DENOM
        combat_act = [r for r in act_rows if r["model_id"] == "Ablation-TransductiveComBat-Audit"]
        assert len(combat_act) == 14, f"expected 14 ComBat action rows, got {len(combat_act)}"
        for r in combat_act:
            assert int(r["tb_A"]) == int(r["n_tb"]) and int(r["od_A"]) == int(r["n_od"]), "ComBat rows must all be A"
            assert int(r["tb_H"]) == 0 and int(r["tb_L"]) == 0 and int(r["od_H"]) == 0 and int(r["od_L"]) == 0
        checks.append({"check": "not_estimable_arm_rows_retained", "status": "PASS",
                       "detail": {"metric_rows": len(combat_rows), "action_rows": len(combat_act),
                                  "all_actions_A": True, "no_row_deleted": True}})
        swe = [r for r in met_rows if r["model_id"] == "Sweeney3-GeneSet-DevRefit-v2"
               and r["fold_held_out"] == "Kaforou" and r["stratum_type"] == "study_overall"]
        assert len(swe) == 1
        s = swe[0]
        assert float(s["ap"]) == 1.0, f"all-positive subset AP must be 1.0, got {s['ap']}"
        assert s["auroc"] == NOT_ESTIMABLE, "all-positive subset AUROC must be not_estimable"
        assert s["calibration_slope"] == NOT_ESTIMABLE and s["citl"] == NOT_ESTIMABLE
        assert float(s["pos_rate"]) == 1.0
        checks.append({"check": "all_positive_subset_ap_1_auroc_not_estimable", "status": "PASS",
                       "detail": {"row": "Sweeney3-GeneSet-DevRefit-v2 / Kaforou / study_overall",
                                  "ap": s["ap"], "auroc": s["auroc"],
                                  "scoreable_od": 0, "scoreable_tb": s["scoreable_n_tb"]}})

        # ---- check: full-cohort arithmetic re-derivation across the actions table ----
        for r in act_rows:
            n_tb, n_od, n_t = int(r["n_tb"]), int(r["n_od"]), int(r["n_total"])
            assert int(r["tb_H"]) + int(r["tb_A"]) + int(r["tb_L"]) == n_tb, f"TB counts do not sum {r['model_id']}"
            assert int(r["od_H"]) + int(r["od_A"]) + int(r["od_L"]) == n_od, f"OD counts do not sum {r['model_id']}"
            if r["sens_full"] != NA_ZERO_DENOM:
                assert abs(float(r["sens_full"]) - (int(r["tb_H"]) + int(r["tb_A"])) / n_tb) <= 1e-12
            if r["spec_full"] != NA_ZERO_DENOM:
                assert abs(float(r["spec_full"]) - int(r["od_L"]) / n_od) <= 1e-12
            if r["refer_rate"] != NA_ZERO_DENOM:
                assert abs(float(r["refer_rate"]) - (int(r["tb_H"]) + int(r["tb_A"]) + int(r["od_H"]) + int(r["od_A"])) / n_t) <= 1e-12
            if r["abstain_rate"] != NA_ZERO_DENOM:
                assert abs(float(r["abstain_rate"]) - (int(r["tb_A"]) + int(r["od_A"])) / n_t) <= 1e-12
        checks.append({"check": "full_cohort_arithmetic_recomputed", "status": "PASS",
                       "detail": "every actions row: 3x2 sums, sens/spec/refer/abstain re-derived from counts"})

        # ---- check 4: kernel vs core equivalence ----
        _kernel_vs_core_checks(pred_path, checks)

        # ---- check 5: bootstrap timing ----
        boot_seconds = sum(timing for timing in diag1["timing"].values())
        assert boot_seconds < 300.0, f"bootstrap too slow: {boot_seconds:.1f}s"
        checks.append({"check": "bootstrap_b2000_speed_recorded", "status": "PASS",
                       "detail": {"bootstrap_seconds_total": round(boot_seconds, 3),
                                  "per_phase_seconds": {k: round(v, 3) for k, v in diag1["timing"].items()},
                                  "B": BOOT_B, "seed": BOOT_SEED,
                                  "pipeline_run1_seconds": round(run1_seconds, 3),
                                  "pipeline_run2_seconds": round(run2_seconds, 3)}})

        # ---- check: inner selection read ----
        assert diag1["inner_selection"]["rows"] == 21, f"inner rows {diag1['inner_selection']['rows']}"
        assert diag1["inner_selection"]["missing_pairs"] == 0
        checks.append({"check": "inner_selection_read_and_consistent", "status": "PASS",
                       "detail": diag1["inner_selection"]})

        # ---- check: guard trace ----
        assert not guard["denied_probes"], f"guard denied probes: {guard['denied_probes'][:5]}"
        results_touched = [p for p in guard["opened_paths"] + guard["writes"] if "/results/" in p.replace("\\", "/").casefold()]
        assert not results_touched, f"results/ path touched: {results_touched[:3]}"
        e3_touched = [p for p in guard["opened_paths"] + guard["writes"]
                      if "e3" in p.replace("\\", "/").casefold()]
        assert not e3_touched, f"E3 path touched: {e3_touched[:3]}"
        receipt["guard"] = {
            "denied_probes": len(guard["denied_probes"]),
            "opened_paths_n": len(guard["opened_paths"]),
            "writes_n": len(guard["writes"]),
            "results_v22_loso_written": False,
            "e3_touched": False,
            "data_or_manifests_touched": False,
            "network_or_subprocess_denied": True,
        }
        checks.append({"check": "guard_zero_protected_path_access", "status": "PASS",
                       "detail": {"denied_probes": 0, "results_touched": 0, "e3_touched": 0,
                                  "writes_confirmed": ["tempdir (inputs + 2 output sets)", str(receipt_path)]}})
        checks.append({"check": "no_writes_outside_tempdir_and_selftest_json", "status": "PASS",
                       "detail": "audit hook allowed writes only under the TemporaryDirectory and the receipt path"})

        # Kaforou strata rows exist for every model in both tables
        site_rows = [r for r in met_rows if r["stratum_type"] == "kaforou_site"]
        hiv_rows = [r for r in met_rows if r["stratum_type"] == "kaforou_hiv"]
        assert len(site_rows) == 14 and len(hiv_rows) == 14, f"strata rows {len(site_rows)}/{len(hiv_rows)}"
        assert {r["stratum"] for r in site_rows} == {"Cape Town", "Malawi"}
        assert {r["stratum"] for r in hiv_rows} == {"HIV_pos", "HIV_neg"}
        checks.append({"check": "kaforou_site_and_hiv_strata_rows_emitted", "status": "PASS",
                       "detail": {"site_strata": ["Cape Town", "Malawi"], "hiv_strata": ["HIV_pos", "HIV_neg"],
                                  "rows_metrics": len(site_rows) + len(hiv_rows)}})

        # ablation row-count and transductive labelling
        _h_abl, abl_rows = _read_csv_rows(paths1["ablation_metrics"])
        assert len(abl_rows) == 18
        transductive = [r for r in abl_rows if r["model_id"] in TRANSDUCTIVE_MODEL_IDS]
        assert len(transductive) == 6
        for r in transductive:
            assert r["deployment_scope"] == "transductive_development_audit_not_deployable"
        # Sweeney/Kaforou vs Platt: TB-only intersection -> strict not_estimable contrast
        swe_abl = [r for r in abl_rows if r["model_id"] == "Sweeney3-GeneSet-DevRefit-v2"
                   and r["fold_held_out"] == "Kaforou"]
        assert len(swe_abl) == 1 and swe_abl[0]["delta_auroc"] == NOT_ESTIMABLE
        assert swe_abl[0]["delta_brier"] == NOT_ESTIMABLE
        assert swe_abl[0]["paired_n_od"] == "0" and int(swe_abl[0]["paired_n_tb"]) >= 16, swe_abl[0]["paired_n_tb"]
        checks.append({"check": "ablation_transductive_labels_and_single_class_intersection", "status": "PASS",
                       "detail": {"transductive_rows": len(transductive),
                                  "single_class_intersection_row": "Sweeney3-GeneSet-DevRefit-v2 / Kaforou",
                                  "contrast_rule": "paired_intersection_missing_class -> not_estimable"}})

        # ComBat DCA rows: tp_refer == tb_A == n_tb
        combat_dca = [r for r in dca_rows if r["model_id"] == "Ablation-TransductiveComBat-Audit"
                      and r["cost_assumption"] == "fixed_action_primary"]
        assert len(combat_dca) == 3 * 2 * 46, f"combat dca rows {len(combat_dca)}"
        for r in combat_dca:
            assert int(r["tb_H"]) == 0 and int(r["tb_L"]) == 0
            assert float(r["tp_refer"]) == float(r["tb_A"]) and float(r["fp_refer"]) == float(r["od_A"])
        checks.append({"check": "not_estimable_arm_dca_rows_retained", "status": "PASS",
                       "detail": {"rows": len(combat_dca), "tp_refer_equals_abstentions": True}})

        receipt["status"] = "PASS"
        receipt["timings_seconds"] = {
            "synthetic_generation": receipt.pop("synthetic_generation_seconds"),
            "pipeline_run1": round(run1_seconds, 3),
            "pipeline_run2": round(run2_seconds, 3),
            "bootstrap_total": round(boot_seconds, 3),
        }
        receipt["checks"] = checks
        receipt["warnings"] = diag1["warnings"]
        receipt["row_counts"] = diag1["row_counts"]
        receipt["e3_access"] = False
        receipt["real_data_access"] = False
        receipt["phase3_v22_core_modified"] = False
        receipt["results_v22_loso_written"] = False
        receipt["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        with open(receipt_path, "w", newline="", encoding="utf-8") as fh:
            fh.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        print(f"SELF-TEST PASS: {len(checks)} checks; receipt: {receipt_path}")
        for c in checks:
            print(f"  [PASS] {c['check']}")
        print(f"  bootstrap B={BOOT_B} seed={BOOT_SEED} total={boot_seconds:.2f}s "
              f"(run1={run1_seconds:.2f}s run2={run2_seconds:.2f}s)")
        return 0
    except Exception as exc:  # noqa: BLE001 - receipt must be written on failure too
        receipt["status"] = "FAIL"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        receipt["traceback"] = traceback.format_exc(limit=40)
        receipt["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        try:
            with open(receipt_path, "w", newline="", encoding="utf-8") as fh:
                fh.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        except Exception:
            pass
        raise


def run_real(args: argparse.Namespace) -> int:
    pred_path = Path(args.predictions_csv) if args.predictions_csv else PROJECT_ROOT / "results" / "v2.2" / "loso" / "outer_predictions_development_only.csv"
    inner_path = Path(args.inner_selection_csv) if args.inner_selection_csv else PROJECT_ROOT / "results" / "v2.2" / "loso" / "inner_selection.csv"
    out_dir = Path(args.output_dir) if args.output_dir else PROJECT_ROOT / "results" / "v2.2" / "loso"
    t0 = time.perf_counter()
    tables, diag = compute_all_tables(pred_path, inner_path)
    paths = write_tables(out_dir, tables)
    elapsed = time.perf_counter() - t0
    print(f"outer_metrics rows: {diag['row_counts']['outer_metrics']}")
    print(f"outer_actions_aggregate rows: {diag['row_counts']['outer_actions_aggregate']}")
    print(f"ablation_metrics rows: {diag['row_counts']['ablation_metrics']}")
    print(f"dca rows: {diag['row_counts']['dca']}")
    for w in diag["warnings"]:
        print(f"WARNING: {w}")
    boot_seconds = sum(diag["timing"].values())
    print(f"bootstrap total {boot_seconds:.2f}s; wall {elapsed:.2f}s")
    for name, path in paths.items():
        print(f"wrote {path} (sha256 {sha256_of_file(path)})")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="SAP v2.2 offline development metrics + DCA calculator (brick 11b)")
    parser.add_argument("--predictions-csv", default=None,
                        help="outer_predictions_development_only.csv (default results/v2.2/loso/)")
    parser.add_argument("--inner-selection-csv", default=None, help="inner_selection.csv (default results/v2.2/loso/)")
    parser.add_argument("--output-dir", default=None, help="output directory (default results/v2.2/loso/)")
    parser.add_argument("--selftest-json", default=None,
                        help="self-test receipt path (default logs/v2.2/script11b_synthetic_selftest.json)")
    parser.add_argument("--synthetic-self-test", action="store_true",
                        help="pure synthetic self-test in a temp dir; zero real-data access; guard enforced")
    args = parser.parse_args(argv)
    if args.synthetic_self_test:
        return run_synthetic_self_test(args)
    return run_real(args)


if __name__ == "__main__":
    sys.exit(main())
