#!/usr/bin/env python3
"""12_v22_kaforou_51way_loo.py — SAP v2.0 §8.2 / v2.1 §4.2 Kaforou 51-scenario
leave-one-out development sensitivity (brick 5/6, planner card P4).

For each of the 51 frozen scenarios (kaforou_51_deletion_plan.csv order; each removes
exactly one Malawi HIV-positive Active TB GSM from the fitting/evaluation membership)
x 3 outer held-out studies (IDEA, Kaforou, Walter) x 2 inductive models
(SS-Rank-L2-Platt, Sweeney3-GeneSet-DevRefit-v2; never transductive arms, never E3)
this script emits the exact long table with unique composite primary key

    scenario_id x held_out_study x model_id x policy_id x endpoint

(kaforou_51way_long.csv; 51*3*2*25 = 7,650 rows) and the summary bound table
(kaforou_51way_summary.csv; 3*2*25 = 150 rows grouped by
held_out_study x model_id x policy_id x endpoint).

Affected vs unaffected folds (SAP v2.0 §8.2):
* IDEA and Walter held-out folds put Kaforou on the training side, so every deletion
  changes the training pool: each scenario reruns the full end-to-end pipeline
  (training-side feature screen -> inner two-source candidate selection OOF with the
  L_min + 1e-12 tie rule -> independently regenerated nested replay OOF -> penalized
  Platt calibration + independent binary / empirical-three-way policy locks ->
  final outer refit -> held-out N=1 assessment). reused_lock_sha256 stays "".
* Kaforou held-out folds train on IDEA + Walter, which no deletion touches; only the
  held-out denominator drops (370 -> 369; 195 TB -> 194 TB in the real cohort). The
  canonical IDEA+Walter training lock is computed once in-process, an explicit
  content-addressed dependency graph (training GSM list, labels, raw/rank matrix
  bytes, frozen universe/annotation mapping hash, phase3_v22_core.py hash, and this
  script's hash) is re-derived per scenario and must match byte-for-byte before the
  lock is reused; a mismatch forces an automatic full-rerun fallback whose recomputed
  lock must equal the canonical lock, and reused_lock_sha256 stays "".

Legal acceleration (card spec 5): the single-sample percentile rank u_j=(r_j-0.5)/m
depends only on the sample itself, so each source's rank matrix is computed once per
authorized read and scenarios slice rows out of it (bitwise-equal to re-encoding);
feature screening, inner OOF selection, replay OOF, Platt, both policy locks and the
final base refit are still fully rerun for every affected scenario. Held-out rows are
scored through the accepted core.n1_predict N=1 path.

Non-estimable keys are never deleted: a failed selection/Platt/policy lock keeps all
25 rows of the (scenario, study, model) triple with exact held-out denominators,
status="not_estimable", value="" and a precise reason. ppv_h / npv_l emit the literal
"NA: zero_denominator" marker when |H| or |L| is zero.

Modes
-----
Formal development mode (--execute; authorized window ONLY, never run under the
current card): verifies the control anchors (SAP v2.0/v2.1/v2.2, the Run 6 gate
receipt, phase3_v22_core.py, v22_guarded_io.py at its official baseline) by direct
reads BEFORE guard installation, installs v22_guarded_io.DevStageGuard (default
deny), initializes the disclosure log idempotently, runs synthetic denial probes,
then drives the full real pipeline through per-fold stage_grant +
read_verified_bytes reads (frozen platform mapping, GPT publication anchors,
reconcile_*_metadata, aggregate_matrix_to_universe, the verified 51-GSM deletion
plan and surplus evidence), computes each source's single-sample percentile ranks
exactly once, reruns every affected fold scenario end-to-end, reuses the Kaforou
fold through the content-addressed dependency graph, and writes the two SAP-mandated
outputs through the official DevStageGuard.stage_write_grant +
write_verified_bytes channel (auto-created authorized parents, fsync, real-time
output_write SHA-256 trace lines in logs/v2.2/dev_access.jsonl). A bare invocation
without a mode switch exits with code 2.

Synthetic self-test mode (--synthetic-self-test; the only mode run under the current
card): everything runs inside tempfile.TemporaryDirectory() with zero real-data
access — a DevStageGuard integration smoke on a synthetic v22-guard-selfcheck-* root
exercises the exact dev-mode guarded read path (stage grant, verified bytes, denial
probes, disclosure log, plan/surplus parsing), then a fully synthetic 3-source fixture
with a frozen 51-GSM ordered deletion plan drives the complete pipeline twice for
byte-level determinism, including 9 deliberately engineered platt_class_count_below_10
scenarios (Sweeney / IDEA fold), a content-addressed reuse path for the Kaforou fold
(50 reused scenarios per model), and a deliberately perturbed dependency graph for
scenario S30 that must fall back to a full rerun whose lock equals the canonical one.
The receipt is written to logs/v2.2/script12_synthetic_selftest.json;
results/v2.2/sensitivity/ is never created in this mode.

Red lines honoured by the self-test mode: no listing/opening/reading/hashing of any
data/, manifests/, results/, models/, logs/phase3a/ or logs/v2.2/dev_access.jsonl
file; E3 strictly off; no touch of <external-workspace>; no git operations; a runtime audit-hook
guard denies protected paths and every write outside the temp dir and the receipt.

Usage (exact card command):
  python -I -B -X utf8 scripts/12_v22_kaforou_51way_loo.py --synthetic-self-test

Isolated-mode note: -I disables the user site-packages that holds this machine's
scipy 1.18.0; this module detects a missing scipy and explicitly re-appends the
documented user site directory (recorded in the receipt as scipy_user_site_added).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import math
import os
import re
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
# Isolated-mode scipy availability fix (as in brick 11b; recorded in receipts).
# ---------------------------------------------------------------------------
SCIPY_USER_SITE_ADDED: str | None = None
try:
    if importlib.util.find_spec("scipy") is None:
        _user_site = _site_module.getusersitepackages()
        if _user_site and Path(_user_site).is_dir():
            sys.path.append(str(Path(_user_site)))
            SCIPY_USER_SITE_ADDED = str(Path(_user_site))
except Exception:  # pragma: no cover
    pass

sys.path.insert(0, str(_SCRIPT_DIR))
import numpy as np

import phase3_v22_core as core          # read-only reuse; hash asserted in self-test
import v22_guarded_io as guarded_io     # read-only reuse; hash asserted in self-test

# ---------------------------------------------------------------------------
# Frozen anchors (SAP v2.0 §8.2, v22_guarded_io CONTROL_ANCHORS, planner card P4).
# ---------------------------------------------------------------------------
SAP_V20_SHA256 = "40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7"
SAP_V21_SHA256 = "78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c"
SAP_V22_SHA256 = "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481"
RUN6_RECEIPT_SHA256 = "193a9db76db48e4203fcc59d2bc010252146d2b416ce8342ba11b77fbd44b5fb"
CORE_SHA256 = guarded_io.CONTROL_ANCHORS["phase3_v22_core_sha256"]
GUARDED_IO_SHA256 = "e19b2ce1e1431aa7b5770c520f995237de161cc4fc7ab7069d0ce9c45fa473ab"
PLATFORM_BY_STUDY = {"IDEA": "GPL10558", "Kaforou": "GPL10558",
                     "Walter": "GPL11532"}
# Universe positions of the fixed Sweeney genes; the synthetic fixture keeps (0, 1, 2)
# and the real --execute path resolves them from the frozen annotation universe order.
_SWEENEY_GENE_IDX: tuple[int, ...] = (0, 1, 2)

def set_sweeney_gene_indices(indices: tuple[int, ...]) -> None:
    global _SWEENEY_GENE_IDX
    if len(indices) != 3 or any(int(i) < 0 for i in indices):
        raise ValueError(f"invalid_sweeney_gene_indices:{indices}")
    _SWEENEY_GENE_IDX = tuple(int(i) for i in indices)
DELETION_PLAN_SHA256 = guarded_io.ALLOWED_DEV_INPUTS["manifests/v1.4/kaforou_51_deletion_plan.csv"]
SAP_PRIMARY_TOTAL = 974   # frozen SAP v2.0 §1.2 development pool: IDEA 530 + Kaforou 370 + Walter 74
SURPLUS_GSMS_SHA256 = guarded_io.ALLOWED_DEV_INPUTS["manifests/v1.3/kaforou_surplus_plausible_gsms.csv"]

STUDY_ORDER = ("IDEA", "Kaforou", "Walter")
MODELS = ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2")
MODEL_LEVEL = "model_level"
POLICY_ORDER = (MODEL_LEVEL, "binary", "empirical_3way")
MODEL_LEVEL_ENDPOINTS = ("auroc", "brier")
BINARY_ENDPOINTS = ("tb_refer_rate", "od_defer_rate", "refer_rate",
                    "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L", "policy_feasibility")
THREEWAY_ENDPOINTS = ("tb_refer_rate", "od_defer_rate", "refer_rate", "abstain_rate",
                      "ppv_h", "npv_l", "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L",
                      "policy_feasibility")
ENDPOINTS_BY_POLICY = {MODEL_LEVEL: MODEL_LEVEL_ENDPOINTS,
                       "binary": BINARY_ENDPOINTS, "empirical_3way": THREEWAY_ENDPOINTS}
LONG_COLUMNS = ("scenario_id", "deleted_gsm", "held_out_study", "model_id", "policy_id",
                "endpoint", "n_total", "n_tb", "n_od", "abstain_n", "status", "value",
                "reason", "reused_lock_sha256")
SUMMARY_COLUMNS = ("held_out_study", "model_id", "policy_id", "endpoint",
                   "n_scenarios_total", "n_estimable", "n_not_estimable",
                   "min_value", "median_value", "max_value",
                   "n_total_min", "n_total_max", "n_tb_min", "n_tb_max",
                   "n_od_min", "n_od_max", "n_reused_lock_scenarios")
DEV_OUTPUT_PATHS = ("results/v2.2/sensitivity/kaforou_51way_long.csv",
                    "results/v2.2/sensitivity/kaforou_51way_summary.csv")
GSM_RE = re.compile(r"GSM\d+")
NOT_ESTIMABLE = "not_estimable"
NA_ZERO_DENOM = "NA: zero_denominator"
CLIP_LO, CLIP_HI = 1e-6, 1.0 - 1e-6
PERTURBED_SCENARIO = "S30"
PLATT_FAILURE_SCENARIOS = ("S01", "S02")
SYN_UNIVERSE_N = 60
SYN_SWEENEY_IDX = (7, 19, 41)   # deliberately NOT (0, 1, 2): proves index generalization


def _syn_gene_ids() -> tuple[str, ...]:
    ids = [f"G{idx:05d}" for idx in range(SYN_UNIVERSE_N)]
    ids[SYN_SWEENEY_IDX[0]] = "GBP5"
    ids[SYN_SWEENEY_IDX[1]] = "DUSP3"
    ids[SYN_SWEENEY_IDX[2]] = "KLF2"
    return tuple(ids)


SYN_GENE_IDS = _syn_gene_ids()


# ---------------------------------------------------------------------------
# Small shared helpers.
# ---------------------------------------------------------------------------

def fmt(x: Any) -> str:
    if isinstance(x, str):
        return x
    if x is None:
        return ""
    v = float(x)
    if not math.isfinite(v):
        raise ValueError(f"nonfinite_value_leak:{v}")
    if v == 0.0:
        v = 0.0
    return format(v, ".12g")


def sha256_of_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def render_csv_bytes(columns: tuple[str, ...], rows: list[dict[str, str]]) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator=chr(10))
    writer.writerow(columns)
    for r in rows:
        writer.writerow([r.get(c, "") for c in columns])
    return buffer.getvalue().encode("utf-8")


def write_csv_rows(path: Path, columns: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    path.write_bytes(render_csv_bytes(columns, rows))


def parse_deletion_plan_bytes(payload: bytes) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Frozen-order 51-GSM deletion plan; schema-tolerant GSM column detection."""
    reader = csv.DictReader(io.TextIOWrapper(io.BytesIO(payload), encoding="utf-8-sig", newline=""))
    header = [h.strip() for h in (reader.fieldnames or [])]
    rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    if not rows:
        raise ValueError("deletion_plan_empty")
    gsm_columns = [c for c in header if c and all(GSM_RE.fullmatch(r.get(c, "")) for r in rows if r.get(c, ""))]
    if not gsm_columns:
        raise ValueError("deletion_plan_has_no_gsm_column")
    gsms = tuple(r[gsm_columns[0]] for r in rows)
    if len(set(gsms)) != len(gsms):
        raise ValueError("deletion_plan_duplicate_gsm")
    id_column = next((c for c in header if c and c.casefold() in ("scenario_id", "scenario", "id")
                      and len({r.get(c, "") for r in rows}) == len(rows)), None)
    scenario_ids = tuple(row[id_column] if id_column else f"S{index:02d}"
                         for index, row in enumerate(rows, start=1))
    return scenario_ids, gsms


def parse_surplus_bytes(payload: bytes) -> frozenset[str]:
    reader = csv.DictReader(io.TextIOWrapper(io.BytesIO(payload), encoding="utf-8-sig", newline=""))
    header = [h.strip() for h in (reader.fieldnames or [])]
    rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    gsm_columns = [c for c in header if c and any(GSM_RE.fullmatch(r.get(c, "")) for r in rows)]
    if not gsm_columns:
        raise ValueError("surplus_file_has_no_gsm_column")
    values = {r[gsm_columns[0]] for r in rows if GSM_RE.fullmatch(r.get(gsm_columns[0], ""))}
    if not values:
        raise ValueError("surplus_file_empty")
    return frozenset(values)


def usable_masks(raw: np.ndarray, universe_n: int) -> dict[str, np.ndarray]:
    coverage_ok = (5 * np.isfinite(raw).sum(axis=1).astype(np.int64) >= 4 * universe_n)
    sweeney_ok = coverage_ok & np.isfinite(raw[:, list(_SWEENEY_GENE_IDX)]).all(axis=1)
    return {"coverage_ok": coverage_ok, "sweeney_ok": sweeney_ok}


def rank_matrix_from_raw(raw: np.ndarray) -> np.ndarray:
    """Per-sample percentile ranks computed once; scenarios slice rows (bitwise-equal)."""
    out = np.empty_like(raw)
    for i in range(raw.shape[0]):
        encoded, _mask = core.sample_rank(raw[i])
        out[i] = encoded
    return out


# ---------------------------------------------------------------------------
# Fold pipeline (shared by dev mode and synthetic self-test).
# ---------------------------------------------------------------------------

def _model_usable(model_id: str, view: dict[str, Any]) -> np.ndarray:
    return view["sweeney_ok"] if model_id == MODELS[1] else view["coverage_ok"]


def _source_view(pool: dict[str, Any], gsm_index: dict[str, int], gsm_list: list[str]) -> dict[str, Any]:
    idx = np.asarray([gsm_index[g] for g in gsm_list], dtype=np.int64)
    return {"gsms": gsm_list, "y": pool["y"][idx], "raw": pool["raw"][idx],
            "ranks": pool["ranks"][idx], "coverage_ok": pool["coverage_ok"][idx],
            "sweeney_ok": pool["sweeney_ok"][idx]}


def fold_denominators(pool: dict[str, Any], gsm_index: dict[str, int], held_out: str,
                      exclude_gsm: str | None) -> tuple[int, int, int]:
    g = [x for x in pool["gsms"] if x != (exclude_gsm or "")]
    idx = np.asarray([gsm_index[x] for x in g], dtype=np.int64)
    y = pool["y"][idx]
    return len(g), int((y == 1).sum()), int((y == 0).sum())


def fit_ssrank_base(ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                    gene_ids: tuple[str, ...], k: int, c_value: float,
                    screen_cache: dict[Any, Any]) -> dict[str, Any]:
    if "master" not in screen_cache:
        # The full effect order inside screen_complete_features is k-independent, so
        # one heavy screen at the largest feasible grid K serves every smaller k as a
        # bitwise-equal prefix slice (mathematically identical, big real-data speedup).
        for probe_k in sorted(core.RANK_K_GRID, reverse=True):
            try:
                screen_cache["master"] = core.screen_complete_features(
                    ranks, labels, studies, gene_ids, probe_k)
                screen_cache["master_k"] = probe_k
                break
            except core.NotEstimable:
                continue
    if "master" not in screen_cache or k > screen_cache["master_k"]:
        raise core.NotEstimable("screen_fewer_than_K_complete_genes")
    selected = screen_cache["master"][:k]
    design = ranks[:, selected]
    weights = core.equal_study_weights(studies)
    means = np.average(design, axis=0, weights=weights)
    fitted = core.fit_weighted_l2(design - means, labels, weights, c_value)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise core.NotEstimable("screened_l2_nonconvergence_or_nonfinite")
    return {"kind": "ss_rank_l2", "features": np.asarray(selected, dtype=np.int64),
            "intercept": fitted.intercept, "coefficients": np.asarray(fitted.coefficients, dtype=np.float64),
            "means": np.asarray(means, dtype=np.float64)}


def fit_sweeney_base(ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                     c_value: float) -> dict[str, Any]:
    design = ranks[:, list(_SWEENEY_GENE_IDX)]
    if np.unique(labels).size != 2:
        raise core.NotEstimable("sweeney_single_class_training_study")
    weights = core.equal_study_weights(studies)
    means = np.average(design, axis=0, weights=weights)
    fitted = core.fit_weighted_l2(design - means, labels, weights, c_value)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise core.NotEstimable("sweeney_l2_nonconvergence_or_nonfinite")
    return {"kind": "sweeney3_generefit_v2",
            "features": np.asarray(_SWEENEY_GENE_IDX, dtype=np.int64),
            "intercept": fitted.intercept, "coefficients": np.asarray(fitted.coefficients, dtype=np.float64),
            "means": np.asarray(means, dtype=np.float64)}


def fit_model_base(model_id: str, ranks: np.ndarray, labels: np.ndarray, studies: np.ndarray,
                   gene_ids: tuple[str, ...], k: int | None, c_value: float,
                   screen_cache: dict[int, np.ndarray]) -> dict[str, Any]:
    if model_id == MODELS[0]:
        return fit_ssrank_base(ranks, labels, studies, gene_ids, int(k), c_value, screen_cache)
    return fit_sweeney_base(ranks, labels, studies, c_value)


def predict_logits(base: dict[str, Any], rank_rows: np.ndarray) -> np.ndarray:
    """Per-row logits with the SAP v2.0 §2.2 mask-aware rules.

    Sweeney3 requires all three fixed genes valid (any missing -> NaN). SS-Rank-L2
    applies the 80% selected-feature coverage rule with the exact L1 renormalization
    multiplier sum_all|beta| / sum_obs|beta| (full validity -> multiplier exactly
    1.0); rows below 80% coverage, or with zero observed L1 weight on a partial
    row, return NaN and abstain — matching core.n1_predict bit-for-bit on full rows
    and to <= 1e-12 on renormalized partial rows."""
    features = base["features"]
    x = rank_rows[:, features]
    beta = base["coefficients"]
    means = base["means"]
    finite = np.isfinite(x)
    full = finite.all(axis=1)
    eta = np.full(rank_rows.shape[0], np.nan, dtype=np.float64)
    rows = np.flatnonzero(full)
    if rows.size:
        eta[rows] = base["intercept"] + (x[rows] - means) @ beta
    if base["kind"] == "sweeney3_generefit_v2":
        return eta
    k = int(len(features))
    observed = finite.sum(axis=1)
    partial = (5 * observed >= 4 * k) & ~full
    rows = np.flatnonzero(partial)
    if rows.size:
        delta = np.where(finite[rows], x[rows] - means, 0.0)
        contrib = np.where(finite[rows], beta * delta, 0.0)
        partial_sum = contrib.sum(axis=1)
        abs_beta = np.abs(beta)
        obs_weight = (finite[rows] * abs_beta).sum(axis=1)
        keep = obs_weight > 0
        if keep.any():
            multiplier = float(abs_beta.sum()) / obs_weight[keep]
            eta[rows[keep]] = base["intercept"] + multiplier * partial_sum[keep]
    return eta


def candidate_grid(model_id: str) -> tuple[tuple[int | None, float], ...]:
    if model_id == MODELS[0]:
        return tuple((k, c) for k in core.RANK_K_GRID for c in core.L2_C_GRID)
    return tuple((None, c) for c in core.L2_C_GRID)


def _fit_single_source(model_id: str, view: dict[str, Any], gene_ids: tuple[str, ...],
                       k: int | None, c_value: float, screen_cache: dict[int, np.ndarray]
                       ) -> dict[str, Any]:
    usable = _model_usable(model_id, view)
    ranks = view["ranks"][usable]
    labels = view["y"][usable]
    studies = np.zeros(len(labels), dtype=np.int64)
    return fit_model_base(model_id, ranks, labels, studies, gene_ids, k, c_value, screen_cache)


def _sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-x))


def select_recipe(model_id: str, train_views: list[dict[str, Any]],
                  gene_ids: tuple[str, ...], audit: dict[str, Any]) -> tuple[int | None, float]:
    """Inner two-source selection OOF with the L_min + 1e-12 tie rule (SAP v2.0 §3.1).

    Every candidate must fit both single-source splits; losses compare on the common
    set scored by every feasible candidate, fixed before examining losses; a
    validation source losing either class on that common set makes the fold's
    selection not_estimable.
    """
    screen_cache: dict[Any, Any] = {}
    oof_store: dict[tuple[int | None, float], list[np.ndarray]] = {}
    infeasible: list[dict[str, Any]] = []
    screen_caches: list[dict[Any, Any]] = [{}, {}]  # one per fit source (never shared)
    for k, c in candidate_grid(model_id):
        arrays: list[np.ndarray | None] = [None, None]  # aligned by validation-source index
        feasible = True
        for fit_i, val_i in ((0, 1), (1, 0)):
            try:
                base = _fit_single_source(model_id, train_views[fit_i], gene_ids, k, c, screen_caches[fit_i])
            except core.NotEstimable as exc:
                infeasible.append({"K": k, "C": c, "reason": str(exc)})
                feasible = False
                break
            logits = predict_logits(base, train_views[val_i]["ranks"])
            valid = _model_usable(model_id, train_views[val_i]) & np.isfinite(logits)
            arrays[val_i] = np.where(valid, logits, np.nan)
        if feasible:
            oof_store[(k, c)] = arrays  # type: ignore[assignment]
    if not oof_store:
        raise core.NotEstimable("selection_no_feasible_candidate")
    per_source_common: list[np.ndarray] = []
    for src_i, view in enumerate(train_views):
        mask: np.ndarray | None = None
        for arrays in oof_store.values():
            m = np.isfinite(arrays[src_i])
            mask = m.copy() if mask is None else (mask & m)
        if np.unique(view["y"][mask]).size != 2:
            raise core.NotEstimable("selection_common_oof_single_class")
        per_source_common.append(mask)
    losses: dict[tuple[int | None, float], float] = {}
    for key, arrays in oof_store.items():
        per_study: list[float] = []
        for src_i, view in enumerate(train_views):
            mask = per_source_common[src_i]
            eta = arrays[src_i][mask]
            p = np.clip(_sigmoid(eta), CLIP_LO, CLIP_HI)
            y_take = view["y"][mask]
            per_study.append(float(np.mean(np.where(y_take == 1, -np.log(p), -np.log1p(-p)))))
        losses[key] = float(np.mean(per_study))
    best = min(losses.values())
    tied = [key for key, loss in losses.items() if loss <= best + 1e-12]
    chosen = min(tied, key=lambda key: (0 if key[0] is None else key[0], key[1]))
    audit["selection"] = {"feasible_n": len(oof_store), "infeasible_n": len(infeasible),
                          "infeasible": infeasible,
                          "l_min": best, "chosen_K": chosen[0], "chosen_C": chosen[1],
                          "losses": {f"K={k},C={c}": v for (k, c), v in sorted(
                              losses.items(), key=lambda kv: (0 if kv[0][0] is None else kv[0][0], kv[0][1]))}}
    return chosen


def replay_oof_logits(model_id: str, chosen: tuple[int | None, float],
                       train_views: list[dict[str, Any]], gene_ids: tuple[str, ...]
                       ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Independently regenerate both held-source nested OOF logits (SAP v2.1 §2.3)."""
    screen_caches: list[dict[Any, Any]] = [{}, {}]  # one per fit source
    lengths = [len(v["gsms"]) for v in train_views]
    oof = np.full(sum(lengths), np.nan)
    for fit_i, val_i in ((0, 1), (1, 0)):
        base = _fit_single_source(model_id, train_views[fit_i], gene_ids, chosen[0], chosen[1],
                                  screen_caches[fit_i])
        logits = predict_logits(base, train_views[val_i]["ranks"])
        valid = _model_usable(model_id, train_views[val_i]) & np.isfinite(logits)
        start = sum(lengths[:val_i])
        oof[start:start + lengths[val_i]] = np.where(valid, logits, np.nan)
    labels = np.concatenate([v["y"] for v in train_views]).astype(np.int64)
    studies = np.concatenate([np.full(len(v["gsms"]), i, dtype=np.int64)
                              for i, v in enumerate(train_views)])
    return oof, labels, studies


def _lock_record(lock: dict[str, Any]) -> dict[str, Any]:
    base = lock["base"]
    return {"model_id": lock["model_id"], "held_out": lock["held_out"],
            "selected_K": lock["selected_K"], "selected_C": lock["selected_C"],
            "platt": lock["platt"], "binary": lock["binary"], "grey": lock["grey"],
            "base": {"features": [int(v) for v in base["features"]],
                     "intercept": float(base["intercept"]),
                     "coefficients": [float(v) for v in base["coefficients"]],
                     "means": [float(v) for v in base["means"]]}}


def train_fold_lock(model_id: str, held_out: str, pools: dict[str, dict[str, Any]],
                    gsm_index: dict[str, int], gene_ids: tuple[str, ...], universe_n: int,
                    *, exclude_gsm: str | None = None) -> dict[str, Any]:
    """Full end-to-end training pipeline for one (model, fold[, scenario]) context."""
    sources = [s for s in STUDY_ORDER if s != held_out]
    views = [_source_view(pools[s], gsm_index, [g for g in pools[s]["gsms"] if g != (exclude_gsm or "")])
            for s in sources]
    audit: dict[str, Any] = {"model_id": model_id, "held_out": held_out,
                             "exclude_gsm": exclude_gsm or ""}
    k, c = select_recipe(model_id, views, gene_ids, audit)
    oof, labels, studies = replay_oof_logits(model_id, (k, c), views, gene_ids)
    calibrator, binary, grey, _ = core.lock_oof_probability_map(oof, labels, studies, use_platt=True)
    screen_cache: dict[Any, Any] = {}
    full_ranks = np.concatenate([v["ranks"] for v in views])
    full_labels = np.concatenate([v["y"] for v in views])
    full_studies = np.concatenate([np.full(len(v["gsms"]), i, dtype=np.int64)
                                   for i, v in enumerate(views)])
    usable_full = np.concatenate([_model_usable(model_id, v) for v in views])
    base = fit_model_base(model_id, full_ranks[usable_full], full_labels[usable_full],
                          full_studies[usable_full], gene_ids, k, c, screen_cache)
    lock = {"model_id": model_id, "held_out": held_out, "selected_K": k, "selected_C": c,
            "platt": calibrator, "binary": binary, "grey": grey, "base": base, "audit": audit}
    lock["lock_sha256"] = core.sha256_bytes(core.canonical_json(_lock_record(lock)))
    return lock


def assess_fold(model_id: str, held_out: str, pools: dict[str, dict[str, Any]],
                gsm_index: dict[str, int], lock: dict[str, Any], universe_n: int,
                *, exclude_gsm: str | None = None) -> dict[str, Any]:
    """Score the held-out rows through the accepted core.n1_predict N=1 path."""
    gsm_list = [g for g in pools[held_out]["gsms"] if g != (exclude_gsm or "")]
    view = _source_view(pools[held_out], gsm_index, gsm_list)
    base = lock["base"]
    calibrator = lock["platt"]
    platt = None if calibrator is None else (float(calibrator["intercept"]), float(calibrator["slope"]))
    grey_cuts = (-1.0, 0.0) if lock["grey"]["cuts"] is None else (float(lock["grey"]["cuts"][0]),
                                                                 float(lock["grey"]["cuts"][1]))
    rows = []
    for i in range(len(view["gsms"])):
        pred = core.n1_predict(view["raw"][i], tuple(int(v) for v in base["features"]),
                              tuple(float(v) for v in base["coefficients"]),
                              float(base["intercept"]),
                              tuple(float(v) for v in base["means"]),
                              platt=platt, binary_cut=float(lock["binary"]["threshold"]),
                              grey_cuts=grey_cuts, universe_n=universe_n)
        rows.append({"gsm": view["gsms"][i], "y": int(view["y"][i]), "logit": pred.raw_logit,
                     "prob": pred.probability, "binary": pred.binary_action,
                     "grey": pred.grey_action, "reason": pred.reason})
    return {"rows": rows, "n_total": len(rows),
            "n_tb": int(sum(1 for r in rows if r["y"] == 1)),
            "n_od": int(sum(1 for r in rows if r["y"] == 0))}


def dependency_graph_hash(train_gsms: list[str], train_labels: np.ndarray,
                          train_raw: np.ndarray, train_ranks: np.ndarray,
                          universe_map_sha256: str, core_sha256: str, script_sha256: str,
                          sentinel: str | None = None) -> str:
    payload = core.canonical_json({
        "train_gsm_list": list(train_gsms),
        "train_labels": [int(v) for v in train_labels],
        "train_raw_matrix_sha256": sha256_bytes(np.ascontiguousarray(train_raw, dtype=np.float64).tobytes()),
        "train_rank_matrix_sha256": sha256_bytes(np.ascontiguousarray(train_ranks, dtype=np.float64).tobytes()),
        "universe_annotation_mapping_sha256": universe_map_sha256,
        "phase3_v22_core_sha256": core_sha256,
        "script_sha256": script_sha256,
        "graph_sentinel": sentinel or "",
    })
    return core.sha256_bytes(payload)


# ---------------------------------------------------------------------------
# Long/summary table builders.
# ---------------------------------------------------------------------------

def _rate(num: int, den: int) -> tuple[str, str, str]:
    if den == 0:
        return NA_ZERO_DENOM, NOT_ESTIMABLE, "zero_denominator"
    return fmt(num / den), "estimable", ""


def build_triple_rows(scenario_id: str, deleted_gsm: str, held_out: str, model_id: str,
                      denominators: tuple[int, int, int],
                      assessment: dict[str, Any] | None, lock: dict[str, Any] | None,
                      reused_sha: str, failure_reason: str | None) -> list[dict[str, str]]:
    """Exactly 25 rows per (scenario, study, model); non-estimable keys retained."""
    n_total, n_tb, n_od = denominators
    out: list[dict[str, str]] = []

    def base_row(policy_id: str, endpoint: str) -> dict[str, str]:
        return {"scenario_id": scenario_id, "deleted_gsm": deleted_gsm, "held_out_study": held_out,
                "model_id": model_id, "policy_id": policy_id, "endpoint": endpoint,
                "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
                "abstain_n": "", "status": "", "value": "", "reason": "",
                "reused_lock_sha256": reused_sha}

    if assessment is None:
        for policy_id in POLICY_ORDER:
            for endpoint in ENDPOINTS_BY_POLICY[policy_id]:
                row = base_row(policy_id, endpoint)
                row["status"] = NOT_ESTIMABLE
                row["reason"] = failure_reason or "fold_pipeline_not_estimable"
                out.append(row)
        return out

    rows = assessment["rows"]
    scored = [r for r in rows if r["reason"] == "SCORED" and r["prob"] is not None]
    unscoreable_n = len(rows) - len(scored)
    logits = np.asarray([r["logit"] for r in scored], dtype=np.float64)
    probs = np.asarray([r["prob"] for r in scored], dtype=np.float64)
    ys = np.asarray([r["y"] for r in scored], dtype=np.int64)

    def point(fn, *args) -> tuple[str, str, str]:
        try:
            return fmt(fn(*args)), "estimable", ""
        except core.NotEstimable as exc:
            return NOT_ESTIMABLE, NOT_ESTIMABLE, str(exc)

    auroc_v, auroc_s, auroc_r = point(core.ranking_auc, logits, ys)
    brier_v, brier_s, brier_r = point(core.brier_score, probs, ys.astype(np.float64))
    for endpoint, value, status, reason in (("auroc", auroc_v, auroc_s, auroc_r),
                                            ("brier", brier_v, brier_s, brier_r)):
        row = base_row(MODEL_LEVEL, endpoint)
        row.update({"value": value, "status": status, "reason": reason,
                    "abstain_n": str(unscoreable_n)})
        out.append(row)

    for policy_id, action_key, status_key in (("binary", "binary", "binary"),
                                              ("empirical_3way", "grey", "grey")):
        counts = {"tb_H": 0, "tb_A": 0, "tb_L": 0, "od_H": 0, "od_A": 0, "od_L": 0}
        for r in rows:
            action = r[action_key]
            if action not in ("H", "A", "L"):
                raise ValueError(f"invalid_action:{action}")
            counts[f"{'tb' if r['y'] == 1 else 'od'}_{action}"] += 1
        h_total = counts["tb_H"] + counts["od_H"]
        l_total = counts["tb_L"] + counts["od_L"]
        for endpoint in ENDPOINTS_BY_POLICY[policy_id]:
            row = base_row(policy_id, endpoint)
            row["abstain_n"] = str(counts["tb_A"] + counts["od_A"])
            if endpoint in ("tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L"):
                row.update({"value": str(counts[endpoint]), "status": "estimable"})
            elif endpoint == "tb_refer_rate":
                row.update(dict(zip(("value", "status", "reason"),
                                    _rate(counts["tb_H"] + counts["tb_A"], n_tb))))
            elif endpoint == "od_defer_rate":
                row.update(dict(zip(("value", "status", "reason"), _rate(counts["od_L"], n_od))))
            elif endpoint == "refer_rate":
                row.update(dict(zip(("value", "status", "reason"),
                                    _rate(counts["tb_H"] + counts["tb_A"] + counts["od_H"] + counts["od_A"], n_total))))
            elif endpoint == "abstain_rate":
                row.update(dict(zip(("value", "status", "reason"),
                                    _rate(counts["tb_A"] + counts["od_A"], n_total))))
            elif endpoint == "ppv_h":
                row.update(dict(zip(("value", "status", "reason"), _rate(counts["tb_H"], h_total))))
            elif endpoint == "npv_l":
                row.update(dict(zip(("value", "status", "reason"), _rate(counts["od_L"], l_total))))
            elif endpoint == "policy_feasibility":
                row.update({"value": lock[status_key]["status"], "status": "estimable"})
            out.append(row)
    return out


def build_summary(long_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    for r in long_rows:
        groups.setdefault((r["held_out_study"], r["model_id"], r["policy_id"], r["endpoint"]), []).append(r)
    out: list[dict[str, str]] = []
    for study in STUDY_ORDER:
        for model_id in MODELS:
            for policy_id in POLICY_ORDER:
                for endpoint in ENDPOINTS_BY_POLICY[policy_id]:
                    rows = groups.get((study, model_id, policy_id, endpoint), [])
                    if len(rows) != 51:
                        raise ValueError(f"summary_group_size:{study}/{model_id}/{policy_id}/{endpoint}:{len(rows)}")
                    estimable = [r for r in rows if r["status"] == "estimable" and r["value"] != ""]
                    not_estimable_n = len(rows) - len(estimable)
                    values = sorted(float(r["value"]) for r in estimable
                                    if r["endpoint"] != "policy_feasibility")
                    n_total_vals = [int(r["n_total"]) for r in rows if r["n_total"] != ""]
                    n_tb_vals = [int(r["n_tb"]) for r in rows if r["n_tb"] != ""]
                    n_od_vals = [int(r["n_od"]) for r in rows if r["n_od"] != ""]
                    reused_n = sum(1 for r in rows if r["reused_lock_sha256"])
                    out.append({"held_out_study": study, "model_id": model_id,
                                "policy_id": policy_id, "endpoint": endpoint,
                                "n_scenarios_total": "51", "n_estimable": str(len(estimable)),
                                "n_not_estimable": str(not_estimable_n),
                                "min_value": fmt(min(values)) if values else "",
                                "median_value": fmt(float(np.median(values))) if values else "",
                                "max_value": fmt(max(values)) if values else "",
                                "n_total_min": str(min(n_total_vals)) if n_total_vals else "",
                                "n_total_max": str(max(n_total_vals)) if n_total_vals else "",
                                "n_tb_min": str(min(n_tb_vals)) if n_tb_vals else "",
                                "n_tb_max": str(max(n_tb_vals)) if n_tb_vals else "",
                                "n_od_min": str(min(n_od_vals)) if n_od_vals else "",
                                "n_od_max": str(max(n_od_vals)) if n_od_vals else "",
                                "n_reused_lock_scenarios": str(reused_n)})
    return out


# ---------------------------------------------------------------------------
# Scenario driver.
# ---------------------------------------------------------------------------

def _fresh_diagnostics() -> dict[str, Any]:
    return {"full_rerun_trainings": 0, "canonical_locks": 0,
            "reuse_evaluations": 0, "fallback_full_reruns": 0}


def train_fold_kaforou(train_pools: dict[str, dict[str, Any]], gsm_index: dict[str, int],
                       gene_ids: tuple[str, ...], universe_n: int, universe_map_sha256: str,
                       core_sha256: str, script_sha256: str,
                       scenario_ids: tuple[str, ...], deleted_gsms: tuple[str, ...],
                       graph_sentinels: dict[str, str] | None = None
                       ) -> tuple[list[tuple[str, str, str, dict[str, Any] | None, str, str]], dict[str, Any]]:
    """Kaforou fold STAGE 1 (training sealing; training-side pools only): the
    canonical IDEA+Walter lock per model plus the per-scenario content-addressed
    reuse decision (or the automatic full-rerun fallback on graph mismatch)."""
    graph_sentinels = graph_sentinels or {}
    diagnostics = _fresh_diagnostics()
    train_gsms = [g for s in ("IDEA", "Walter") for g in train_pools[s]["gsms"]]
    train_labels = np.concatenate([train_pools[s]["y"] for s in ("IDEA", "Walter")])
    train_raw = np.concatenate([train_pools[s]["raw"] for s in ("IDEA", "Walter")])
    train_ranks = np.concatenate([train_pools[s]["ranks"] for s in ("IDEA", "Walter")])
    canonical: dict[str, dict[str, Any]] = {}
    for model_id in MODELS:
        lock = train_fold_lock(model_id, "Kaforou", train_pools, gsm_index, gene_ids, universe_n)
        graph = dependency_graph_hash(train_gsms, train_labels, train_raw, train_ranks,
                                      universe_map_sha256, core_sha256, script_sha256)
        canonical[model_id] = {"lock": lock, "graph_sha256": graph}
        diagnostics["canonical_locks"] += 1
    sealed: list[tuple[str, str, str, dict[str, Any] | None, str, str]] = []
    for scenario_id, deleted_gsm in zip(scenario_ids, deleted_gsms, strict=True):
        for model_id in MODELS:
            graph = dependency_graph_hash(train_gsms, train_labels, train_raw, train_ranks,
                                          universe_map_sha256, core_sha256, script_sha256,
                                          sentinel=graph_sentinels.get(scenario_id))
            if graph == canonical[model_id]["graph_sha256"]:
                diagnostics["reuse_evaluations"] += 1
                sealed.append((scenario_id, deleted_gsm, model_id,
                               canonical[model_id]["lock"], "", canonical[model_id]["lock"]["lock_sha256"]))
            else:
                lock = train_fold_lock(model_id, "Kaforou", train_pools, gsm_index, gene_ids, universe_n)
                if lock["lock_sha256"] != canonical[model_id]["lock"]["lock_sha256"]:
                    raise ValueError("fallback_lock_differs_from_canonical")
                diagnostics["fallback_full_reruns"] += 1
                sealed.append((scenario_id, deleted_gsm, model_id, lock, "", ""))
    return sealed, diagnostics


def assess_fold_kaforou(heldout_pool: dict[str, Any], gsm_index: dict[str, int], universe_n: int,
                        sealed: list[tuple[str, str, str, dict[str, Any] | None, str, str]],
                        progress: Any = None) -> list[dict[str, str]]:
    """Kaforou fold STAGE 2 (held-out scoring): only after every training decision is
    sealed, the freshly (re-)read held-out pool is scored lock by lock."""
    long_rows: list[dict[str, str]] = []
    pools = {"Kaforou": heldout_pool}
    for s_index, (scenario_id, deleted_gsm, model_id, lock, failure, reused_sha) in enumerate(sealed, start=1):
        denoms = fold_denominators(heldout_pool, gsm_index, "Kaforou", deleted_gsm)
        if lock is None:
            long_rows.extend(build_triple_rows(scenario_id, deleted_gsm, "Kaforou", model_id,
                                               denoms, None, None, reused_sha, failure))
        else:
            assessment = assess_fold(model_id, "Kaforou", pools, gsm_index, lock,
                                      universe_n, exclude_gsm=deleted_gsm)
            long_rows.extend(build_triple_rows(scenario_id, deleted_gsm, "Kaforou", model_id,
                                               denoms, assessment, lock, reused_sha, None))
        if progress is not None:
            progress(f"S{s_index:02d}/51 Kaforou-fold held-out scored")
    return long_rows


def train_fold_affected(held_out: str, train_pools: dict[str, dict[str, Any]],
                        gsm_index: dict[str, int], gene_ids: tuple[str, ...], universe_n: int,
                        scenario_ids: tuple[str, ...], deleted_gsms: tuple[str, ...]
                        ) -> tuple[list[tuple[str, str, str, dict[str, Any] | None, str, str]], dict[str, Any]]:
    """IDEA / Walter fold STAGE 1 (training sealing; training-side pools only — the
    held-out pool is not even passed in). Every scenario reruns the full end-to-end
    pipeline: screen, selection OOF, replay OOF, Platt, both policy locks, refit."""
    diagnostics = _fresh_diagnostics()
    sealed: list[tuple[str, str, str, dict[str, Any] | None, str, str]] = []
    for scenario_id, deleted_gsm in zip(scenario_ids, deleted_gsms, strict=True):
        for model_id in MODELS:
            try:
                lock = train_fold_lock(model_id, held_out, train_pools, gsm_index, gene_ids,
                                       universe_n, exclude_gsm=deleted_gsm)
                diagnostics["full_rerun_trainings"] += 1
                sealed.append((scenario_id, deleted_gsm, model_id, lock, "", ""))
            except core.NotEstimable as exc:
                diagnostics["full_rerun_trainings"] += 1
                sealed.append((scenario_id, deleted_gsm, model_id, None, f"fold_pipeline:{exc}", ""))
    return sealed, diagnostics


def assess_fold_affected(held_out: str, heldout_pool: dict[str, Any], gsm_index: dict[str, int],
                         universe_n: int,
                         sealed: list[tuple[str, str, str, dict[str, Any] | None, str, str]],
                         progress: Any = None) -> list[dict[str, str]]:
    """IDEA / Walter fold STAGE 2 (held-out scoring): only after every lock is sealed,
    the freshly (re-)read held-out pool is scored lock by lock."""
    long_rows: list[dict[str, str]] = []
    pools = {held_out: heldout_pool}
    denoms = fold_denominators(heldout_pool, gsm_index, held_out, None)
    for s_index, (scenario_id, deleted_gsm, model_id, lock, failure, reused_sha) in enumerate(sealed, start=1):
        if lock is None:
            long_rows.extend(build_triple_rows(scenario_id, deleted_gsm, held_out, model_id,
                                               denoms, None, None, reused_sha, failure))
        else:
            assessment = assess_fold(model_id, held_out, pools, gsm_index, lock,
                                     universe_n, exclude_gsm=None)
            long_rows.extend(build_triple_rows(scenario_id, deleted_gsm, held_out, model_id,
                                               denoms, assessment, lock, reused_sha, None))
        if progress is not None:
            progress(f"S{s_index:02d}/51 {held_out}-fold held-out scored")
    return long_rows


def run_all_scenarios(pools: dict[str, dict[str, Any]], gsm_index: dict[str, int],
                      gene_ids: tuple[str, ...], universe_n: int, universe_map_sha256: str,
                      core_sha256: str, script_sha256: str,
                      scenario_ids: tuple[str, ...], deleted_gsms: tuple[str, ...],
                      graph_sentinels: dict[str, str] | None = None,
                      progress: Any = None) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, Any]]:
    """51 frozen-order scenarios x 3 folds x 2 models in a strict two-phase order per
    fold (mirroring the --execute stage split): stage 1 seals every training lock on
    fresh training-side views only, then stage 2 scores a fresh held-out view. IDEA
    and Walter folds fully rerun; the Kaforou fold reuses its content-addressed lock."""
    long_rows: list[dict[str, str]] = []
    diagnostics = _fresh_diagnostics()
    sealed_counts: dict[str, int] = {}
    for held_out in ("IDEA", "Walter", "Kaforou"):
        sources = [s for s in STUDY_ORDER if s != held_out]
        train_pools = {s: _source_view(pools[s], gsm_index, list(pools[s]["gsms"])) for s in sources}
        assert held_out not in train_pools, "held-out source must never sit in the training stage"
        if held_out == "Kaforou":
            sealed, diag_train = train_fold_kaforou(
                train_pools, gsm_index, gene_ids, universe_n, universe_map_sha256, core_sha256,
                script_sha256, scenario_ids, deleted_gsms, graph_sentinels=graph_sentinels)
        else:
            sealed, diag_train = train_fold_affected(
                held_out, train_pools, gsm_index, gene_ids, universe_n, scenario_ids, deleted_gsms)
        assert len(sealed) == len(scenario_ids) * len(MODELS),             "every training lock must be sealed before any held-out scoring"
        sealed_counts[held_out] = len(sealed)
        heldout_pool = _source_view(pools[held_out], gsm_index, list(pools[held_out]["gsms"]))
        if held_out == "Kaforou":
            fold_rows = assess_fold_kaforou(heldout_pool, gsm_index, universe_n, sealed,
                                            progress=progress)
        else:
            fold_rows = assess_fold_affected(held_out, heldout_pool, gsm_index, universe_n,
                                             sealed, progress=progress)
        long_rows.extend(fold_rows)
        for key, value in diag_train.items():
            diagnostics[key] += value
    summary_rows = build_summary(long_rows)
    diagnostics["long_rows"] = len(long_rows)
    diagnostics["summary_rows"] = len(summary_rows)
    diagnostics["sealed_locks_per_fold"] = sealed_counts
    return long_rows, summary_rows, diagnostics


# ---------------------------------------------------------------------------
# Formal development mode (default; completion reserved for the authorized window).
# ---------------------------------------------------------------------------

def verify_control_anchors() -> dict[str, str]:
    """Direct pre-install verification of every control anchor the card names."""
    anchors = {
        "protocol/PRE_REGISTERED_SAP_v2.0.md": SAP_V20_SHA256,
        "protocol/PRE_REGISTERED_SAP_v2.1.md": SAP_V21_SHA256,
        "protocol/PRE_REGISTERED_SAP_v2.2.md": SAP_V22_SHA256,
        "logs/v2.2/synthetic_gate_results_run6.json": RUN6_RECEIPT_SHA256,
        "scripts/phase3_v22_core.py": CORE_SHA256,
        "scripts/v22_guarded_io.py": GUARDED_IO_SHA256,
    }
    verified: dict[str, str] = {}
    for rel, expected in anchors.items():
        actual = sha256_of_file(PROJECT_ROOT / rel)
        if actual != expected:
            raise ValueError(f"control anchor mismatch: {rel}: {actual}")
        verified[rel] = actual
    verified["scripts/12_v22_kaforou_51way_loo.py"] = sha256_of_file(_SCRIPT_PATH)
    return verified


def _frozen_study_tokens() -> dict[str, str]:
    """Map each frozen study label to its raw accession token, derived exclusively
    from v22_guarded_io.DEV_PATHS_BY_STUDY matrix file names (zero new assumptions):
    IDEA -> GSE144127, Kaforou -> GSE37250, Walter -> GSE73408."""
    mapping: dict[str, str] = {}
    for study in STUDY_ORDER:
        matrix_rel = next(rel for rel in guarded_io.DEV_PATHS_BY_STUDY[study]
                          if rel.endswith("_series_matrix.txt.gz"))
        token = matrix_rel.rsplit("/", 1)[-1][: -len("_series_matrix.txt.gz")]
        mapping[token] = study
    return mapping


def _parse_candidate_ledger(payload: bytes) -> tuple[dict[str, frozenset[str]], dict[str, int], int]:
    """Parse the pinned loso_candidate_assignments ledger (real schema: gse, gsm,
    held_out_study, role, study_source, source_component; 974 samples x 3 folds).
    Returns ({study: frozenset(role == "test_candidate" GSM)}, {study: rows in that
    study's fold group}, total_rows). Every sample is test_candidate exactly once
    (its own held-out fold) and train_candidate in the other two folds."""
    token_to_study = _frozen_study_tokens()
    reader = csv.DictReader(io.TextIOWrapper(io.BytesIO(payload), encoding="utf-8-sig", newline=""))
    header = [h.strip() for h in (reader.fieldnames or [])]
    rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    if not rows:
        raise ValueError("candidate_ledger_empty")
    gsm_columns = [c for c in header if c and all(GSM_RE.fullmatch(r.get(c, "")) for r in rows if r.get(c, ""))]
    if not gsm_columns:
        raise ValueError("candidate_ledger_has_no_gsm_column")
    gsm_col = gsm_columns[0]
    token_preference = ([c for c in header if c.casefold() == "held_out_study"]
                        + [c for c in header if c.casefold() == "gse"])
    token_columns = [c for c in token_preference
                     if c and {r.get(c, "") for r in rows} <= set(token_to_study)]
    if not token_columns:
        raise ValueError("candidate_ledger_has_no_study_column")
    token_col = token_columns[0]
    role_columns = [c for c in header
                    if c != gsm_col and {r.get(c, "") for r in rows} <= {"train_candidate", "test_candidate"}]
    if not role_columns:
        raise ValueError("candidate_ledger_has_no_role_column")
    role_col = role_columns[0]
    per_study_tests: dict[str, set[str]] = {study: set() for study in STUDY_ORDER}
    group_rows: dict[str, int] = {study: 0 for study in STUDY_ORDER}
    for row in rows:
        study = token_to_study[row[token_col]]
        role = row[role_col]
        if role not in ("train_candidate", "test_candidate"):
            raise ValueError(f"candidate_ledger_invalid_role:{role}")
        group_rows[study] += 1
        if role == "test_candidate":
            per_study_tests[study].add(row[gsm_col])
    return ({study: frozenset(gsms) for study, gsms in per_study_tests.items()},
            group_rows, len(rows))


def run_real(args: argparse.Namespace) -> int:
    """Guarded real development pipeline (authorized real-data window ONLY; never
    invoked by the current card). Everything below is wired but not executed today:
    per-fold stage grants + verified byte-stream reads + reconciliation feed the
    shared 51-scenario compute, and the two SAP-mandated outputs go through the
    official DevStageGuard.stage_write_grant + write_verified_bytes channel with
    real-time output_write SHA-256 trace lines."""
    anchors = verify_control_anchors()
    script_sha = sha256_of_file(_SCRIPT_PATH)  # pre-install: own digest for the dependency graph
    guard = guarded_io.DevStageGuard()
    guard.install()
    guarded_io.ensure_retrospective_disclosures(guard.audit_path)
    for probe in ("data/raw/protected_e3_matrix.tsv", "results/v2.2/e3_amended/primary_aggregate.csv",
                  "models/v2.2/locked_primary_bundle_v2.2.json"):
        assert guard.synthetic_probe(probe, check_stage=True), f"sentinel probe failed: {probe}"
    guard.write_audit_event({"event_type": "kaforou_51way_execute_start", "scenarios": 51,
                             "models": list(MODELS), "anchors_verified": sorted(anchors)})

    with guard.stage_grant("common_dev_inputs", guarded_io.COMMON_DEV_PATHS):
        universe_b = guard.read_verified_bytes("manifests/v1.2/frozen_annotation_universe.csv")
        annot_b = guard.read_verified_bytes("manifests/v1.4/annotation_targets.csv")
        ledger_b = guard.read_verified_bytes("manifests/v1.4/loso_candidate_assignments.csv")
    ledger_tests, ledger_group_rows, ledger_total = _parse_candidate_ledger(ledger_b)
    if ledger_total != 3 * SAP_PRIMARY_TOTAL:
        raise ValueError(f"candidate_ledger_total_rows_mismatch:{ledger_total}:"
                         f"expected:{3 * SAP_PRIMARY_TOTAL}")
    for study, count in ledger_group_rows.items():
        if count != SAP_PRIMARY_TOTAL:
            raise ValueError(f"candidate_ledger_fold_row_count_mismatch:{study}:{count}:"
                             f"expected:{SAP_PRIMARY_TOTAL}")
    universe_map_sha = sha256_bytes(universe_b)
    annotation_probe = guarded_io.parse_annotation_and_universe_bytes(
        universe_b, annot_b, PLATFORM_BY_STUDY["Kaforou"])
    gene_ids = tuple(annotation_probe["universe"])
    if len(gene_ids) != core.UNIVERSE_N:
        raise ValueError(f"universe size mismatch: {len(gene_ids)}")
    sweeney_idx: list[int] = []
    for symbol in ("GBP5", "DUSP3", "KLF2"):
        if symbol not in annotation_probe["universe"]:
            raise ValueError(f"sweeney_gene_missing_from_universe:{symbol}")
        sweeney_idx.append(annotation_probe["universe"].index(symbol))
    set_sweeney_gene_indices(tuple(sweeney_idx))
    universe_n = int(guarded_io.CONTROL_ANCHORS["published_sources"]["Kaforou"]["universe_n"])

    rank_cache: dict[str, np.ndarray] = {}
    recon_cache: dict[str, dict[str, Any]] = {}
    annotation_cache: dict[str, dict[str, Any]] = {}
    gsm_index: dict[str, int] = {}
    ledger_checked: set[str] = set()

    def load_pool(study: str) -> dict[str, Any]:
        """Fresh verified byte-stream read and a fresh pool object on EVERY call (a
        held-out source is never a cross-fold cached object); the pure per-source
        single-sample percentile ranks are computed exactly once and reused."""
        paths = guarded_io.DEV_PATHS_BY_STUDY[study]
        matrix_rel = next(p for p in paths if p.endswith("_series_matrix.txt.gz"))
        record_rel = next(p for p in paths if p.endswith("_series_record.txt"))
        extra_rels = tuple(p for p in paths if p not in (matrix_rel, record_rel))
        with guard.stage_grant(f"study_{study}", paths):
            matrix_b = guard.read_verified_bytes(matrix_rel)
            guard.read_verified_bytes(record_rel)
            if extra_rels:
                guard.read_verified_bytes(extra_rels[0])
        parsed = guarded_io.parse_series_matrix_bytes(matrix_b)
        platform = PLATFORM_BY_STUDY[study]
        if platform not in annotation_cache:
            annotation_cache[platform] = guarded_io.parse_annotation_and_universe_bytes(
                universe_b, annot_b, platform)
        collapsed = guarded_io.aggregate_matrix_to_universe(parsed, annotation_cache[platform])
        if study not in recon_cache:
            if study == "IDEA":
                recon_cache[study] = guarded_io.reconcile_idea_metadata(parsed)
            elif study == "Kaforou":
                recon_cache[study] = guarded_io.reconcile_kaforou_metadata(parsed)
            else:
                recon_cache[study] = guarded_io.reconcile_walter_metadata(parsed)
        recon = recon_cache[study]
        labels = recon["primary_labels"]
        gsms = [g for g in parsed["sample_ids"] if g in labels]
        if set(gsms) != set(labels):
            raise ValueError(f"{study}: parsed primary set differs from frozen reconciliation")
        matrix = collapsed["matrix"]
        order = {g: i for i, g in enumerate(parsed["sample_ids"])}
        raw = np.asarray([[matrix[gene_i][order[g]] for gene_i in range(len(gene_ids))]
                          for g in gsms], dtype=np.float64)
        y = np.asarray([labels[g] for g in gsms], dtype=np.int64)
        if study not in rank_cache:
            rank_cache[study] = rank_matrix_from_raw(raw)
        masks = usable_masks(raw, universe_n)
        pool = {"gsms": gsms, "y": y, "raw": raw,
                "ranks": rank_cache[study],
                "coverage_ok": masks["coverage_ok"], "sweeney_ok": masks["sweeney_ok"]}
        for i, g in enumerate(gsms):
            gsm_index[g] = i
        if study not in ledger_checked:
            ledger_checked.add(study)
            if set(gsms) != set(ledger_tests[study]):
                raise ValueError(f"{study}: pool membership differs from the pinned "
                                 f"role==test_candidate ledger "
                                 f"(pool {len(set(gsms))} vs ledger {len(ledger_tests[study])})")
        return pool

    # Kaforou inputs first: verify the frozen plan, the surplus evidence and the exact
    # 51 reconciled Malawi HIV-positive Active TB GSMs before any fold runs.
    with guard.stage_grant("kaforou_plan_inputs",
                           ("manifests/v1.4/kaforou_51_deletion_plan.csv",
                            "manifests/v1.3/kaforou_surplus_plausible_gsms.csv")):
        plan_b = guard.read_verified_bytes("manifests/v1.4/kaforou_51_deletion_plan.csv")
        surplus_b = guard.read_verified_bytes("manifests/v1.3/kaforou_surplus_plausible_gsms.csv")
    scenario_ids, deleted_gsms = parse_deletion_plan_bytes(plan_b)
    if len(deleted_gsms) != 51 or len(set(deleted_gsms)) != 51:
        raise ValueError(f"deletion plan must list 51 distinct scenarios: {len(deleted_gsms)}")
    if not set(deleted_gsms) <= parse_surplus_bytes(surplus_b):
        raise ValueError("deletion plan GSMs are not a subset of the surplus-plausible evidence")
    load_pool("Kaforou")
    if set(recon_cache["Kaforou"]["malawi_hiv_positive_tb_gsms"]) != set(deleted_gsms):
        raise ValueError("deletion plan GSM set differs from the reconciled 51 Malawi HIV+ TB GSMs")

    core_sha = CORE_SHA256
    long_rows: list[dict[str, str]] = []
    diagnostics = _fresh_diagnostics()
    for held_out in ("Kaforou", "IDEA", "Walter"):
        sources = [s for s in STUDY_ORDER if s != held_out]
        train_paths = tuple(p for s in sources for p in guarded_io.DEV_PATHS_BY_STUDY[s])
        # --- stage 1: training sealing (the two training sources + common pure-dev
        #     anchors only; the held-out source is never granted in this stage) ---
        with guard.stage_grant(f"fold_{held_out}_train", train_paths + guarded_io.COMMON_DEV_PATHS):
            train_pools = {s: load_pool(s) for s in sources}
            if held_out == "Kaforou":
                sealed, fold_diag = train_fold_kaforou(
                    train_pools, gsm_index, gene_ids, universe_n, universe_map_sha, core_sha,
                    script_sha, scenario_ids, deleted_gsms)
            else:
                sealed, fold_diag = train_fold_affected(
                    held_out, train_pools, gsm_index, gene_ids, universe_n,
                    scenario_ids, deleted_gsms)
        # --- stage 2: held-out assessment (only after every lock is sealed; the one
        #     held-out source is granted alone and re-read via read_verified_bytes) ---
        with guard.stage_grant(f"fold_{held_out}_heldout", guarded_io.DEV_PATHS_BY_STUDY[held_out]):
            heldout_pool = load_pool(held_out)
            if held_out == "Kaforou":
                fold_rows = assess_fold_kaforou(heldout_pool, gsm_index, universe_n, sealed,
                                                 progress=lambda message: print(message))
            else:
                fold_rows = assess_fold_affected(held_out, heldout_pool, gsm_index, universe_n,
                                                  sealed, progress=lambda message: print(message))
        long_rows.extend(fold_rows)
        for key in diagnostics:
            diagnostics[key] += fold_diag[key]
        guard.write_audit_event({"event_type": "kaforou_51way_fold_complete",
                                 "held_out": held_out, "rows": len(fold_rows),
                                 "sealed_locks": len(sealed)})
    summary_rows = build_summary(long_rows)
    long_bytes = render_csv_bytes(LONG_COLUMNS, long_rows)
    summary_bytes = render_csv_bytes(SUMMARY_COLUMNS, summary_rows)
    with guard.stage_write_grant("kaforou_51way_outputs", DEV_OUTPUT_PATHS):
        digest_long = guard.write_verified_bytes(DEV_OUTPUT_PATHS[0], long_bytes)
        digest_summary = guard.write_verified_bytes(DEV_OUTPUT_PATHS[1], summary_bytes)
    guard.write_audit_event({"event_type": "kaforou_51way_execute_complete",
                             "long_rows": len(long_rows), "summary_rows": len(summary_rows),
                             "long_sha256": digest_long, "summary_sha256": digest_summary,
                             "diagnostics": diagnostics})
    print(f"kaforou_51way complete: long={len(long_rows)} rows, summary={len(summary_rows)} rows; "
          f"output_write sha256 {digest_long[:12]}... / {digest_summary[:12]}...")
    return 0


# ---------------------------------------------------------------------------
# Synthetic self-test runtime guard (audit hook), mirroring brick 11b.
# ---------------------------------------------------------------------------

def install_selftest_guard(temp_root: Path, json_output: Path) -> dict[str, Any]:
    temp_root = temp_root.resolve()
    json_output = json_output.resolve()
    allowed_read = {_SCRIPT_PATH, _SCRIPT_PATH.with_name("phase3_v22_core.py"),
                    _SCRIPT_PATH.with_name("v22_guarded_io.py"),
                    PROJECT_ROOT / "protocol" / "PRE_REGISTERED_SAP_v2.0.md",
                    PROJECT_ROOT / "protocol" / "PRE_REGISTERED_SAP_v2.1.md",
                    PROJECT_ROOT / "protocol" / "PRE_REGISTERED_SAP_v2.2.md"}
    runtime_roots = [Path(sys.base_prefix).resolve(), Path(_site_module.getusersitepackages()).resolve()]
    runtime_roots += [Path(p).resolve() for p in _site_module.getsitepackages()]
    trace: dict[str, Any] = {"opened_paths": [], "denied_probes": [], "writes": []}
    forbidden = ("/data/", "/manifests/", "/results/", "/models/", "/logs/phase3a/",
                 "gse", "gsm", "e3_amended", "e3_locked", "dev_access")

    def validate(raw_path: Any, write: bool) -> None:
        path = Path(os.fsdecode(raw_path)).resolve()
        normalized = str(path).replace("\\", "/").casefold()
        if path.is_relative_to(temp_root):
            (trace["writes"] if write else trace["opened_paths"]).append(str(path))
            return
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
        if not write:
            if path in allowed_read:
                trace["opened_paths"].append(str(path))
                return
            if any(path.is_relative_to(root) for root in runtime_roots):
                trace["opened_paths"].append(str(path))
                return
        trace["denied_probes"].append({"path": str(raw_path), "marker": "path_not_allowlisted"})
        raise PermissionError("selftest runtime guard denied unlisted path")

    def fence(event: str, args: tuple[Any, ...]) -> None:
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
        if event == "os.mkdir":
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
# Synthetic fixture (zero real data; deterministic; engineered edge cases).
# ---------------------------------------------------------------------------

def build_synthetic_fixture() -> dict[str, Any]:
    """3 synthetic sources, 51-scenario ordered plan, surplus evidence, low-coverage
    rows, Sweeney GBP5-invalid rows, and 2 engineered platt_class_count_below_10
    scenarios (Sweeney / IDEA fold) driven by the 2 Sweeney-valid Malawi TB rows:
    both training sources keep near-balanced Sweeney validity (Walter 8 TB / 19 OD,
    Kaforou 2 TB / 10 OD) so nested Platt intercepts stay close (no cross-source
    Simpson inversion), while deleting one of the two Kaforou-valid TB rows drops the
    pooled replay TB count from 10 to 9 < 10 and fit_platt raises its exact
    platt_class_count_below_10 reason."""
    set_sweeney_gene_indices(SYN_SWEENEY_IDX)
    rng = np.random.default_rng(20261203)
    pools: dict[str, dict[str, Any]] = {}

    def _finish(study: str, gsms: list[str], labels: list[int], raw_rows: list[np.ndarray]) -> None:
        raw = np.vstack(raw_rows)
        y = np.asarray(labels, dtype=np.int64)
        masks = usable_masks(raw, SYN_UNIVERSE_N)
        pools[study] = {"gsms": gsms, "y": y, "raw": raw,
                        "ranks": rank_matrix_from_raw(raw),
                        "coverage_ok": masks["coverage_ok"], "sweeney_ok": masks["sweeney_ok"]}

    def draw(study: str, tag: str, n_tb: int, n_od: int, tb_gene0_valid_n: int,
             od_gene0_valid_n: int | None = None, low_tb: int = 0, low_od: int = 0,
             decisive_tb_i: int | None = None) -> None:
        raw_rows: list[np.ndarray] = []
        labels: list[int] = []
        gsms: list[str] = []
        for cls, n_cls in ((1, n_tb), (0, n_od)):
            for i in range(n_cls):
                sample_i = i if cls == 1 else n_tb + i
                gsms.append(f"GSM9{tag}{sample_i:04d}")
                labels.append(cls)
                row = rng.normal(0.0, 1.0, SYN_UNIVERSE_N)
                if cls == 1:
                    row[SYN_SWEENEY_IDX[0]] += 1.6   # GBP5
                    row[SYN_SWEENEY_IDX[1]] += 1.1   # DUSP3
                    row[SYN_SWEENEY_IDX[2]] -= 0.9   # KLF2
                    for g in range(3, 26):
                        if g not in (SYN_SWEENEY_IDX[0], SYN_SWEENEY_IDX[1]):
                            row[g] += 0.55
                    if decisive_tb_i is not None and i == decisive_tb_i:
                        row[SYN_SWEENEY_IDX[0]] += 2.5   # decisive positive stabilizes the fit direction
                        row[SYN_SWEENEY_IDX[1]] += 1.8
                        row[SYN_SWEENEY_IDX[2]] -= 1.5
                else:
                    for g in range(26, 36):
                        row[g] += 0.40
                gene0_valid_n = tb_gene0_valid_n if cls == 1 else (od_gene0_valid_n if od_gene0_valid_n is not None else n_cls)
                low_n = low_tb if cls == 1 else low_od
                if i < low_n:
                    keep = rng.choice(SYN_UNIVERSE_N, size=30, replace=False)
                    mask = np.zeros(SYN_UNIVERSE_N, dtype=bool)
                    mask[keep] = True
                    row = np.where(mask, row, np.nan)
                elif i >= gene0_valid_n:
                    row[SYN_SWEENEY_IDX[0]] = np.nan   # GBP5-invalid rows
                raw_rows.append(row)
        _finish(study, gsms, labels, raw_rows)

    draw("IDEA", "1", 30, 30, tb_gene0_valid_n=30, low_tb=1, low_od=1)      # IDEA 60 rows
    draw("Walter", "2", 35, 35, tb_gene0_valid_n=8, low_od=1)  # Walter 70 rows (8 Sweeney-valid TB)
    # Kaforou: 55 TB = 51 Malawi HIV+ plan rows (first 9 Sweeney-valid) + 4 Cape Town rows
    # (GBP5 invalid); 30 OD with the first two rows low-coverage.
    raw_rows: list[np.ndarray] = []
    labels: list[int] = []
    gsms: list[str] = []
    for i in range(55):
        gsms.append(f"GSM93{i:04d}")
        labels.append(1)
        row = rng.normal(0.0, 1.0, SYN_UNIVERSE_N)
        row[SYN_SWEENEY_IDX[0]] += 1.6
        row[SYN_SWEENEY_IDX[1]] += 1.1
        row[SYN_SWEENEY_IDX[2]] -= 0.9
        for g in range(3, 26):
            if g not in (SYN_SWEENEY_IDX[0], SYN_SWEENEY_IDX[1]):
                row[g] += 0.55
        if i < 2:
            row[SYN_SWEENEY_IDX[0]] += 1.0   # strong signature for the 2 Sweeney-valid Malawi rows
            row[SYN_SWEENEY_IDX[1]] += 0.7
            row[SYN_SWEENEY_IDX[2]] -= 0.6
        if i >= 2:
            row[SYN_SWEENEY_IDX[0]] = np.nan   # Malawi rows 2..50 and Cape Town rows are GBP5-invalid
        raw_rows.append(row)
    for i in range(30):
        gsms.append(f"GSM94{i:04d}")
        labels.append(0)
        row = rng.normal(0.0, 1.0, SYN_UNIVERSE_N)
        for g in range(26, 36):
            row[g] += 0.40
        if i < 2:
            keep = rng.choice(SYN_UNIVERSE_N, size=30, replace=False)
            mask = np.zeros(SYN_UNIVERSE_N, dtype=bool)
            mask[keep] = True
            row = np.where(mask, row, np.nan)
        elif i >= 12:
            row[SYN_SWEENEY_IDX[0]] = np.nan   # keep exactly 10 Sweeney-valid OD rows (i=2..11)
        raw_rows.append(row)
    _finish("Kaforou", gsms, labels, raw_rows)

    gsm_index = {g: i for study in STUDY_ORDER for i, g in enumerate(pools[study]["gsms"])}
    scenario_ids = tuple(f"S{i:02d}" for i in range(1, 52))
    deleted_gsms = tuple(f"GSM93{i:04d}" for i in range(51))
    return {"pools": pools, "gsm_index": gsm_index, "scenario_ids": scenario_ids,
            "deleted_gsms": deleted_gsms, "surplus_extra": tuple(f"GSM95{i:04d}" for i in range(5))}


def write_synthetic_plan_files(plan_path: Path, surplus_path: Path,
                               fixture: dict[str, Any]) -> tuple[Path, Path]:
    with open(plan_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(("scenario_id", "deleted_gsm", "stratum_note"))
        for scenario_id, gsm in zip(fixture["scenario_ids"], fixture["deleted_gsms"], strict=True):
            writer.writerow((scenario_id, gsm, "synthetic_malawi_hiv_positive_active_tb"))
    with open(surplus_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(("gsm_id", "evidence_note"))
        for gsm in fixture["deleted_gsms"]:
            writer.writerow((gsm, "synthetic_surplus_plausible"))
        for gsm in fixture["surplus_extra"]:
            writer.writerow((gsm, "synthetic_surplus_plausible_extra"))
    return plan_path, surplus_path


def _synthetic_ledger_bytes(fixture: dict[str, Any]) -> bytes:
    """Synthetic loso_candidate_assignments ledger in the REAL frozen schema
    (gse, gsm, held_out_study, role, study_source, source_component) with the real
    accession tokens: every sample is test_candidate exactly once (its own held-out
    fold) and train_candidate in the other two folds."""
    tokens = {study: token for token, study in _frozen_study_tokens().items()}
    all_rows = [(study, gsm) for study in STUDY_ORDER
                for gsm in fixture["pools"][study]["gsms"]]
    lines = ["gse,gsm,held_out_study,role,study_source,source_component"]
    for held_out in STUDY_ORDER:
        for study, gsm in all_rows:
            role = "test_candidate" if study == held_out else "train_candidate"
            lines.append(f"{tokens[study]},{gsm},{tokens[held_out]},{role},"
                         f"synthetic_source_{study},synthetic_component_{held_out}")
    return ("\n".join(lines) + "\n").encode("utf-8")


# ---------------------------------------------------------------------------
# DevStageGuard integration smoke (temp v22-guard-selfcheck-* root; zero real data).
# ---------------------------------------------------------------------------

def run_guard_integration_smoke(fixture: dict[str, Any], long_csv_bytes: bytes,
                                summary_csv_bytes: bytes, base_dir: Path) -> dict[str, Any]:
    """Exercise the exact dev-mode guarded read AND official write paths against the
    real DevStageGuard class on a synthetic pinned root nested under the self-test
    temp dir: stage grant, verified bytes, denial probes, disclosure log, plan/surplus
    parsing, then the official stage_write_grant + write_verified_bytes channel with
    exact output_write SHA-256 trace lines and byte-exact landed files."""
    holder = tempfile.TemporaryDirectory(prefix="v22-guard-selfcheck-12_", dir=str(base_dir))
    root = Path(holder.name)
    try:
        (root / "manifests/v1.4").mkdir(parents=True)
        (root / "manifests/v1.3").mkdir(parents=True)
        (root / "logs/v2.2").mkdir(parents=True)
        plan_rel = "manifests/v1.4/kaforou_51_deletion_plan.csv"
        surplus_rel = "manifests/v1.3/kaforou_surplus_plausible_gsms.csv"
        plan_target = root / plan_rel
        surplus_target = root / surplus_rel
        write_synthetic_plan_files(plan_target, surplus_target, fixture)
        pins = {plan_rel: sha256_bytes(plan_target.read_bytes()),
                surplus_rel: sha256_bytes(surplus_target.read_bytes())}
        guard = guarded_io.DevStageGuard(root, guarded_io.ACCESS_LOG, _test_expected_inputs=pins)
        with guard._synthetic_session():
            guarded_io.ensure_retrospective_disclosures(guard.audit_path)
            assert guard.synthetic_probe("data/raw/protected_e3_matrix.txt.gz", check_stage=True)
            assert guard.synthetic_probe(DEV_OUTPUT_PATHS[0], check_stage=True)
            assert guard.synthetic_probe("models/v2.2/locked_primary_bundle_v2.2.json", check_stage=True)
            with guard.stage_grant("kaforou_plan_inputs", (plan_rel, surplus_rel)):
                assert guard.synthetic_probe("data/raw/GSE37250_series_matrix.txt.gz", check_stage=True)
                plan_b = guard.read_verified_bytes(plan_rel)
                surplus_b = guard.read_verified_bytes(surplus_rel)
                scenario_ids, deleted_gsms = parse_deletion_plan_bytes(plan_b)
                assert len(deleted_gsms) == 51
                assert scenario_ids[0] == "S01" and scenario_ids[25] == "S26"
                assert set(deleted_gsms) <= parse_surplus_bytes(surplus_b)
            assert guard.synthetic_probe(plan_rel, check_stage=True)
            # --- official symmetric write channel (new v22_guarded_io baseline) ---
            with guard.stage_write_grant("kaforou_51way_outputs", DEV_OUTPUT_PATHS):
                digest_long = guard.write_verified_bytes(DEV_OUTPUT_PATHS[0], long_csv_bytes)
                digest_summary = guard.write_verified_bytes(DEV_OUTPUT_PATHS[1], summary_csv_bytes)
            assert digest_long == sha256_bytes(long_csv_bytes)
            assert digest_summary == sha256_bytes(summary_csv_bytes)
            audit = [json.loads(line) for line in guard.read_existing_audit_log().decode("utf-8").splitlines()]
            reads = [e for e in audit if e.get("event_type") == "verified_input_read"]
            assert len(reads) == 2 and all(e["sha256_match"] for e in reads)
            writes = [e for e in audit if e.get("event_type") == "output_write"]
            assert len(writes) == 2
            by_path = {e["path"]: e for e in writes}
            assert set(by_path) == set(DEV_OUTPUT_PATHS)
            assert by_path[DEV_OUTPUT_PATHS[0]]["sha256"] == digest_long
            assert by_path[DEV_OUTPUT_PATHS[1]]["sha256"] == digest_summary
            assert by_path[DEV_OUTPUT_PATHS[0]]["bytes"] == len(long_csv_bytes)
            assert by_path[DEV_OUTPUT_PATHS[1]]["bytes"] == len(summary_csv_bytes)
            assert any(e.get("event_type") == "stage_write_grant" for e in audit)
            assert any(e.get("event_type") == "stage_write_revoke" for e in audit)
            assert not any(e.get("event_type") == "project_open_denied" for e in audit)
        # Byte-exact landed files (read after the guard session releases its hooks).
        assert (root / DEV_OUTPUT_PATHS[0]).read_bytes() == long_csv_bytes
        assert (root / DEV_OUTPUT_PATHS[1]).read_bytes() == summary_csv_bytes
        return {"status": "PASS", "verified_reads": 2, "denial_probes": 5,
                "stage_isolation": True,
                "official_write_channel": {
                    "stage": "kaforou_51way_outputs",
                    "paths": list(DEV_OUTPUT_PATHS),
                    "sha256": {"kaforou_51way_long.csv": digest_long,
                               "kaforou_51way_summary.csv": digest_summary},
                    "bytes": {"kaforou_51way_long.csv": len(long_csv_bytes),
                              "kaforou_51way_summary.csv": len(summary_csv_bytes)},
                    "audit_event": "output_write"},
                "root": "nested v22-guard-selfcheck-* fixture under the self-test temp dir"}
    finally:
        holder.cleanup()


def _renormalization_parity_probe() -> dict[str, Any]:
    """Direct parity of the stdlib-path predict_logits against core.n1_predict on
    full rows, renormalized partial rows (>=80% selected-feature coverage), the
    <80% abstain boundary and the zero observed L1 weight abstain."""
    rng = np.random.default_rng(20261204)
    universe_n = 60
    features = np.asarray([3, 5, 8, 11, 14, 17, 20, 23, 26, 29], dtype=np.int64)
    beta = rng.normal(0.0, 1.0, len(features))
    beta[2:] = 0.0   # the zero-observed-weight case needs every OBSERVED beta zero
    means = rng.random(len(features))
    base = {"kind": "ss_rank_l2", "features": features,
            "intercept": 0.3, "coefficients": beta, "means": means}
    full_row = rng.normal(6.0, 1.5, universe_n)
    rows = {
        "full": full_row.copy(),
        "partial_9_of_10": np.where(np.arange(universe_n) == int(features[0]), np.nan, full_row),
        "partial_zero_weight": np.where(np.isin(np.arange(universe_n), features[:2]), np.nan, full_row),
        "below_80pct": np.where(np.isin(np.arange(universe_n), features[:3]), np.nan, full_row),
    }
    expected_reason = {
        "full": "SCORED",
        "partial_9_of_10": "SCORED",
        "partial_zero_weight": "ABSTAIN_ZERO_OBSERVED_WEIGHT",
        "below_80pct": "ABSTAIN_LOW_FEATURE_COVERAGE",
    }
    max_diff = 0.0
    discrete_ok = True
    for label, raw in rows.items():
        ranks, mask = core.sample_rank(raw)
        eta = float(predict_logits(base, ranks.reshape(1, -1))[0])
        pred = core.n1_predict(raw, tuple(int(v) for v in features),
                               tuple(float(v) for v in beta), float(base["intercept"]),
                               tuple(float(v) for v in means), platt=None, binary_cut=0.5,
                               grey_cuts=(0.3, 0.7), universe_n=universe_n)
        if expected_reason[label] == "SCORED":
            discrete_ok = discrete_ok and pred.reason == "SCORED" and math.isfinite(eta)
            max_diff = max(max_diff, abs(eta - float(pred.raw_logit)))
        else:
            discrete_ok = discrete_ok and pred.reason == expected_reason[label] and math.isnan(eta)
            discrete_ok = discrete_ok and pred.raw_logit is None
    return {"max_abs_diff": max_diff, "mask_action_reason_identical": discrete_ok,
            "cases": sorted(rows)}


# ---------------------------------------------------------------------------
# Synthetic self-test.
# ---------------------------------------------------------------------------

def _read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, "r", newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        return list(reader.fieldnames or []), [dict(r) for r in reader]


def run_synthetic_self_test(args: argparse.Namespace) -> int:
    receipt_path = (Path(args.selftest_json).resolve() if args.selftest_json
                    else PROJECT_ROOT / "logs" / "v2.2" / "script12_synthetic_selftest.json")
    command = ('sys.executable -I -B -X utf8 '
               'scripts/12_v22_kaforou_51way_loo.py --synthetic-self-test')
    checks: list[dict[str, Any]] = []
    receipt: dict[str, Any] = {
        "schema": "script12_synthetic_selftest",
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
        "dev_mode_only_anchor_run6_receipt_sha256": RUN6_RECEIPT_SHA256,
        "checks": checks,
    }
    temp_holder: tempfile.TemporaryDirectory | None = None
    try:
        assert sys.flags.optimize == 0, "assertions are disabled (python -O); self-test refuses to run"
        receipt["assertions_enabled"] = True
        assert receipt_path.parent.is_dir(), f"receipt directory missing: {receipt_path.parent}"
        receipt["phase3_v22_core_sha256"] = sha256_of_file(_SCRIPT_PATH.with_name("phase3_v22_core.py"))
        receipt["v22_guarded_io_sha256"] = sha256_of_file(_SCRIPT_PATH.with_name("v22_guarded_io.py"))
        receipt["script_sha256"] = sha256_of_file(_SCRIPT_PATH)
        assert receipt["phase3_v22_core_sha256"] == CORE_SHA256, "core hash drifted"
        assert receipt["v22_guarded_io_sha256"] == GUARDED_IO_SHA256, "guarded_io baseline drifted"
        sap_hashes = {rel: sha256_of_file(PROJECT_ROOT / "protocol" / rel)
                      for rel in ("PRE_REGISTERED_SAP_v2.0.md", "PRE_REGISTERED_SAP_v2.1.md",
                                  "PRE_REGISTERED_SAP_v2.2.md")}
        assert sap_hashes["PRE_REGISTERED_SAP_v2.0.md"] == SAP_V20_SHA256
        assert sap_hashes["PRE_REGISTERED_SAP_v2.1.md"] == SAP_V21_SHA256
        assert sap_hashes["PRE_REGISTERED_SAP_v2.2.md"] == SAP_V22_SHA256
        receipt["sap_sha256"] = sap_hashes
        receipt["v22_guarded_io_baseline"] = GUARDED_IO_SHA256

        # --- a bare invocation must exit with code 2 ---
        rc_no_args = main([])
        assert rc_no_args == 2, f"no-args exit code {rc_no_args}"
        checks.append({"check": "no_args_invocation_exit_2", "status": "PASS",
                       "detail": f"main([]) returned {rc_no_args}"})

        # --- synthetic fixture + plan files inside TemporaryDirectory ---
        temp_holder = tempfile.TemporaryDirectory(prefix="p12_selftest_")
        temp_root = Path(temp_holder.name).resolve()  # expand Windows 8.3 short-path form
        in_dir = temp_root / "inputs"
        out1 = temp_root / "run1"
        out2 = temp_root / "run2"
        in_dir.mkdir()
        guard = install_selftest_guard(temp_root, receipt_path)
        t_gen = time.perf_counter()
        fixture = build_synthetic_fixture()
        plan_path, surplus_path = write_synthetic_plan_files(
            in_dir / "kaforou_51_deletion_plan.csv", in_dir / "kaforou_surplus_plausible_ids.csv", fixture)
        scenario_ids, deleted_gsms = parse_deletion_plan_bytes(plan_path.read_bytes())
        assert scenario_ids == fixture["scenario_ids"] and deleted_gsms == fixture["deleted_gsms"]
        assert set(deleted_gsms) <= parse_surplus_bytes(surplus_path.read_bytes())
        receipt["synthetic"] = {
            "universe_n": SYN_UNIVERSE_N,
            "per_study_rows": {s: len(fixture["pools"][s]["gsms"]) for s in STUDY_ORDER},
            "per_study_tb": {s: int((fixture["pools"][s]["y"] == 1).sum()) for s in STUDY_ORDER},
            "scenarios": 51, "models": list(MODELS),
            "engineered_platt_failure_scenarios": list(PLATT_FAILURE_SCENARIOS),
            "perturbed_dependency_scenario": PERTURBED_SCENARIO,
            "generation_seconds": round(time.perf_counter() - t_gen, 3),
        }
        universe_map_sha = sha256_bytes(core.canonical_json(list(SYN_GENE_IDS)))
        core_sha = receipt["phase3_v22_core_sha256"]
        script_sha = receipt["script_sha256"]

        # --- canonical Kaforou-fold locks must be estimable before the loop ---
        pools, gsm_index = fixture["pools"], fixture["gsm_index"]
        canonical_probe = {m: train_fold_lock(m, "Kaforou", pools, gsm_index, SYN_GENE_IDS,
                                             SYN_UNIVERSE_N)["lock_sha256"] for m in MODELS}
        assert all(v and len(v) == 64 for v in canonical_probe.values())
        receipt["canonical_lock_sha256_probe"] = canonical_probe

        # --- P8-Fix verifications: generalized Sweeney indices, renormalization
        #     parity vs core.n1_predict, and the two-stage train/held-out split ---
        assert _SWEENEY_GENE_IDX == SYN_SWEENEY_IDX and (0, 1, 2) != SYN_SWEENEY_IDX
        assert SYN_GENE_IDS[SYN_SWEENEY_IDX[0]] == "GBP5"
        assert SYN_GENE_IDS[SYN_SWEENEY_IDX[1]] == "DUSP3"
        assert SYN_GENE_IDS[SYN_SWEENEY_IDX[2]] == "KLF2"
        canonical_sweeney = train_fold_lock(MODELS[1], "Kaforou", pools, gsm_index,
                                             SYN_GENE_IDS, SYN_UNIVERSE_N)
        assert tuple(int(v) for v in canonical_sweeney["base"]["features"]) == SYN_SWEENEY_IDX
        parity = _renormalization_parity_probe()
        assert parity["max_abs_diff"] <= 1e-12, parity
        assert parity["mask_action_reason_identical"], parity
        receipt["sweeney_gene_indices"] = list(SYN_SWEENEY_IDX)
        receipt["renormalization_parity_vs_n1_predict"] = parity
        checks.append({"check": "sweeney_indices_generalized_and_partial_renormalization_parity",
                       "status": "PASS",
                       "detail": {"sweeney_gene_indices": list(SYN_SWEENEY_IDX),
                                  "parity_max_abs_diff": parity["max_abs_diff"],
                                  "cases": parity["cases"]}})

        # --- two full 51-scenario runs for determinism ---
        t_run1 = time.perf_counter()
        rows1, summary1, diag1 = run_all_scenarios(
            pools, gsm_index, SYN_GENE_IDS, SYN_UNIVERSE_N, universe_map_sha, core_sha, script_sha,
            scenario_ids, deleted_gsms,
            graph_sentinels={PERTURBED_SCENARIO: "deliberate_dependency_graph_perturbation"},
            progress=lambda msg: print(msg))
        run1_seconds = time.perf_counter() - t_run1
        out1.mkdir()
        write_csv_rows(out1 / "kaforou_51way_long.csv", LONG_COLUMNS, rows1)
        write_csv_rows(out1 / "kaforou_51way_summary.csv", SUMMARY_COLUMNS, summary1)
        t_run2 = time.perf_counter()
        rows2, summary2, diag2 = run_all_scenarios(
            pools, gsm_index, SYN_GENE_IDS, SYN_UNIVERSE_N, universe_map_sha, core_sha, script_sha,
            scenario_ids, deleted_gsms,
            graph_sentinels={PERTURBED_SCENARIO: "deliberate_dependency_graph_perturbation"},
            progress=None)
        run2_seconds = time.perf_counter() - t_run2
        out2.mkdir()
        write_csv_rows(out2 / "kaforou_51way_long.csv", LONG_COLUMNS, rows2)
        write_csv_rows(out2 / "kaforou_51way_summary.csv", SUMMARY_COLUMNS, summary2)
        sha1 = {name: sha256_of_file(out1 / name) for name in
                ("kaforou_51way_long.csv", "kaforou_51way_summary.csv")}
        sha2 = {name: sha256_of_file(out2 / name) for name in sha1}
        assert sha1 == sha2, f"determinism failure: {sha1} vs {sha2}"
        checks.append({"check": "determinism_byte_identical_two_runs", "status": "PASS",
                       "detail": "both output CSVs byte-identical across two full 51-scenario runs",
                       "output_csv_sha256_run1": sha1, "output_csv_sha256_run2": sha2})

        # --- DevStageGuard official write-path smoke (nested synthetic root) ---
        long_bytes = render_csv_bytes(LONG_COLUMNS, rows1)
        summary_bytes = render_csv_bytes(SUMMARY_COLUMNS, summary1)
        t_smoke = time.perf_counter()
        smoke = run_guard_integration_smoke(fixture, long_bytes, summary_bytes, temp_root)
        receipt["devstage_guard_integration_smoke"] = smoke
        receipt["devstage_guard_smoke_seconds"] = round(time.perf_counter() - t_smoke, 3)
        checks.append({"check": "official_stage_write_grant_and_write_verified_bytes", "status": "PASS",
                       "detail": smoke})

        # --- case 1: outputs, unique composite key, 306 core combinations ---
        assert diag1["long_rows"] == 51 * 3 * 2 * 25 == 7650, diag1["long_rows"]
        assert diag1["summary_rows"] == 3 * 2 * 25 == 150, diag1["summary_rows"]
        keys = [(r["scenario_id"], r["held_out_study"], r["model_id"], r["policy_id"], r["endpoint"])
                for r in rows1]
        assert len(set(keys)) == len(keys), "duplicate composite primary key"
        triples = {(r["scenario_id"], r["held_out_study"], r["model_id"]) for r in rows1}
        assert len(triples) == 306, len(triples)
        for scenario_id in scenario_ids:
            for study in STUDY_ORDER:
                for model_id in MODELS:
                    triple_rows = [r for r in rows1 if r["scenario_id"] == scenario_id
                                   and r["held_out_study"] == study and r["model_id"] == model_id]
                    assert len(triple_rows) == 25
                    assert {(r["policy_id"], r["endpoint"]) for r in triple_rows} == {
                        (p, e) for p in POLICY_ORDER for e in ENDPOINTS_BY_POLICY[p]}
        header_long, _ = _read_csv_rows(out1 / "kaforou_51way_long.csv")
        header_sum, _ = _read_csv_rows(out1 / "kaforou_51way_summary.csv")
        assert tuple(header_long) == LONG_COLUMNS and tuple(header_sum) == SUMMARY_COLUMNS
        checks.append({"check": "outputs_long_and_summary_complete_unique_primary_key", "status": "PASS",
                       "detail": {"long_rows": 7650, "summary_rows": 150, "core_combinations": 306,
                                  "rows_per_triple": 25, "duplicate_keys": 0}})

        # --- case 2: Kaforou denominators drop exactly 1; reuse + perturbation fallback ---
        kaf_rows = [r for r in rows1 if r["held_out_study"] == "Kaforou"]
        assert all(r["n_total"] == "84" and r["n_tb"] == "54" and r["n_od"] == "30" for r in kaf_rows)
        assert all(r["n_total"] == "60" and r["n_tb"] == "30" and r["n_od"] == "30"
                   for r in rows1 if r["held_out_study"] == "IDEA")
        assert all(r["n_total"] == "70" and r["n_tb"] == "35" and r["n_od"] == "35"
                   for r in rows1 if r["held_out_study"] == "Walter")
        reused = [r for r in kaf_rows if r["reused_lock_sha256"]]
        assert len(reused) == 50 * 2 * 25, len(reused)
        assert all(re.fullmatch(r"[0-9a-f]{64}", r["reused_lock_sha256"]) for r in reused)
        perturbed_rows = [r for r in kaf_rows if r["scenario_id"] == PERTURBED_SCENARIO]
        assert len(perturbed_rows) == 50 and all(r["reused_lock_sha256"] == "" for r in perturbed_rows)
        assert diag1["reuse_evaluations"] == 50 * 2 and diag1["fallback_full_reruns"] == 2
        checks.append({"check": "kaforou_denominator_minus_one_and_content_addressed_reuse", "status": "PASS",
                       "detail": {"n_total": 84, "n_tb": "55-1=54", "n_od": 30,
                                  "reused_scenarios_per_model": 50, "reused_sha64_nonempty": True,
                                  "perturbed_scenario": PERTURBED_SCENARIO,
                                  "perturbation_result": "reuse rejected -> automatic full rerun, "
                                                          "recomputed lock == canonical lock, "
                                                          "reused_lock_sha256 empty",
                                  "canonical_lock_sha256": canonical_probe}})

        # --- case 3: affected folds fully rerun with empty reused_lock_sha256 ---
        affected = [r for r in rows1 if r["held_out_study"] in ("IDEA", "Walter")]
        assert len(affected) == 51 * 2 * 2 * 25
        assert all(r["reused_lock_sha256"] == "" for r in affected)
        assert diag1["full_rerun_trainings"] == 51 * 2 * 2, diag1["full_rerun_trainings"]
        assert diag1.get("sealed_locks_per_fold") == {"IDEA": 102, "Walter": 102, "Kaforou": 102}
        checks.append({"check": "two_stage_train_sealing_then_heldout_scoring", "status": "PASS",
                       "detail": {"sealed_locks_per_fold": diag1["sealed_locks_per_fold"],
                                  "stage_1": "every (scenario, model) training lock sealed on "
                                             "training-side views only (held-out source absent)",
                                  "stage_2": "fresh held-out view scored only after all seals",
                                  "execute_mode": "separate fold_X_train / fold_X_heldout grants; "
                                                  "held-out re-read via read_verified_bytes"}})
        checks.append({"check": "idea_walter_affected_folds_full_rerun", "status": "PASS",
                       "detail": {"full_rerun_trainings": diag1["full_rerun_trainings"],
                                  "reused_lock_sha256_all_empty": True}})

        # --- case 4: engineered Platt failure keys retained with exact reason ---
        failed = [r for r in rows1 if r["status"] == NOT_ESTIMABLE]
        pipeline_failed = [r for r in failed if r["reason"].startswith("fold_pipeline:")]
        zero_den = [r for r in failed if r["reason"] == "zero_denominator"]
        other_failed = [r for r in failed if not r["reason"].startswith("fold_pipeline:")
                        and r["reason"] != "zero_denominator"]
        pipeline_keys = {(r["scenario_id"], r["held_out_study"], r["model_id"]) for r in pipeline_failed}
        expected_keys = {(s, "IDEA", MODELS[1]) for s in PLATT_FAILURE_SCENARIOS}
        assert pipeline_keys == expected_keys, f"unexpected keys: {sorted(pipeline_keys - expected_keys)[:5]}"
        assert len(pipeline_failed) == 2 * 25
        assert all("platt_class_count_below_10" in r["reason"] for r in pipeline_failed)
        assert all(r["value"] == "" for r in pipeline_failed)
        assert all(r["n_total"] == "60" and r["n_tb"] == "30" and r["n_od"] == "30"
                   for r in pipeline_failed)
        assert not other_failed, f"unexpected not_estimable reasons: {other_failed[:3]}"
        assert zero_den, "the zero_denominator rule was never exercised"
        assert all(r["endpoint"] in ("ppv_h", "npv_l") and r["value"] == NA_ZERO_DENOM
                   and r["policy_id"] == "empirical_3way" for r in zero_den)
        sum_fail = [r for r in summary1 if r["model_id"] == MODELS[1] and r["held_out_study"] == "IDEA"]
        assert len(sum_fail) == 25
        for r in sum_fail:
            if r["endpoint"] == "npv_l":
                assert r["n_not_estimable"] == "51" and r["n_estimable"] == "0", (r["endpoint"], r["n_not_estimable"])
            else:
                assert r["n_not_estimable"] == "2" and r["n_estimable"] == "49", (r["endpoint"], r["n_not_estimable"])
        zero_den_groups = sorted({(r["held_out_study"], r["model_id"], r["policy_id"], r["endpoint"], r["reason"])
                                 for r in zero_den})
        checks.append({"check": "platt_failure_keys_retained_exact_reason_and_summary_counts", "status": "PASS",
                       "detail": {"failed_scenarios": list(PLATT_FAILURE_SCENARIOS),
                                  "pipeline_failed_rows": len(pipeline_failed),
                                  "reason": "platt_class_count_below_10",
                                  "zero_denominator_rows": len(zero_den),
                                  "zero_denominator_groups": [list(g) for g in zero_den_groups],
                                  "summary_n_not_estimable": {"npv_l": 51, "other_endpoints": 2},
                                  "summary_n_estimable": {"npv_l": 0, "other_endpoints": 49}}})

        # --- value hygiene: no silent NaN; estimable rows carry values ---
        bad_cells: list[str] = []
        for r in rows1 + summary1:
            for col, cell in r.items():
                token = (cell or "").strip().casefold()
                if token in ("nan", "-nan", "inf", "-inf", "+inf", "infinity", "-infinity", "1.#ind", "1.#inf"):
                    bad_cells.append(f"{col}={cell!r}")
        assert not bad_cells, f"silent NaN cells: {bad_cells[:8]}"
        assert all(r["value"] != "" for r in rows1 if r["status"] == "estimable")
        checks.append({"check": "no_silent_nan_and_estimable_values_present", "status": "PASS"})

        # --- summary bounds spot checks ---
        for r in summary1:
            assert r["n_scenarios_total"] == "51"
            if r["policy_id"] == "binary" and r["endpoint"] == "tb_H":
                assert r["n_reused_lock_scenarios"] == ("50" if r["held_out_study"] == "Kaforou" else "0")
        checks.append({"check": "summary_bounds_and_reuse_counts", "status": "PASS",
                       "detail": "every group n_scenarios_total=51; Kaforou groups reused=50 "
                                 "(51 minus perturbed S30); IDEA/Walter groups reused=0"})

        # --- E2-Fix: role == test_candidate exact ledger reconciliation on the real
        #     frozen 6-column 3-fold schema (accession tokens + train/test roles) ---
        ledger_bytes = _synthetic_ledger_bytes(fixture)
        ledger_tests, ledger_group_rows, ledger_total = _parse_candidate_ledger(ledger_bytes)
        synthetic_total = sum(len(fixture["pools"][s]["gsms"]) for s in STUDY_ORDER)
        assert ledger_total == 3 * synthetic_total, (ledger_total, synthetic_total)
        assert all(count == synthetic_total for count in ledger_group_rows.values())
        for study in STUDY_ORDER:
            assert set(ledger_tests[study]) == set(fixture["pools"][study]["gsms"])
        tampered_lines = ledger_bytes.decode("utf-8").splitlines()
        drop_index = next(i for i, line in enumerate(tampered_lines)
                          if f",{fixture['pools']['IDEA']['gsms'][0]}," in line
                          and "test_candidate" in line)
        tampered = "\n".join(l for i, l in enumerate(tampered_lines) if i != drop_index) + "\n"
        tests_t, groups_t, total_t = _parse_candidate_ledger(tampered.encode("utf-8"))
        assert set(tests_t["IDEA"]) != set(fixture["pools"]["IDEA"]["gsms"])
        assert total_t == 3 * synthetic_total - 1
        assert any(count != synthetic_total for count in groups_t.values())
        receipt["ledger_reconciliation"] = {
            "schema": "gse,gsm,held_out_study,role,study_source,source_component",
            "tokens": {study: token for token, study in _frozen_study_tokens().items()},
            "synthetic_total": synthetic_total, "ledger_rows": ledger_total,
            "exact_identity_per_study": True}
        checks.append({"check": "ledger_role_test_candidate_exact_identity", "status": "PASS",
                       "detail": {"ledger_rows": ledger_total,
                                  "per_fold_rows": synthetic_total,
                                  "identity": "role==test_candidate GSM set == pool GSM set "
                                              "per study (exact ==)",
                                  "tamper_detected": "dropped test row breaks identity and "
                                                     "fold row-count assertion"}})

        # --- case 5 recorded: timing of the full synthetic 51-scenario run ---
        total_scenario_seconds = run1_seconds
        assert total_scenario_seconds < 1800.0
        checks.append({"check": "fifty_one_scenario_timing_recorded", "status": "PASS",
                       "detail": {"run1_seconds": round(run1_seconds, 2),
                                  "run2_seconds": round(run2_seconds, 2),
                                  "trainings_run1": dict(diag1)}})

        # --- case 6: zero real data / E3 access; no sensitivity dir; receipt written ---
        assert not guard["denied_probes"], f"guard denied probes: {guard['denied_probes'][:5]}"
        touched = [p for p in guard["opened_paths"] + guard["writes"]
                   if not Path(p).is_relative_to(temp_root)
                   and any(tok in p.replace("\\", "/").casefold()
                           for tok in ("/data/", "/manifests/", "/results/", "/models/", "e3_", "dev_access"))]
        assert not touched, f"protected path touched: {touched[:3]}"
        assert not (PROJECT_ROOT / "results" / "v2.2" / "sensitivity").exists()
        assert not (PROJECT_ROOT / "results" / "v2.2" / "e3_amended").exists()
        receipt["guard"] = {"denied_probes": len(guard["denied_probes"]),
                            "opened_paths_n": len(guard["opened_paths"]),
                            "writes_n": len(guard["writes"]),
                            "results_v22_sensitivity_created": False,
                            "e3_touched": False, "data_models_manifests_touched": False,
                            "network_or_subprocess_denied": True}
        checks.append({"check": "zero_real_data_e3_access_and_no_sensitivity_writes", "status": "PASS",
                       "detail": {"denied_probes": 0,
                                  "results/v2.2/sensitivity created": False,
                                  "results/v2.2/e3_amended created": False,
                                  "writes_confirmed": ["tempdir (inputs + 2 output sets)",
                                                       str(receipt_path)]}})

        receipt["status"] = "PASS"
        receipt["timings_seconds"] = {
            "devstage_guard_smoke": receipt["devstage_guard_smoke_seconds"],
            "synthetic_generation": receipt["synthetic"]["generation_seconds"],
            "scenario_run1": round(run1_seconds, 2),
            "scenario_run2": round(run2_seconds, 2),
            "scenario_loop_total": round(total_scenario_seconds, 2),
        }
        receipt["diagnostics"] = {k: v for k, v in diag1.items() if k not in ("long_rows", "summary_rows")}
        receipt["row_counts"] = {"kaforou_51way_long.csv": 7650, "kaforou_51way_summary.csv": 150}
        receipt["e3_access"] = False
        receipt["real_data_access"] = False
        receipt["phase3_v22_core_modified"] = False
        receipt["v22_guarded_io_modified"] = False
        receipt["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        with open(receipt_path, "w", newline="", encoding="utf-8") as fh:
            fh.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        print(f"SELF-TEST PASS: {len(checks)} checks; receipt: {receipt_path}")
        for c in checks:
            print(f"  [PASS] {c['check']}")
        print(f"  51-scenario run: run1={run1_seconds:.1f}s run2={run2_seconds:.1f}s")
        return 0
    except Exception as exc:  # noqa: BLE001 - the receipt must be written on failure too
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Kaforou 51-scenario leave-one-out development sensitivity (SAP v2.0 §8.2; brick 12)")
    parser.add_argument("--execute", action="store_true",
                        help="guarded real development pipeline (authorized real-data window only)")
    parser.add_argument("--selftest-json", default=None,
                        help="self-test receipt path (default logs/v2.2/script12_synthetic_selftest.json)")
    parser.add_argument("--synthetic-self-test", action="store_true",
                        help="pure synthetic self-test in a temp dir; zero real-data access; guard enforced")
    args = parser.parse_args(argv)
    if args.synthetic_self_test:
        return run_synthetic_self_test(args)
    if args.execute:
        return run_real(args)
    sys.stderr.write("script12: choose --synthetic-self-test or --execute\n")
    return 2


if __name__ == "__main__":
    sys.exit(main())
