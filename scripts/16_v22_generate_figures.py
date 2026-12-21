#!/usr/bin/env python3
"""v2.2 publication figure generator (300 DPI PNG + vector PDF).

Renders the five development JBI figure families (Fig 1-5) from the development result
tables.  ``--mode dev-only`` renders Fig 1-5.  ``--synthetic-self-test`` renders all
five development figures from synthetic fixtures inside a temporary directory.

Exit codes
----------
0 success / self test passed
1 rendering failure
2 no mode selected
3 required input table missing (fail fast)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import math
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

PROJECT_ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parent.parent))
FIGURES_DIR = PROJECT_ROOT / "figures" / "v2.2"
DEV_RESULTS = PROJECT_ROOT / "results" / "v2.2"
SELF_TEST_REPORT = PROJECT_ROOT / "logs" / "v2.2" / "script16_synthetic_selftest.json"

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
PDF_MAGIC = b"%PDF-"
DPI = 300
MIN_BYTES = 10_240
SUPPRESSION_LITERAL = "<5 (suppressed_privacy_and_anti_reconstruction)"

OKABE_ITO = ("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00",
             "#CC79A7")
EXIT_OK, EXIT_FAIL, EXIT_NO_MODE, EXIT_MISSING = 0, 1, 2, 3


def _bootstrap() -> None:
    try:
        import numpy  # noqa: F401
        import matplotlib  # noqa: F401
    except ModuleNotFoundError:
        import site

        candidate = site.getusersitepackages()
        if candidate and Path(candidate).is_dir() and candidate not in sys.path:
            sys.path.append(candidate)


_bootstrap()

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


class MissingInput(RuntimeError):
    """A required result table is absent: fail fast rather than render a partial figure."""


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# --------------------------------------------------------------------------------------
# Table access
# --------------------------------------------------------------------------------------
def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise MissingInput(str(path))
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise MissingInput(f"{path} (empty)")
    return rows


def read_json(path: Path) -> Any:
    if not path.is_file():
        raise MissingInput(str(path))
    return json.loads(path.read_text(encoding="utf-8"))


def column(rows: Sequence[dict[str, str]], *names: str) -> str:
    available = set(rows[0]) if rows else set()
    for name in names:
        if name in available:
            return name
    raise MissingInput(f"none of {names} present in {sorted(available)[:8]}")


def numeric(rows: Sequence[dict[str, str]], key: str) -> np.ndarray:
    values = []
    for row in rows:
        text = str(row.get(key, "")).strip()
        try:
            values.append(float(text))
        except ValueError:
            values.append(float("nan"))
    return np.asarray(values, dtype=float)


def labels_of(rows: Sequence[dict[str, str]], key: str) -> list[str]:
    return [str(row.get(key, "")) for row in rows]


def study_overall(rows: Sequence[dict[str, str]]) -> list[dict[str, str]]:
    """11b emits study_overall rows plus kaforou_site / kaforou_hiv strata rows; the
    summary panels plot only the study_overall stratum."""
    return [row for row in rows if row.get("stratum_type") == "study_overall"]


def safe_float(text: Any) -> float:
    """11b writes literal not_estimable / NA: zero_denominator markers in value
    cells; non-numeric cells plot as NaN and are skipped."""
    try:
        return float(str(text).strip())
    except (TypeError, ValueError):
        return float("nan")


# --------------------------------------------------------------------------------------
# Rendering helpers
# --------------------------------------------------------------------------------------
def _sha_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


sha_of = _sha_of


def _save(fig, out_dir: Path, stem: str) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    png = out_dir / f"{stem}.png"
    pdf = out_dir / f"{stem}.pdf"
    fig.savefig(png, dpi=DPI, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return {"stem": stem,
            "png": {"path": str(png), "bytes": png.stat().st_size},
            "pdf": {"path": str(pdf), "bytes": pdf.stat().st_size}}


def _style(ax, *, title: str | None = None, xlabel: str | None = None, ylabel: str | None = None) -> None:
    ax.grid(True, which="major", color="#D0D0D0", linewidth=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if title:
        ax.set_title(title, fontsize=9, fontweight="bold")
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=8)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=8)
    ax.tick_params(labelsize=7)


def _finite(values: np.ndarray) -> np.ndarray:
    return values[np.isfinite(values)]


# --------------------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------------------
def fig1_architecture(out_dir: Path, tables: dict[str, Any]) -> dict[str, Any]:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.axis("off")
    boxes = [
        (0.02, 0.62, "IDEA source\n530 ( +89 descriptive hold-out )", OKABE_ITO[5]),
        (0.02, 0.44, "Kaforou source\n370 = Cape Town 204 + Malawi 166\n(51-way LOO sensitivity)", OKABE_ITO[3]),
        (0.02, 0.26, "Walter source\n74", OKABE_ITO[2]),
        (0.36, 0.55, "Primary development pool\n974", OKABE_ITO[0]),
        (0.36, 0.33, "No-Cape-Town geography lock\n770", OKABE_ITO[1]),
        (0.66, 0.66, "Gate v2.0-Dev", OKABE_ITO[4]),
        (0.66, 0.46, "Gate v2.2-E3", OKABE_ITO[6]),
        (0.66, 0.26, "Amended external evaluation\nE3 = 178, v2.0_amended_evaluation", OKABE_ITO[7]),
        (0.66, 0.06, "Isolated / withheld\nE1/E2 held, UK O'Garra 1,056, technical re-runs 54", "#666666"),
    ]
    for x, y, text, colour in boxes:
        ax.add_patch(plt.Rectangle((x, y), 0.30, 0.14, facecolor=colour, alpha=0.16,
                                   edgecolor=colour, linewidth=1.0,
                                   transform=ax.transAxes, clip_on=False))
        ax.text(x + 0.15, y + 0.07, text, ha="center", va="center", fontsize=6.4,
                transform=ax.transAxes, color="#111111")
    for y_from, y_to in ((0.68, 0.62), (0.50, 0.55)):
        ax.annotate("", xy=(0.35, y_to), xytext=(0.33, y_from),
                    arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
                    xycoords=ax.transAxes, textcoords=ax.transAxes)
    ax.text(0.5, -0.02, "STARD / TRIPOD+AI style flow. Development pool only; no E3 data is "
                        "read by --mode dev-only.", ha="center", va="top", fontsize=6,
            transform=ax.transAxes, color="#444444")
    return _save(fig, out_dir, "fig1_cohort_architecture_and_gates")


def _model_series(rows, model_key, metric_key):
    models = list(dict.fromkeys(labels_of(rows, model_key)))
    return models


def fig2_loso(out_dir: Path, tables: dict[str, Any]) -> dict[str, Any]:
    outer = study_overall(tables["outer_metrics"])
    ablation = tables["ablation_metrics"]
    model_key = column(outer, "model_id", "model")
    study_key = column(outer, "fold_held_out", "study", "held_out_study", "heldout")
    auroc_key = column(outer, "auroc", "AUROC", "auroc_unclipped")
    lo_key = column(outer, "auroc_ci_low", "ci_low")
    hi_key = column(outer, "auroc_ci_high", "ci_high")
    ap_key = column(outer, "ap", "average_precision", "ap_tieblock")
    prevalence_key = column(outer, "pos_rate", "prevalence", "positive_rate")
    models = list(dict.fromkeys(labels_of(outer, model_key)))
    studies = list(dict.fromkeys(labels_of(outer, study_key)))

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
    ax = axes[0]
    width = 0.8 / max(1, len(models))
    for index, model in enumerate(models):
        xs, ys, err = [], [], []
        for position, study in enumerate(studies):
            pick = [row for row in outer
                    if row[model_key] == model and row[study_key] == study]
            if not pick:
                continue
            point, low, high = (safe_float(pick[0][auroc_key]),
                                safe_float(pick[0][lo_key]), safe_float(pick[0][hi_key]))
            if not (math.isfinite(point) and math.isfinite(low) and math.isfinite(high)):
                continue
            xs.append(position + index * width)
            ys.append(point)
            err.append(max(0.0, high - point))
        if not xs:
            continue
        transductive = "audit" in model.lower() or "combat" in model.lower()
        ax.errorbar(xs, ys, yerr=err, fmt="s" if transductive else "o", markersize=3.5,
                    capsize=2, linewidth=0.8, label=model,
                    color=OKABE_ITO[(index + 1) % len(OKABE_ITO)])
    ax.set_xticks(range(len(studies)))
    ax.set_xticklabels(studies, fontsize=7)
    _style(ax, title="A  Unclipped AUROC by held-out study", ylabel="AUROC")
    ax.axhline(0.5, color="#999999", linestyle=":", linewidth=0.8)
    ax.legend(fontsize=5.2, frameon=False, loc="lower right", ncol=1)

    ax = axes[1]
    for index, model in enumerate(models):
        ys, xs = [], []
        for row in outer:
            if row[model_key] != model:
                continue
            value = safe_float(row[ap_key])
            if math.isfinite(value):
                xs.append(len(xs))
                ys.append(value)
        ax.scatter(xs, ys, s=10, color=OKABE_ITO[(index + 1) % len(OKABE_ITO)], label=model)
    prevalences = [safe_float(row[prevalence_key]) for row in outer]
    finite_prevalences = [v for v in prevalences if math.isfinite(v)]
    if finite_prevalences:
        ax.axhline(float(np.mean(finite_prevalences)), color="#555555", linestyle="--",
                   linewidth=0.8, label="mean prevalence")
    _style(ax, title="B  Unique-score-block AP", ylabel="Average precision")
    ax.legend(fontsize=5.0, frameon=False)

    ax = axes[2]
    abl_model_key = column(ablation, "model_id", "model")
    abl_study_key = column(ablation, "fold_held_out", "study", "held_out_study")
    delta_key = column(ablation, "delta_auroc", "auroc_delta")
    base_rows = [row for row in ablation
                 if math.isfinite(safe_float(row[delta_key]))]
    ys = np.arange(len(base_rows))
    values = [safe_float(row[delta_key]) for row in base_rows]
    ax.errorbar(values, ys, xerr=0.0, fmt="o", markersize=3, color=OKABE_ITO[6])
    ax.axvline(0.0, color="#666666", linestyle="--", linewidth=0.8)
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{row[abl_study_key]}:{row[abl_model_key]}" for row in base_rows],
                       fontsize=5.5)
    _style(ax, title="C  Paired Delta AUROC vs SS-Rank-L2-Platt", xlabel="Delta AUROC")
    fig.text(0.01, -0.02, "Transductive audit arms are marked Non-deployable transductive audit; "
                          "ablation table supplies the preprocessing contrast.", fontsize=5.5,
             color="#444444")
    return _save(fig, out_dir, "fig2_loso_discrimination_and_ablation")


def _is_primary(row: dict[str, str], model_key: str) -> bool:
    return "platt" in str(row.get(model_key, "")).lower()


def fig3_calibration(out_dir: Path, tables: dict[str, Any]) -> dict[str, Any]:
    outer = study_overall(tables["outer_metrics"])
    actions = tables["outer_actions_aggregate"]
    model_key = column(outer, "model_id", "model")
    study_key = column(outer, "fold_held_out", "study", "held_out_study")
    brier_key = column(outer, "brier", "brier_score")
    ece_key = column(outer, "ece_10", "ece")

    def _mean_finite(rows, key):
        values = [safe_float(row[key]) for row in rows]
        values = [v for v in values if math.isfinite(v)]
        return float(np.mean(values)) if values else float("nan")

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.6))
    ax = axes[0]
    models = list(dict.fromkeys(labels_of(outer, model_key)))
    xs = np.arange(len(models))
    brier = [_mean_finite([r for r in outer if r[model_key] == m], brier_key) for m in models]
    ece = [_mean_finite([r for r in outer if r[model_key] == m], ece_key) for m in models]
    ax.bar(xs - 0.2, brier, width=0.4, label="Brier", color=OKABE_ITO[5])
    ax.bar(xs + 0.2, ece, width=0.4, label="ECE (10 bins)", color=OKABE_ITO[1])
    ax.set_xticks(xs)
    ax.set_xticklabels(models, rotation=30, ha="right", fontsize=6)
    _style(ax, title="A  Calibration error", ylabel="Score (lower is better)")
    ax.legend(fontsize=6, frameon=False)

    ax = axes[1]
    action_study = column(actions, "fold_held_out", "study", "held_out_study")
    action_model = column(actions, "model_id", "model")
    chosen = [row for row in actions
              if row.get("stratum_type") == "study_overall"
              and row.get("policy_id") == "empirical_3way"
              and "platt" in str(row.get(action_model, "")).lower()]
    if not chosen:
        chosen = [row for row in actions
                  if row.get("stratum_type") == "study_overall"
                  and row.get("policy_id") == "empirical_3way"]
    bottom = np.zeros(len(chosen))
    for pair, label, colour in ((("tb_H", "od_H"), "H refer", OKABE_ITO[6]),
                                (("tb_A", "od_A"), "A abstain/review", OKABE_ITO[1]),
                                (("tb_L", "od_L"), "L defer", OKABE_ITO[3])):
        values = np.asarray([safe_float(row[pair[0]]) + safe_float(row[pair[1]])
                             for row in chosen], dtype=float)
        values = np.nan_to_num(values, nan=0.0)
        ax.bar(labels_of(chosen, action_study), values, bottom=bottom, label=label,
               color=colour, alpha=0.85)
        bottom += values
    if bottom.size:
        ax.axhline(0.9 * bottom.max(), color=OKABE_ITO[6], linestyle="--", linewidth=0.8)
        ax.axhline(0.7 * bottom.max(), color=OKABE_ITO[5], linestyle="--", linewidth=0.8)
    _style(ax, title="B  Three-zone triage per study", ylabel="Profiles")
    ax.legend(fontsize=6, frameon=False)
    fig.text(0.01, -0.03, "Dashed lines: WHO 90%/70% planning reference only, not deployment "
                          "pass/fail.", fontsize=5.5, color="#444444")
    return _save(fig, out_dir, "fig3_calibration_and_greyzone_triage")


def fig4_dca(out_dir: Path, tables: dict[str, Any]) -> dict[str, Any]:
    rows = [row for row in tables["dca"]
            if row.get("model_id") == "SS-Rank-L2-Platt"
            and row.get("cost_assumption") == "fixed_action_primary"]
    study_key = column(rows, "fold_held_out", "study", "held_out_study")
    policy_key = column(rows, "policy_id", "policy")
    pt_key = column(rows, "p_t", "threshold")
    nb_key = column(rows, "nb_policy", "net_benefit")
    nb_all_key = column(rows, "nb_all", "nb_refer_all")
    reduce_key = column(rows, "net_reduction_per_100", "net_reduction")
    studies = list(dict.fromkeys(labels_of(rows, study_key)))
    policies = [p for p in ("binary", "empirical_3way") if any(r[policy_key] == p for r in rows)]
    fig, axes = plt.subplots(2, len(studies), figsize=(10.5, 5.2), squeeze=False)
    for index, study in enumerate(studies):
        top = axes[0][index]
        bottom = axes[1][index]
        for policy_index, policy in enumerate(policies):
            subset = [row for row in rows
                      if row[study_key] == study and row[policy_key] == policy]
            if not subset:
                continue
            subset.sort(key=lambda row: safe_float(row[pt_key]))
            xs = np.asarray([safe_float(row[pt_key]) for row in subset], dtype=float)
            nb = np.asarray([safe_float(row[nb_key]) for row in subset], dtype=float)
            nb_all = np.asarray([safe_float(row[nb_all_key]) for row in subset], dtype=float)
            red = np.asarray([safe_float(row[reduce_key]) for row in subset], dtype=float)
            colour = OKABE_ITO[5] if policy == "binary" else OKABE_ITO[3]
            top.plot(xs, nb, color=colour, linewidth=1.2, label=f"{policy} fixed policy")
            top.plot(xs, nb_all, color=OKABE_ITO[6], linestyle="--", linewidth=0.8,
                      label="Refer-All")
            top.fill_between(xs, nb, 0.0, color=colour, alpha=0.10)
            bottom.plot(xs, red, color=colour, linewidth=1.2, label=policy)
        top.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, label="Refer-None")
        _style(top, title=f"{study}: net benefit (SS-Rank-L2-Platt)", ylabel="NB(p_t)")
        top.legend(fontsize=5.5, frameon=False)
        bottom.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8)
        _style(bottom, title=f"{study}: unnecessary referrals avoided", xlabel="Threshold p_t",
               ylabel="per 100 patients")
    fig.text(0.01, -0.02, "Dashed line: Refer-All from the nb_all column; the c_A=0.5 "
                          "hypothetical sensitivity is excluded from the primary curves.",
             fontsize=5.5, color="#444444")
    return _save(fig, out_dir, "fig4_fixed_action_dca")


def fig5_kaforou(out_dir: Path, tables: dict[str, Any]) -> dict[str, Any]:
    long_rows = [row for row in tables["kaforou_51way_long"]
                 if row.get("policy_id") == "model_level"
                 and row.get("endpoint") == "auroc"
                 and row.get("status") == "estimable"]
    model_key = column(long_rows, "model_id", "model")
    value_key = column(long_rows, "value", "auroc", "AUROC")
    models = list(dict.fromkeys(labels_of(long_rows, model_key)))
    fig, ax = plt.subplots(figsize=(7.6, 3.4))
    rng = np.random.default_rng(20261210)
    for index, model in enumerate(models):
        values = np.asarray([safe_float(row[value_key]) for row in long_rows
                             if row[model_key] == model], dtype=float)
        values = values[np.isfinite(values)]
        if not values.size:
            continue
        jitter = index + rng.uniform(-0.16, 0.16, size=values.size)
        ax.scatter(jitter, values, s=6, alpha=0.65,
                   color=OKABE_ITO[(index + 2) % len(OKABE_ITO)], label=model)
        ax.plot([index - 0.28, index + 0.28], [values.min()] * 2, color="#333333", linewidth=1.0)
        ax.plot([index - 0.28, index + 0.28], [np.median(values)] * 2, color="#333333", linewidth=2.0)
        ax.plot([index - 0.28, index + 0.28], [values.max()] * 2, color="#333333", linewidth=1.0)
    ax.set_xticks(range(len(models)))
    ax.set_xticklabels(models, rotation=20, ha="right", fontsize=7)
    _style(ax, title="Kaforou 51-way leave-one-out robustness bound", ylabel="AUROC")
    ax.legend(fontsize=6, frameon=False)
    ax.text(0.01, -0.06, "Robustness bound only, no scenario selected.", transform=ax.transAxes,
            fontsize=5.8, color="#444444")
    return _save(fig, out_dir, "fig5_kaforou_51way_loo_sensitivity")



def load_dev_tables(root: Path) -> dict[str, Any]:
    base = root / "results" / "v2.2"
    return {
        "outer_metrics": read_csv(base / "loso" / "outer_metrics.csv"),
        "ablation_metrics": read_csv(base / "loso" / "ablation_metrics.csv"),
        "outer_actions_aggregate": read_csv(base / "loso" / "outer_actions_aggregate.csv"),
        "dca": read_csv(base / "loso" / "dca.csv"),
        "kaforou_51way_long": read_csv(base / "sensitivity" / "kaforou_51way_long.csv"),
        "kaforou_51way_summary": read_csv(base / "sensitivity" / "kaforou_51way_summary.csv"),
    }



def render(mode: str, *, root: Path, out_dir: Path) -> dict[str, Any]:
    tables = load_dev_tables(root)
    rendered = [
        fig1_architecture(out_dir, tables),
        fig2_loso(out_dir, tables),
        fig3_calibration(out_dir, tables),
        fig4_dca(out_dir, tables),
        fig5_kaforou(out_dir, tables),
    ]
    return {"mode": mode, "figures": rendered, "out_dir": str(out_dir)}


# --------------------------------------------------------------------------------------
# Synthetic fixtures
# --------------------------------------------------------------------------------------
STUDIES = ("IDEA", "Kaforou", "Walter")
MODELS = ("SS-Rank-L2-Platt", "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
          "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2",
          "Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")


def write_csv(path: Path, header: Sequence[str], rows: Iterable[Sequence[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow(row)
    path.write_bytes(buffer.getvalue().encode("utf-8"))


def synthesise(root: Path) -> None:
    """Fixtures mirror the REAL 11b / 12 schemas: fold_held_out + stratum_type columns,
    pos_rate, policy_id and cost_assumption dimensions, literal not_estimable markers
    and long-format sensitivity rows with status filtering."""
    base = root / "results" / "v2.2"
    rng = np.random.default_rng(20261211)
    outer = []
    strata = [("study_overall", "overall")] * 3 + \
        [("kaforou_site", "Cape Town"), ("kaforou_site", "Malawi"),
         ("kaforou_hiv", "HIV_pos"), ("kaforou_hiv", "HIV_neg")]
    for study in STUDIES:
        groups = strata if study == "Kaforou" else strata[:3]
        for stratum_type, stratum in groups:
            for model in MODELS:
                transductive = "Cohort" in model or "ComBat" in model
                combat = "ComBat" in model
                estimable = not combat
                auroc = float(np.clip(rng.normal(0.80 if not transductive else 0.62, 0.04), 0.5, 0.99))
                outer.append({
                    "fold_held_out": study, "stratum_type": stratum_type, "stratum": stratum,
                    "model_id": model,
                    "deployment_scope": "transductive_development_audit_not_deployable"
                    if transductive else "inductive_development_comparator",
                    "n_total": "530" if study == "IDEA" else ("370" if study == "Kaforou" else "74"),
                    "auroc": f"{auroc:.6f}" if estimable else "not_estimable",
                    "auroc_status": "estimable" if estimable else "not_estimable",
                    "auroc_ci_low": f"{max(0.5, auroc - 0.04):.6f}" if estimable else "not_estimable",
                    "auroc_ci_high": f"{min(1.0, auroc + 0.04):.6f}" if estimable else "not_estimable",
                    "ap": f"{rng.uniform(0.4, 0.8):.6f}" if estimable else "not_estimable",
                    "pos_rate": f"{rng.uniform(0.3, 0.6):.6f}" if estimable
                    else "NA: zero_denominator",
                    "brier": f"{rng.uniform(0.12, 0.3):.4f}" if estimable else "not_estimable",
                    "ece": f"{rng.uniform(0.03, 0.09):.4f}" if estimable else "not_estimable",
                    "calibration_slope": f"{rng.uniform(0.8, 1.2):.4f}" if estimable else "not_estimable",
                    "citl": f"{rng.uniform(-0.1, 0.1):.4f}" if estimable else "not_estimable"})
    write_csv(base / "loso" / "outer_metrics.csv",
              ["fold_held_out", "stratum_type", "stratum", "model_id", "deployment_scope",
               "n_total", "auroc", "auroc_status", "auroc_ci_low", "auroc_ci_high", "ap",
               "pos_rate", "brier", "ece", "calibration_slope", "citl"],
              [[row[c] for c in ["fold_held_out", "stratum_type", "stratum", "model_id",
                                 "deployment_scope", "n_total", "auroc", "auroc_status",
                                 "auroc_ci_low", "auroc_ci_high", "ap", "pos_rate", "brier",
                                 "ece", "calibration_slope", "citl"]] for row in outer])
    ablation = []
    for study in STUDIES:
        for model in MODELS[1:]:
            feasible = "Cohort" not in model and "ComBat" not in model
            ablation.append({
                "fold_held_out": study, "model_id": model,
                "deployment_scope": "transductive_development_audit_not_deployable"
                if not feasible else "inductive_development_comparator",
                "paired_n": "42" if feasible else "0",
                "delta_auroc": f"{rng.normal(0, 0.04):.6f}" if feasible else "not_estimable",
                "delta_auroc_status": "estimable" if feasible else "not_estimable",
                "delta_brier": f"{rng.normal(0, 0.02):.6f}" if feasible else "not_estimable",
                "delta_brier_status": "estimable" if feasible else "not_estimable"})
    write_csv(base / "loso" / "ablation_metrics.csv",
              ["fold_held_out", "model_id", "deployment_scope", "paired_n", "delta_auroc",
               "delta_auroc_status", "delta_brier", "delta_brier_status"],
              [[row[c] for c in ["fold_held_out", "model_id", "deployment_scope", "paired_n",
                                 "delta_auroc", "delta_auroc_status", "delta_brier",
                                 "delta_brier_status"]] for row in ablation])
    actions = []
    for study in STUDIES:
        groups = strata if study == "Kaforou" else strata[:3]
        for stratum_type, stratum in groups:
            for model in MODELS[:5]:
                for policy in ("binary", "empirical_3way"):
                    tb_h, tb_a, tb_l = (int(rng.integers(20, 90)), int(rng.integers(2, 20)),
                                        int(rng.integers(80, 160)))
                    od_h, od_a, od_l = (int(rng.integers(2, 30)), int(rng.integers(1, 12)),
                                        int(rng.integers(60, 200)))
                    actions.append({
                        "fold_held_out": study, "stratum_type": stratum_type,
                        "stratum": stratum, "model_id": model, "policy_id": policy,
                        "tb_H": str(tb_h), "tb_A": str(tb_a), "tb_L": str(tb_l),
                        "od_H": str(od_h), "od_A": str(od_a), "od_L": str(od_l)})
    write_csv(base / "loso" / "outer_actions_aggregate.csv",
              ["fold_held_out", "stratum_type", "stratum", "model_id", "policy_id",
               "tb_H", "tb_A", "tb_L", "od_H", "od_A", "od_L"],
              [[row[c] for c in ["fold_held_out", "stratum_type", "stratum", "model_id",
                                 "policy_id", "tb_H", "tb_A", "tb_L", "od_H", "od_A",
                                 "od_L"]] for row in actions])
    dca_rows = []
    for study in STUDIES:
        for policy in ("binary", "empirical_3way"):
            for step in range(5, 51):
                pt = step / 100
                nb = float(0.3 - 0.6 * pt + rng.normal(0, 0.01))
                dca_rows.append({
                    "fold_held_out": study, "model_id": "SS-Rank-L2-Platt",
                    "policy_id": policy, "cost_assumption": "fixed_action_primary",
                    "p_t": f"{pt:.2f}", "nb_policy": f"{nb:.6f}",
                    "nb_all": f"{float(0.45 - 0.8 * pt):.6f}",
                    "net_reduction_per_100": f"{max(0.0, 60 * (0.3 - pt)):.3f}"})
    write_csv(base / "loso" / "dca.csv",
              ["fold_held_out", "model_id", "policy_id", "cost_assumption", "p_t",
               "nb_policy", "nb_all", "net_reduction_per_100"],
              [[row[c] for c in ["fold_held_out", "model_id", "policy_id", "cost_assumption",
                                 "p_t", "nb_policy", "nb_all",
                                 "net_reduction_per_100"]] for row in dca_rows])
    long_rows = []
    for scenario in range(51):
        for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2"):
            broken = scenario == 17 and model == "Sweeney3-GeneSet-DevRefit-v2"
            long_rows.append({
                "scenario_id": f"KAF_DROP_{scenario + 1:02d}",
                "deleted_gsm": f"GSM93{scenario:04d}", "held_out_study": "Kaforou",
                "model_id": model, "policy_id": "model_level", "endpoint": "auroc",
                "n_total": "84", "n_tb": "54", "n_od": "30", "abstain_n": "2",
                "status": "not_estimable" if broken else "estimable",
                "value": "" if broken else f"{rng.normal(0.82, 0.03):.6f}",
                "reason": "fold_pipeline:platt_optimizer_nonconvergence" if broken else "",
                "reused_lock_sha256": "c" * 64})
    write_csv(base / "sensitivity" / "kaforou_51way_long.csv",
              ["scenario_id", "deleted_gsm", "held_out_study", "model_id", "policy_id",
               "endpoint", "n_total", "n_tb", "n_od", "abstain_n", "status", "value",
               "reason", "reused_lock_sha256"],
              [[row[c] for c in ["scenario_id", "deleted_gsm", "held_out_study", "model_id",
                                 "policy_id", "endpoint", "n_total", "n_tb", "n_od",
                                 "abstain_n", "status", "value", "reason",
                                 "reused_lock_sha256"]] for row in long_rows])
    write_csv(base / "sensitivity" / "kaforou_51way_summary.csv",
              ["held_out_study", "model_id", "policy_id", "endpoint", "n_scenarios_total",
               "n_estimable", "n_not_estimable", "min_value", "median_value", "max_value"],
              [["Kaforou", model, "model_level", "auroc", "51", "50" if model != "Sweeney3-GeneSet-DevRefit-v2" else "49",
                "1" if model == "Sweeney3-GeneSet-DevRefit-v2" else "0",
                "0.78", "0.82", "0.86"]
               for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2")])


# --------------------------------------------------------------------------------------
# Self test
# --------------------------------------------------------------------------------------
def _file_receipt(path: Path, magic: bytes) -> dict[str, Any]:
    blob = path.read_bytes() if path.is_file() else b""
    return {"path": str(path), "bytes": len(blob), "exists": path.is_file(),
            "magic_ok": blob.startswith(magic), "nonempty": len(blob) >= MIN_BYTES}


def run_synthetic_self_test(report_path: Path) -> int:
    cases: list[dict[str, Any]] = []
    figures_before = (sorted(path.name for path in FIGURES_DIR.iterdir())
                      if FIGURES_DIR.is_dir() else None)

    def record(case: int, name: str, passed: bool, detail: str) -> None:
        cases.append({"case": case, "name": name, "status": "PASS" if passed else "FAIL",
                      "detail": detail})

    no_mode = main([])
    record(1, "no mode selected exits 2", no_mode == EXIT_NO_MODE, f"rc={no_mode}")

    with tempfile.TemporaryDirectory(prefix="script16_selftest_") as temporary:
        workspace = Path(temporary).resolve()
        if workspace.is_relative_to(PROJECT_ROOT):
            sys.stderr.write("script16: refusing to render inside the project\n")
            return 3
        dev_root = workspace / "dev"
        synthesise(dev_root)
        dev_out = workspace / "figures_dev"
        result = render("dev-only", root=dev_root, out_dir=dev_out)
        receipts = []
        for figure in result["figures"]:
            receipts.append(_file_receipt(Path(figure["png"]["path"]), PNG_MAGIC))
            receipts.append(_file_receipt(Path(figure["pdf"]["path"]), PDF_MAGIC))
        ok = len(result["figures"]) == 5 and len(receipts) == 10 and all(
            item["magic_ok"] and item["nonempty"] for item in receipts)
        record(2, "dev-only renders Fig 1-5 as 10 files (5 PNG + 5 PDF)",
               ok, f"figures={len(result['figures'])} files={len(receipts)} "
                   f"all_magic={all(i['magic_ok'] for i in receipts)} "
                   f"min_bytes={min(i['bytes'] for i in receipts)}")

        missing_root = workspace / "missing"
        synthesise(missing_root)
        (missing_root / "results/v2.2/loso/dca.csv").unlink()
        try:
            render("dev-only", root=missing_root, out_dir=workspace / "figures_missing")
        except MissingInput as exc:
            raised = str(exc)
        else:
            raised = ""
        record(4, "missing required table fails fast (exit 3)", bool(raised),
               f"missing_input={raised[-60:]}")

        figures_after = (sorted(path.name for path in FIGURES_DIR.iterdir())
                         if FIGURES_DIR.is_dir() else None)
        project_clean = (figures_after == figures_before)
        record(3, "project tree untouched: the self-test creates no real figure file",
               project_clean,
               f"figures_unchanged={figures_after == figures_before}")


    payload = {
        "schema": "v2.2-script16-synthetic-selftest-1",
        "script": {"path": "scripts/16_v22_generate_figures.py",
                   "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
        "mode": "synthetic-self-test",
        "generated_utc": utc_stamp(),
        "matplotlib": matplotlib.__version__,
        "acceptance_command": ("python -I -B -X utf8 "
                               "scripts/16_v22_generate_figures.py "
                               "--synthetic-self-test"),
        "case_count": len(cases),
        "cases": cases,
        "all_passed": all(case["status"] == "PASS" for case in cases),
        "failures": [case["name"] for case in cases if case["status"] != "PASS"],
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_bytes(json.dumps(payload, ensure_ascii=False, indent=2).encode("utf-8"))
    print(json.dumps({"event": "synthetic_self_test", "cases": len(cases),
                      "status": "PASS" if payload["all_passed"] else "FAIL",
                      "failures": payload["failures"], "report": str(report_path)},
                     ensure_ascii=True))
    return EXIT_OK if payload["all_passed"] else EXIT_FAIL


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="v2.2 publication figure generator (dev Fig 1-5)")
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--mode", choices=("dev-only",), default=None)
    parser.add_argument("--synthetic-self-test", action="store_true")
    parser.add_argument("--self-test-report", default=str(SELF_TEST_REPORT))
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args(argv)

    if args.synthetic_self_test:
        return run_synthetic_self_test(Path(args.self_test_report).resolve())
    if args.execute and args.mode:
        try:
            result = render(args.mode, root=PROJECT_ROOT,
                            out_dir=Path(args.out_dir) if args.out_dir else FIGURES_DIR)
        except MissingInput as exc:
            print(json.dumps({"event": "render", "status": "MISSING",
                              "reason_code": str(exc)[-160:]}, ensure_ascii=True))
            return EXIT_MISSING
        print(json.dumps({"event": "render", "status": "PASS",
                          "files": sum(2 for _ in result["figures"])}, ensure_ascii=True))
        return EXIT_OK
    sys.stderr.write("script16: choose --synthetic-self-test or --execute --mode dev-only\n")
    return EXIT_NO_MODE


if __name__ == "__main__":
    raise SystemExit(main())
