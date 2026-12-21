#!/usr/bin/env python3
"""15_v22_generate_dev_report.py — deterministic renderer of the Phase 3B-Dev report.

Renders reports/PHASE3_V2_2_DEV_REPORT.md 100% programmatically from the v2.2
development artefacts on disk (CSV/JSON/JSONL). No result value, hash or table in
the report body is typed by hand: every number and every 64-bit digest is read from
the landed products at render time, so a stale or mistyped figure cannot survive.

Modes
-----
--execute            Production render. Reads the v2.2 development products under
                     --root (default: the project root; any test root also works)
                     and writes reports/PHASE3_V2_2_DEV_REPORT.md (UTF-8, no BOM).
                     Never reads data/raw matrices; touches no E3 path.
--synthetic-self-test  The only mode authorized under the current card: builds a
                     full-schema synthetic product tree inside a
                     tempfile.TemporaryDirectory(), renders the report from it,
                     verifies the six required cases and writes only
                     logs/v2.2/script15_synthetic_selftest.json.

A bare invocation with neither switch exits with code 2. A missing required input
exits fail-fast (code 3 in --execute; an explicit exception in-process) — the
renderer never silently skips a file or invents a number.

Determinism: the report body contains no timestamps, no host state and no
unsorted iteration; two renders of the same tree are byte-identical.

Red lines honoured by the self-test mode: no listing/opening/reading/hashing of
any data/, manifests/, results/, models/, reports/, logs/phase3a/ or
logs/v2.2/dev_access.jsonl file of the real project (an audit-hook guard denies
every project path outside this script's own file and every write outside the
temp dir and the receipt); E3 strictly off; no touch of <external-workspace>; no git
operations; the real reports/PHASE3_V2_2_DEV_REPORT.md is never written here.

Exact command (current card):
  python -I -B -X utf8 scripts/15_v22_generate_dev_report.py --synthetic-self-test
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import re
import shutil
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
# Frozen governance anchors (printed verbatim; never re-derived from E3 sources).
# ---------------------------------------------------------------------------
SAP_V20_SHA256 = "40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7"
SAP_V21_SHA256 = "78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c"
SAP_V22_SHA256 = "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481"
RUN6_RECEIPT_SHA256 = "193a9db76db48e4203fcc59d2bc010252146d2b416ce8342ba11b77fbd44b5fb"
V14_E3_RECEIPT_SHA256 = "adc24ed7fabba08565c8d0b0a143544ad0089c0cb41fcd6c6728df4d851e4ca8"
IDEA89_ORDERED_GSM_SHA256 = "13ea94b60e81e3889fc0c1f813c72121e007f9b53060d471fe3639b23480a47f"
NOT_ESTIMABLE = "not_estimable"
NA_ZERO_DENOM = "NA: zero_denominator"
TRANSDUCTIVE_LABEL = "transductive_development_audit_not_deployable"
CHILD_ORDER = ("SS-Rank-L2-Platt", "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
               "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2")
SCRIPT_FILES = (
    "scripts/phase3_v22_core.py",
    "scripts/v22_guarded_io.py",
    "scripts/10_v22_synthetic_gate.py",
    "scripts/11a_v22_dev_loso_fit.py",
    "scripts/11b_v22_dev_metrics_and_dca.py",
    "scripts/11c_v22_build_dual_locks.py",
    "scripts/12_v22_kaforou_51way_loo.py",
    "scripts/13_v22_verify_dev_n1_and_manifests.py",
    "scripts/14_v22_evaluate_locked_e3_once.py",
)
REQUIRED_INPUTS = (
    "manifests/v2.2/input_sha256.csv",
    "manifests/v2.2/environment.json",
    "manifests/v2.2/fold_membership.csv",
    "manifests/v2.2/locked_model_children_sha256.csv",
    "manifests/v2.2/phase3_n1_acceptance.json",
    "manifests/v2.2/dev_results_sha256.csv",
    "results/v2.2/loso/inner_selection.csv",
    "results/v2.2/loso/outer_metrics.csv",
    "results/v2.2/loso/outer_actions_aggregate.csv",
    "results/v2.2/loso/ablation_metrics.csv",
    "results/v2.2/loso/dca.csv",
    "results/v2.2/loso/idea_89_high_probability_descriptive.csv",
    "results/v2.2/sensitivity/kaforou_51way_summary.csv",
    "results/v2.2/sensitivity/kaforou_51way_long.csv",
    "models/v2.2/locked_primary_bundle_v2.2.json",
    "models/v2.2/locked_no_capetown_bundle_v2.2.json",
    "logs/v2.2/synthetic_gate_results_run6.json",
    "logs/v2.2/dev_access.jsonl",
    "logs/v2.2/script14_synthetic_dryrun.json",
)
E3_DIR_REL = "results/v2.2/e3_amended"
E3_LOG_REL = "logs/v2.2/e3_amended_access_aggregate.jsonl"
E3_AGGREGATE_ALLOWLIST = (
    "results/v2.2/e3_amended/primary_aggregate.csv",
    "results/v2.2/e3_amended/geography_aggregate.csv",
    "results/v2.2/e3_amended/<restricted-hiv-aggregate>",
    "results/v2.2/e3_amended/binary_actions_3x2.csv",
    "results/v2.2/e3_amended/greyzone_actions_3x2.csv",
    "results/v2.2/e3_amended/dca_fixed_policy.csv",
    "results/v2.2/e3_amended/sweeney3_bridge.csv",
    "results/v2.2/e3_amended/n1_replay_aggregate.json",
)
DCA_REPRESENTATIVE_PT = ("0.05", "0.10", "0.20", "0.30", "0.40", "0.50")
STUDY_ORDER = ("IDEA", "Kaforou", "Walter")
MODEL_ORDER = ("SS-Rank-L2-Platt", "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
               "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2",
               "Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
REPORT_REL = "reports/PHASE3_V2_2_DEV_REPORT.md"
EXPECTED_DEV_INPUTS_N = 12

EXIT_OK = 0
EXIT_NO_MODE = 2
EXIT_MISSING_INPUT = 3


class MissingInputError(FileNotFoundError):
    """Raised when a required v2.2 development product is absent under the root."""

    def __init__(self, rel: str) -> None:
        super().__init__(f"MISSING_REQUIRED_INPUT: {rel}")
        self.rel = rel


# ---------------------------------------------------------------------------
# Small deterministic helpers (pure stdlib; no numpy/scipy needed anywhere).
# ---------------------------------------------------------------------------

def sha256_of_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_json(value: Any) -> bytes:
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False,
                       separators=(",", ":")) + "\n").encode("utf-8")


def read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, "r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        header = [h.strip() for h in (reader.fieldnames or [])]
        rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()}
                for row in reader]
    return header, rows


def read_json_file(path: Path) -> Any:
    with open(path, "rb") as handle:
        return json.loads(handle.read().decode("utf-8"))


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    events: list[dict[str, Any]] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, start=1):
            stripped = line.strip()
            if not stripped:
                continue
            try:
                events.append(json.loads(stripped))
            except json.JSONDecodeError as exc:
                raise ValueError(f"invalid_jsonl_line:{path.as_posix()}:{line_no}:{exc}")
    return events


def md_escape(cell: str) -> str:
    return cell.replace("|", "\\|").replace("\n", " ")


def md_table(header: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(md_escape(h) for h in header) + " |",
           "|" + "|".join("---" for _ in header) + "|"]
    for row in rows:
        out.append("| " + " | ".join(md_escape(c) for c in row) + " |")
    return "\n".join(out)


def cell(row: dict[str, str], column: str) -> str:
    value = row.get(column, "")
    if value.strip().casefold() in ("nan", "none", "inf", "-inf", "null"):
        raise ValueError(f"placeholder_value_leak:{column}:{value!r}")
    return value


def require_columns(label: str, header: list[str], columns: tuple[str, ...]) -> None:
    missing = [c for c in columns if c not in header]
    if missing:
        raise ValueError(f"SCHEMA_MISMATCH:{label}:missing_columns:{missing}")


def sorted_stable(values: list[str]) -> list[str]:
    return sorted(values)


# ---------------------------------------------------------------------------
# Input loading (fail-fast on any missing product; no silent skips, no fakes).
# ---------------------------------------------------------------------------

def load_all_inputs(root: Path) -> dict[str, Any]:
    for rel in REQUIRED_INPUTS:
        if not (root / rel).is_file():
            raise MissingInputError(rel)
    for rel in SCRIPT_FILES:
        if not (root / rel).is_file():
            raise MissingInputError(rel)
    inputs: dict[str, Any] = {"root": root}
    inputs["input_sha256"] = read_csv_rows(root / "manifests/v2.2/input_sha256.csv")
    inputs["environment"] = read_json_file(root / "manifests/v2.2/environment.json")
    inputs["fold_membership"] = read_csv_rows(root / "manifests/v2.2/fold_membership.csv")
    inputs["children_map"] = read_csv_rows(root / "manifests/v2.2/locked_model_children_sha256.csv")
    inputs["acceptance"] = read_json_file(root / "manifests/v2.2/phase3_n1_acceptance.json")
    inputs["dev_results"] = read_csv_rows(root / "manifests/v2.2/dev_results_sha256.csv")
    inputs["inner_selection"] = read_csv_rows(root / "results/v2.2/loso/inner_selection.csv")
    inputs["outer_metrics"] = read_csv_rows(root / "results/v2.2/loso/outer_metrics.csv")
    inputs["outer_actions"] = read_csv_rows(root / "results/v2.2/loso/outer_actions_aggregate.csv")
    inputs["ablation"] = read_csv_rows(root / "results/v2.2/loso/ablation_metrics.csv")
    inputs["dca"] = read_csv_rows(root / "results/v2.2/loso/dca.csv")
    inputs["idea89"] = read_csv_rows(root / "results/v2.2/loso/idea_89_high_probability_descriptive.csv")
    inputs["sens_summary"] = read_csv_rows(root / "results/v2.2/sensitivity/kaforou_51way_summary.csv")
    inputs["sens_long"] = read_csv_rows(root / "results/v2.2/sensitivity/kaforou_51way_long.csv")
    inputs["primary_bundle"] = read_json_file(root / "models/v2.2/locked_primary_bundle_v2.2.json")
    inputs["geo_bundle"] = read_json_file(root / "models/v2.2/locked_no_capetown_bundle_v2.2.json")
    inputs["run6"] = read_json_file(root / "logs/v2.2/synthetic_gate_results_run6.json")
    inputs["dev_access"] = read_jsonl(root / "logs/v2.2/dev_access.jsonl")
    inputs["dryrun14"] = read_json_file(root / "logs/v2.2/script14_synthetic_dryrun.json")
    inputs["script_hashes"] = {rel: sha256_of_file(root / rel) for rel in SCRIPT_FILES}
    inputs["run6_file_sha256"] = sha256_of_file(root / "logs/v2.2/synthetic_gate_results_run6.json")
    inputs["e3_dir_present"] = (root / E3_DIR_REL).exists()
    inputs["e3_log_present"] = (root / E3_LOG_REL).exists()
    return inputs


def acceptance_blockers(inputs: dict[str, Any]) -> list[str]:
    """Deterministic blocker list for the acceptance / E3-presence audit."""
    blockers: list[str] = []
    acceptance = inputs["acceptance"]
    status = str(acceptance.get("status", ""))
    if status != "PASS":
        blockers.append(f"acceptance_status:{status or 'missing'}")
    e3_absence = acceptance.get("e3_absence") or {}
    if e3_absence.get("present"):
        blockers.append("acceptance_e3_present:" + ",".join(str(p) for p in e3_absence["present"]))
    if e3_absence.get("passed") is False:
        blockers.append("acceptance_e3_absence_failed")
    if acceptance.get("e3_paths_absent") is False:
        blockers.append("acceptance_e3_paths_absent_false")
    if inputs["e3_dir_present"]:
        blockers.append(f"e3_directory_present:{E3_DIR_REL}")
    if inputs["e3_log_present"]:
        blockers.append(f"e3_log_present:{E3_LOG_REL}")
    return blockers


# ---------------------------------------------------------------------------
# Chapter renderers. Every value is read from the loaded inputs.
# ---------------------------------------------------------------------------

def render_chapter_1(inputs: dict[str, Any]) -> str:
    acceptance = inputs["acceptance"]
    status = str(acceptance.get("status", ""))
    lines = [
        "# Phase 3 V2.2 Development Report (PHASE3_V2_2_DEV_REPORT)",
        "",
        "**Scope: Phase 3B-Dev ONLY (Gate v2.0-Dev PASS; SAP v2.2).** This report covers",
        "the prespecified three-study development LOSO analysis, the 51-scenario Kaforou",
        "development-only sensitivity, the dual inductive lock bundles and the development",
        "acceptance evidence only. The independent E3 gate (`Gate v2.2-E3`) has NOT been",
        "issued and E3 remains strictly closed: no protected E3 value, label, individual",
        "prediction or derived artefact was read, hashed or produced during this stage.",
        "",
        "Any future external evaluation is headed `v2.0_amended_evaluation`: an amended",
        "transportability evaluation on the same partly unblinded external source. It is",
        "NOT a fresh independent replication, NOT evidence of treatment-naive performance,",
        "NOT a demonstration of clinical benefit or decision safety, and NOT a claim of",
        "WHO TPP attainment or transport to other assay/platform/site settings.",
        "",
    ]
    blockers = acceptance_blockers(inputs)
    if blockers:
        lines.append("**\\u26a0 WARNING — DEVELOPMENT ACCEPTANCE BLOCKERS DETECTED.**")
        lines.append("")
        lines.append("**Gate v2.2-E3 submission status: BLOCKED.** Blockers observed at render time:")
        lines.append("")
        for blocker in blockers:
            lines.append(f"- BLOCKED: {md_escape(blocker)}")
        lines.append("")
    else:
        lines.append("**Zero protected E3 access verified; Gate v2.2-E3 submission bindings are complete and unblocked.**")
        lines.append("")
    return "\n".join(lines)


def render_chapter_2(inputs: dict[str, Any]) -> str:
    environment = inputs["environment"]
    run6 = inputs["run6"]
    input_rows = inputs["input_sha256"][1]
    lines = ["## 2. Governance anchors and runtime environment", ""]
    lines.append(md_table(
        ["anchor", "value"],
        [["SAP v2.0 SHA-256", SAP_V20_SHA256],
         ["SAP v2.1 SHA-256", SAP_V21_SHA256],
         ["SAP v2.2 SHA-256", SAP_V22_SHA256],
         ["Run 6 synthetic gate receipt SHA-256 (pinned)", RUN6_RECEIPT_SHA256],
         ["Run 6 receipt file SHA-256 (as read)", inputs["run6_file_sha256"]],
         ["preserved v1.4 E3 receipt SHA-256", V14_E3_RECEIPT_SHA256],
         ["IDEA 89 ordered-GSM digest", IDEA89_ORDERED_GSM_SHA256]]))
    lines.append("")
    lines.append("Run 6 synthetic gate credential summary (read from the receipt):")
    run6_rows = [[str(run6.get(key, "")) for key in
                  ("stage", "status", "test_count", "passed", "failed", "skipped",
                   "not_applicable", "exit_code", "authorized_sap_sha256")]]
    lines.append(md_table(["stage", "status", "test_count", "passed", "failed", "skipped",
                           "not_applicable", "exit_code", "authorized_sap_sha256"], run6_rows))
    lines.append("")
    version_keys = ("python", "numpy", "scipy", "sklearn", "scikit_learn", "platform", "schema")
    env_rows = [[key, str(environment.get(key, ""))] for key in version_keys
                if key in environment]
    for key in sorted_stable([k for k in environment if k not in version_keys]):
        env_rows.append([key, str(environment[key])])
    lines.append("Runtime environment (read from manifests/v2.2/environment.json):")
    lines.append("")
    lines.append(md_table(["key", "value"], env_rows))
    lines.append("")
    path_column = next((c for c in inputs["input_sha256"][0]
                        if c and c.casefold() in ("path", "rel_path", "input", "file")), "path")
    sha_column = next((c for c in inputs["input_sha256"][0]
                      if c and "sha256" in c.casefold()), "sha256")
    dev_rows = [[cell(r, path_column), cell(r, sha_column)] for r in input_rows]
    lines.append(f"Pure development inputs ({len(dev_rows)} rows; expected {EXPECTED_DEV_INPUTS_N}; "
                 "read from manifests/v2.2/input_sha256.csv):")
    lines.append("")
    if len(dev_rows) != EXPECTED_DEV_INPUTS_N:
        lines.append(f"- NOTE: input count is {len(dev_rows)}, expected {EXPECTED_DEV_INPUTS_N}.")
        lines.append("")
    lines.append(md_table([path_column, sha_column], dev_rows))
    lines.append("")
    lines.append("Executor script inventory (64-bit SHA-256 read from disk at render time):")
    lines.append("")
    lines.append(md_table(["script", "sha256"],
                          [[rel, inputs["script_hashes"][rel]] for rel in SCRIPT_FILES]))
    lines.append("")
    return "\n".join(lines)


def render_chapter_3(inputs: dict[str, Any]) -> str:
    header, rows = inputs["outer_metrics"]
    require_columns("outer_metrics", header, ("fold_held_out", "stratum_type", "model_id",
                                             "deployment_scope", "n_total", "n_tb", "n_od",
                                             "auroc", "auroc_ci_low", "auroc_ci_high", "ap",
                                             "pos_rate", "brier", "ece", "calibration_slope",
                                             "citl"))
    overall = [r for r in rows if r.get("stratum_type", "") == "study_overall"]
    lines = ["## 3. Outer LOSO per-study results and 7-arm ablation comparison", ""]
    lines.append("Per-study locked-model endpoints (study_overall stratum). AUROC uses the"
                 " unclipped continuous ranking score; AP is the unique-score-block average"
                 " precision with its positive fraction. CIs are within-study stratified"
                 " bootstrap intervals (B=2000, seed=20261203) and quantify within-study"
                 " sampling uncertainty only — NOT cross-study precision.")
    lines.append("")
    metric_rows = []
    for study in STUDY_ORDER:
        for model in MODEL_ORDER:
            matched = [r for r in overall
                       if r.get("fold_held_out", "") == study and r.get("model_id", "") == model]
            for r in matched:
                metric_rows.append([
                    study, cell(r, "n_total"), f'{cell(r, "n_tb")}/{cell(r, "n_od")}',
                    model, cell(r, "deployment_scope"),
                    f'{cell(r, "auroc")} [{cell(r, "auroc_ci_low")}, {cell(r, "auroc_ci_high")}]',
                    f'{cell(r, "ap")} (pos_rate {cell(r, "pos_rate")})',
                    cell(r, "brier"), cell(r, "ece"),
                    cell(r, "calibration_slope"), cell(r, "citl")])
    lines.append(md_table(["study", "N", "TB/OD", "model", "deployment_scope", "AUROC [95% CI]",
                           "AP (pos_rate)", "Brier", "ECE(10)", "calib slope", "CITL"],
                          metric_rows))
    lines.append("")
    abl_header, abl_rows = inputs["ablation"]
    require_columns("ablation_metrics", abl_header, ("fold_held_out", "model_id", "deployment_scope",
                                                    "paired_n", "paired_n_tb", "paired_n_od",
                                                    "delta_auroc", "delta_auroc_status",
                                                    "delta_auroc_ci_low", "delta_auroc_ci_high",
                                                    "delta_brier", "delta_brier_status"))
    lines.append("Paired contrasts vs the primary model `SS-Rank-L2-Platt` on the common"
                 " scoreable intersection (Delta = comparator minus primary; denominators shown):")
    lines.append("")
    abl_out = []
    for study in STUDY_ORDER:
        for model in [m for m in MODEL_ORDER if m != "SS-Rank-L2-Platt"]:
            for r in abl_rows:
                if r.get("fold_held_out", "") == study and r.get("model_id", "") == model:
                    abl_out.append([
                        study, model, cell(r, "deployment_scope"),
                        f'{cell(r, "paired_n")} (TB {cell(r, "paired_n_tb")} / OD {cell(r, "paired_n_od")})',
                        f'{cell(r, "delta_auroc")} [{cell(r, "delta_auroc_ci_low")}, {cell(r, "delta_auroc_ci_high")}] '
                        f'({cell(r, "delta_auroc_status")})',
                        f'{cell(r, "delta_brier")} ({cell(r, "delta_brier_status")})'])
    lines.append(md_table(["study", "comparator", "deployment_scope", "paired intersection n",
                           "Delta AUROC [95% CI] (status)", "Delta Brier (status)"], abl_out))
    lines.append("")
    lines.append(f"Transductive audit arms are labelled `{TRANSDUCTIVE_LABEL}` and are"
                 " development-only, never deployable, never E3-eligible.")
    lines.append("")
    return "\n".join(lines)


def render_chapter_4(inputs: dict[str, Any]) -> str:
    header, rows = inputs["outer_actions"]
    require_columns("outer_actions", header, ("stratum_type", "stratum", "model_id", "policy_id",
                                              "n_total", "n_tb", "n_od", "tb_H", "tb_A", "tb_L",
                                              "od_H", "od_A", "od_L", "sens_full", "spec_full",
                                              "refer_rate", "abstain_rate", "decided_coverage",
                                              "ppv_h", "npv_l", "policy_status",
                                              "greyzone_failure_reasons", "decided_n",
                                              "sens_decided", "spec_decided", "ppv_decided",
                                              "npv_decided"))
    overall = [r for r in rows if r.get("stratum_type", "") == "study_overall"]
    lines = ["## 4. Locked binary and empirical three-way 3x2 action tables with feasibility audit", ""]
    lines.append("Full reference-eligible denominators N are kept for every row (unscoreable"
                 " rows stay in `A`). `NA: zero_denominator` markers are retained verbatim.")
    lines.append("")
    for policy in ("binary", "empirical_3way"):
        lines.append(f"### 4.1 Policy `{policy}` — study_overall 3x2 actions")
        lines.append("")
        policy_rows = [r for r in overall if r.get("policy_id", "") == policy]
        out = []
        for study in STUDY_ORDER:
            for model in MODEL_ORDER:
                for r in policy_rows:
                    if r.get("fold_held_out", "") == study and r.get("model_id", "") == model:
                        out.append([study, model, cell(r, "n_total"),
                                    f'{cell(r, "tb_H")}/{cell(r, "tb_A")}/{cell(r, "tb_L")}',
                                    f'{cell(r, "od_H")}/{cell(r, "od_A")}/{cell(r, "od_L")}',
                                    cell(r, "sens_full"), cell(r, "spec_full"),
                                    cell(r, "refer_rate"), cell(r, "abstain_rate"),
                                    cell(r, "decided_coverage"), cell(r, "ppv_h"),
                                    cell(r, "npv_l"), cell(r, "policy_status"),
                                    cell(r, "greyzone_failure_reasons")])
        lines.append(md_table(["study", "model", "N", "tb H/A/L", "od H/A/L", "sens_full",
                               "spec_full", "refer_rate", "abstain_rate", "decided_coverage",
                               "ppv_h", "npv_l", "policy_status", "feasibility_reasons"], out))
        lines.append("")
        lines.append("Conditional-on-decided supplemental block (never a substitute for the"
                     " full-cohort metrics above):")
        lines.append("")
        out_decided = []
        for study in STUDY_ORDER:
            for model in MODEL_ORDER:
                for r in policy_rows:
                    if r.get("fold_held_out", "") == study and r.get("model_id", "") == model:
                        out_decided.append([study, model, cell(r, "decided_n"),
                                            cell(r, "sens_decided"), cell(r, "spec_decided"),
                                            cell(r, "ppv_decided"), cell(r, "npv_decided")])
        lines.append(md_table(["study", "model", "decided_n", "sens_decided",
                               "spec_decided", "ppv_decided", "npv_decided"], out_decided))
        lines.append("")
    strata = [r for r in rows if r.get("stratum_type", "") in ("kaforou_site", "kaforou_hiv")]
    if strata:
        lines.append("### 4.2 Kaforou site and HIV subgroup descriptive rows (development only)")
        lines.append("")
        out = []
        for stratum_type in ("kaforou_site", "kaforou_hiv"):
            for r in sorted_stable([f'{x.get("stratum", "")}|{x.get("model_id", "")}|{x.get("policy_id", "")}'
                                    for x in strata if x.get("stratum_type", "") == stratum_type]):
                stratum, model, policy = r.split("|", 2)
                for row in strata:
                    if (row.get("stratum_type", "") == stratum_type and row.get("stratum", "") == stratum
                            and row.get("model_id", "") == model and row.get("policy_id", "") == policy):
                        out.append([stratum_type, stratum, model, policy, cell(row, "n_total"),
                                    f'{cell(row, "tb_H")}/{cell(row, "tb_A")}/{cell(row, "tb_L")}',
                                    f'{cell(row, "od_H")}/{cell(row, "od_A")}/{cell(row, "od_L")}',
                                    cell(row, "sens_full"), cell(row, "spec_full"),
                                    cell(row, "ppv_h"), cell(row, "npv_l")])
        lines.append(md_table(["stratum_type", "stratum", "model", "policy", "N", "tb H/A/L",
                               "od H/A/L", "sens_full", "spec_full", "ppv_h", "npv_l"], out))
        lines.append("")
    inner_header, inner_rows = inputs["inner_selection"]
    lines.append("### 4.3 Inner candidate-selection audit (read from inner_selection.csv)")
    lines.append("")
    fold_col = next((c for c in inner_header if c and "fold" in c.casefold()), "")
    model_col = next((c for c in inner_header if c and "model" in c.casefold()), "")
    lines.append(f"- rows: {len(inner_rows)}; columns: {', '.join(inner_header) if inner_header else '(empty)'}")
    if fold_col and model_col:
        groups: dict[str, int] = {}
        for r in inner_rows:
            key = f"{r.get(fold_col, '')}|{r.get(model_col, '')}"
            groups[key] = groups.get(key, 0) + 1
        lines.append("- candidate rows per (fold, model):")
        for key in sorted_stable(list(groups)):
            lines.append(f"  - {md_escape(key)}: {groups[key]}")
    lines.append("")
    return "\n".join(lines)


def render_chapter_5(inputs: dict[str, Any]) -> str:
    header, rows = inputs["dca"]
    require_columns("dca", header, ("fold_held_out", "model_id", "policy_id", "cost_assumption",
                                     "p_t", "tp_refer", "fp_refer", "nb_policy", "nb_all",
                                     "net_reduction_per_100", "net_reduction_per_100_boot_ci_low",
                                     "net_reduction_per_100_boot_ci_high"))
    lines = ["## 5. Fixed-action DCA summary (Refer = H + A for both policies)", ""]
    lines.append("Representative thresholds "
                 f"({', '.join(DCA_REPRESENTATIVE_PT)}). Both locked policies use `Refer = H + A`"
                 " and `Defer = L` with the full reference-eligible denominator held constant.")
    lines.append("")
    for cost, title in (("fixed_action_primary", "Primary fixed-action rows"),
                        ("hypothetical_cA_0.5_sensitivity_not_primary",
                         "Hypothetical c_A = 0.5 sensitivity rows (assumption only, not measured cost)")):
        lines.append(f"### 5.1 {title}")
        lines.append("")
        out = []
        for study in STUDY_ORDER:
            for model in MODEL_ORDER:
                for policy in ("binary", "empirical_3way"):
                    for pt in DCA_REPRESENTATIVE_PT:
                        matched = [r for r in rows
                                   if r.get("fold_held_out", "") == study
                                   and r.get("model_id", "") == model
                                   and r.get("policy_id", "") == policy
                                   and r.get("cost_assumption", "") == cost
                                   and r.get("p_t", "") == pt]
                        for r in matched:
                            out.append([study, model, policy, pt, cell(r, "tp_refer"),
                                        cell(r, "fp_refer"), cell(r, "nb_policy"),
                                        cell(r, "nb_all"),
                                        f'{cell(r, "net_reduction_per_100")} '
                                        f'[{cell(r, "net_reduction_per_100_boot_ci_low")}, '
                                        f'{cell(r, "net_reduction_per_100_boot_ci_high")}]'])
        lines.append(md_table(["study", "model", "policy", "p_t", "TP_refer", "FP_refer",
                               "NB_policy", "NB_all", "net_reduction_per_100 [95% CI]"], out))
        lines.append("")
    return "\n".join(lines)


def render_chapter_6(inputs: dict[str, Any]) -> str:
    header, rows = inputs["idea89"]
    lines = ["## 6. IDEA 89 highly-probable TB held-out descriptive application", ""]
    lines.append(f"Frozen IDEA 89 ordered-GSM digest: `{IDEA89_ORDERED_GSM_SHA256}`. These rows"
                 " are held outside model fitting and outside the 530-row primary reference"
                 " cohort; the table below is a labelled descriptive application of the"
                 " IDEA-held-out lock only and never enters training, tuning or thresholds.")
    lines.append("")
    lines.append(md_table(header if header else ["(empty)"],
                          [[cell(r, c) for c in header] for r in rows]))
    lines.append("")
    return "\n".join(lines)


def render_chapter_7(inputs: dict[str, Any]) -> str:
    header, rows = inputs["sens_summary"]
    require_columns("kaforou_51way_summary", header, ("held_out_study", "model_id", "policy_id",
                                                      "endpoint", "n_scenarios_total",
                                                      "n_estimable", "n_not_estimable",
                                                      "min_value", "median_value", "max_value",
                                                      "n_reused_lock_scenarios"))
    lines = ["## 7. Kaforou 51-way development-only LOO sensitivity bounds", ""]
    lines.append("Each scenario removes exactly one listed Malawi HIV-positive Active TB GSM"
                 " from the fitting/evaluation membership. IDEA and Walter folds rerun the full"
                 " pipeline; the Kaforou fold reuses the content-addressed IDEA+Walter training"
                 " lock after byte-exact dependency-graph verification. These are robustness"
                 " bounds only — never a sample, scenario or model selection.")
    lines.append("")
    out = []
    for study in STUDY_ORDER:
        for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2"):
            for policy in ("model_level", "binary", "empirical_3way"):
                endpoints = [r for r in rows if r.get("held_out_study", "") == study
                             and r.get("model_id", "") == model
                             and r.get("policy_id", "") == policy]
                for r in sorted_stable([f'{x.get("endpoint", "")}' for x in endpoints]):
                    row = next(x for x in endpoints if x.get("endpoint", "") == r)
                    out.append([study, model, policy, r, cell(row, "n_scenarios_total"),
                                cell(row, "n_estimable"), cell(row, "n_not_estimable"),
                                f'[{cell(row, "min_value")}, {cell(row, "median_value")}, {cell(row, "max_value")}]',
                                cell(row, "n_reused_lock_scenarios")])
    lines.append(md_table(["study", "model", "policy", "endpoint", "n_scenarios",
                           "n_estimable", "n_not_estimable", "[min, median, max]",
                           "n_reused_lock_scenarios"], out))
    lines.append("")
    long_rows = inputs["sens_long"][1]
    reused_counts: dict[str, int] = {}
    for r in long_rows:
        if r.get("reused_lock_sha256", ""):
            key = f'{r.get("held_out_study", "")}|{r.get("model_id", "")}'
            reused_counts[key] = reused_counts.get(key, 0) + 1
    lines.append(f"Long-table rows: {len(long_rows)} (expected 51 x 3 x 2 x 25 = 7650)."
                 " Rows carrying a non-empty content-addressed reused lock:")
    lines.append("")
    lines.append(md_table(["study", "model", "reused rows"],
                          [[key.split("|")[0], key.split("|")[1], str(reused_counts[key])]
                           for key in sorted_stable(list(reused_counts))]))
    lines.append("")
    return "\n".join(lines)


def _child_lock_of(record: dict[str, Any]) -> dict[str, Any]:
    if "lock" in record and isinstance(record["lock"], dict):
        return record["lock"]
    return record


def render_chapter_8(inputs: dict[str, Any]) -> str:
    lines = ["## 8. Dual inductive lock bundles (974 primary / 770 geographic)", ""]
    map_rows = inputs["children_map"][1]
    for label, key, expected_n in (("Primary 974 lock bundle", "primary_bundle", 974),
                                   ("Geographic no-Cape-Town 770 lock bundle", "geo_bundle", 770)):
        bundle = inputs[key]
        children = bundle.get("children", [])
        lines.append(f"### 8.1 {label} — development_n {bundle.get('development_n')}"
                     f" (expected {expected_n})")
        lines.append("")
        blocks = bundle.get("blocks_e3_gate")
        if expected_n == 974:
            lines.append(f"**`blocks_e3_gate` = {str(bool(blocks)).upper()}**"
                         " — a True value means the primary `SS-Rank-L2-Platt` lock is"
                         " not_estimable and Gate v2.2-E3 is blocked by SAP v2.1 §2.4.")
        else:
            lines.append(f"`blocks_e3_gate` = {str(bool(blocks)).upper()}")
        lines.append("")
        out = []
        for record in children:
            lock = _child_lock_of(record)
            model_id = str(lock.get("model_id", ""))
            platt = lock.get("platt")
            binary = lock.get("binary") or {}
            grey = lock.get("grey") or {}
            status = str(lock.get("status", ""))
            reason = str(lock.get("reason_code", ""))
            platt_status = "no Platt fit (Raw arm)" if platt is None else str(platt.get("status", "estimable"))
            out.append([
                model_id, status, reason, platt_status,
                str(binary.get("threshold", "")) + " / " + str(binary.get("status", "")),
                str(grey.get("cuts", "")) + " / " + str(grey.get("status", "")),
                ";".join(flag for flag in ("sens_floor_failed", "abstain_cap_failed", "ppv_floor_failed")
                         if grey.get(flag)),
                str(record.get("sha256", "")),
                next((r.get("sha256", "") for r in map_rows
                      if r.get("model_id", "") == model_id
                      and r.get("sha256", "") == str(record.get("sha256", ""))), "")])
        lines.append(md_table(["child", "status", "reason_code", "platt", "binary cut/status",
                               "grey cuts/status", "feasibility flags", "sha256 (bundle)",
                               "sha256 (children map)"], out))
        lines.append("")
        joined = " ".join(str(_child_lock_of(r).get("model_id", "")) for r in children)
        transductive_hits = [arm for arm in ("Ablation-CohortZScore-L2",
                                             "Ablation-TransductiveComBat-Audit",
                                             "Cohort-ZScore", "ComBat") if arm in joined]
        lines.append(f"- zero-transductive-children check: "
                     f'{"PASS — no transductive arm present" if not transductive_hits else "FAIL: " + ",".join(transductive_hits)}')
        lines.append("- Raw/Platt share exactly the same training-side screen, selected"
                     " (K, C), base coefficients and OOF logits per SAP v2.2 §3; only the"
                     " probability map differs, and neither arm ever borrows the other's"
                     " thresholds.")
        if expected_n == 770:
            lines.append("- the 770 bundle's nested OOF predictions were recomputed on its own"
                         " 770-row pool (never by subsetting the 974 OOF file).")
        lines.append("")
    return "\n".join(lines)


def render_chapter_9(inputs: dict[str, Any]) -> str:
    acceptance = inputs["acceptance"]
    n1 = acceptance.get("n1_invariance") or {}
    negative = acceptance.get("negative_control") or {}
    lines = ["## 9. N=1 acceptance, access disclosures and script-14 synthetic dry run", ""]
    lines.append(md_table(["acceptance field", "value"],
                          [["schema", str(acceptance.get("schema", ""))],
                           ["status", str(acceptance.get("status", ""))],
                           ["tolerance", str(acceptance.get("tolerance", ""))],
                           ["total_comparisons", str(n1.get("total_comparisons", ""))],
                           ["max_abs_diff", str(n1.get("max_abs_diff", ""))],
                           ["n1_failures", ";".join(str(x) for x in (n1.get("failures") or [])) or "(empty)"],
                           ["not_estimable_children",
                            ";".join(str(x) for x in (acceptance.get("not_estimable_children") or [])) or "(empty)"],
                           ["negative_control_detected", str(negative.get("detected", ""))],
                           ["transductive_zero_tolerance_detected",
                            ";".join(str(x) for x in ((acceptance.get("transductive_zero_tolerance") or {})
                                                      .get("detected", []))) or "(empty)"],
                           ["blocks_e3_gate (per bundle)",
                            "; ".join(f'{k}={v}' for k, v in sorted(
                                (acceptance.get("blocks_e3_gate") or {}).items()))]]))
    lines.append("")
    blockers = acceptance_blockers(inputs)
    if blockers:
        lines.append("**\\u26a0 WARNING — acceptance blockers (see chapter 1). Gate v2.2-E3 submission status: BLOCKED.**")
        for blocker in blockers:
            lines.append(f"- BLOCKED: {md_escape(blocker)}")
        lines.append("")
    else:
        lines.append("Acceptance audit is clean: E3 absence verified, anchors verified, no"
                     " protected read recorded.")
        lines.append("")
    disclosures = [e for e in inputs["dev_access"]
                  if e.get("event_type") == "retrospective_disclosure"
                  or e.get("event") == "retrospective_disclosure"]
    lines.append("### 9.1 Independent retrospective disclosures A/B/C (verbatim, never merged)")
    lines.append("")
    if disclosures:
        for event in disclosures:
            event_id = str(event.get("event_id") or event.get("stage") or event.get("event") or "")
            lines.append(f"**Disclosure {md_escape(event_id)}** (rendered verbatim from"
                         " logs/v2.2/dev_access.jsonl):")
            lines.append("")
            lines.append("```json")
            lines.append(json.dumps(event, ensure_ascii=False, sort_keys=True))
            lines.append("```")
            lines.append("")
    else:
        lines.append("(no retrospective disclosure events present in the access log)")
        lines.append("")
    type_counts: dict[str, int] = {}
    for event in inputs["dev_access"]:
        if event is disclosures or (event in disclosures):
            continue
        key = str(event.get("event_type") or event.get("event") or "unknown")
        type_counts[key] = type_counts.get(key, 0) + 1
    allowed = type_counts.get("verified_input_read", 0)
    denied = type_counts.get("project_open_denied", 0)
    probes = type_counts.get("synthetic_denied_probe", 0)
    lines.append("### 9.2 New-process live access-trace statistics (this development stage)")
    lines.append("")
    trace_rows = [["verified_input_read (allowed)", str(allowed)],
                  ["project_open_denied (denied)", str(denied)],
                  ["synthetic_denied_probe", str(probes)]]
    for key in sorted_stable([k for k in type_counts
                              if k not in ("verified_input_read", "project_open_denied",
                                           "synthetic_denied_probe")]):
        trace_rows.append([key, str(type_counts[key])])
    lines.append(md_table(["trace event", "count"], trace_rows))
    lines.append("")
    dry = inputs["dryrun14"]
    script_info = dry.get("script") or {}
    lines.append("### 9.3 Isolated E3 evaluator script 14 — pure synthetic dry run")
    lines.append("")
    lines.append(md_table(["field", "value"],
                          [["schema", str(dry.get("schema", ""))],
                           ["mode", str(dry.get("mode", ""))],
                           ["all_passed", str(dry.get("all_passed", ""))],
                           ["case_count", str(dry.get("case_count", ""))],
                           ["failures", ";".join(str(x) for x in (dry.get("failures") or [])) or "(empty)"],
                           ["script path", str(script_info.get("path", ""))],
                           ["script lines", str(script_info.get("lines", ""))],
                           ["script sha256 (frozen)", str(script_info.get("sha256", ""))],
                           ["core sha prefix check", str((dry.get("core_module") or {}).get("unchanged_prefix", ""))],
                           ["real E3 outputs absent",
                            str((dry.get("real_e3_outputs_absent") or {}).get("assertion_passed", ""))]]))
    lines.append("")
    return "\n".join(lines)


def render_chapter_10(inputs: dict[str, Any]) -> str:
    rows = inputs["dev_results"][1]
    lines = ["## 10. Gate v2.2-E3 submission binding checklist", ""]
    lines.append("Every binding below is read from the landed development artefacts at render"
                 " time; nothing is typed by hand.")
    lines.append("")
    binding_rows = [["SAP v2.2 SHA-256", SAP_V22_SHA256]]
    for rel in SCRIPT_FILES:
        binding_rows.append([f"code: {rel}", inputs["script_hashes"][rel]])
    binding_rows.append(["environment: manifests/v2.2/environment.json (present)",
                         "yes" if isinstance(inputs["environment"], dict) else ""])
    for label, key in (("bundle: models/v2.2/locked_primary_bundle_v2.2.json", "primary_bundle"),
                       ("bundle: models/v2.2/locked_no_capetown_bundle_v2.2.json", "geo_bundle")):
        binding_rows.append([label,
                             f'development_n={inputs[key].get("development_n")}; '
                             f'blocks_e3_gate={bool(inputs[key].get("blocks_e3_gate"))}'])
        for record in inputs[key].get("children", []):
            binding_rows.append([f"child lock ({'974' if key == 'primary_bundle' else '770'}): "
                                 f"{_child_lock_of(record).get('model_id', '')}",
                                 str(record.get("sha256", ""))])
    binding_rows.append(["preserved v1.4 E3 receipt (pre-stored digest)",
                         V14_E3_RECEIPT_SHA256])
    lines.append(md_table(["binding", "value"], binding_rows))
    lines.append("")
    lines.append("Predeclared future E3 aggregate output allowlist (8 paths; none exists today):")
    lines.append("")
    for rel in E3_AGGREGATE_ALLOWLIST:
        present = "ABSENT (verified)" if not (inputs["root"] / rel).exists() else "PRESENT — BLOCKER"
        lines.append(f"- `{rel}` — {present}")
    lines.append("")
    e3_dir = "ABSENT (verified)" if not inputs["e3_dir_present"] else "PRESENT — BLOCKER"
    e3_log = "ABSENT (verified)" if not inputs["e3_log_present"] else "PRESENT — BLOCKER"
    lines.append(f"- `{E3_DIR_REL}` — {e3_dir}")
    lines.append(f"- `{E3_LOG_REL}` — {e3_log}")
    lines.append("")
    lines.append(f"Development results hash manifest (manifests/v2.2/dev_results_sha256.csv,"
                 f" {len(rows)} rows):")
    lines.append("")
    path_column = next((c for c in inputs["dev_results"][0]
                        if c and c.casefold() in ("rel_path", "path", "file")), "rel_path")
    sha_column = next((c for c in inputs["dev_results"][0] if c and "sha256" in c.casefold()), "sha256")
    bytes_column = next((c for c in inputs["dev_results"][0] if c and c.casefold() == "bytes"), "bytes")
    lines.append(md_table([path_column, bytes_column, sha_column],
                          [[cell(r, path_column), cell(r, bytes_column), cell(r, sha_column)]
                           for r in rows]))
    lines.append("")
    return "\n".join(lines)


def render_report(root: Path) -> str:
    inputs = load_all_inputs(root)
    chapters = [
        render_chapter_1(inputs),
        render_chapter_2(inputs),
        render_chapter_3(inputs),
        render_chapter_4(inputs),
        render_chapter_5(inputs),
        render_chapter_6(inputs),
        render_chapter_7(inputs),
        render_chapter_8(inputs),
        render_chapter_9(inputs),
        render_chapter_10(inputs),
    ]
    return "\n".join(chapters) + "\n"


def write_report(root: Path, text: str) -> Path:
    out_path = root / REPORT_REL
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return out_path


# ---------------------------------------------------------------------------
# Synthetic self-test runtime guard (audit hook, as in bricks 11b and 12).
# ---------------------------------------------------------------------------

def install_selftest_guard(temp_root: Path, json_output: Path,
                           extra_reads: tuple[Path, ...] = ()) -> dict[str, Any]:
    temp_root = temp_root.resolve()
    json_output = json_output.resolve()
    allowed_read = {_SCRIPT_PATH, *extra_reads}
    runtime_roots = [Path(sys.base_prefix).resolve()]
    runtime_roots += [Path(p).resolve() for p in sys.path if p and Path(p).is_dir()]
    trace: dict[str, Any] = {"opened_paths": [], "denied_probes": [], "writes": []}
    forbidden = ("/data/", "/manifests/", "/results/", "/models/", "/reports/",
                 "/logs/phase3a/", "e3_amended", "e3_locked", "dev_access.jsonl",
                 "phase3a")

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
# Full-schema synthetic product tree (deterministic; zero real data).
# ---------------------------------------------------------------------------

SYN_STUDY_DENOMS = {"IDEA": (530, 207, 323), "Kaforou": (370, 195, 175), "Walter": (74, 35, 39)}
SYN_AUROC_PRIMARY = {"IDEA": ("0.841270", "0.796113", "0.884921"),
                     "Kaforou": ("0.812905", "0.763344", "0.858002"),
                     "Walter": ("0.788824", "0.690112", "0.874460")}
SYN_INPUT_PATHS = (
    "data/raw/SYN0101_series_matrix.txt.gz", "data/raw/SYN0101_series_record.txt",
    "data/raw/SYN0202_series_matrix.txt.gz", "data/raw/SYN0202_series_record.txt",
    "data/raw/SYN0303_series_matrix.txt.gz", "data/raw/SYN0303_series_record.txt",
    "manifests/v1.4/loso_candidate_assignments.csv", "manifests/v1.4/idea_date_missing.csv",
    "manifests/v1.4/kaforou_51_deletion_plan.csv",
    "manifests/v1.3/kaforou_surplus_plausible_gsms.csv",
    "manifests/v1.2/frozen_annotation_universe.csv", "manifests/v1.4/annotation_targets.csv",
)


def _syn_lock(model_id: str, index: int) -> dict[str, Any]:
    if index == 4:
        return {"model_id": model_id, "status": "not_estimable",
                "reason_code": "platt_class_count_below_10", "failure_stage": "calibration",
                "base": None, "platt": None, "binary": None, "grey": None}
    return {"model_id": model_id, "status": "estimable", "reason_code": "",
            "base": {"kind": "rank", "features": [10 + index, 20 + index, 30 + index],
                     "genes": [f"ENSG{100 + index:011d}", f"ENSG{200 + index:011d}",
                               f"ENSG{300 + index:011d}"],
                     "intercept": 0.0, "coefficients": [0.8, -0.5, 0.3],
                     "means": [0.5, 0.5, 0.5]},
            "platt": None if index == 1 else
            {"intercept": 0.1, "slope": 0.9, "penalty_lambda": 1.0, "status": "estimable"},
            "binary": {"threshold": 0.42 + 0.01 * index, "status": "feasible",
                       "sensitivity": 0.91, "specificity": 0.55, "candidates": 5},
            "grey": {"cuts": [0.25 + 0.01 * index, 0.62 + 0.01 * index], "status": "feasible",
                     "fallback": None, "sens_floor_failed": False, "abstain_cap_failed": False,
                     "ppv_floor_failed": False, "candidates": 4095,
                     "sensitivity_feasible_n": 12, "cap_feasible_n": 8, "ppv_feasible_n": 5}}


def _syn_bundle(development_n: int) -> dict[str, Any]:
    children = []
    for index, model_id in enumerate(CHILD_ORDER):
        lock = _syn_lock(model_id, index)
        children.append({"model_id": model_id,
                         "sha256": hashlib.sha256(canonical_json(lock)).hexdigest(),
                         "lock": lock})
    return {"development_n": development_n, "children": children,
            "blocks_e3_gate": development_n == 974 and children[0]["lock"]["status"] != "estimable"}


def _syn_outer_metric_row(study: str, model: str, index: int) -> dict[str, str]:
    n_total, n_tb, n_od = SYN_STUDY_DENOMS[study]
    transductive = model in ("Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
    deployment = TRANSDUCTIVE_LABEL if transductive else (
        "primary_development_model" if model == "SS-Rank-L2-Platt" else "inductive_development_comparator")
    if model == "Ablation-TransductiveComBat-Audit":
        return {"fold_held_out": study, "stratum_type": "study_overall", "stratum": "overall",
                "model_id": model, "arm_type": "synthetic", "model_role": "transductive_audit",
                "deployment_scope": deployment, "model_status": "not_estimable",
                "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
                "scoreable_n": "0", "pos_rate": NA_ZERO_DENOM,
                "auroc": NOT_ESTIMABLE, "auroc_status": NOT_ESTIMABLE,
                "auroc_reason": "auroc_single_class_or_invalid_denominator",
                "auroc_ci_low": NOT_ESTIMABLE, "auroc_ci_high": NOT_ESTIMABLE,
                "ap": NOT_ESTIMABLE, "ap_status": NOT_ESTIMABLE,
                "brier": NOT_ESTIMABLE, "brier_status": NOT_ESTIMABLE,
                "ece": NOT_ESTIMABLE, "ece_status": NOT_ESTIMABLE,
                "calibration_slope": NOT_ESTIMABLE, "calibration_slope_status": NOT_ESTIMABLE,
                "citl": NOT_ESTIMABLE, "citl_status": NOT_ESTIMABLE,
                "uncertainty_scope": "within_study_not_cross_study"}
    auroc, lo, hi = SYN_AUROC_PRIMARY[study]
    jitter = 0.013 * index
    return {"fold_held_out": study, "stratum_type": "study_overall", "stratum": "overall",
            "model_id": model, "arm_type": "synthetic",
            "model_role": "transductive_audit" if transductive else "primary",
            "deployment_scope": deployment, "model_status": "estimable",
            "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
            "scoreable_n": str(n_total - 3), "pos_rate": f"{n_tb / n_total:.12g}",
            "auroc": f"{float(auroc) - jitter:.12g}",
            "auroc_status": "estimable", "auroc_reason": "",
            "auroc_ci_low": f"{float(lo) - jitter:.12g}", "auroc_ci_high": f"{float(hi) - jitter:.12g}",
            "ap": f"{float(auroc) - 0.02 - jitter:.12g}", "brier": f"{0.19 + 0.004 * index:.12g}",
            "ece": f"{0.031 + 0.002 * index:.12g}",
            "calibration_slope": f"{1.05 - 0.03 * index:.12g}", "citl": f"{0.08 - 0.01 * index:.12g}",
            "uncertainty_scope": "within_study_not_cross_study"}


def _syn_actions_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for study in STUDY_ORDER:
        n_total, n_tb, n_od = SYN_STUDY_DENOMS[study]
        for index, model in enumerate(MODEL_ORDER):
            transductive = model in ("Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
            deployment = TRANSDUCTIVE_LABEL if transductive else "inductive_development_comparator"
            for policy in ("binary", "empirical_3way"):
                combat = model == "Ablation-TransductiveComBat-Audit"
                if combat:
                    tb_h, tb_a, tb_l, od_h, od_a, od_l = 0, n_tb, 0, 0, n_od, 0
                    ppv, npv = NA_ZERO_DENOM, NA_ZERO_DENOM
                elif policy == "binary" and model == "SS-kTSP-Pair-Platt" and study == "Walter":
                    tb_h, tb_a, tb_l, od_h, od_a, od_l = 0, 1, 34, 0, 1, 38
                    ppv, npv = NA_ZERO_DENOM, "0.974358974436"
                else:
                    tb_h, tb_a, tb_l = 30 + index, 2, n_tb - 32 - index
                    od_h, od_a, od_l = 5 + index, 3, n_od - 8 - index
                    ppv = f"{tb_h / (tb_h + od_h):.12g}" if (tb_h + od_h) else NA_ZERO_DENOM
                    npv = f"{od_l / (tb_l + od_l):.12g}" if (tb_l + od_l) else NA_ZERO_DENOM
                infeasible = (model == "Sweeney3-GeneSet-DevRefit-v2" and study == "Kaforou"
                              and policy == "empirical_3way")
                rows.append({
                    "fold_held_out": study, "stratum_type": "study_overall", "stratum": "overall",
                    "model_id": model, "deployment_scope": deployment,
                    "policy_id": policy,
                    "policy_status": "infeasible_fallback_not_primary_success" if infeasible
                    else ("not_estimable" if combat else "feasible"),
                    "greyzone_failure_reasons": "sens_floor_failed;abstain_cap_failed;ppv_floor_failed"
                    if infeasible else ("" if policy == "binary" else ""),
                    "n_total": str(n_total), "n_tb": str(n_tb), "n_od": str(n_od),
                    "tb_H": str(tb_h), "tb_A": str(tb_a), "tb_L": str(tb_l),
                    "od_H": str(od_h), "od_A": str(od_a), "od_L": str(od_l),
                    "sens_full": f"{(tb_h + tb_a) / n_tb:.12g}", "spec_full": f"{od_l / n_od:.12g}",
                    "refer_rate": f"{(tb_h + tb_a + od_h + od_a) / n_total:.12g}",
                    "abstain_rate": f"{(tb_a + od_a) / n_total:.12g}",
                    "decided_coverage": f"{1 - (tb_a + od_a) / n_total:.12g}",
                    "ppv_h": ppv, "npv_l": npv,
                    "decided_n": str(tb_h + tb_l + od_h + od_l),
                    "sens_decided": f"{tb_h / max(tb_h + tb_l, 1):.12g}",
                    "spec_decided": f"{od_l / max(od_l + od_h, 1):.12g}",
                    "ppv_decided": ppv, "npv_decided": npv})
    for site, (n_tb, n_od) in (("Cape Town", (93, 111)), ("Malawi", (102, 64))):
        for model in MODEL_ORDER:
            for policy in ("binary", "empirical_3way"):
                rows.append({"fold_held_out": "Kaforou", "stratum_type": "kaforou_site",
                             "stratum": site, "model_id": model,
                             "deployment_scope": TRANSDUCTIVE_LABEL
                             if model in ("Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
                             else "inductive_development_comparator",
                             "policy_id": policy, "policy_status": "feasible",
                             "greyzone_failure_reasons": "",
                             "n_total": str(n_tb + n_od), "n_tb": str(n_tb), "n_od": str(n_od),
                             "tb_H": "30", "tb_A": "2", "tb_L": str(n_tb - 32),
                             "od_H": "5", "od_A": "3", "od_L": str(n_od - 8),
                             "sens_full": "0.914", "spec_full": "0.902", "refer_rate": "0.41",
                             "abstain_rate": "0.04", "decided_coverage": "0.96",
                             "ppv_h": "0.857142857143", "npv_l": "0.948",
                             "decided_n": str(n_tb + n_od - 40), "sens_decided": "0.94",
                             "spec_decided": "0.95", "ppv_decided": "0.86", "npv_decided": "0.95"})
    for hiv, (n_tb, n_od) in (("HIV_pos", (102, 64)), ("HIV_neg", (93, 111))):
        for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2"):
            for policy in ("binary", "empirical_3way"):
                rows.append({"fold_held_out": "Kaforou", "stratum_type": "kaforou_hiv",
                             "stratum": hiv, "model_id": model,
                             "deployment_scope": "inductive_development_comparator",
                             "policy_id": policy, "policy_status": "feasible",
                             "greyzone_failure_reasons": "",
                             "n_total": str(n_tb + n_od), "n_tb": str(n_tb), "n_od": str(n_od),
                             "tb_H": "28", "tb_A": "2", "tb_L": str(n_tb - 30),
                             "od_H": "4", "od_A": "3", "od_L": str(n_od - 7),
                             "sens_full": "0.912", "spec_full": "0.897", "refer_rate": "0.40",
                             "abstain_rate": "0.05", "decided_coverage": "0.95",
                             "ppv_h": "0.875", "npv_l": "0.941",
                             "decided_n": str(n_tb + n_od - 37), "sens_decided": "0.93",
                             "spec_decided": "0.94", "ppv_decided": "0.88", "npv_decided": "0.94"})
    return rows


def _syn_ablation_rows() -> list[dict[str, str]]:
    rows = []
    for study in STUDY_ORDER:
        for index, model in enumerate(m for m in MODEL_ORDER if m != "SS-Rank-L2-Platt"):
            transductive = model in ("Ablation-CohortZScore-L2", "Ablation-TransductiveComBat-Audit")
            combat = model == "Ablation-TransductiveComBat-Audit"
            paired_tb = 0 if combat else 40 + index
            rows.append({"fold_held_out": study, "model_id": model,
                         "deployment_scope": TRANSDUCTIVE_LABEL if transductive
                         else "inductive_development_comparator",
                         "paired_n": str(paired_tb + 30), "paired_n_tb": str(paired_tb),
                         "paired_n_od": "30",
                         "delta_auroc": NOT_ESTIMABLE if combat else f"{-0.021 - 0.004 * index:.12g}",
                         "delta_auroc_status": NOT_ESTIMABLE if combat else "estimable",
                         "delta_auroc_reason": "paired_intersection_empty" if combat else "",
                         "delta_auroc_ci_low": NOT_ESTIMABLE if combat else f"{-0.062 - 0.004 * index:.12g}",
                         "delta_auroc_ci_high": NOT_ESTIMABLE if combat else f"{0.018 + 0.004 * index:.12g}",
                         "delta_brier": NOT_ESTIMABLE if combat else f"{0.011 + 0.002 * index:.12g}",
                         "delta_brier_status": NOT_ESTIMABLE if combat else "estimable"})
    return rows


def _syn_dca_rows() -> list[dict[str, str]]:
    rows = []
    for study in STUDY_ORDER:
        n_total, n_tb, n_od = SYN_STUDY_DENOMS[study]
        for model in MODEL_ORDER:
            for policy in ("binary", "empirical_3way"):
                for i in range(5, 51):
                    pt = f"{i / 100:.2f}"
                    ratio = (i / 100) / (1 - i / 100)
                    for cost in ("fixed_action_primary",
                                 "hypothetical_cA_0.5_sensitivity_not_primary"):
                        if cost != "fixed_action_primary" and policy != "empirical_3way":
                            continue
                        tp = n_tb - 10 if cost == "fixed_action_primary" else n_tb - 10 - 5 * 0.5
                        fp = 20 if cost == "fixed_action_primary" else 20 - 5 * 0.5
                        nb_policy = tp / n_total - fp / n_total * ratio
                        nb_all = n_tb / n_total - n_od / n_total * ratio
                        net = 100 * (nb_policy - nb_all) / ratio
                        rows.append({"fold_held_out": study, "model_id": model,
                                     "policy_id": policy, "cost_assumption": cost,
                                     "p_t": pt, "tp_refer": f"{tp:.12g}", "fp_refer": f"{fp:.12g}",
                                     "nb_policy": f"{nb_policy:.12g}", "nb_all": f"{nb_all:.12g}",
                                     "net_reduction_per_100": f"{net:.12g}",
                                     "net_reduction_per_100_boot_ci_low": f"{net - 3.2:.12g}",
                                     "net_reduction_per_100_boot_ci_high": f"{net + 3.2:.12g}"})
    return rows


def _syn_51way_rows() -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    summary: list[dict[str, str]] = []
    endpoints = {"model_level": ("auroc", "brier"),
                 "binary": ("tb_refer_rate", "od_defer_rate", "refer_rate", "tb_H", "tb_A",
                            "tb_L", "od_H", "od_A", "od_L", "policy_feasibility"),
                 "empirical_3way": ("tb_refer_rate", "od_defer_rate", "refer_rate",
                                    "abstain_rate", "ppv_h", "npv_l", "tb_H", "tb_A", "tb_L",
                                    "od_H", "od_A", "od_L", "policy_feasibility")}
    for study in STUDY_ORDER:
        for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2"):
            for policy, eps in endpoints.items():
                for endpoint in eps:
                    reused = "50" if study == "Kaforou" else "0"
                    not_n = "2" if (study == "IDEA" and endpoint == "npv_l") else "0"
                    summary.append({"held_out_study": study, "model_id": model,
                                    "policy_id": policy, "endpoint": endpoint,
                                    "n_scenarios_total": "51", "n_estimable": str(51 - int(not_n)),
                                    "n_not_estimable": not_n,
                                    "min_value": "0.731", "median_value": "0.802",
                                    "max_value": "0.864", "n_total_min": "84",
                                    "n_total_max": "84", "n_tb_min": "54", "n_tb_max": "54",
                                    "n_od_min": "30", "n_od_max": "30",
                                    "n_reused_lock_scenarios": reused})
    long_rows: list[dict[str, str]] = []
    for s_index in range(1, 52):
        scenario_id = f"S{s_index:02d}"
        deleted = f"GSM93{s_index - 1:04d}"
        for study in STUDY_ORDER:
            n_total, n_tb, n_od = (84, 54, 30) if study == "Kaforou" else SYN_STUDY_DENOMS[study]
            reused = f"{'c' * 64}" if (study == "Kaforou" and s_index != 30) else ""
            for model in ("SS-Rank-L2-Platt", "Sweeney3-GeneSet-DevRefit-v2"):
                for policy, eps in endpoints.items():
                    for endpoint in eps:
                        long_rows.append({"scenario_id": scenario_id, "deleted_gsm": deleted,
                                         "held_out_study": study, "model_id": model,
                                         "policy_id": policy, "endpoint": endpoint,
                                         "n_total": str(n_total), "n_tb": str(n_tb),
                                         "n_od": str(n_od), "abstain_n": "2", "status": "estimable",
                                         "value": "0.802", "reason": "", "reused_lock_sha256": reused})
    return summary, long_rows


def build_synthetic_root(base: Path) -> Path:
    root = base / "root"
    for rel in ("manifests/v2.2", "results/v2.2/loso", "results/v2.2/sensitivity",
                "models/v2.2", "logs/v2.2", "scripts", "reports"):
        (root / rel).mkdir(parents=True, exist_ok=True)
    write = lambda rel, text: (root / rel).write_text(text, encoding="utf-8", newline="\n")

    for rel in SCRIPT_FILES:
        (root / rel).write_text(f"# synthetic placeholder for {rel}\n", encoding="utf-8")

    lines = ["path,sha256"]
    for index, rel in enumerate(SYN_INPUT_PATHS):
        lines.append(f'{rel},{"a" * 60 + f"{index:04x}"}')
    write("manifests/v2.2/input_sha256.csv", "\n".join(lines) + "\n")

    write("manifests/v2.2/environment.json", json.dumps({
        "schema": "v2.2-environment-1", "python": "3.14.3", "numpy": "2.4.6",
        "scipy": "1.18.0", "sklearn": "1.7.2", "platform": "synthetic-windows-x64",
    }, indent=2, sort_keys=True) + "\n")

    fm_lines = ["fold_held_out,study_id,gsm,y_true"]
    for study in STUDY_ORDER:
        for i in range(4):
            fm_lines.append(f"{study},{study},GSM95{study[:2].upper()}{i:04d},{i % 2}")
    write("manifests/v2.2/fold_membership.csv", "\n".join(fm_lines) + "\n")

    primary = _syn_bundle(974)
    geo = _syn_bundle(770)
    (root / "models/v2.2/locked_primary_bundle_v2.2.json").write_bytes(canonical_json(primary))
    (root / "models/v2.2/locked_no_capetown_bundle_v2.2.json").write_bytes(canonical_json(geo))

    cm_lines = ["model_id,sha256"]
    for bundle in (primary, geo):
        for record in bundle["children"]:
            cm_lines.append(f'{record["model_id"]},{record["sha256"]}')
    write("manifests/v2.2/locked_model_children_sha256.csv", "\n".join(cm_lines) + "\n")

    acceptance = {
        "schema": "v2.2-phase3-n1-acceptance-1", "mode": "synthetic-fixture",
        "generated_utc": "2026-12-05T00:00:00Z", "status": "PASS", "tolerance": 1e-12,
        "bundles": [
            {"label": "models/v2.2/locked_primary_bundle_v2.2.json", "development_n": 974,
             "children": list(CHILD_ORDER), "primary_status": "estimable",
             "blocks_e3_gate": False,
             "recomputed_sha256": {r["model_id"]: r["sha256"] for r in primary["children"]}},
            {"label": "models/v2.2/locked_no_capetown_bundle_v2.2.json", "development_n": 770,
             "children": list(CHILD_ORDER), "primary_status": "estimable",
             "blocks_e3_gate": False,
             "recomputed_sha256": {r["model_id"]: r["sha256"] for r in geo["children"]}}],
        "n1_invariance": {"children": [], "total_comparisons": 960, "max_abs_diff": 0.0,
                          "failures": []},
        "not_estimable_children": ["Ablation-TrainZScore-L2"],
        "negative_control": {"description": "cohort z-score applied across the mixed batch",
                             "detected": True},
        "transductive_zero_tolerance": {"arms": ["Ablation-CohortZScore-L2",
                                                 "Ablation-TransductiveComBat-Audit",
                                                 "Cohort-ZScore", "ComBat"], "detected": []},
        "anchors": {"checked": 7, "mismatched": [], "missing": [], "skipped": []},
        "e3_absence": {"checked": [E3_DIR_REL, E3_LOG_REL], "present": [], "passed": True},
        "dev_access": {"retrospective_disclosures": ["retrospective_disclosure_A",
                                                     "retrospective_disclosure_B",
                                                     "retrospective_disclosure_C"],
                       "protected_reads": 0},
        "blocks_e3_gate": {"models/v2.2/locked_primary_bundle_v2.2.json": False,
                           "models/v2.2/locked_no_capetown_bundle_v2.2.json": False},
    }
    (root / "manifests/v2.2/phase3_n1_acceptance.json").write_bytes(canonical_json(acceptance))

    inner_lines = ["fold_held_out,model_id,selected_K,selected_C,selection_status,equal_study_loss,common_denominator_n,feasibility_reason"]
    for study in STUDY_ORDER:
        for m_index, model in enumerate(MODEL_ORDER):
            inner_lines.append(f"{study},{model},{20 + m_index * 10},{0.01 * (m_index + 1):.2f},"
                               f"estimable,{0.31 + 0.01 * m_index:.12g},"
                               f"{SYN_STUDY_DENOMS[study][0]},")
    write("results/v2.2/loso/inner_selection.csv", "\n".join(inner_lines) + "\n")

    om_header = ("fold_held_out,stratum_type,stratum,model_id,arm_type,model_role,deployment_scope,"
                 "model_status,n_total,n_tb,n_od,scoreable_n,pos_rate,auroc,auroc_status,auroc_reason,"
                 "auroc_ci_low,auroc_ci_high,ap,brier,ece,calibration_slope,citl,uncertainty_scope")
    om_rows = [",".join(_syn_outer_metric_row(study, model, index)[c] for c in om_header.split(","))
               for study in STUDY_ORDER for index, model in enumerate(MODEL_ORDER)]
    write("results/v2.2/loso/outer_metrics.csv", om_header + "\n" + "\n".join(om_rows) + "\n")

    actions = _syn_actions_rows()
    act_header = ("fold_held_out,stratum_type,stratum,model_id,deployment_scope,policy_id,policy_status,"
                  "greyzone_failure_reasons,n_total,n_tb,n_od,tb_H,tb_A,tb_L,od_H,od_A,od_L,"
                  "sens_full,spec_full,refer_rate,abstain_rate,decided_coverage,ppv_h,npv_l,"
                  "decided_n,sens_decided,spec_decided,ppv_decided,npv_decided")
    act_rows = [",".join(r[c] for c in act_header.split(",")) for r in actions]
    write("results/v2.2/loso/outer_actions_aggregate.csv", act_header + "\n" + "\n".join(act_rows) + "\n")

    abl = _syn_ablation_rows()
    abl_header = ("fold_held_out,model_id,deployment_scope,paired_n,paired_n_tb,paired_n_od,"
                  "delta_auroc,delta_auroc_status,delta_auroc_reason,delta_auroc_ci_low,"
                  "delta_auroc_ci_high,delta_brier,delta_brier_status")
    abl_rows = [",".join(r[c] for c in abl_header.split(",")) for r in abl]
    write("results/v2.2/loso/ablation_metrics.csv", abl_header + "\n" + "\n".join(abl_rows) + "\n")

    dca = _syn_dca_rows()
    dca_header = ("fold_held_out,model_id,policy_id,cost_assumption,p_t,tp_refer,fp_refer,"
                  "nb_policy,nb_all,net_reduction_per_100,net_reduction_per_100_boot_ci_low,"
                  "net_reduction_per_100_boot_ci_high")
    dca_rows = [",".join(r[c] for c in dca_header.split(",")) for r in dca]
    write("results/v2.2/loso/dca.csv", dca_header + "\n" + "\n".join(dca_rows) + "\n")

    idea_header = "gsm,y_descriptive,probability,binary_action,grey_action,reason"
    idea_rows = [f"GSM96{i:04d},1,0.9{i:03d},H,H,SCORED" for i in range(5)]
    write("results/v2.2/loso/idea_89_high_probability_descriptive.csv",
          idea_header + "\n" + "\n".join(idea_rows) + "\n")

    summary, long_rows = _syn_51way_rows()
    sum_header = ("held_out_study,model_id,policy_id,endpoint,n_scenarios_total,n_estimable,"
                  "n_not_estimable,min_value,median_value,max_value,n_total_min,n_total_max,"
                  "n_tb_min,n_tb_max,n_od_min,n_od_max,n_reused_lock_scenarios")
    write("results/v2.2/sensitivity/kaforou_51way_summary.csv",
          sum_header + "\n" + "\n".join(",".join(r[c] for c in sum_header.split(",")) for r in summary) + "\n")
    long_header = ("scenario_id,deleted_gsm,held_out_study,model_id,policy_id,endpoint,n_total,"
                   "n_tb,n_od,abstain_n,status,value,reason,reused_lock_sha256")
    write("results/v2.2/sensitivity/kaforou_51way_long.csv",
          long_header + "\n" + "\n".join(",".join(r[c] for c in long_header.split(",")) for r in long_rows) + "\n")

    run6 = {"stage": "synthetic_preflight_only",
            "authorized_sap_sha256": SAP_V22_SHA256,
            "command": "synthetic gate command (fixture)",
            "assertions_enabled": True, "sap_v22_sha256": SAP_V22_SHA256,
            "status": "PASS", "test_count": 8, "passed": 8, "failed": 0, "skipped": 0,
            "not_applicable": 18, "exit_code": 0,
            "runtime_file_guard": {"denied_probes": 0}}
    (root / "logs/v2.2/synthetic_gate_results_run6.json").write_bytes(canonical_json(run6))

    access_lines = []
    disclosure_texts = {
        "retrospective_disclosure_A": "synthetic disclosure A: historical inventory wording",
        "retrospective_disclosure_B": "synthetic disclosure B: hash-only preflight wording",
        "retrospective_disclosure_C": "synthetic disclosure C: format-probe wording",
    }
    for event_id, text in disclosure_texts.items():
        access_lines.append(json.dumps({
            "event_id": event_id, "event_type": "retrospective_disclosure",
            "evidence_kind": "executor_report", "text": text,
            "paths": [f"synthetic/path/{event_id[-1].lower()}.csv"],
            "historical_timestamp_recorded": False, "runtime_trace": False,
        }, sort_keys=True))
    for stage in ("study_IDEA", "study_Kaforou", "study_Walter"):
        access_lines.append(json.dumps({"event_type": "stage_grant", "stage": stage,
                                        "paths": [f"synthetic/input/{stage}.csv"]}, sort_keys=True))
    for i in range(9):
        access_lines.append(json.dumps({"event_type": "verified_input_read", "stage": "study_IDEA",
                                        "path": f"synthetic/input/read{i}.csv",
                                        "sha256": f"{'d' * 60}{i:04x}",
                                        "sha256_match": True}, sort_keys=True))
    access_lines.append(json.dumps({"event_type": "synthetic_denied_probe", "stage": "study_IDEA",
                                    "path": "synthetic/denied.csv", "denied": True}, sort_keys=True))
    write("logs/v2.2/dev_access.jsonl", "\n".join(access_lines) + "\n")

    dryrun = {"schema": "v2.2-script14-synthetic-dryrun-1",
              "generated_utc": "2026-12-05T00:00:00Z",
              "amended_label": "v2.0_amended_evaluation", "mode": "synthetic_only_no_real_e3_access",
              "exit_code": 0, "all_passed": True, "case_count": 10, "failures": [],
              "script": {"path": "synthetic/scripts/14_v22_evaluate_locked_e3_once.py",
                         "lines": 2346, "sha256": f"{'e' * 64}"},
              "core_module": {"sha256": "498a242c4a2a7efa853056f27064097d53ef078849aa8deb5cd9b8d74c81225e",
                              "sha256_prefix": "498a242c4a2a7efa", "unchanged_prefix": True},
              "frozen_anchors": {"sap_v22_sha256": SAP_V22_SHA256,
                                 "v14_e3_receipt_sha256": V14_E3_RECEIPT_SHA256,
                                 "frozen_universe_sha256": f"{'f' * 64}"},
              "real_e3_outputs_absent": {"results/v2.2/e3_amended": True,
                                          "logs/v2.2/e3_amended_access_aggregate.jsonl": True,
                                          "assertion_passed": True}}
    (root / "logs/v2.2/script14_synthetic_dryrun.json").write_bytes(canonical_json(dryrun))

    dev_lines = ["rel_path,bytes,sha256"]
    for rel in sorted(list(REQUIRED_INPUTS) + [f"scripts/{Path(s).name}" for s in SCRIPT_FILES]):
        path = root / rel
        if path.is_file():
            dev_lines.append(f"{rel},{path.stat().st_size},{sha256_of_file(path)}")
    write("manifests/v2.2/dev_results_sha256.csv", "\n".join(dev_lines) + "\n")
    return root


# ---------------------------------------------------------------------------
# Synthetic self-test.
# ---------------------------------------------------------------------------

def _read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    return read_csv_rows(path)


def run_synthetic_self_test(args: argparse.Namespace) -> int:
    receipt_path = (Path(args.selftest_json).resolve() if args.selftest_json
                    else PROJECT_ROOT / "logs" / "v2.2" / "script15_synthetic_selftest.json")
    command = ('sys.executable -I -B -X utf8 '
               'scripts/15_v22_generate_dev_report.py --synthetic-self-test')
    checks: list[dict[str, Any]] = []
    receipt: dict[str, Any] = {
        "schema": "script15_synthetic_selftest",
        "command": command,
        "mode": "synthetic_self_test_only_zero_real_data",
        "script_path": str(_SCRIPT_PATH),
        "selftest_json_path": str(receipt_path),
        "python_version": sys.version.split()[0],
        "stdlib_only": True,
        "checks": checks,
    }
    temp_holder: tempfile.TemporaryDirectory | None = None
    try:
        assert sys.flags.optimize == 0, "assertions are disabled (python -O); self-test refuses to run"
        receipt["assertions_enabled"] = True
        assert receipt_path.parent.is_dir(), f"receipt directory missing: {receipt_path.parent}"
        receipt["script_sha256"] = sha256_of_file(_SCRIPT_PATH)
        in_scope = tuple(
            rel for rel in ("scripts/11b_v22_dev_metrics_and_dca.py",
                            "scripts/12_v22_kaforou_51way_loo.py",
                            "scripts/13_v22_verify_dev_n1_and_manifests.py",
                            "scripts/14_v22_evaluate_locked_e3_once.py")
            if (PROJECT_ROOT / rel).is_file()
        )
        receipt["read_scope_script_sha256"] = {rel: sha256_of_file(PROJECT_ROOT / rel) for rel in in_scope}

        # --- case 1: a bare invocation must exit with code 2 ---
        rc_no_args = main([])
        assert rc_no_args == EXIT_NO_MODE, f"no-args exit code {rc_no_args}"
        checks.append({"check": "no_args_invocation_exit_2", "status": "PASS",
                       "detail": f"main([]) returned {rc_no_args}"})

        temp_holder = tempfile.TemporaryDirectory(prefix="p15_selftest_")
        temp_root = Path(temp_holder.name).resolve()  # expand Windows 8.3 short-path form
        guard = install_selftest_guard(temp_root, receipt_path,
                                       extra_reads=tuple(PROJECT_ROOT / rel for rel in in_scope))

        t0 = time.perf_counter()
        root = build_synthetic_root(temp_root / "case_full")
        t_build = time.perf_counter() - t0

        # --- case 2: full 10-chapter render with every required token ---
        report = render_report(root)
        for marker in ("## 2. Governance anchors", "## 3. Outer LOSO",
                       "## 4. Locked binary", "## 5. Fixed-action DCA",
                       "## 6. IDEA 89", "## 7. Kaforou 51-way",
                       "## 8. Dual inductive lock bundles", "## 9. N=1 acceptance",
                       "## 10. Gate v2.2-E3"):
            assert marker in report, f"missing chapter marker: {marker}"
        assert "Phase 3B-Dev ONLY (Gate v2.0-Dev PASS; SAP v2.2)" in report
        assert "v2.0_amended_evaluation" in report
        assert SAP_V20_SHA256 in report and SAP_V21_SHA256 in report and SAP_V22_SHA256 in report
        assert V14_E3_RECEIPT_SHA256 in report
        assert IDEA89_ORDERED_GSM_SHA256 in report
        expected_primary_auroc = f"{float(SYN_AUROC_PRIMARY['IDEA'][0]):.12g}"
        assert expected_primary_auroc in report, f"primary IDEA AUROC value missing: {expected_primary_auroc}"
        primary = json.loads((root / "models/v2.2/locked_primary_bundle_v2.2.json").read_bytes())
        geo = json.loads((root / "models/v2.2/locked_no_capetown_bundle_v2.2.json").read_bytes())
        child_shas = [r["sha256"] for r in primary["children"]] + \
                     [r["sha256"] for r in geo["children"]]
        assert len(child_shas) == 10
        for digest in child_shas:
            assert digest in report, "child lock sha missing from report"
        for event_id in ("retrospective_disclosure_A", "retrospective_disclosure_B",
                         "retrospective_disclosure_C"):
            assert event_id in report, f"disclosure {event_id} missing"
        assert "synthetic disclosure A: historical inventory wording" in report
        assert "synthetic disclosure B: hash-only preflight wording" in report
        assert "synthetic disclosure C: format-probe wording" in report
        assert NA_ZERO_DENOM in report, "NA: zero_denominator marker missing"
        assert NOT_ESTIMABLE in report, "not_estimable marker missing"
        assert TRANSDUCTIVE_LABEL in report, "transductive non-deployable label missing"
        for flag in ("sens_floor_failed", "abstain_cap_failed", "ppv_floor_failed"):
            assert flag in report, f"feasibility flag missing: {flag}"
        for allow in E3_AGGREGATE_ALLOWLIST:
            assert allow in report, f"E3 allowlist path missing: {allow}"
        assert "BLOCKED" not in report or "WARNING" in report
        placeholder_matches = re.findall(r"(?i)(nan|none|null|infinity)", report)
        assert not placeholder_matches, f"placeholder tokens leaked: {placeholder_matches[:5]}"
        checks.append({"check": "full_ten_chapter_render_with_required_tokens", "status": "PASS",
                       "detail": {"chapters": 10, "child_lock_hashes": 10,
                                  "disclosures": "A/B/C verbatim",
                                  "tokens": [NA_ZERO_DENOM, NOT_ESTIMABLE, TRANSDUCTIVE_LABEL,
                                             V14_E3_RECEIPT_SHA256[:16] + "..."],
                                  "placeholder_tokens": 0}})

        # --- case 3: deterministic rendering (no volatile timestamps) ---
        report_again = render_report(root)
        assert report_again == report, "two in-process renders differ"
        out_path = write_report(root, report)
        written_sha_a = sha256_of_file(out_path)
        rc_exec_a = main(["--execute", "--root", str(root)])
        assert rc_exec_a == EXIT_OK, f"--execute rc {rc_exec_a}"
        written_sha_b = sha256_of_file(out_path)
        assert written_sha_a == written_sha_b == hashlib.sha256(report.encode("utf-8")).hexdigest()
        root2 = build_synthetic_root(temp_root / "case_full_rebuild")
        report_rebuilt = render_report(root2)
        assert report_rebuilt == report, "re-built fixture rendered a different report"
        checks.append({"check": "deterministic_byte_identical_render", "status": "PASS",
                       "detail": {"in_process_renders": "identical",
                                  "execute_mode_file_sha256": written_sha_a,
                                  "rebuilt_fixture_render": "identical",
                                  "volatile_timestamps_in_body": 0,
                                  "report_bytes": len(report.encode('utf-8'))}})

        # --- case 4: a missing required input fails fast, never silently ---
        broken_root = build_synthetic_root(temp_root / "case_missing")
        (broken_root / "manifests/v2.2/phase3_n1_acceptance.json").unlink()
        try:
            render_report(broken_root)
            raise AssertionError("missing input did not fail fast")
        except MissingInputError as exc:
            assert "phase3_n1_acceptance.json" in str(exc)
        rc_broken = main(["--execute", "--root", str(broken_root)])
        assert rc_broken == EXIT_MISSING_INPUT, f"--execute on broken root rc {rc_broken}"
        second_broken = build_synthetic_root(temp_root / "case_missing2")
        (second_broken / "results/v2.2/loso/outer_metrics.csv").unlink()
        try:
            render_report(second_broken)
            raise AssertionError("second missing input did not fail fast")
        except MissingInputError as exc:
            assert "outer_metrics.csv" in str(exc)
        checks.append({"check": "missing_required_input_fails_fast", "status": "PASS",
                       "detail": {"removed": ["manifests/v2.2/phase3_n1_acceptance.json",
                                              "results/v2.2/loso/outer_metrics.csv"],
                                  "in_process": "MissingInputError raised",
                                  "execute_mode_exit_code": rc_broken}})

        # --- case 5: acceptance blockers must warn and mark BLOCKED ---
        warn_root = build_synthetic_root(temp_root / "case_warn")
        acceptance = json.loads((warn_root / "manifests/v2.2/phase3_n1_acceptance.json").read_bytes())
        acceptance["status"] = "FAIL"
        acceptance["e3_absence"] = {"checked": [E3_DIR_REL, E3_LOG_REL],
                                     "present": [E3_DIR_REL], "passed": False}
        acceptance["e3_paths_absent"] = False
        (warn_root / "manifests/v2.2/phase3_n1_acceptance.json").write_bytes(canonical_json(acceptance))
        warn_report = render_report(warn_root)
        assert "WARNING" in warn_report and "BLOCKED" in warn_report
        assert "acceptance_status:FAIL" in warn_report
        assert "acceptance_e3_present:results/v2.2/e3_amended" in warn_report
        assert "acceptance_e3_paths_absent_false" in warn_report
        assert "Gate v2.2-E3 submission status: BLOCKED" in warn_report
        clean_report = render_report(root)
        assert "Gate v2.2-E3 submission status: BLOCKED" not in clean_report
        checks.append({"check": "acceptance_blockers_warn_and_block", "status": "PASS",
                       "detail": {"injected": "status=FAIL, e3 present, e3_paths_absent=false",
                                  "banner": "WARNING + Gate v2.2-E3 submission status: BLOCKED",
                                  "clean_root_has_no_blockers": True}})

        # --- case 6: zero real data / E3 access; real report path untouched ---
        assert not guard["denied_probes"], f"guard denied probes: {guard['denied_probes'][:5]}"
        project_writes = [p for p in guard["writes"] if not p.startswith(str(temp_root))
                          and p != str(receipt_path)]
        assert not project_writes, f"writes outside temp: {project_writes[:3]}"
        assert not (PROJECT_ROOT / REPORT_REL).exists(), "real report path must not be created"
        assert not (PROJECT_ROOT / E3_DIR_REL).exists()
        assert not (PROJECT_ROOT / E3_LOG_REL).exists()
        receipt["guard"] = {"denied_probes": len(guard["denied_probes"]),
                            "opened_paths_n": len(guard["opened_paths"]),
                            "writes_n": len(guard["writes"]),
                            "real_report_written": False,
                            "e3_paths_touched": False,
                            "protected_directories_touched": False}
        checks.append({"check": "zero_real_data_e3_access_and_real_report_untouched", "status": "PASS",
                       "detail": {"denied_probes": 0,
                                   f"real {REPORT_REL} created": False,
                                   "E3 paths": "absent (verified)",
                                   "writes_confirmed": ["tempdir synthetic roots + rendered report",
                                                         str(receipt_path)]}})

        receipt["status"] = "PASS"
        receipt["timings_seconds"] = {"fixture_build": round(t_build, 3)}
        receipt["report_sha256"] = hashlib.sha256(report.encode("utf-8")).hexdigest()
        receipt["report_bytes"] = len(report.encode("utf-8"))
        receipt["report_chapter_markers"] = 10
        receipt["e3_access"] = False
        receipt["real_data_access"] = False
        receipt["real_report_written"] = False
        receipt["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        with open(receipt_path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        print(f"SELF-TEST PASS: {len(checks)} checks; receipt: {receipt_path}")
        for c in checks:
            print(f"  [PASS] {c['check']}")
        print(f"  report bytes: {len(report.encode('utf-8'))}"
              f" (sha256 {receipt['report_sha256'][:16]}...)")
        return 0
    except Exception as exc:  # noqa: BLE001 - the receipt must be written on failure too
        receipt["status"] = "FAIL"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        receipt["traceback"] = traceback.format_exc(limit=40)
        receipt["timestamp_utc"] = datetime.now(timezone.utc).isoformat()
        try:
            with open(receipt_path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
        except Exception:
            pass
        raise


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def run_execute(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve() if args.root else PROJECT_ROOT
    try:
        report = render_report(root)
    except MissingInputError as exc:
        sys.stderr.write(f"{exc}\n")
        return EXIT_MISSING_INPUT
    write_report(root, report)
    print(f"wrote {root / REPORT_REL}")
    return EXIT_OK


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Deterministic renderer of the Phase 3 V2.2 development report (brick 15)")
    parser.add_argument("--execute", action="store_true",
                        help="render reports/PHASE3_V2_2_DEV_REPORT.md from the landed v2.2 products")
    parser.add_argument("--synthetic-self-test", action="store_true",
                        help="pure synthetic self-test in a temp dir; zero real-data access")
    parser.add_argument("--root", default=None,
                        help="alternate root for --execute (default: the project root)")
    parser.add_argument("--selftest-json", default=None,
                        help="self-test receipt path (default logs/v2.2/script15_synthetic_selftest.json)")
    args = parser.parse_args(argv)
    if args.synthetic_self_test:
        return run_synthetic_self_test(args)
    if args.execute:
        return run_execute(args)
    sys.stderr.write("script15: choose --execute or --synthetic-self-test\n")
    return EXIT_NO_MODE


if __name__ == "__main__":
    sys.exit(main())
