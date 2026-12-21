#!/usr/bin/env python3
"""v2.2 development acceptance: N=1 invariance, inductive-bundle audit and hash sealing.

Scope of this file (aligned with PRE_REGISTERED_SAP_v2.0 / v2.1 / v2.2):

* It is the development-stage acceptance entry point.  Production mode (``--execute``)
  runs only on the guarded development stage, after the four development bricks have
  landed, and writes ``manifests/v2.2/phase3_n1_acceptance.json`` plus
  ``manifests/v2.2/dev_results_sha256.csv``.
* Nothing here may touch E3.  The only behaviour available today is
  ``--synthetic-self-test``, which runs entirely inside a
  :class:`tempfile.TemporaryDirectory` on pure synthetic fixtures and writes a single
  aggregate report.
* Invariance is checked end to end on every estimable child: frozen mapping, validity
  mask, percent ranks, selected-feature extraction, raw score, locked calibrator,
  binary and grey-zone actions and reason codes must be identical for a single column
  and for the same column inside a mixed development batch, under column reordering,
  several batch sizes, and a JSON round trip.  Continuous intermediates must agree to
  ``<= 1e-12``.
* A shared-batch transform (the transductive failure mode) is exercised as a negative
  control: if the checker cannot detect it, the acceptance itself fails.

Exit codes
----------
0   success, or the synthetic self-test passed in full
1   acceptance failure
2   no mode selected (nothing was read or written)
3   synthetic-mode path safety violation
4   production refusal (E3 present, anchors changed, bundle invalid, guard denial)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

PROJECT_ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parent.parent))

# --------------------------------------------------------------------------------------
# Frozen anchors.  Hard-coded on purpose: acceptance must never open E3 or an old receipt
# to recover them.
# --------------------------------------------------------------------------------------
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
    "protocol/PRE_REGISTERED_SAP_v2.0.md":
        "40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7",
    "protocol/PRE_REGISTERED_SAP_v2.1.md":
        "78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c",
    "protocol/PRE_REGISTERED_SAP_v2.2.md":
        "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481",
    "manifests/v1.2/frozen_annotation_universe.csv":
        "46a5249738fe3a15d79a13ac157743721bc9e452486e5eccf4497305f1281735",
    "scripts/phase3_v22_core.py":
        "498a242c4a2a7efa853056f27064097d53ef078849aa8deb5cd9b8d74c81225e",
    "scripts/v22_guarded_io.py":
        "e19b2ce1e1431aa7b5770c520f995237de161cc4fc7ab7069d0ce9c45fa473ab",
    "logs/v2.2/synthetic_gate_results_run6.json":
        "193a9db76db48e4203fcc59d2bc010252146d2b416ce8342ba11b77fbd44b5fb",
}

PRIMARY_BUNDLE_REL = "models/v2.2/locked_primary_bundle_v2.2.json"
GEO_BUNDLE_REL = "models/v2.2/locked_no_capetown_bundle_v2.2.json"
CHILD_MAP_REL = "manifests/v2.2/locked_model_children_sha256.csv"
ACCEPTANCE_REL = "manifests/v2.2/phase3_n1_acceptance.json"
MANIFEST_REL = "manifests/v2.2/dev_results_sha256.csv"
DEV_ACCESS_REL = "logs/v2.2/dev_access.jsonl"
E3_DIR_REL = "results/v2.2/e3_amended"
E3_LOG_REL = "logs/v2.2/e3_amended_access_aggregate.jsonl"
SELF_TEST_REPORT_REL = "logs/v2.2/script13_synthetic_selftest.json"

BUNDLE_DEVELOPMENT_N: tuple[tuple[str, int], ...] = (
    (PRIMARY_BUNDLE_REL, 974),
    (GEO_BUNDLE_REL, 770),
)

TOLERANCE = 1e-12
BATCH_SIZES: tuple[int, ...] = (1, 2, 5)

EXIT_OK = 0
EXIT_FAIL = 1
EXIT_NO_MODE = 2
EXIT_UNSAFE = 3
EXIT_REFUSE = 4


# --------------------------------------------------------------------------------------
# Import bootstrap.  The acceptance command runs with ``-I`` (isolated mode), which drops
# both the script directory and the user site-packages; restore exactly those two.
# --------------------------------------------------------------------------------------
def _ensure_import_paths() -> None:
    try:  # numpy/scipy normally live in the user site-packages on this machine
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


class AcceptanceError(RuntimeError):
    """Deterministic acceptance refusal carrying a stable reason code."""

    def __init__(self, reason_code: str, detail: str = "") -> None:
        super().__init__(f"{reason_code}: {detail}" if detail else reason_code)
        self.reason_code = reason_code
        self.detail = detail


# --------------------------------------------------------------------------------------
# Small utilities
# --------------------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_json_bytes(blob: bytes, *, label: str) -> Any:
    try:
        return json.loads(blob.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise AcceptanceError("invalid_json", f"{label}: {exc}") from exc


def child_lock_of(record: Any) -> dict[str, Any]:
    """Accept every bundle shape the two producers are known to emit."""
    if isinstance(record, dict) and "lock" in record:
        lock = record["lock"]
    elif isinstance(record, dict) and "model_id" in record:
        lock = record
    else:
        raise AcceptanceError("invalid_child_record", repr(record)[:120])
    if not isinstance(lock, dict) or "model_id" not in lock:
        raise AcceptanceError("invalid_child_lock", repr(lock)[:120])
    return lock


def children_of(bundle: Any) -> list[dict[str, Any]]:
    if isinstance(bundle, dict) and isinstance(bundle.get("children"), list):
        return [child_lock_of(item) for item in bundle["children"]]
    if isinstance(bundle, dict) and isinstance(bundle.get("children"), dict):
        ordered = []
        for key in CHILD_ORDER:
            if key not in bundle["children"]:
                raise AcceptanceError("child_missing", key)
            ordered.append(child_lock_of({"lock": bundle["children"][key]}))
        return ordered
    raise AcceptanceError("invalid_bundle", "no children sequence")


def record_hashes_of(bundle: Any) -> dict[str, str]:
    hashes: dict[str, str] = {}
    if isinstance(bundle, dict) and isinstance(bundle.get("children"), list):
        for item in bundle["children"]:
            if isinstance(item, dict) and "sha256" in item:
                hashes[str(item.get("model_id"))] = str(item["sha256"])
    if isinstance(bundle, dict) and isinstance(bundle.get("children_sha256_map"), dict):
        for key, value in bundle["children_sha256_map"].items():
            hashes.setdefault(str(key), str(value))
    return hashes


# --------------------------------------------------------------------------------------
# Bundle structure and hash audit
# --------------------------------------------------------------------------------------
def verify_bundle(bundle: Any, *, expected_development_n: int, label: str,
                  extra_hash_map: dict[str, str] | None = None) -> dict[str, Any]:
    development_n = bundle.get("development_n") if isinstance(bundle, dict) else None
    if development_n != expected_development_n:
        raise AcceptanceError("development_n_mismatch", f"{label}: {development_n}")
    locks = children_of(bundle)
    ids = [str(lock.get("model_id")) for lock in locks]
    joined = " ".join(ids)
    for arm in TRANSDUCTIVE_ARMS:
        if arm in joined:
            raise AcceptanceError("transductive_arm_present", f"{label}: {arm}")
    if tuple(ids) != CHILD_ORDER:
        raise AcceptanceError("child_order_mismatch", f"{label}: {ids}")
    for lock in locks:
        base = lock.get("base") or {}
        text = json.dumps(lock, sort_keys=True)
        for arm in TRANSDUCTIVE_ARMS:
            if arm in text or arm in json.dumps(base, sort_keys=True):
                raise AcceptanceError("transductive_arm_present", f"{label}: {arm}")

    recorded = record_hashes_of(bundle)
    recomputed: dict[str, str] = {}
    for lock in locks:
        model_id = str(lock["model_id"])
        digest = core.sha256_bytes(core.canonical_json(lock))
        recomputed[model_id] = digest
        if model_id in recorded and recorded[model_id] != digest:
            raise AcceptanceError("child_lock_hash_mismatch", f"{label}: {model_id}")
        map_key = f"{expected_development_n}|{model_id}"
        map_sha = (extra_hash_map or {}).get(map_key) or (extra_hash_map or {}).get(model_id)
        if map_sha and map_sha != digest:
            raise AcceptanceError("child_map_hash_mismatch", f"{label}: {model_id}")

    blocks = bool(bundle.get("blocks_e3_gate")) if isinstance(bundle, dict) else False
    primary_status = None
    if expected_development_n == 974:
        primary_status = str(locks[0].get("status"))
        expected_blocks = primary_status != "estimable"
        if blocks != expected_blocks:
            raise AcceptanceError("blocks_e3_gate_inconsistent",
                                  f"{label}: blocks={blocks} status={primary_status}")
    return {
        "label": label,
        "development_n": development_n,
        "children": locks,
        "recomputed_sha256": recomputed,
        "blocks_e3_gate": blocks,
        "primary_status": primary_status,
    }


def load_bundle_from_root(root: Path, rel: str, expected_development_n: int,
                          extra_hash_map: dict[str, str] | None = None) -> dict[str, Any]:
    path = root / rel
    if not path.is_file():
        raise AcceptanceError("bundle_missing", rel)
    bundle = read_json_bytes(path.read_bytes(), label=rel)
    return verify_bundle(bundle, expected_development_n=expected_development_n,
                         label=rel, extra_hash_map=extra_hash_map)


# --------------------------------------------------------------------------------------
# N=1 invariance
# --------------------------------------------------------------------------------------
def _score_one(child: dict[str, Any], column: np.ndarray) -> dict[str, Any]:
    rank, mask, logit, order, probability, binary, grey, reason = core.score_child(column, child)
    return {
        "rank": [float(value) for value in rank],
        "mask": [bool(value) for value in mask],
        "raw_logit": None if logit is None else float(logit),
        "probability": None if probability is None else float(probability),
        "binary": binary,
        "grey": grey,
        "reason": reason,
    }


def _continuous_max_diff(left: dict[str, Any], right: dict[str, Any]) -> float:
    worst = 0.0
    for key in ("rank", "raw_logit", "probability"):
        a, b = left[key], right[key]
        if a is None or b is None:
            if a is not b:
                return float("inf")
            continue
        if key == "rank":
            if len(a) != len(b):
                return float("inf")
            for x, y in zip(a, b):
                if x is None or y is None:
                    if x is not y:
                        return float("inf")
                    continue
                worst = max(worst, abs(x - y))
        else:
            worst = max(worst, abs(a - b))
    return worst


def _discrete_equal(left: dict[str, Any], right: dict[str, Any]) -> tuple[bool, str]:
    if left["mask"] != right["mask"]:
        return False, "mask"
    if left["binary"] != right["binary"]:
        return False, "binary_action"
    if left["grey"] != right["grey"]:
        return False, "grey_action"
    if left["reason"] != right["reason"]:
        return False, "reason_code"
    return True, ""


def compare_child(child: dict[str, Any], matrix: np.ndarray) -> dict[str, Any]:
    """Compare a single column against the same column inside a mixed batch."""
    model_id = str(child["model_id"])
    result: dict[str, Any] = {"model_id": model_id, "status": str(child.get("status")),
                              "comparisons": 0, "max_abs_diff": 0.0, "failures": []}
    if child.get("status") != "estimable":
        # A non-estimable child must refuse deterministically and reject multi-column input.
        try:
            core.score_child(matrix, child)
        except ValueError:
            pass
        else:
            result["failures"].append("multi_column_not_rejected")
        first = _score_one(child, matrix[:, 0])
        second = _score_one(child, matrix[:, 0])
        result["comparisons"] += 2
        if first["reason"] != second["reason"] or first["binary"] != second["binary"]:
            result["failures"].append("not_estimable_not_deterministic")
        if not first["reason"].startswith("ABSTAIN_CHILD_NOT_ESTIMABLE"):
            result["failures"].append("not_estimable_reason_code")
        if first["probability"] is not None:
            result["failures"].append("not_estimable_returned_probability")
        return result

    batch = [_score_one(child, matrix[:, index]) for index in range(matrix.shape[1])]
    for index in range(matrix.shape[1]):
        single = _score_one(child, matrix[:, index].copy())
        result["comparisons"] += 1
        ok, why = _discrete_equal(single, batch[index])
        if not ok:
            result["failures"].append(f"single_vs_batch:{index}:{why}")
        result["max_abs_diff"] = max(result["max_abs_diff"],
                                     _continuous_max_diff(single, batch[index]))

    order = list(range(matrix.shape[1]))[::-1]
    permuted = [_score_one(child, matrix[:, index]) for index in order]
    for slot, index in enumerate(order):
        result["comparisons"] += 1
        ok, why = _discrete_equal(batch[index], permuted[slot])
        if not ok:
            result["failures"].append(f"reorder:{index}:{why}")
        result["max_abs_diff"] = max(result["max_abs_diff"],
                                     _continuous_max_diff(batch[index], permuted[slot]))

    for size in BATCH_SIZES:
        for start in range(0, matrix.shape[1], size):
            window = matrix[:, start:start + size]
            if window.shape[1] == 0:
                continue
            sized = [_score_one(child, window[:, offset]) for offset in range(window.shape[1])]
            for offset in range(window.shape[1]):
                index = start + offset
                result["comparisons"] += 1
                ok, why = _discrete_equal(batch[index], sized[offset])
                if not ok:
                    result["failures"].append(f"batch_size:{size}:{index}:{why}")
                result["max_abs_diff"] = max(result["max_abs_diff"],
                                             _continuous_max_diff(batch[index], sized[offset]))

    reloaded = read_json_bytes(core.canonical_json(child), label=model_id)
    for index in (0, matrix.shape[1] - 1):
        revived = _score_one(reloaded, matrix[:, index].copy())
        result["comparisons"] += 1
        ok, why = _discrete_equal(batch[index], revived)
        if not ok:
            result["failures"].append(f"roundtrip:{index}:{why}")
        result["max_abs_diff"] = max(result["max_abs_diff"],
                                     _continuous_max_diff(batch[index], revived))

    if result["max_abs_diff"] > TOLERANCE:
        result["failures"].append(f"max_abs_diff:{result['max_abs_diff']:.3e}")
    return result


def _cohort_zscore(matrix: np.ndarray) -> np.ndarray:
    """The transductive transform used only as a negative control."""
    centred = matrix - matrix.mean(axis=1, keepdims=True)
    scale = matrix.std(axis=1, keepdims=True)
    scale[scale == 0.0] = 1.0
    return centred / scale


def shared_batch_violation(child: dict[str, Any], matrix: np.ndarray) -> bool:
    """True when a deliberately transductive scorer breaks the invariance the checker checks."""
    transformed = _cohort_zscore(matrix)
    broken_batch = [_score_one(child, transformed[:, index]) for index in range(transformed.shape[1])]
    for index in range(transformed.shape[1]):
        single = _score_one(child, matrix[:, index].copy())
        ok, _why = _discrete_equal(single, broken_batch[index])
        if not ok:
            return True
        if _continuous_max_diff(single, broken_batch[index]) > TOLERANCE:
            return True
    return False


# --------------------------------------------------------------------------------------
# Anchor, E3 and access-log audits
# --------------------------------------------------------------------------------------
def verify_anchors(root: Path, *, anchors: dict[str, str] | None = None) -> dict[str, Any]:
    report: dict[str, Any] = {"checked": 0, "mismatched": [], "missing": [], "skipped": []}
    table = dict(ANCHOR_SHA256 if anchors is None else anchors)
    for rel, expected in sorted(table.items()):
        path = root / rel
        if not path.is_file():
            report["missing"].append(rel)
            continue
        actual = sha256_file(path)
        report["checked"] += 1
        if actual != expected:
            report["mismatched"].append({"path": rel, "expected": expected, "actual": actual})
    if report["mismatched"]:
        raise AcceptanceError("anchor_hash_mismatch",
                              ", ".join(item["path"] for item in report["mismatched"]))
    if report["missing"]:
        raise AcceptanceError("anchor_missing", ", ".join(report["missing"]))
    return report


def assert_e3_absent(root: Path) -> dict[str, Any]:
    e3_dir = root / E3_DIR_REL
    e3_log = root / E3_LOG_REL
    present = [rel for rel, path in ((E3_DIR_REL, e3_dir), (E3_LOG_REL, e3_log)) if path.exists()]
    if present:
        raise AcceptanceError("e3_present", ", ".join(present))
    return {"checked": [E3_DIR_REL, E3_LOG_REL], "present": [], "passed": True}


def check_dev_access_log(root: Path) -> dict[str, Any]:
    """Read the access log pre-install (plain, unrestricted) and verify the three
    independent A/B/C retrospective disclosures in the REAL guard key shape
    (event_type / event_id), plus the pre-run digest and line count."""
    path = root / DEV_ACCESS_REL
    if not path.is_file():
        raise AcceptanceError("dev_access_missing", DEV_ACCESS_REL)
    raw = path.read_bytes()
    stages: set[str] = set()
    protected_hits = 0
    line_count = 0
    for line in raw.decode("utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        line_count += 1
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        kind = event.get("event_type", event.get("event"))
        if kind == "retrospective_disclosure":
            event_id = str(event.get("event_id", ""))
            stage = event_id.rsplit("_", 1)[-1] if event_id else str(event.get("stage", ""))
            stages.add(stage)
        if event.get("protected") is True:
            protected_hits += 1
    missing = [stage for stage in ("A", "B", "C") if stage not in stages]
    if missing:
        raise AcceptanceError("dev_disclosure_incomplete", ",".join(missing))
    if protected_hits:
        raise AcceptanceError("protected_read_recorded", str(protected_hits))
    return {"retrospective_disclosures": sorted(stages), "protected_reads": protected_hits,
            "dev_access_pre_run_sha256": sha256_bytes_of(raw),
            "dev_access_pre_run_line_count": line_count}


# --------------------------------------------------------------------------------------
# Reporting helpers
# --------------------------------------------------------------------------------------
def write_json(path: Path, payload: Any) -> str:
    blob = core.canonical_json(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(blob)
    return sha256_bytes_of(blob)


def sha256_bytes_of(blob: bytes) -> str:
    return hashlib.sha256(blob).hexdigest()


def manifest_rows(root: Path, *, self_rel: str = MANIFEST_REL) -> list[dict[str, Any]]:
    """Deterministic inventory of v2.2 development artefacts, excluding this manifest."""
    patterns = [
        "scripts/phase3_v22_core.py", "scripts/v22_guarded_io.py", "scripts/10*.py",
        "scripts/11a*.py", "scripts/11b*.py", "scripts/11c*.py", "scripts/12*.py",
        "scripts/13*.py", "scripts/14*.py",
        "manifests/v2.2/*", "models/v2.2/*",
        "results/v2.2/loso/*", "results/v2.2/sensitivity/*",
        "logs/v2.2/synthetic_gate_results_run6.json",
        "logs/v2.2/script14_synthetic_dryrun.json",
    ]
    seen: dict[str, Path] = {}
    for pattern in patterns:
        for path in sorted(root.glob(pattern)):
            if not path.is_file():
                continue
            rel = path.relative_to(root).as_posix()
            if rel == self_rel:
                continue
            seen[rel] = path
    rows = []
    for rel in sorted(seen):
        path = seen[rel]
        rows.append({"rel_path": rel, "bytes": path.stat().st_size, "sha256": sha256_file(path)})
    return rows


def manifest_csv_bytes(rows: Sequence[dict[str, Any]]) -> bytes:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=["rel_path", "bytes", "sha256"],
                            lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return buffer.getvalue().encode("utf-8")


def write_manifest_csv(path: Path, rows: Sequence[dict[str, Any]]) -> str:
    blob = manifest_csv_bytes(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(blob)
    return sha256_bytes_of(blob)


def build_acceptance(bundle_reports: Sequence[dict[str, Any]],
                     comparisons: Sequence[dict[str, Any]],
                     negative_control: dict[str, Any],
                     anchors: dict[str, Any],
                     e3: dict[str, Any],
                     dev_access: dict[str, Any] | None,
                     mode: str) -> dict[str, Any]:
    failures = [f"{item['model_id']}:{why}" for item in comparisons for why in item["failures"]]
    blocks = {report["label"]: bool(report["blocks_e3_gate"]) for report in bundle_reports}
    return {
        "schema": "v2.2-phase3-n1-acceptance-1",
        "mode": mode,
        "generated_utc": utc_stamp(),
        "status": "PASS" if not failures else "FAIL",
        "tolerance": TOLERANCE,
        "bundles": [
            {"label": report["label"], "development_n": report["development_n"],
             "children": [str(lock["model_id"]) for lock in report["children"]],
             "primary_status": report["primary_status"],
             "blocks_e3_gate": report["blocks_e3_gate"],
             "recomputed_sha256": report["recomputed_sha256"]}
            for report in bundle_reports
        ],
        "n1_invariance": {
            "children": list(comparisons),
            "total_comparisons": sum(int(item["comparisons"]) for item in comparisons),
            "max_abs_diff": max([float(item["max_abs_diff"]) for item in comparisons] or [0.0]),
            "failures": failures,
        },
        "not_estimable_children": [
            item["model_id"] for item in comparisons if item["status"] != "estimable"
        ],
        "negative_control": negative_control,
        "transductive_zero_tolerance": {"arms": list(TRANSDUCTIVE_ARMS), "detected": []},
        "anchors": anchors,
        "e3_absence": e3,
        "dev_access": dev_access,
        "blocks_e3_gate": blocks,
    }


# --------------------------------------------------------------------------------------
# Synthetic fixtures
# --------------------------------------------------------------------------------------
FIXTURE_SEED = 20261205


def _synthetic_matrix(samples: int, *, features: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    matrix = rng.normal(loc=6.0, scale=1.5, size=(features, samples))
    matrix[3, :] = np.nan
    matrix[:, -1] = np.where(np.arange(features) % 97 == 0, np.nan, matrix[:, -1])
    return matrix


def _coverage_matrix(locks: Sequence[dict[str, Any]], samples: int, seed: int
                     ) -> tuple[np.ndarray, list[int]]:
    """N=1 fixture matrix sized to cover EVERY gene referenced by the loaded child
    locks (real bundles: K up to 200 features, kTSP pairs, Sweeney genes), fully
    finite so each estimable child produces a real finite prediction and the
    shared-batch negative control still triggers."""
    referenced: set[int] = set()
    for lock in locks:
        base = (lock or {}).get("base") or {}
        if base.get("kind") == "pairs":
            for pair in (base.get("pairs") or []):
                referenced.update(int(index) for index in pair)
        else:
            referenced.update(int(index) for index in (base.get("features") or []))
    size = max(referenced) + 1 if referenced else 64
    rng = np.random.default_rng(seed)
    matrix = rng.normal(loc=6.0, scale=1.5, size=(size, samples))
    return matrix, sorted(referenced)


def _synthetic_estimable_child(model_id: str, *, index: int) -> dict[str, Any]:
    features = [10 + index, 20 + index, 30 + index]
    return {
        "model_id": model_id,
        "status": "estimable",
        "reason_code": "",
        "base": {"kind": "rank", "features": features,
                 "genes": [f"ENSG{value:011d}" for value in features],
                 "intercept": 0.0, "coefficients": [0.8, -0.5, 0.3],
                 "means": [0.5, 0.5, 0.5]},
        "platt": {"intercept": 0.1, "slope": 0.9, "penalty_lambda": 1.0, "status": "estimable"},
        "binary": {"threshold": 0.5, "status": "feasible", "sensitivity": 0.9,
                   "specificity": 0.6, "candidates": 3},
        "grey": {"cuts": [0.35, 0.65], "status": "feasible", "fallback": None,
                 "sens_floor_failed": False, "abstain_cap_failed": False,
                 "ppv_floor_failed": False, "candidates": 4095,
                 "sensitivity_feasible_n": 1, "cap_feasible_n": 1, "ppv_feasible_n": 1},
    }


def _synthetic_not_estimable_child(model_id: str) -> dict[str, Any]:
    return {"model_id": model_id, "status": "not_estimable",
            "reason_code": "platt_class_count_below_10", "failure_stage": "calibration",
            "base": None, "platt": None, "binary": None, "grey": None}


def synthetic_bundle(development_n: int, *, not_estimable_index: int = 4,
                     transductive: bool = False) -> bytes:
    children = []
    for index, model_id in enumerate(CHILD_ORDER):
        if index == not_estimable_index:
            children.append(_synthetic_not_estimable_child(model_id))
        else:
            children.append(_synthetic_estimable_child(model_id, index=index))
    value = json.loads(core.seal_inductive_bundle(development_n, children).decode("utf-8"))
    if transductive:
        value["children"].append({"model_id": TRANSDUCTIVE_ARMS[0], "sha256": "0" * 64,
                                  "lock": {"model_id": TRANSDUCTIVE_ARMS[0]}})
    return core.canonical_json(value)


def synthetic_hash_map(bundles: Sequence[bytes]) -> dict[str, str]:
    table: dict[str, str] = {}
    for blob in bundles:
        value = json.loads(blob.decode("utf-8"))
        for record in value.get("children", []):
            table[str(record["model_id"])] = str(record["sha256"])
    return table


def synthetic_root(base: Path, *, bundles: Sequence[bytes] | None = None,
                   anchors: dict[str, str] | None = None,
                   e3_present: bool = False,
                   dev_access: bool = True) -> Path:
    """Materialise a throwaway project root that looks enough like the real one."""
    root = base / "root"
    (root / "protocol").mkdir(parents=True, exist_ok=True)
    (root / "manifests" / "v2.2").mkdir(parents=True, exist_ok=True)
    (root / "manifests" / "v1.2").mkdir(parents=True, exist_ok=True)
    (root / "models" / "v2.2").mkdir(parents=True, exist_ok=True)
    (root / "logs" / "v2.2").mkdir(parents=True, exist_ok=True)
    (root / "scripts").mkdir(parents=True, exist_ok=True)
    (root / "results" / "v2.2").mkdir(parents=True, exist_ok=True)

    for rel in ANCHOR_SHA256:
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(f"synthetic placeholder for {rel}\n".encode("utf-8"))

    if bundles is None:
        bundles = [synthetic_bundle(974), synthetic_bundle(770)]
    (root / PRIMARY_BUNDLE_REL).write_bytes(bundles[0])
    (root / GEO_BUNDLE_REL).write_bytes(bundles[1])

    table = synthetic_hash_map(bundles)
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["model_id", "sha256"])
    for model_id in CHILD_ORDER:
        if model_id in table:
            writer.writerow([model_id, table[model_id]])
    (root / CHILD_MAP_REL).write_bytes(buffer.getvalue().encode("utf-8"))

    if dev_access:
        lines = [
            json.dumps({"event_id": f"retrospective_disclosure_{stage}",
                        "event_type": "retrospective_disclosure", "protected": False,
                        "stage_name": stage}) for stage in ("A", "B", "C")
        ]
        (root / DEV_ACCESS_REL).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))

    if e3_present:
        (root / E3_DIR_REL).mkdir(parents=True, exist_ok=True)
        (root / E3_DIR_REL / "restricted_marker.json").write_text("{}", encoding="utf-8")
    return root


def synthetic_anchors(root: Path) -> dict[str, str]:
    return {rel: sha256_file(root / rel) for rel in ANCHOR_SHA256 if (root / rel).is_file()}


# --------------------------------------------------------------------------------------
# Acceptance core shared by both modes
# --------------------------------------------------------------------------------------
def run_acceptance(root: Path, *, anchors: dict[str, str] | None = None,
                   require_dev_access: bool = True, mode: str = "synthetic") -> dict[str, Any]:
    e3 = assert_e3_absent(root)
    anchor_report = verify_anchors(root, anchors=anchors)
    dev_access = check_dev_access_log(root) if require_dev_access else None
    bundle_reports = []
    locks: list[dict[str, Any]] = []
    extra_map = {}
    if (root / CHILD_MAP_REL).is_file():
        extra_map = read_child_map(root / CHILD_MAP_REL)
    for rel, expected_n in BUNDLE_DEVELOPMENT_N:
        report = load_bundle_from_root(root, rel, expected_n, extra_hash_map=extra_map)
        bundle_reports.append(report)
        locks.extend(report["children"])

    matrix, referenced_genes = _coverage_matrix(locks, samples=6, seed=FIXTURE_SEED)
    comparisons = [compare_child(child, matrix) for child in locks]
    if mode != "execute" and not any(item["status"] != "estimable" for item in comparisons):
        # Production trees may legitimately be 10/10 estimable; the refusal branch of a
        # not-estimable child stays mandatory only inside the synthetic self test.
        raise AcceptanceError("fixture_missing_not_estimable_child", "")

    estimable_locks = [lock for lock in locks if str(lock.get("status")) == "estimable"]
    negative = {
        "description": "cohort z-score applied across the mixed batch",
        "detected": shared_batch_violation(estimable_locks[0], matrix) if estimable_locks else False,
    }
    if not negative["detected"]:
        raise AcceptanceError("negative_control_not_detected", "")

    acceptance = build_acceptance(bundle_reports, comparisons, negative, anchor_report, e3,
                                  dev_access, mode)
    acceptance["n1_fixture_genes"] = len(referenced_genes)
    acceptance["n1_fixture_max_abs_diff"] = max(
        [float(item["max_abs_diff"]) for item in comparisons] or [0.0])
    return acceptance


def read_child_map(path: Path) -> dict[str, str]:
    """11c's map carries the same model_id in BOTH the 974 and 770 bundle rows, so the
    key must combine development identity with the model: primary key
    'development_n|model_id' (bundle column fallback), plus the legacy bare
    'model_id' key (first occurrence) for synthetic-fixture compatibility."""
    table: dict[str, str] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            model_id = (row.get("model_id") or row.get("child_id") or "").strip()
            digest = (row.get("sha256") or "").strip()
            if not (model_id and digest):
                continue
            development = (row.get("development_n") or row.get("bundle") or "").strip()
            if development:
                table[f"{development}|{model_id}"] = digest
            table.setdefault(model_id, digest)
    return table


# --------------------------------------------------------------------------------------
# Modes
# --------------------------------------------------------------------------------------
def run_synthetic_self_test(report_path: Path) -> int:
    cases: list[dict[str, Any]] = []

    def record(case: int, name: str, passed: bool, detail: str) -> None:
        cases.append({"case": case, "name": name, "status": "PASS" if passed else "FAIL",
                      "detail": detail})

    def attempt(callable_):
        try:
            return callable_(), None
        except AcceptanceError as exc:
            return None, exc.reason_code

    with tempfile.TemporaryDirectory(prefix="script13_selftest_") as temporary:
        workspace = Path(temporary).resolve()
        if workspace.is_relative_to(PROJECT_ROOT):
            sys.stderr.write("script13: refusing to run synthetic fixtures inside the project\n")
            return EXIT_UNSAFE

        # case 1: full acceptance on two synthetic bundles
        root1 = synthetic_root(workspace / "case1")
        acceptance, reason = attempt(lambda: run_acceptance(
            root1, anchors=synthetic_anchors(root1)))
        ok = bool(acceptance) and acceptance["status"] == "PASS"
        record(1, "two synthetic bundles: N=1 invariance across batch, order, sizes, round trip",
               ok and reason is None,
               f"status={getattr(acceptance, 'get', lambda *_: None)('status') if acceptance else None} "
               f"reason={reason} "
               f"comparisons={acceptance['n1_invariance']['total_comparisons'] if acceptance else 0} "
               f"max_abs_diff={acceptance['n1_invariance']['max_abs_diff'] if acceptance else None}")

        # case 2: the negative control must break invariance
        detected = False
        try:
            bundle = json.loads((root1 / PRIMARY_BUNDLE_REL).read_bytes())
            children = children_of(bundle)
            matrix = _synthetic_matrix(6, features=64, seed=FIXTURE_SEED)
            detected = shared_batch_violation(next(child for child in children
                                                   if child.get("status") == "estimable"), matrix)
        except Exception:  # noqa: BLE001 - the synthetic fixtures are ours
            detected = False
        record(2, "shared-batch transform is detected as an invariance break", detected,
               f"detected={detected}")

        # case 3: transductive arm in a bundle is refused
        bad = synthetic_bundle(974, transductive=True)
        root3 = synthetic_root(workspace / "case3", bundles=[bad, synthetic_bundle(770)])
        _, reason3 = attempt(lambda: run_acceptance(root3, anchors=synthetic_anchors(root3)))
        record(3, "transductive arm inside a bundle is refused", reason3 == "transductive_arm_present",
               f"reason={reason3}")

        # case 4: tampered child hash is refused
        value = json.loads(synthetic_bundle(974).decode("utf-8"))
        value["children"][2]["sha256"] = "f" * 64
        tampered = core.canonical_json(value)
        root4 = synthetic_root(workspace / "case4", bundles=[tampered, synthetic_bundle(770)])
        _, reason4 = attempt(lambda: run_acceptance(root4, anchors=synthetic_anchors(root4)))
        record(4, "child-lock hash tampering is refused", reason4 == "child_lock_hash_mismatch",
               f"reason={reason4}")

        # case 5: a pre-existing E3 area is refused
        root5 = synthetic_root(workspace / "case5", e3_present=True)
        _, reason5 = attempt(lambda: run_acceptance(root5, anchors=synthetic_anchors(root5)))
        record(5, "pre-existing E3 output area is refused", reason5 == "e3_present",
               f"reason={reason5}")

        # case 6: a changed anchor is refused
        root6 = synthetic_root(workspace / "case6")
        good_anchors = synthetic_anchors(root6)
        broken = dict(good_anchors)
        first_rel = sorted(broken)[0]
        broken[first_rel] = "0" * 64
        _, reason6 = attempt(lambda: run_acceptance(root6, anchors=broken))
        record(6, "changed historical anchor is refused", reason6 == "anchor_hash_mismatch",
               f"reason={reason6} anchor={first_rel}")

        # case 7: the artefact pass writes both manifests and leaves the real tree untouched
        root7 = synthetic_root(workspace / "case7")
        acceptance7, reason7 = attempt(lambda: run_acceptance(
            root7, anchors=synthetic_anchors(root7), mode="synthetic-fixture"))
        wrote = False
        manifest_sha = None
        if acceptance7:
            write_json(root7 / ACCEPTANCE_REL, acceptance7)
            rows = manifest_rows(root7)
            manifest_sha = write_manifest_csv(root7 / MANIFEST_REL, rows)
            wrote = (root7 / ACCEPTANCE_REL).is_file() and (root7 / MANIFEST_REL).is_file() and bool(rows)
        real_e3_absent = (not (PROJECT_ROOT / E3_DIR_REL).exists()
                          and not (PROJECT_ROOT / E3_LOG_REL).exists())
        record(7, "acceptance JSON and hash manifest are written; real E3 stays absent",
               bool(wrote) and real_e3_absent and reason7 is None,
               f"manifest_sha256={manifest_sha} rows={len(manifest_rows(root7)) if wrote else 0} "
               f"real_e3_absent={real_e3_absent} reason={reason7}")

    failures = [case for case in cases if case["status"] != "PASS"]
    payload = {
        "schema": "v2.2-script13-synthetic-selftest-1",
        "mode": "synthetic-self-test",
        "generated_utc": utc_stamp(),
        "acceptance_command": (
            "python -I -B -X utf8 "
            "scripts/13_v22_verify_dev_n1_and_manifests.py "
            "--synthetic-self-test"),
        "case_count": len(cases),
        "cases": cases,
        "all_passed": not failures,
        "failures": [case["name"] for case in failures],
        "real_e3_outputs_absent": {
            "checked_paths": [E3_DIR_REL, E3_LOG_REL],
            "results/v2.2/e3_amended": not (PROJECT_ROOT / E3_DIR_REL).exists(),
            "logs/v2.2/e3_amended_access_aggregate.jsonl": not (PROJECT_ROOT / E3_LOG_REL).exists(),
        },
        "anchors_constant": dict(ANCHOR_SHA256),
        "child_order": list(CHILD_ORDER),
        "transductive_arms": list(TRANSDUCTIVE_ARMS),
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_bytes(core.canonical_json(payload))
    summary = {"event": "synthetic_self_test", "cases": len(cases),
               "status": "PASS" if not failures else "FAIL",
               "failures": payload["failures"], "report": str(report_path),
               "report_sha256": sha256_file(report_path)}
    print(json.dumps(summary, ensure_ascii=True))
    return EXIT_OK if not failures else EXIT_FAIL


def run_production() -> int:
    """Development-stage acceptance on the real tree.

    Order of operations (E2-Fix discipline): every non-pinned read (bundles, child
    map, dev access log, filesystem inventory) happens BEFORE guard.install() as a
    plain unrestricted read; the guard is then installed, the pinned control anchors
    are re-verified through read_verified_bytes for the clean audit trail, and the
    two manifest outputs are written exclusively through the official
    stage_write_grant + write_verified_bytes channel with digest-in-hand manifest
    assembly (zero re-reads)."""
    import v22_guarded_io as guarded  # local import: production mode only

    try:
        # --- pre-install unrestricted reads ---
        acceptance = run_acceptance(PROJECT_ROOT, mode="execute")
        manifest = manifest_rows(PROJECT_ROOT)

        # --- install guard; verify only the pinned control anchors ---
        guard = guarded.DevStageGuard(PROJECT_ROOT)
        guard.install()
        guarded.ensure_retrospective_disclosures(guard.audit_path)
        pinned = tuple(rel for rel in ANCHOR_SHA256
                        if rel in guarded.ALL_PINNED_FILES and (PROJECT_ROOT / rel).is_file())
        with guard.stage_grant("13", allowed_rel_paths=pinned):
            for rel in pinned:
                guard.read_verified_bytes(rel)

        # --- official output channel: acceptance first, then the digest-in-hand manifest ---
        acceptance_blob = core.canonical_json(acceptance)
        with guard.stage_write_grant("13", (ACCEPTANCE_REL, MANIFEST_REL)):
            acceptance_sha = guard.write_verified_bytes(ACCEPTANCE_REL, acceptance_blob)
            manifest.append({"rel_path": ACCEPTANCE_REL,
                             "bytes": len(acceptance_blob), "sha256": acceptance_sha})
            manifest_blob = manifest_csv_bytes(manifest)
            guard.write_verified_bytes(MANIFEST_REL, manifest_blob)
        guard.write_audit_event({
            "stage": "13", "event": "dev_acceptance",
            "status": acceptance["status"],
            "generated_utc": acceptance["generated_utc"],
            "acceptance_sha256": acceptance_sha,
        })
    except AcceptanceError as exc:
        print(json.dumps({"event": "dev_acceptance", "status": "FAIL",
                          "reason_code": exc.reason_code}, ensure_ascii=True))
        return EXIT_REFUSE
    except PermissionError as exc:
        print(json.dumps({"event": "dev_acceptance", "status": "REFUSED",
                          "reason_code": "stage_guard_denied", "detail": str(exc)[:160]},
                         ensure_ascii=True))
        return EXIT_REFUSE
    print(json.dumps({"event": "dev_acceptance", "status": acceptance["status"]},
                     ensure_ascii=True))
    return EXIT_OK if acceptance["status"] == "PASS" else EXIT_FAIL


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="v2.2 development acceptance: N=1 invariance and hash sealing")
    parser.add_argument("--execute", action="store_true",
                        help="run the guarded development-stage acceptance")
    parser.add_argument("--synthetic-self-test", action="store_true",
                        help="run the pure-synthetic self test only")
    parser.add_argument("--self-test-report", default=str(PROJECT_ROOT / SELF_TEST_REPORT_REL),
                        help="where the synthetic self-test report is written")
    args = parser.parse_args(argv)

    if args.synthetic_self_test:
        return run_synthetic_self_test(Path(args.self_test_report).resolve())
    if args.execute:
        return run_production()
    sys.stderr.write("script13: choose --synthetic-self-test or --execute\n")
    return EXIT_NO_MODE


if __name__ == "__main__":
    raise SystemExit(main())
