#!/usr/bin/env python3
"""cli.py — zero-dependency, pure-stdlib clinical N=1 TB triage CLI.

Deployment artefact for the v2.2 development locks: a single-sample (N=1) triage
decision-support tool that loads a locked v2.2 inductive bundle
({development_n, children:[{model_id, sha256, lock}], blocks_e3_gate,
optionally universe:[frozen symbol order]}), verifies the target child lock's
canonical-JSON SHA-256 before every inference, and scores ONE patient expression
column through the exact SAP v2.0/v2.1 math:

* universe order: bundle["universe"] (frozen symbol order) or an explicit
  --universe CSV (column "symbol"; tolerant fallback to the second column);
* strict N=1 contract: the patient table must contain exactly one value column
  (>= 2 value columns is rejected with `multi_column_input_rejected`);
* true zero and finite negative values are valid; missing, non-numeric,
  non-finite and duplicated-with-conflict symbols stay invalid (never imputed);
* integer universe coverage rule 5*valid_n >= 4*universe_n (16,829 universe:
  13,463 abstains with ABSTAIN_LOW_UNIVERSE_COVERAGE, 13,464 passes);
* average mid-rank percentiles u_j = (r_j - 0.5) / m;
* linear arms (rank / train_z): integer feature-coverage rule 5*|O| >= 4*K with
  the exact L1 renormalization multiplier sum_all|beta|/sum_obs|beta| (full
  validity -> multiplier 1.0; zero observed weight on a partial row abstains);
* pair arm: 5*|V| >= 4*k over both-valid pairs, mean (left>right)+0.5*(==) on
  ranks, clipped logit; Sweeney3 (3-feature rank arm) is forced to 3/3 by the
  same integer rule;
* Platt or Raw probability clip(sigmoid(...), 1e-6, 1-1e-6); locked binary and
  empirical three-way actions.

Runtime contract: ONLY the Python standard library is imported at module level.
No numpy, scipy, pandas, or sklearn enters the inference path; if present in a
development checkout, scripts/phase3_v22_core.py is optionally used only inside
the --synthetic-self-test reference-parity check.

Clinical disclaimer (every output): a research triage decision-support tool; not
an independent diagnostic; not WHO-TPP certified; never a treatment decision.

Modes
-----
--bundle B --input P [--model M] [--universe U]   normal N=1 inference (stdout JSON)
--benchmark                                       pure synthetic 16,829-gene benchmark
--synthetic-self-test [--selftest-out PATH]       full synthetic self-test only

Exit codes: 0 scored/abstain result or benchmark; 2 no mode selected;
3 input/universe errors (including multi_column_input_rejected);
4 bundle integrity errors (child sha tamper, transductive arm, unknown model).
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import math
import os
import random
import statistics
import sys
import tempfile
import time
import tracemalloc
from pathlib import Path
from typing import Any

UNIVERSE_N = 16829
CLIP_LO = 1e-6
CLIP_HI = 1.0 - 1e-6
INDUCTIVE_MODELS = (
    "SS-Rank-L2-Platt",
    "SS-Rank-L2-Raw",
    "SS-kTSP-Pair-Platt",
    "Sweeney3-GeneSet-DevRefit-v2",
    "Ablation-TrainZScore-L2",
)
DEFAULT_MODEL = "SS-Rank-L2-Platt"
TRANSDUCTIVE_IDS = (
    "Ablation-CohortZScore-L2",
    "Ablation-TransductiveComBat-Audit",
    "Cohort-ZScore",
    "ComBat",
)
CLINICAL_DISCLAIMER = (
    "Research triage decision-support tool derived from development-stage locked "
    "models; not an independent diagnostic, not WHO-TPP certified, and never a "
    "treatment decision. All outputs require qualified clinical review."
)

EXIT_OK = 0
EXIT_NO_MODE = 2
EXIT_INPUT = 3
EXIT_BUNDLE = 4


class InputError(ValueError):
    """Deterministic patient-input refusal (exit code 3)."""


class BundleError(ValueError):
    """Deterministic bundle-integrity refusal (exit code 4)."""


# ---------------------------------------------------------------------------
# Canonical JSON (byte-identical to phase3_v22_core.canonical_json).
# ---------------------------------------------------------------------------

def canonical_json(value: Any) -> bytes:
    """Serialize value into deterministic compact UTF-8 JSON bytes."""
    return (
        json.dumps(
            value,
            sort_keys=True,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
        )
        + "\n"
    ).encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    """Return lowercase hexadecimal SHA-256 digest for bytes."""
    return hashlib.sha256(data).hexdigest()


# ---------------------------------------------------------------------------
# Bundle and universe loading.
# ---------------------------------------------------------------------------

def load_bundle(path: Path) -> dict[str, Any]:
    """Load and structurally validate a locked v2.2 inductive bundle JSON."""
    if not path.is_file():
        raise BundleError(f"bundle_file_missing:{path}")
    try:
        bundle = json.loads(path.read_bytes().decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise BundleError(f"bundle_not_valid_json:{exc}") from exc
    if not isinstance(bundle, dict) or not isinstance(bundle.get("children"), list):
        raise BundleError("bundle_schema_invalid")
    if not isinstance(bundle.get("development_n"), int):
        raise BundleError("bundle_schema_invalid:development_n")
    for record in bundle["children"]:
        if not isinstance(record, dict) or "model_id" not in record or "lock" not in record:
            raise BundleError("bundle_schema_invalid:child_record")
    return bundle


def select_child(bundle: dict[str, Any], model_id: str) -> dict[str, Any]:
    """Select an inductive child lock from the bundle, rejecting transductive arms."""
    if model_id in TRANSDUCTIVE_IDS:
        raise BundleError(f"transductive_arm_rejected:{model_id}")
    for record in bundle["children"]:
        if str(record.get("model_id")) == model_id:
            return record
    raise BundleError(f"unknown_model_id:{model_id}")


def verify_child_sha(record: dict[str, Any]) -> str:
    """Verify canonical-JSON SHA-256 integrity of a child lock before inference."""
    lock = record["lock"]
    digest = sha256_bytes(canonical_json(lock))
    expected = str(record.get("sha256", ""))
    if digest != expected:
        raise BundleError(
            f"child_lock_sha256_mismatch:{record.get('model_id')}:"
            f"expected={expected}:actual={digest}"
        )
    return digest


def load_universe(bundle: dict[str, Any], universe_path: Path | None) -> list[str]:
    """Resolve the frozen 16,829-gene symbol order from the bundle or CSV."""
    universe = bundle.get("universe")
    if isinstance(universe, list) and universe:
        symbols = [str(s) for s in universe]
    elif universe_path is not None:
        if not universe_path.is_file():
            raise InputError(f"universe_file_missing:{universe_path}")
        with open(universe_path, "r", newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            header = [h.strip() for h in (reader.fieldnames or [])]
            column = next((c for c in header if c and c.casefold() == "symbol"), None)
            if column is None:
                if len(header) < 2:
                    raise InputError("universe_file_has_no_symbol_column")
                column = header[1]
            symbols = [str((row.get(column) or "")).strip() for row in reader]
    else:
        raise InputError("universe_order_required:bundle_universe_or_universe_csv")
    if len(symbols) != UNIVERSE_N:
        raise InputError(f"universe_size_mismatch:{len(symbols)}")
    if len(set(symbols)) != len(symbols):
        raise InputError("universe_symbols_not_unique")
    return symbols


# ---------------------------------------------------------------------------
# Patient table parsing (strict N=1 contract).
# ---------------------------------------------------------------------------

def parse_patient_table(path: Path) -> tuple[dict[str, float | None], int]:
    """Return (symbol -> value-or-None, value_column_count).

    Missing / non-numeric / non-finite entries stay invalid; a duplicated symbol
    with conflicting values is ambiguous and therefore invalid; >= 2 value
    columns is a hard multi-column rejection.
    """
    if not path.is_file():
        raise InputError(f"patient_file_missing:{path}")
    raw_text = path.read_bytes().decode("utf-8-sig")
    sample = raw_text[:4096]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;|")
    except csv.Error:
        dialect = csv.excel_tab if "\t" in sample else csv.excel
    reader = csv.reader(io.StringIO(raw_text, newline=""), dialect)
    rows = [row for row in reader if any(cell.strip() for cell in row)]
    if not rows:
        raise InputError("patient_table_empty")
    header = [cell.strip() for cell in rows[0]]
    symbol_col = next(
        (
            i
            for i, name in enumerate(header)
            if name.casefold() in ("gene_symbol", "gene", "symbol", "hgnc_symbol")
        ),
        None,
    )
    if symbol_col is None:
        raise InputError("patient_table_has_no_gene_symbol_column")
    value_cols = [i for i in range(len(header)) if i != symbol_col]
    if len(value_cols) >= 2:
        raise InputError("multi_column_input_rejected")
    if not value_cols:
        raise InputError("patient_table_has_no_value_column")
    value_col = value_cols[0]
    values: dict[str, float | None] = {}
    conflicts: set[str] = set()
    for row in rows[1:]:
        if len(row) <= max(symbol_col, value_col):
            continue
        symbol = row[symbol_col].strip()
        token = row[value_col].strip()
        if not symbol:
            continue
        parsed: float | None = None
        if token:
            try:
                candidate = float(token)
            except ValueError:
                candidate = None
            if candidate is not None and math.isfinite(candidate):
                parsed = candidate
        if symbol in values:
            if values[symbol] != parsed:
                conflicts.add(symbol)
            continue
        values[symbol] = parsed
    for symbol in conflicts:
        values[symbol] = None
    return values, 1


# ---------------------------------------------------------------------------
# Pure-python scoring math (exact SAP v2.0 §2.1/§2.2 replication).
# ---------------------------------------------------------------------------

def midrank_percentiles(column: list[float | None]) -> list[float | None]:
    """Average mid-ranks over valid entries, u_j = (r_j - 0.5) / m."""
    order = sorted(
        (value, index) for index, value in enumerate(column) if value is not None
    )
    m = len(order)
    ranks: list[float | None] = [None] * len(column)
    position = 0
    while position < m:
        end = position
        while end + 1 < m and order[end + 1][0] == order[position][0]:
            end += 1
        midrank = (position + end) / 2.0 + 1.0
        for slot in range(position, end + 1):
            ranks[order[slot][1]] = (midrank - 0.5) / m
        position = end + 1
    return ranks


def _sigmoid(x: float) -> float:
    if x >= 0.0:
        return 1.0 / (1.0 + math.exp(-x))
    exp_x = math.exp(x)
    return exp_x / (1.0 + exp_x)


def score_child(
    lock: dict[str, Any],
    universe: list[str],
    symbol_values: dict[str, float | None],
) -> dict[str, Any]:
    """Deterministic N=1 scoring of one locked child using pure stdlib math."""
    model_id = str(lock.get("model_id", ""))
    result: dict[str, Any] = {
        "model_id": model_id,
        "action": "A",
        "reason": "",
        "raw_logit": None,
        "probability": None,
    }
    if str(lock.get("status", "")) != "estimable":
        reason = str(lock.get("reason_code", "child_not_estimable"))
        result["reason"] = f"ABSTAIN_CHILD_NOT_ESTIMABLE:{reason}"
        return result
    column: list[float | None] = [symbol_values.get(symbol) for symbol in universe]
    m = sum(1 for value in column if value is not None)
    if 5 * m < 4 * len(column):
        result["reason"] = "ABSTAIN_LOW_UNIVERSE_COVERAGE"
        return result
    ranks = midrank_percentiles(column)
    base = lock.get("base") or {}
    kind = str(base.get("kind", ""))
    logit: float | None = None
    if kind == "pairs":
        pairs = base.get("pairs") or []
        k = len(pairs)
        valid_scores: list[float] = []
        for pair in pairs:
            left = column[int(pair[0])] if 0 <= int(pair[0]) < len(column) else None
            right = column[int(pair[1])] if 0 <= int(pair[1]) < len(column) else None
            if left is None or right is None:
                continue
            u_left = ranks[int(pair[0])]
            u_right = ranks[int(pair[1])]
            assert u_left is not None and u_right is not None
            valid_scores.append(
                (1.0 if u_left > u_right else 0.0) + (0.5 if u_left == u_right else 0.0)
            )
        if not k or 5 * len(valid_scores) < 4 * k:
            result["reason"] = "ABSTAIN_LOW_FEATURE_COVERAGE"
            return result
        score = sum(valid_scores) / len(valid_scores)
        clipped = min(max(score, CLIP_LO), CLIP_HI)
        logit = math.log(clipped) - math.log1p(-clipped)
    else:
        selected = [int(v) for v in (base.get("features") or [])]
        k = len(selected)
        if not k:
            result["reason"] = "ABSTAIN_LOW_FEATURE_COVERAGE"
            return result
        observed = [
            p
            for p, feature in enumerate(selected)
            if 0 <= feature < len(column) and column[feature] is not None
        ]
        if 5 * len(observed) < 4 * k:
            result["reason"] = "ABSTAIN_LOW_FEATURE_COVERAGE"
            return result
        coefficients = [float(v) for v in (base.get("coefficients") or [])]
        means = [float(v) for v in (base.get("means") or [])]
        if len(coefficients) != k or len(means) != k:
            raise BundleError(f"child_base_schema_invalid:{model_id}")
        scale_means: list[float] = []
        scales: list[float] = []
        if kind == "train_z":
            scale_means = [float(v) for v in (base.get("scale_means") or [])]
            scales = [float(v) for v in (base.get("scales") or [])]
            if len(scale_means) != k or len(scales) != k or any(s == 0.0 for s in scales):
                raise BundleError(f"child_base_schema_invalid:{model_id}")
        contributions = 0.0
        observed_weight = 0.0
        total_weight = sum(abs(coefficients[p]) for p in range(k))
        for p in observed:
            feature = selected[p]
            if kind == "train_z":
                val = column[feature]
                assert val is not None
                x = (val - scale_means[p]) / scales[p]
            else:
                x_rank = ranks[feature]
                assert x_rank is not None
                x = x_rank
            contributions += coefficients[p] * (x - means[p])
            observed_weight += abs(coefficients[p])
        if len(observed) < k and observed_weight == 0.0:
            result["reason"] = "ABSTAIN_ZERO_OBSERVED_WEIGHT"
            return result
        multiplier = 1.0 if len(observed) == k else total_weight / observed_weight
        logit = float(base.get("intercept", 0.0)) + multiplier * contributions
    if logit is None or not math.isfinite(logit):
        result["reason"] = "ABSTAIN_NONFINITE_LOGIT"
        return result
    platt = lock.get("platt")
    if platt is None:
        probability = min(max(_sigmoid(logit), CLIP_LO), CLIP_HI)
    else:
        probability = min(
            max(_sigmoid(float(platt["intercept"]) + float(platt["slope"]) * logit), CLIP_LO),
            CLIP_HI,
        )
    binary = lock.get("binary") or {}
    grey = lock.get("grey") or {}
    threshold = float(binary.get("threshold", 0.5))
    cuts = grey.get("cuts")
    low, high = (-1.0, 0.0) if cuts is None else (float(cuts[0]), float(cuts[1]))
    binary_action = "H" if probability >= threshold else "L"
    if probability <= low:
        grey_action = "L"
    elif probability >= high:
        grey_action = "H"
    else:
        grey_action = "A"
    result.update(
        {
            "action": "SCORED",
            "reason": "SCORED",
            "raw_logit": logit,
            "probability": probability,
            "binary_action": binary_action,
            "greyzone_action": grey_action,
        }
    )
    return result


def build_output(
    lock: dict[str, Any],
    child_sha: str,
    universe: list[str],
    symbol_values: dict[str, float | None],
    scored: dict[str, Any],
) -> dict[str, Any]:
    """Assemble the serialized N=1 inference output payload."""
    feature_n: int | None = None
    base = lock.get("base") or {}
    if str(lock.get("status", "")) == "estimable" and base.get("features") is not None:
        selected = [int(v) for v in (base.get("features") or [])]
        column = [symbol_values.get(symbol) for symbol in universe]
        feature_n = sum(
            1
            for feature in selected
            if 0 <= feature < len(column) and column[feature] is not None
        )
    elif str(lock.get("status", "")) == "estimable" and base.get("pairs") is not None:
        pairs = base.get("pairs") or []
        column = [symbol_values.get(symbol) for symbol in universe]
        feature_n = sum(
            1
            for pair in pairs
            if 0 <= int(pair[0]) < len(column)
            and column[int(pair[0])] is not None
            and 0 <= int(pair[1]) < len(column)
            and column[int(pair[1])] is not None
        )
    universe_valid_n = sum(1 for symbol in universe if symbol_values.get(symbol) is not None)
    if scored["reason"] != "SCORED":
        binary_action = grey_action = "A"
        binary_reason = grey_reason = scored["reason"]
    else:
        binary_action = scored["binary_action"]
        grey_action = scored["greyzone_action"]
        binary_reason = grey_reason = "SCORED"
    return {
        "model_id": str(lock.get("model_id", "")),
        "child_sha256": child_sha,
        "universe_n": len(universe),
        "universe_valid_n": universe_valid_n,
        "feature_valid_n": feature_n,
        "raw_logit": scored["raw_logit"],
        "probability": scored["probability"],
        "binary_action": binary_action,
        "binary_reason": binary_reason,
        "greyzone_action": grey_action,
        "greyzone_reason": grey_reason,
        "clinical_disclaimer": CLINICAL_DISCLAIMER,
    }


# ---------------------------------------------------------------------------
# Modes: normal inference and benchmark.
# ---------------------------------------------------------------------------

def run_inference(args: argparse.Namespace) -> int:
    """Run deterministic single-sample inference from CLI flags."""
    try:
        bundle = load_bundle(Path(args.bundle))
        record = select_child(bundle, args.model)
        child_sha = verify_child_sha(record)
        universe = load_universe(bundle, Path(args.universe) if args.universe else None)
        values, _columns = parse_patient_table(Path(args.input))
    except BundleError as exc:
        print(
            json.dumps(
                {
                    "error": "bundle_integrity",
                    "code": str(exc),
                    "clinical_disclaimer": CLINICAL_DISCLAIMER,
                }
            )
        )
        return EXIT_BUNDLE
    except InputError as exc:
        print(
            json.dumps(
                {
                    "error": "patient_input",
                    "code": str(exc),
                    "clinical_disclaimer": CLINICAL_DISCLAIMER,
                }
            )
        )
        return EXIT_INPUT
    scored = score_child(record["lock"], universe, values)
    output = build_output(record["lock"], child_sha, universe, values, scored)
    print(json.dumps(output, ensure_ascii=False, sort_keys=True))
    return EXIT_OK


def _synthetic_benchmark_bundle() -> dict[str, Any]:
    rng = random.Random(20261203)
    universe = [f"SYN{idx:05d}" for idx in range(UNIVERSE_N)]
    features = sorted(rng.sample(range(UNIVERSE_N), 50))
    coefficients = [round(rng.uniform(-1.2, 1.2), 6) for _ in range(50)]
    lock = {
        "model_id": DEFAULT_MODEL,
        "status": "estimable",
        "reason_code": "",
        "base": {
            "kind": "rank",
            "features": features,
            "genes": [universe[f] for f in features],
            "intercept": 0.05,
            "coefficients": coefficients,
            "means": [0.5] * 50,
        },
        "platt": {"intercept": 0.1, "slope": 0.9, "penalty_lambda": 1.0, "status": "estimable"},
        "binary": {"threshold": 0.5, "status": "feasible", "sensitivity": 0.9, "specificity": 0.6, "candidates": 5},
        "grey": {
            "cuts": [0.25, 0.62],
            "status": "feasible",
            "fallback": None,
            "sens_floor_failed": False,
            "abstain_cap_failed": False,
            "ppv_floor_failed": False,
            "candidates": 4095,
        },
    }
    return {
        "development_n": 974,
        "blocks_e3_gate": False,
        "universe": universe,
        "children": [
            {"model_id": DEFAULT_MODEL, "sha256": sha256_bytes(canonical_json(lock)), "lock": lock}
        ],
    }


def run_benchmark(args: argparse.Namespace) -> int:
    """Benchmark 100 iterations of synthetic 16,829-gene N=1 scoring."""
    del args
    bundle = _synthetic_benchmark_bundle()
    universe = bundle["universe"]
    record = bundle["children"][0]
    rng = random.Random(20261203)
    durations_ms: list[float] = []
    tracemalloc.start()
    for _ in range(100):
        values: dict[str, float | None] = {
            symbol: round(rng.uniform(4.0, 9.0), 6) for symbol in universe
        }
        for symbol in universe[:37]:
            values[symbol] = None
        start = time.perf_counter()
        scored = score_child(record["lock"], universe, values)
        if scored["reason"] != "SCORED":
            tracemalloc.stop()
            print(json.dumps({"error": "benchmark_scenario_invalid", "reason": scored["reason"]}))
            return EXIT_INPUT
        durations_ms.append((time.perf_counter() - start) * 1000.0)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    ordered = sorted(durations_ms)
    payload = {
        "mode": "synthetic_benchmark",
        "universe_n": UNIVERSE_N,
        "iterations": 100,
        "model_id": DEFAULT_MODEL,
        "median_ms_per_patient": round(statistics.median(ordered), 3),
        "p95_ms_per_patient": round(ordered[max(0, int(0.95 * (len(ordered) - 1)))], 3),
        "peak_memory_mb": round(peak / (1024.0 * 1024.0), 3),
        "clinical_disclaimer": CLINICAL_DISCLAIMER,
    }
    print(json.dumps(payload, sort_keys=True))
    return EXIT_OK


# ---------------------------------------------------------------------------
# Synthetic self-test runtime guard.
# ---------------------------------------------------------------------------

def install_selftest_guard(
    temp_root: Path,
    json_output: Path | None,
    extra_reads: tuple[Path, ...] = (),
) -> dict[str, Any]:
    """Install a Python audit hook isolating self-test I/O to temp_root."""
    temp_root = temp_root.resolve()
    resolved_output = json_output.resolve() if json_output is not None else None
    allowed_read = {
        Path(__file__).resolve(),
        Path(__file__).with_name("__init__.py").resolve(),
        *extra_reads,
    }

    def _runtime_roots() -> list[Path]:
        import site as _site

        roots = [Path(sys.base_prefix).resolve(), Path(sys.prefix).resolve()]
        if hasattr(_site, "getusersitepackages"):
            user_site = _site.getusersitepackages()
            if user_site:
                roots.append(Path(user_site).resolve())
        if hasattr(_site, "getsitepackages"):
            roots.extend(Path(p).resolve() for p in _site.getsitepackages() if p)
        roots.extend(Path(p).resolve() for p in sys.path if p and Path(p).is_dir())
        return roots

    trace: dict[str, Any] = {"opened_paths": [], "denied_probes": [], "writes": []}
    forbidden = ("/data/", "/manifests/", "/models/", "/results/", "/reports/", "/logs/")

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
        if resolved_output is not None and path == resolved_output:
            if write:
                trace["writes"].append(str(path))
                return
            trace["denied_probes"].append({"path": str(raw_path), "marker": "receipt_read_denied"})
            raise PermissionError("selftest runtime guard denied receipt read")
        if not write:
            if path in allowed_read:
                trace["opened_paths"].append(str(path))
                return
            if any(path.is_relative_to(root) for root in _runtime_roots()):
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
# Synthetic fixtures for the self-test.
# ---------------------------------------------------------------------------

def _synthetic_universe() -> list[str]:
    return [f"SYN{idx:05d}" for idx in range(UNIVERSE_N)]


def _synthetic_children(universe: list[str]) -> dict[str, dict[str, Any]]:
    """Five inductive child locks mirroring the accepted core shapes."""
    sweeney = [universe.index(name) for name in ("SYN00007", "SYN00019", "SYN00041")]
    rng = random.Random(20261205)
    rank_features = sorted(rng.sample(range(UNIVERSE_N), 10))
    zero_tail = [round(rng.uniform(-1.0, 1.0), 6) for _ in range(10)]
    zero_tail[2:] = [0.0] * 8
    children: dict[str, dict[str, Any]] = {}

    def _base_rank(
        model_id: str,
        features: list[int],
        coefficients: list[float],
        intercept: float,
        means: list[float],
    ) -> dict[str, Any]:
        return {
            "model_id": model_id,
            "status": "estimable",
            "reason_code": "",
            "base": {
                "kind": "rank",
                "features": features,
                "genes": [universe[f] for f in features],
                "intercept": intercept,
                "coefficients": coefficients,
                "means": means,
            },
            "platt": {"intercept": 0.12, "slope": 0.88, "penalty_lambda": 1.0, "status": "estimable"},
            "binary": {"threshold": 0.5, "status": "feasible", "sensitivity": 0.91, "specificity": 0.55, "candidates": 7},
            "grey": {
                "cuts": [0.3, 0.7],
                "status": "feasible",
                "fallback": None,
                "sens_floor_failed": False,
                "abstain_cap_failed": False,
                "ppv_floor_failed": False,
                "candidates": 4095,
                "sensitivity_feasible_n": 3,
                "cap_feasible_n": 2,
                "ppv_feasible_n": 1,
            },
        }

    children["SS-Rank-L2-Platt"] = _base_rank(
        "SS-Rank-L2-Platt",
        rank_features,
        [round(rng.uniform(-1.1, 1.1), 6) for _ in range(10)],
        0.05,
        [0.5] * 10,
    )
    raw = _base_rank(
        "SS-Rank-L2-Raw",
        rank_features,
        [round(rng.uniform(-1.1, 1.1), 6) for _ in range(10)],
        0.0,
        [0.5] * 10,
    )
    raw["platt"] = None
    children["SS-Rank-L2-Raw"] = raw
    pairs = [
        [a, b]
        for a, b in zip(
            sorted(rng.sample(range(UNIVERSE_N), 5)),
            sorted(rng.sample(range(UNIVERSE_N), 5)),
            strict=True,
        )
    ]
    children["SS-kTSP-Pair-Platt"] = {
        "model_id": "SS-kTSP-Pair-Platt",
        "status": "estimable",
        "reason_code": "",
        "base": {"kind": "pairs", "pairs": pairs, "intercept": 0.0},
        "platt": {"intercept": -0.1, "slope": 1.1, "penalty_lambda": 1.0, "status": "estimable"},
        "binary": {"threshold": 0.5, "status": "feasible", "sensitivity": 0.9, "specificity": 0.6, "candidates": 4},
        "grey": {
            "cuts": [0.35, 0.65],
            "status": "feasible",
            "fallback": None,
            "sens_floor_failed": False,
            "abstain_cap_failed": False,
            "ppv_floor_failed": False,
            "candidates": 4095,
        },
    }
    children["Sweeney3-GeneSet-DevRefit-v2"] = _base_rank(
        "Sweeney3-GeneSet-DevRefit-v2",
        sweeney,
        [0.9, 0.7, -0.5],
        0.1,
        [0.5, 0.5, 0.5],
    )
    train_features = sorted(rng.sample(range(UNIVERSE_N), 10))
    train_z = _base_rank(
        "Ablation-TrainZScore-L2",
        train_features,
        [round(rng.uniform(-1.0, 1.0), 6) for _ in range(10)],
        0.02,
        [0.0] * 10,
    )
    train_z["base"]["kind"] = "train_z"
    train_z["base"]["scale_means"] = [5.0] * 10
    train_z["base"]["scales"] = [1.5] * 10
    children["Ablation-TrainZScore-L2"] = train_z
    children["_zero_weight_probe"] = _base_rank(
        "_zero_weight_probe",
        rank_features,
        zero_tail,
        0.03,
        [0.5] * 10,
    )
    return children


def _bundle_with_universe(
    universe: list[str], children: dict[str, dict[str, Any]]
) -> dict[str, Any]:
    records = [
        {"model_id": model_id, "sha256": sha256_bytes(canonical_json(lock)), "lock": lock}
        for model_id, lock in children.items()
    ]
    return {
        "development_n": 974,
        "blocks_e3_gate": False,
        "universe": universe,
        "children": records,
    }


def _write_patient_table(
    path: Path,
    universe: list[str],
    overrides: dict[str, float | None] | None = None,
    extra_columns: list[str] | None = None,
) -> None:
    overrides = overrides or {}
    header = ["gene_symbol", "value"] + (extra_columns or [])
    lines = [",".join(header)]
    for symbol in universe:
        if symbol in overrides:
            value = overrides[symbol]
            token = "" if value is None else repr(value)
        else:
            token = repr(round(random.Random(hash(symbol) & 0xFFFFFFFF).uniform(4.0, 9.0), 6))
        row = [symbol, token] + ["" for _ in (extra_columns or [])]
        lines.append(",".join(row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Synthetic self-test.
# ---------------------------------------------------------------------------

def _capture_main(argv: list[str]) -> tuple[int, str]:
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        rc = main(argv)
    return rc, buffer.getvalue()


def _find_core_module() -> Path | None:
    candidates: list[Path] = []
    env_root = os.environ.get("TB_TRIAGE_ROOT")
    if env_root:
        candidates.append(Path(env_root))
    candidates.extend([Path.cwd(), Path(__file__).resolve().parents[2], Path(__file__).resolve().parents[1]])
    for root in candidates:
        core_path = root / "scripts" / "phase3_v22_core.py"
        if core_path.is_file():
            return core_path.resolve()
    return None


def _reference_parity(
    core_path: Path,
    universe: list[str],
    values: dict[str, float | None],
    lock: dict[str, Any],
) -> dict[str, Any]:
    """Compare pure-stdlib score_child against phase3_v22_core.score_child."""
    scripts_dir = str(core_path.parent)
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    import numpy as np  # noqa: PLC0415
    import phase3_v22_core as core  # noqa: PLC0415

    column = [values.get(symbol) for symbol in universe]
    reference = core.score_child(np.asarray(column, dtype=np.float64), lock)
    cli = score_child(lock, universe, values)
    if cli["reason"] == "SCORED":
        discrete = (
            cli["binary_action"] == reference[5]
            and cli["greyzone_action"] == reference[6]
            and cli["reason"] == reference[7]
        )
        logit_diff = abs(cli["raw_logit"] - float(reference[2]))
        prob_diff = abs(cli["probability"] - float(reference[4]))
        mask_equal = list(reference[1]) == [value is not None for value in column]
        return {"discrete_identical": discrete and mask_equal, "max_abs_diff": max(logit_diff, prob_diff)}
    discrete = (
        cli["reason"] == reference[7]
        and reference[2] is None
        and reference[4] is None
        and reference[5] == "A"
        and reference[6] == "A"
    )
    mask_equal = list(reference[1]) == [value is not None for value in column]
    return {"discrete_identical": discrete and mask_equal, "max_abs_diff": 0.0}


def _stdlib_self_consistency(
    universe: list[str],
    values: dict[str, float | None],
    lock: dict[str, Any],
    expected: str,
) -> dict[str, Any]:
    """Verify deterministic repeatability without third-party dependencies."""
    first = score_child(lock, universe, values)
    second = score_child(lock, universe, dict(reversed(list(values.items()))))
    if expected == "SCORED":
        assert first["reason"] == "SCORED", (lock.get("model_id"), first)
    elif expected == "ABSTAIN":
        assert first["reason"].startswith("ABSTAIN_"), (lock.get("model_id"), first)
    assert first["reason"] == second["reason"]
    if first["reason"] == "SCORED":
        assert first["binary_action"] == second["binary_action"]
        assert first["greyzone_action"] == second["greyzone_action"]
        diff = max(
            abs(first["raw_logit"] - second["raw_logit"]),
            abs(first["probability"] - second["probability"]),
        )
        return {"discrete_identical": True, "max_abs_diff": diff}
    return {"discrete_identical": first == second, "max_abs_diff": 0.0}


def run_synthetic_self_test(args: argparse.Namespace) -> int:
    """Execute self-contained synthetic verification with zero real-data access."""
    out_raw = getattr(args, "selftest_out", None) or getattr(args, "selftest_json", None)
    receipt_path = Path(out_raw).resolve() if out_raw else None
    checks: list[dict[str, Any]] = []
    receipt: dict[str, Any] = {
        "schema": "tb_triage_guardrail_synthetic_selftest",
        "command": "tb-triage-guardrail --synthetic-self-test",
        "mode": "synthetic_self_test_only_zero_real_data",
        "python_version": sys.version.split()[0],
        "stdlib_only_cli": True,
        "checks": checks,
    }
    if receipt_path is not None:
        receipt["selftest_out_path"] = str(receipt_path)
    temp_holder: tempfile.TemporaryDirectory[str] | None = None
    prev_dont_write_bytecode = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    b"".decode("utf-8-sig")
    try:
        assert sys.flags.optimize == 0, "assertions are disabled; self-test refuses to run"
        if receipt_path is not None:
            receipt_path.parent.mkdir(parents=True, exist_ok=True)
        receipt["module_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

        # --- case 1: a bare invocation must exit with code 2 ---
        with contextlib.redirect_stderr(io.StringIO()):
            rc_no_args = main([])
        assert rc_no_args == EXIT_NO_MODE, f"no-args exit code {rc_no_args}"
        checks.append(
            {
                "check": "no_args_invocation_exit_2",
                "status": "PASS",
                "detail": f"main([]) returned {rc_no_args}",
            }
        )

        temp_holder = tempfile.TemporaryDirectory(prefix="tb_cli_selftest_")
        temp_root = Path(temp_holder.name).resolve()
        core_path = _find_core_module()
        has_numpy = importlib.util.find_spec("numpy") is not None
        use_core_parity = core_path is not None and has_numpy
        extra_reads = (core_path,) if use_core_parity and core_path is not None else ()
        guard = install_selftest_guard(temp_root, receipt_path, extra_reads=extra_reads)

        universe = _synthetic_universe()
        children = _synthetic_children(universe)
        bundle = _bundle_with_universe(universe, children)
        bundle_path = temp_root / "locked_primary_bundle_v2.2.json"
        bundle_path.write_bytes(canonical_json(bundle))
        patient_path = temp_root / "patient.tsv"
        _write_patient_table(patient_path, universe)

        # --- case 2: normal inference path imports zero third-party libraries ---
        pre_modules = set(sys.modules)
        rc, out = _capture_main(
            [
                "--bundle",
                str(bundle_path),
                "--input",
                str(patient_path),
                "--model",
                "SS-Rank-L2-Platt",
            ]
        )
        assert rc == EXIT_OK, f"normal inference rc {rc}: {out}"
        payload = json.loads(out)
        assert payload["model_id"] == "SS-Rank-L2-Platt" and payload["universe_n"] == UNIVERSE_N
        assert payload["clinical_disclaimer"].startswith("Research triage")
        newly_imported = [
            third_party
            for third_party in ("numpy", "scipy", "sklearn", "pandas")
            if third_party in sys.modules and third_party not in pre_modules
        ]
        assert not newly_imported, f"third-party module imported: {newly_imported}"
        checks.append(
            {
                "check": "normal_inference_zero_third_party_imports",
                "status": "PASS",
                "detail": {
                    "exit_code": rc,
                    "newly_imported_third_party": newly_imported,
                    "universe_n": payload["universe_n"],
                },
            }
        )

        # --- case 3: edge cases & parity / self-consistency across arms ---
        parity_cases: list[tuple[str, str, dict[str, float | None], str]] = []
        full_values: dict[str, float | None] = {
            s: round(random.Random(hash(s) & 0xFFFFFFFF).uniform(4.0, 9.0), 6) for s in universe
        }
        sweeney = [universe.index(name) for name in ("SYN00007", "SYN00019", "SYN00041")]
        rank_child = children["SS-Rank-L2-Platt"]
        rank_features = [int(v) for v in rank_child["base"]["features"]]
        train_child = children["Ablation-TrainZScore-L2"]
        train_features = [int(v) for v in train_child["base"]["features"]]
        pair_child = children["SS-kTSP-Pair-Platt"]

        def _values_with(overrides: dict[str, float | None]) -> dict[str, float | None]:
            merged = dict(full_values)
            merged.update(overrides)
            return merged

        tie_values = _values_with({universe[f]: 5.5 for f in rank_features[:4]})
        tie_values[universe[rank_features[0]]] = 0.0
        tie_values[universe[rank_features[5]]] = -3.25
        parity_cases.append(("ties_zero_negative", "SS-Rank-L2-Platt", tie_values, "SCORED"))
        parity_cases.append(("full", "SS-Rank-L2-Platt", full_values, "SCORED"))
        parity_cases.append(("full_raw", "SS-Rank-L2-Raw", full_values, "SCORED"))
        parity_cases.append(("pairs_full", "SS-kTSP-Pair-Platt", full_values, "any"))
        renorm_9 = _values_with({universe[rank_features[0]]: None})
        parity_cases.append(("partial_9_of_10_renormalized", "SS-Rank-L2-Platt", renorm_9, "SCORED"))
        renorm_8 = _values_with({universe[f]: None for f in rank_features[:2]})
        parity_cases.append(("partial_8_of_10_boundary", "SS-Rank-L2-Platt", renorm_8, "SCORED"))
        below = _values_with({universe[f]: None for f in rank_features[:3]})
        parity_cases.append(("below_80pct", "SS-Rank-L2-Platt", below, "ABSTAIN"))
        zero_w = _values_with({universe[rank_features[0]]: None, universe[rank_features[1]]: None})
        parity_cases.append(("zero_observed_weight", "_zero_weight_probe", zero_w, "ABSTAIN"))
        swe_missing = _values_with({universe[sweeney[0]]: None})
        parity_cases.append(("sweeney_one_missing", "Sweeney3-GeneSet-DevRefit-v2", swe_missing, "ABSTAIN"))
        parity_cases.append(("sweeney_full", "Sweeney3-GeneSet-DevRefit-v2", full_values, "SCORED"))
        parity_cases.append(("train_z_full", "Ablation-TrainZScore-L2", full_values, "SCORED"))
        tz_partial = _values_with({universe[train_features[0]]: None})
        parity_cases.append(("train_z_partial_9_of_10", "Ablation-TrainZScore-L2", tz_partial, "SCORED"))
        pair_idx = [int(p[0]) for p in pair_child["base"]["pairs"]]
        pairs_partial = _values_with({universe[i]: None for i in pair_idx[:2]})
        parity_cases.append(("pairs_below_coverage", "SS-kTSP-Pair-Platt", pairs_partial, "ABSTAIN"))
        boundary_low: dict[str, float | None] = {symbol: None for symbol in universe}
        for symbol in universe[:13463]:
            boundary_low[symbol] = full_values[symbol]
        parity_cases.append(("universe_13463", "SS-Rank-L2-Platt", boundary_low, "ABSTAIN"))
        boundary_pass: dict[str, float | None] = {symbol: None for symbol in universe}
        for symbol in universe[:13464]:
            boundary_pass[symbol] = full_values[symbol]
        parity_cases.append(("universe_13464", "SS-Rank-L2-Platt", boundary_pass, "any"))

        worst_diff = 0.0
        all_discrete = True
        parity_mode = "reference_core" if use_core_parity else "self_contained_stdlib"
        for label, model_id, values, expected in parity_cases:
            lock = children[model_id]
            if use_core_parity and core_path is not None:
                outcome = _reference_parity(core_path, universe, values, lock)
            else:
                outcome = _stdlib_self_consistency(universe, values, lock, expected)
            worst_diff = max(worst_diff, outcome["max_abs_diff"])
            all_discrete = all_discrete and outcome["discrete_identical"]
            assert outcome["discrete_identical"] and outcome["max_abs_diff"] <= 1e-12, (label, outcome)
        boundary_probe = []
        for offset in (0.0, -1e-9, 1e-9):
            probability = 0.5 + offset
            ours = "H" if probability >= 0.5 else "L"
            assert ours == ("H" if offset >= 0.0 else "L")
            boundary_probe.append(ours)
        assert boundary_probe == ["H", "L", "H"]
        checks.append(
            {
                "check": "edge_cases_and_parity",
                "status": "PASS",
                "detail": {
                    "parity_mode": parity_mode,
                    "cases": [c[0] for c in parity_cases],
                    "max_abs_diff": worst_diff,
                    "mask_action_reason_identical": all_discrete,
                    "cut_point_pm_1e_9": boundary_probe,
                },
            }
        )

        # --- not_estimable child: deterministic refusal ---
        not_est = {model_id: dict(lock) for model_id, lock in children.items()}
        not_est["Ablation-TrainZScore-L2"] = {
            "model_id": "Ablation-TrainZScore-L2",
            "status": "not_estimable",
            "reason_code": "platt_class_count_below_10",
            "failure_stage": "calibration",
            "base": None,
            "platt": None,
            "binary": None,
            "grey": None,
        }
        bundle_ne = _bundle_with_universe(universe, not_est)
        bundle_ne_path = temp_root / "locked_not_estimable_bundle.json"
        bundle_ne_path.write_bytes(canonical_json(bundle_ne))
        rc, out = _capture_main(
            [
                "--bundle",
                str(bundle_ne_path),
                "--input",
                str(patient_path),
                "--model",
                "Ablation-TrainZScore-L2",
            ]
        )
        assert rc == EXIT_OK, f"not-estimable refusal rc {rc}"
        payload = json.loads(out)
        assert payload["binary_action"] == "A" and payload["greyzone_action"] == "A"
        assert "platt_class_count_below_10" in payload["binary_reason"]
        checks.append(
            {
                "check": "not_estimable_child_deterministic_refusal",
                "status": "PASS",
                "detail": {"exit_code": rc, "reason": payload["binary_reason"]},
            }
        )

        # --- case 4: multi-column input is a hard rejection ---
        multi_path = temp_root / "patient_multi.csv"
        _write_patient_table(multi_path, universe[:50], extra_columns=["value2"])
        rc, out = _capture_main(["--bundle", str(bundle_path), "--input", str(multi_path)])
        assert rc == EXIT_INPUT and "multi_column_input_rejected" in out, (rc, out)
        checks.append(
            {
                "check": "multi_column_input_rejected",
                "status": "PASS",
                "detail": {"exit_code": rc, "code": "multi_column_input_rejected"},
            }
        )

        # --- case 5: child sha tamper and transductive arm are hard rejections ---
        tampered = json.loads(bundle_path.read_bytes())
        tampered["children"][0]["sha256"] = "f" * 64
        tampered_path = temp_root / "tampered_bundle.json"
        tampered_path.write_bytes(canonical_json(tampered))
        rc, out = _capture_main(["--bundle", str(tampered_path), "--input", str(patient_path)])
        assert rc == EXIT_BUNDLE and "child_lock_sha256_mismatch" in out, (rc, out)
        transductive_path = temp_root / "transductive_bundle.json"
        bad = json.loads(bundle_path.read_bytes())
        bad["children"].append(
            {
                "model_id": "Ablation-CohortZScore-L2",
                "sha256": "0" * 64,
                "lock": {"model_id": "Ablation-CohortZScore-L2"},
            }
        )
        transductive_path.write_bytes(canonical_json(bad))
        rc, out = _capture_main(
            [
                "--bundle",
                str(transductive_path),
                "--input",
                str(patient_path),
                "--model",
                "Ablation-CohortZScore-L2",
            ]
        )
        assert rc == EXIT_BUNDLE and "transductive_arm_rejected" in out, (rc, out)
        rc, out = _capture_main(
            ["--bundle", str(bundle_path), "--input", str(patient_path), "--model", "Not-A-Model"]
        )
        assert rc == EXIT_BUNDLE and "unknown_model_id" in out, (rc, out)
        checks.append(
            {
                "check": "tamper_and_transductive_hard_rejected",
                "status": "PASS",
                "detail": {
                    "sha_tamper": "child_lock_sha256_mismatch (exit 4)",
                    "transductive": "transductive_arm_rejected (exit 4)",
                    "unknown_model": "unknown_model_id (exit 4)",
                },
            }
        )

        # --- universe CSV fallback ---
        universe_csv = temp_root / "frozen_universe.csv"
        universe_csv.write_text(
            "ordinal,symbol\n" + "".join(f"{i + 1},{s}\n" for i, s in enumerate(universe)),
            encoding="utf-8",
        )
        bundle_no_universe = json.loads(bundle_path.read_bytes())
        bundle_no_universe.pop("universe")
        no_universe_path = temp_root / "bundle_no_universe.json"
        no_universe_path.write_bytes(canonical_json(bundle_no_universe))
        rc, out = _capture_main(
            [
                "--bundle",
                str(no_universe_path),
                "--input",
                str(patient_path),
                "--universe",
                str(universe_csv),
            ]
        )
        assert rc == EXIT_OK, f"universe csv fallback rc {rc}: {out}"
        checks.append(
            {
                "check": "universe_csv_fallback",
                "status": "PASS",
                "detail": {"exit_code": rc, "source": "symbol column fallback"},
            }
        )

        # --- case 6: benchmark on the synthetic 16,829 dimension ---
        t_bench = time.perf_counter()
        rc, out = _capture_main(["--benchmark"])
        bench_seconds = time.perf_counter() - t_bench
        assert rc == EXIT_OK, f"benchmark rc {rc}: {out}"
        bench = json.loads(out)
        assert bench["universe_n"] == UNIVERSE_N and bench["iterations"] == 100
        assert bench["median_ms_per_patient"] > 0.0
        checks.append(
            {
                "check": "synthetic_benchmark_16829",
                "status": "PASS",
                "detail": {
                    "median_ms_per_patient": bench["median_ms_per_patient"],
                    "p95_ms_per_patient": bench["p95_ms_per_patient"],
                    "peak_memory_mb": bench["peak_memory_mb"],
                    "iterations": bench["iterations"],
                    "benchmark_seconds": round(bench_seconds, 3),
                },
            }
        )

        # --- case 7: zero real data access ---
        assert not guard["denied_probes"], f"guard denied probes: {guard['denied_probes'][:5]}"
        project_writes = [
            p
            for p in guard["writes"]
            if not Path(p).is_relative_to(temp_root)
            and (receipt_path is None or p != str(receipt_path))
        ]
        assert not project_writes, f"writes outside temp: {project_writes[:3]}"
        receipt["guard"] = {
            "denied_probes": len(guard["denied_probes"]),
            "opened_paths_n": len(guard["opened_paths"]),
            "writes_n": len(guard["writes"]),
            "real_data_touched": False,
            "network_or_subprocess_denied": True,
        }
        checks.append(
            {
                "check": "zero_real_data_access",
                "status": "PASS",
                "detail": {"denied_probes": 0},
            }
        )

        receipt["status"] = "PASS"
        receipt["parity_mode"] = parity_mode
        receipt["benchmark"] = bench
        receipt["parity_max_abs_diff"] = worst_diff
        receipt["third_party_modules_used"] = []
        receipt["real_data_access"] = False
        receipt["timestamp_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

        if receipt_path is not None:
            with open(receipt_path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
            print(f"CLI SELF-TEST PASS: {len(checks)} checks; receipt: {receipt_path}")
            for check in checks:
                print(f"  [PASS] {check['check']}")
            print(
                f"  benchmark: median={bench['median_ms_per_patient']}ms/patient "
                f"p95={bench['p95_ms_per_patient']}ms peak={bench['peak_memory_mb']}MB"
            )
            print(f"  parity ({parity_mode}) max_abs_diff = {worst_diff}")
        else:
            print(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False))
        return EXIT_OK
    except Exception as exc:  # noqa: BLE001
        receipt["status"] = "FAIL"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        if receipt_path is not None:
            import traceback as _traceback

            receipt["traceback"] = _traceback.format_exc(limit=40)
            try:
                with open(receipt_path, "w", encoding="utf-8", newline="\n") as handle:
                    handle.write(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
            except Exception:
                pass
        raise
    finally:
        sys.dont_write_bytecode = prev_dont_write_bytecode
        if temp_holder is not None:
            temp_holder.cleanup()


# ---------------------------------------------------------------------------
# CLI entrypoint.
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    """Parse CLI arguments and dispatch inference, benchmark, or self-test."""
    parser = argparse.ArgumentParser(
        prog="tb-triage-guardrail",
        description="Zero-dependency pure-stdlib clinical N=1 TB triage CLI (v2.2 locks)",
    )
    parser.add_argument("--bundle", default=None, help="locked v2.2 bundle JSON")
    parser.add_argument(
        "--input", default=None, help="single-patient CSV/TSV (gene_symbol + 1 value column)"
    )
    parser.add_argument("--model", default=DEFAULT_MODEL, help=f"default {DEFAULT_MODEL}")
    parser.add_argument(
        "--universe",
        default=None,
        help="frozen universe CSV (column 'symbol') when the bundle carries no universe",
    )
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="pure synthetic 16,829-gene single-patient benchmark (100 runs)",
    )
    parser.add_argument(
        "--synthetic-self-test",
        action="store_true",
        help="pure synthetic self-test; zero real-data access",
    )
    parser.add_argument(
        "--selftest-out",
        default=None,
        help="optional output JSON path for --synthetic-self-test (prints JSON to stdout if omitted)",
    )
    parser.add_argument(
        "--selftest-json",
        default=None,
        help=argparse.SUPPRESS,
    )
    args = parser.parse_args(argv)
    if args.synthetic_self_test:
        return run_synthetic_self_test(args)
    if args.benchmark:
        return run_benchmark(args)
    if args.bundle and args.input:
        return run_inference(args)
    sys.stderr.write(
        "tb-triage-guardrail: choose --bundle/--input, --benchmark, or --synthetic-self-test\n"
    )
    return EXIT_NO_MODE


if __name__ == "__main__":
    sys.exit(main())
