"""Pure v2.2 math and inference helpers; imports and functions read no files."""

from __future__ import annotations

import hashlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
import site
import sys
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit
from scipy.stats import rankdata


UNIVERSE_N = 16829
MIN_VALID_N = 13464
SAP_SHA256 = "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481"


class NotEstimable(ValueError):
    pass


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def install_synthetic_file_fence(output_path: Path, *, extra_sources: tuple[Path, ...] = ()) -> dict[str, Any]:
    project_root = Path(__file__).resolve().parents[1]
    allowed_source = {Path(__file__).resolve(), Path(__file__).with_name("10_v22_synthetic_gate.py").resolve()}
    allowed_source.add(Path(__file__).with_name("10_v22_synthetic_gate_run4.py").resolve())
    allowed_source.add(project_root / "protocol" / "PRE_REGISTERED_SAP_v2.2.md")
    allowed_source.update(project_root / "logs" / "v2.2" / name for name in (
        "synthetic_gate_results.json", "synthetic_gate_results_run1_failed.json",
        "synthetic_gate_results_run2.json", "synthetic_gate_results_run3.json",
        "synthetic_gate_results_run4_failed.json", "synthetic_gate_results_run4.json",
        "synthetic_gate_results_run9.json", "synthetic_gate_results_run5_failed.json",
        "synthetic_gate_results_run5_failed2.json", "synthetic_gate_results_run5_attempt3_failed.json",
        "synthetic_gate_results_run5.json", "synthetic_gate_results_run6_failed.json",
        "synthetic_gate_results_run6_initial.json"))
    allowed_source.update(Path(path).resolve() for path in extra_sources)
    runtime_roots = {Path(sys.base_prefix).resolve(), Path(site.getusersitepackages()).resolve(),
                     *(Path(path).resolve() for path in site.getsitepackages())}
    output_path = output_path.resolve()
    trace: dict[str, Any] = {"opened_paths": [], "denied_probes": []}
    forbidden = tuple(token.casefold() for token in ("E-MTAB-8290", "/data/", "/manifests/",
                                                     "/results/", "/logs/phase3a/", "gse", "gsm"))

    def validate(raw_path: Any, write: bool) -> None:
        path = Path(os.fsdecode(raw_path)).resolve()
        normalized = str(path).replace("\\", "/").casefold()
        marker = next((token for token in forbidden if token in normalized), None)
        if marker is not None:
            trace["denied_probes"].append({"path": str(raw_path), "marker": marker})
            raise PermissionError("synthetic runtime guard denied protected path")
        if path.is_relative_to(project_root):
            if write and path == output_path:
                trace["opened_paths"].append(str(path))
                return
            if not write and path in allowed_source:
                trace["opened_paths"].append(str(path))
                return
            if not write and path == output_path:
                raise PermissionError("synthetic runtime guard denied output read")
            trace["denied_probes"].append({"path": str(raw_path), "marker": "project_path_not_allowlisted"})
            raise PermissionError("synthetic runtime guard denied project path")
        if not write and any(path.is_relative_to(runtime) for runtime in runtime_roots):
            trace["opened_paths"].append(str(path))
            return
        trace["denied_probes"].append({"path": str(raw_path), "marker": "external_path_not_allowlisted"})
        raise PermissionError("synthetic runtime guard denied external path")

    def fence(event, args):
        if event == "open":
            if not args or isinstance(args[0], int):
                return
            flags = args[2] if len(args) > 2 and isinstance(args[2], int) else 0
            write = bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND))
            try:
                mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
                write = write or any(flag in mode for flag in ("w", "a", "x", "+"))
            except Exception:
                pass
            validate(args[0], write)
            return
        if event == "os.mkdir":
            path = Path(os.fsdecode(args[0])).resolve()
            if path != output_path.parent:
                raise PermissionError("synthetic runtime guard denied directory creation")
        if event == "os.mkdir":
            path = Path(os.fsdecode(args[0])).resolve()
            if path == output_path.parent:
                return
            raise PermissionError("synthetic runtime guard denied directory creation")
        if event in {"os.rmdir", "os.remove", "os.rename", "os.replace", "subprocess.Popen", "socket.connect"}:
            raise PermissionError("synthetic runtime guard denied mutation or network")

    sys.addaudithook(fence)
    return trace


def canonical_json(value: Any) -> bytes:
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n").encode("utf-8")


def sample_rank(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    raw = np.asarray(values, dtype=np.float64)
    if raw.ndim != 1:
        raise ValueError("single-sample encoder requires one dimension")
    mask = np.isfinite(raw)
    encoded = np.full(raw.shape, np.nan, dtype=np.float64)
    valid_n = int(mask.sum())
    if valid_n:
        encoded[mask] = (rankdata(raw[mask], method="average") - 0.5) / valid_n
    return encoded, mask


def meets_coverage(valid_n: int, universe_n: int = UNIVERSE_N) -> bool:
    if not (0 <= valid_n <= universe_n and universe_n > 0):
        raise ValueError("invalid integer coverage counts")
    return 5 * valid_n >= 4 * universe_n


def weighted_l2_objective_gradient(theta: np.ndarray, design: np.ndarray, labels: np.ndarray,
                                   weights: np.ndarray, c_value: float) -> tuple[float, np.ndarray]:
    x = np.asarray(design, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    t = np.asarray(theta, dtype=np.float64)
    if x.ndim != 2 or y.shape != (x.shape[0],) or w.shape != y.shape or t.shape != (x.shape[1] + 1,):
        raise ValueError("incompatible weighted logistic objective shapes")
    if not np.isfinite(x).all() or not np.isfinite(w).all() or np.any(w <= 0) or not np.isin(y, (0, 1)).all() or c_value <= 0:
        raise ValueError("invalid weighted logistic objective inputs")
    eta = t[0] + x @ t[1:]
    loss = float(np.sum(w * (np.logaddexp(0.0, eta) - y * eta)) + np.dot(t[1:], t[1:]) / (2.0 * c_value))
    residual = w * (expit(eta) - y)
    gradient = np.concatenate(([residual.sum()], x.T @ residual + t[1:] / c_value))
    return loss, gradient


@dataclass(frozen=True)
class LogisticFit:
    intercept: float
    coefficients: tuple[float, ...]
    converged: bool
    iterations: int
    objective: float


def fit_weighted_l2(design: np.ndarray, labels: np.ndarray, weights: np.ndarray, c_value: float,
                    initial: np.ndarray | None = None, *, tol: float = 1e-8) -> LogisticFit:
    x = np.asarray(design, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    start = np.zeros(x.shape[1] + 1, dtype=np.float64) if initial is None else np.asarray(initial, dtype=np.float64)

    def objective(theta):
        loss, gradient = weighted_l2_objective_gradient(theta, x, y, weights, c_value)
        return loss / weight_sum, gradient / weight_sum

    weight_sum = float(np.sum(weights))
    result = minimize(objective, start, method="L-BFGS-B", jac=True,
                      options={"maxiter": 2000, "ftol": 64 * np.finfo(float).eps, "gtol": tol, "maxls": 50})
    return LogisticFit(float(result.x[0]), tuple(float(v) for v in result.x[1:]),
                       bool(result.success and np.isfinite(result.fun)), int(result.nit), float(result.fun * weight_sum))


@dataclass(frozen=True)
class PlattFit:
    intercept: float
    slope: float
    converged: bool


def fit_platt(raw_logits: np.ndarray, labels: np.ndarray, weights: np.ndarray, lam: float = 1.0) -> PlattFit:
    z = np.asarray(raw_logits, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    if (z.ndim != 1 or z.shape != y.shape or z.shape != w.shape or not np.isfinite(z).all()
            or not np.isfinite(w).all() or np.any(w <= 0) or not np.isin(y, (0, 1)).all()):
        raise NotEstimable("invalid_platt_input")
    if np.unique(y).size != 2 or min(np.sum(y == 0), np.sum(y == 1)) < 10:
        raise NotEstimable("platt_class_count_below_10")
    if (np.ptp(z) == 0 or np.max(z[y == 1]) <= np.min(z[y == 0])
            or np.max(z[y == 0]) <= np.min(z[y == 1])):
        raise NotEstimable("platt_constant_or_separation")

    w = w / w.sum()

    def objective(ab):
        eta = ab[0] + ab[1] * z
        loss = -float(np.sum(w * (y * log_expit(eta) + (1.0 - y) * log_expit(-eta)))) + 0.5 * lam * ab[1] ** 2
        residual = w * (expit(eta) - y)
        grad = np.array([residual.sum(), np.dot(residual, z) + lam * ab[1]])
        return loss, grad

    result = minimize(objective, np.array([0.0, 1.0]), method="L-BFGS-B", jac=True,
                      options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-9})
    if not result.success:
        raise NotEstimable("platt_optimizer_nonconvergence")
    if not np.isfinite(result.x).all():
        raise NotEstimable("platt_nonfinite_estimate")
    if result.x[1] <= 0:
        raise NotEstimable("platt_nonpositive_slope")
    return PlattFit(float(result.x[0]), float(result.x[1]), True)


def combat_parametric_eb(values: np.ndarray, batch_ids: np.ndarray, *, tol: float = 1e-4,
                         max_iter: int = 100, min_batch: int = 5) -> tuple[np.ndarray, dict[str, Any]]:
    x = np.asarray(values, dtype=np.float64)
    batches = np.asarray(batch_ids)
    if x.ndim != 2 or batches.shape != (x.shape[0],) or not np.isfinite(x).all():
        raise NotEstimable("combat_input_shape_or_nonfinite")
    names = tuple(sorted(set(batches.tolist()), key=str))
    indices = [np.flatnonzero(batches == name) for name in names]
    n = len(batches)
    if len(names) < 2 or any(len(idx) < min_batch for idx in indices):
        raise NotEstimable("combat_batch_below_minimum")
    grand = np.vstack([x[idx].mean(axis=0) for idx in indices])
    sizes = np.asarray([len(idx) for idx in indices], dtype=np.float64)
    pooled_mean = np.average(grand, axis=0, weights=sizes)
    pooled_var = np.zeros(x.shape[1], dtype=np.float64)
    for idx, mean in zip(indices, grand, strict=True):
        pooled_var += np.sum((x[idx] - mean) ** 2, axis=0)
    pooled_var /= n
    if not np.isfinite(pooled_var).all() or np.any(pooled_var <= 0):
        raise NotEstimable("combat_invalid_pooled_variance")
    standard = (x - pooled_mean) / np.sqrt(pooled_var)
    gamma_hat = np.vstack([standard[idx].mean(axis=0) for idx in indices])
    delta_hat = np.vstack([standard[idx].var(axis=0, ddof=1) for idx in indices])
    if not np.isfinite(gamma_hat).all() or not np.isfinite(delta_hat).all() or np.any(delta_hat <= 0):
        raise NotEstimable("combat_invalid_initial_location_or_variance")
    gamma_bar = gamma_hat.mean(axis=1)
    tau2 = gamma_hat.var(axis=1, ddof=1)
    delta_mean = delta_hat.mean(axis=1)
    delta_var = delta_hat.var(axis=1, ddof=1)
    if (not np.isfinite(gamma_bar).all() or not np.isfinite(tau2).all() or np.any(tau2 <= 0)
            or not np.isfinite(delta_mean).all() or not np.isfinite(delta_var).all() or np.any(delta_var <= 0)):
        raise NotEstimable("combat_invalid_prior_moment")
    alpha = 2.0 + delta_mean ** 2 / delta_var
    beta = delta_mean * (alpha - 1.0)
    if not np.isfinite(alpha).all() or not np.isfinite(beta).all() or np.any(alpha <= 0) or np.any(beta <= 0):
        raise NotEstimable("combat_invalid_prior_parameter")
    gamma_star = gamma_hat.copy()
    delta_star = delta_hat.copy()
    for _iteration in range(1, max_iter + 1):
        old_gamma = gamma_star.copy()
        old_delta = delta_star.copy()
        for b, idx in enumerate(indices):
            sample_n = len(idx)
            gamma_star[b] = (tau2[b] * sample_n * gamma_hat[b] + delta_star[b] * gamma_bar[b]) / (
                tau2[b] * sample_n + delta_star[b]
            )
            residual_ss = np.sum((standard[idx] - gamma_star[b]) ** 2, axis=0)
            delta_star[b] = (0.5 * residual_ss + beta[b]) / (sample_n / 2.0 + alpha[b] - 1.0)
        if (not np.isfinite(gamma_star).all() or not np.isfinite(delta_star).all()
                or np.any(delta_star <= 0)):
            raise NotEstimable("combat_invalid_posterior_parameter")
        relative_gamma = np.abs(gamma_star - old_gamma) / np.maximum(np.abs(old_gamma), 1e-12)
        relative_delta = np.abs(delta_star - old_delta) / np.maximum(np.abs(old_delta), 1e-12)
        if max(float(relative_gamma.max()), float(relative_delta.max())) < tol:
            break
    else:
        raise NotEstimable("combat_failed_to_converge")
    corrected = np.empty_like(x)
    for b, idx in enumerate(indices):
        corrected[idx] = ((standard[idx] - gamma_star[b]) / np.sqrt(delta_star[b])) * np.sqrt(pooled_var) + pooled_mean
    validate_combat_parameters(gamma_hat, gamma_star, gamma_bar, delta_hat, delta_star, pooled_var,
                               np.r_[sizes, pooled_var])
    audit = {"batch_ids": names, "batch_n": tuple(int(len(i)) for i in indices), "iterations": _iteration,
             "gamma_hat": gamma_hat.copy(), "gamma_star": gamma_star.copy(), "gamma_bar": gamma_bar.copy(),
             "delta_hat": delta_hat.copy(), "delta_star": delta_star.copy(), "var_pooled": pooled_var.copy(),
             "converged": True}
    return corrected, audit


def validate_combat_parameters(gamma_hat: np.ndarray, gamma_star: np.ndarray, gamma_bar: np.ndarray,
                               delta_hat: np.ndarray, delta_star: np.ndarray, var_pooled: np.ndarray,
                               denominators: np.ndarray) -> None:
    for name, location in (("gamma_hat", gamma_hat), ("gamma_star", gamma_star), ("gamma_bar", gamma_bar)):
        if not np.isfinite(location).all():
            raise NotEstimable(f"combat_nonfinite_{name}")
    for name, scale in (("delta_hat", delta_hat), ("delta_star", delta_star), ("var_pooled", var_pooled)):
        if not np.isfinite(scale).all() or np.any(scale <= 0):
            raise NotEstimable(f"combat_nonpositive_or_nonfinite_{name}")
    if not np.isfinite(denominators).all() or np.any(denominators <= 0):
        raise NotEstimable("combat_nonpositive_or_nonfinite_denominator")


def frozen_stage_lock(selected_k: int, selected_c: float, calibrator: dict[str, float],
                      binary_policy: dict[str, Any], grey_policy: dict[str, Any]) -> tuple[dict[str, Any], bytes, str]:
    lock = {"K": int(selected_k), "C": float(selected_c), "platt": calibrator,
            "binary": binary_policy, "grey": grey_policy}
    blob = canonical_json(lock)
    return lock, blob, sha256_bytes(blob)


def validate_stage_b_lock(stage_a_blob: bytes, stage_a_sha: str, stage_b_blob: bytes) -> None:
    if sha256_bytes(stage_a_blob) != stage_a_sha or stage_b_blob != stage_a_blob:
        raise NotEstimable("combat_stage_a_calibration_or_policy_lock_changed")


def validate_stage_b_handoff(stage_a_blob: bytes, stage_a_sha: str, stage_b_lock: dict[str, Any], *,
                              audit_lock_complete: bool) -> None:
    if sha256_bytes(stage_a_blob) != stage_a_sha:
        raise NotEstimable("combat_stage_a_lock_hash_mismatch")
    if not audit_lock_complete:
        raise NotEstimable("combat_stage_b_lock_not_complete")
    frozen = {key: stage_b_lock.get(key) for key in ("K", "C", "platt", "binary", "grey")}
    if canonical_json(frozen) != stage_a_blob:
        raise NotEstimable("combat_stage_a_frozen_recipe_or_policy_changed")


def frozen_calibration_policy_bytes(calibrator: dict[str, Any], binary_policy: dict[str, Any],
                                    grey_policy: dict[str, Any]) -> bytes:
    return canonical_json({"platt": calibrator, "binary": binary_policy, "grey": grey_policy})


def validate_stage_b_reuse(stage_a_bytes: bytes, stage_a_sha: str, stage_b_bytes: bytes) -> None:
    if sha256_bytes(stage_a_bytes) != stage_a_sha or stage_b_bytes != stage_a_bytes:
        raise NotEstimable("combat_stage_a_calibration_or_policy_lock_changed")


RANK_K_GRID = (20, 50, 100, 200)
L2_C_GRID = (0.01, 0.05, 0.1, 0.5, 1.0, 5.0)


def equal_study_weights(studies: np.ndarray) -> np.ndarray:
    _, inverse, counts = np.unique(studies, return_inverse=True, return_counts=True)
    return len(studies) / (len(counts) * counts[inverse])


def screen_complete_features(values, labels, studies, gene_ids, selected_k):
    """Use within-study AUC effects; prioritize direction consistency, then HGNC ties."""
    complete = np.flatnonzero(np.isfinite(values).all(axis=0))
    if len(complete) < selected_k:
        raise NotEstimable("screen_fewer_than_K_complete_genes")
    effects = []
    for study in np.unique(studies):
        take = studies == study
        positive = labels[take] == 1
        n_positive = int(positive.sum())
        n_negative = len(positive) - n_positive
        if not n_positive or not n_negative:
            raise NotEstimable("screen_single_class_training_study")
        ranks = rankdata(values[take][:, complete], axis=0)
        auc = (ranks[positive].sum(axis=0) - n_positive * (n_positive + 1) / 2) / (n_positive * n_negative)
        effects.append(2 * auc - 1)
    effects = np.stack(effects)
    consistent = np.all(effects > 0, axis=0) | np.all(effects < 0, axis=0)
    priority = np.where(consistent, np.mean(np.abs(effects), axis=0), np.abs(effects.mean(axis=0)))
    order = sorted(range(len(complete)), key=lambda j: (not consistent[j], -priority[j], gene_ids[complete[j]]))
    return complete[order[:selected_k]]


def fit_screened_l2(values, labels, studies, gene_ids, selected_k, selected_c):
    selected = screen_complete_features(values, labels, studies, gene_ids, selected_k)
    design = values[:, selected]
    weights = equal_study_weights(studies)
    means = np.average(design, axis=0, weights=weights)
    fitted = fit_weighted_l2(design - means, labels, weights, selected_c)
    if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
        raise NotEstimable("screened_l2_nonconvergence_or_nonfinite")
    return {"kind": "values", "features": selected.tolist(), "genes": [gene_ids[j] for j in selected],
            "intercept": fitted.intercept, "coefficients": list(fitted.coefficients), "means": means.tolist()}


def derive_locked_policies(probabilities, labels, studies):
    """Fit the SAP binary and empirical-grey policies; nonfinite rows remain A."""
    probabilities = np.asarray(probabilities, dtype=float)
    labels = np.asarray(labels)
    studies = np.asarray(studies)
    if (probabilities.ndim != 1 or labels.shape != probabilities.shape or studies.shape != labels.shape
            or not np.isin(labels, (0, 1)).all()):
        raise NotEstimable("invalid_policy_input")
    strata = [studies == study for study in np.unique(studies)]
    positives = labels == 1
    scoreable = np.isfinite(probabilities)
    sizes = [int(take.sum()) for take in strata]
    cases = [int((take & positives).sum()) for take in strata]
    controls = [size - case for size, case in zip(sizes, cases, strict=True)]
    if not sizes or not all(cases) or not all(controls) or not scoreable.any():
        raise NotEstimable("policy_missing_class_or_scoreable_oof")
    if np.any((probabilities[scoreable] < 0) | (probabilities[scoreable] > 1)):
        raise NotEstimable("invalid_policy_probability")

    def equal_source_counts(mask, denominators):
        multiple = math.lcm(*denominators)
        numerator = sum(int((mask & take).sum()) * (multiple // denominator)
                        for take, denominator in zip(strata, denominators, strict=True))
        return numerator, multiple * len(strata)

    scores = np.unique(probabilities[scoreable])
    thresholds = np.unique(np.r_[0., scores, np.minimum(1., np.nextafter(scores, np.inf)), 1.])
    binary_rows = []
    for cut in thresholds:
        low = scoreable & (probabilities < cut)
        tb_low, tb_den = equal_source_counts(low & positives, cases)
        od_low, od_den = equal_source_counts(low & ~positives, controls)
        binary_rows.append((tb_den - tb_low, od_low, float(cut)))
    feasible = [row for row in binary_rows if 10 * row[0] >= 9 * tb_den]
    sens, spec, cut = (min(feasible, key=lambda row: (-row[1], row[2])) if feasible else
                       min(binary_rows, key=lambda row: (-row[0], -row[1], row[2])))
    binary = {"threshold": cut, "status": "feasible" if feasible else "infeasible_sensitivity_constraint",
              "sensitivity": sens / tb_den, "specificity": spec / od_den, "candidates": len(binary_rows)}

    prevalence, total_den = equal_source_counts(positives, sizes)
    lower, higher = {}, {}
    for point in range(5, 96):
        low = scoreable & (probabilities <= point / 100)
        high = scoreable & (probabilities >= point / 100)
        lower[point] = (equal_source_counts(low, sizes)[0], equal_source_counts(low & positives, cases)[0],
                        equal_source_counts(low & ~positives, controls)[0])
        higher[point] = (equal_source_counts(high, sizes)[0], equal_source_counts(high & positives, sizes)[0])
    sens_rows, cap_rows, ppv_rows = [], [], []
    for low_cut, (n_low, tb_low, spec) in lower.items():
        if 10 * (tb_den - tb_low) < 9 * tb_den:
            continue
        for high_cut in range(low_cut + 1, 96):
            n_high, n_high_tb = higher[high_cut]
            abstain = total_den - n_low - n_high
            row = (spec, abstain, high_cut - low_cut, low_cut, high_cut)
            sens_rows.append(row)
            if 100 * abstain <= 35 * total_den:
                cap_rows.append(row)
                if n_high and n_high_tb * total_den >= prevalence * n_high:
                    ppv_rows.append(row)
    if ppv_rows:
        selected = min(ppv_rows, key=lambda row: (-row[0], *row[1:]))
        fallback = None
    elif sens_rows:
        selected = min(sens_rows, key=lambda row: (row[1], -row[0], *row[2:]))
        fallback = "sensitivity_only"
    else:
        selected = None
        fallback = "all_refer"
    grey = {"cuts": None if selected is None else [selected[3] / 100, selected[4] / 100],
            "status": "feasible" if fallback is None else "infeasible_fallback_not_primary_success",
            "fallback": fallback, "sens_floor_failed": not sens_rows, "abstain_cap_failed": not cap_rows,
            "ppv_floor_failed": not ppv_rows, "candidates": 91 * 90 // 2,
            "sensitivity_feasible_n": len(sens_rows), "cap_feasible_n": len(cap_rows),
            "ppv_feasible_n": len(ppv_rows)}
    return binary, grey


def lock_oof_probability_map(raw_logits, labels, studies, *, use_platt):
    logits = np.asarray(raw_logits, dtype=float)
    labels, studies = np.asarray(labels), np.asarray(studies)
    valid = np.isfinite(logits)
    calibrator = None
    probabilities = np.full(logits.shape, np.nan)
    if use_platt:
        if np.unique(studies[valid]).size != np.unique(studies).size:
            raise NotEstimable("platt_missing_scoreable_study")
        fit = fit_platt(logits[valid], labels[valid], equal_study_weights(studies[valid]))
        calibrator = {"intercept": fit.intercept, "slope": fit.slope, "penalty_lambda": 1.0, "status": "estimable"}
        probabilities[valid] = expit(fit.intercept + fit.slope * logits[valid])
    else:
        probabilities[valid] = expit(logits[valid])
    probabilities = np.clip(probabilities, 1e-6, 1 - 1e-6)
    binary, grey = derive_locked_policies(probabilities, labels, studies)
    return calibrator, binary, grey, probabilities


class GuardedHeldoutLabels:
    """Lazy label access; an unopened label loader is released only by a sealed audit lock."""

    def __init__(self, loader):
        self._loader = loader
        self._labels = None
        self._audit_lock_sha = None
        self.denied_reads = 0
        self.allowed_reads = 0

    def read(self):
        if self._audit_lock_sha is None:
            self.denied_reads += 1
            raise PermissionError("combat_heldout_labels_locked")
        if self._labels is None:
            self._labels = np.array(self._loader(), copy=True)
            self._labels.setflags(write=False)
        self.allowed_reads += 1
        return self._labels

    def __getitem__(self, key):
        return self.read()[key]

    def __iter__(self):
        return iter(self.read())

    def __len__(self):
        return len(self.read())

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self.read(), dtype=dtype, copy=copy)

    def _release_after_seal(self, stage_a_blob, stage_a_sha, audit_blob, audit_sha):
        if self._audit_lock_sha is not None:
            raise PermissionError("combat_heldout_guard_already_released")
        if sha256_bytes(audit_blob) != audit_sha:
            raise NotEstimable("combat_stage_b_lock_hash_mismatch")
        audit = json.loads(audit_blob)
        validate_stage_b_handoff(stage_a_blob, stage_a_sha, audit, audit_lock_complete=audit["stage_b_lock_complete"])
        if audit["stage_a_sha256"] != stage_a_sha:
            raise NotEstimable("combat_stage_a_lock_hash_mismatch")
        self._audit_lock_sha = audit_sha


def _combat_common(values, studies):
    columns = np.flatnonzero(np.isfinite(values).all(axis=0))
    if columns.size < 2:
        raise NotEstimable("combat_insufficient_common_genes")
    corrected, audit = combat_parametric_eb(values[:, columns], studies)
    return columns, corrected, audit


def _combat_choose_recipe(values, labels, studies, gene_ids, usable):
    sources = np.unique(studies)
    candidates, audit = [], []
    for selected_k in RANK_K_GRID:
        for selected_c in L2_C_GRID:
            oof = np.full(labels.shape, np.nan)
            screens = {}
            record = {"K": selected_k, "C": selected_c}
            try:
                for source in sources:
                    train = usable & (studies != source)
                    validation = usable & (studies == source)
                    fit = fit_screened_l2(values[train], labels[train], studies[train], gene_ids, selected_k, selected_c)
                    screens[str(source)] = fit["genes"]
                    oof[validation] = fit["intercept"] + (values[validation][:, fit["features"]] - fit["means"]) @ fit["coefficients"]
            except NotEstimable as exc:
                record.update(status="not_estimable", reason=str(exc))
            else:
                record.update(status="estimable", scoreable_n=int(np.isfinite(oof).sum()), screens=screens)
                candidates.append((record, oof))
            audit.append(record)
    if not candidates:
        raise NotEstimable("combat_no_feasible_selection_candidate")
    common = np.logical_and.reduce([np.isfinite(oof) for _, oof in candidates])
    for source in sources:
        if np.unique(labels[common & (studies == source)]).size != 2:
            raise NotEstimable("combat_selection_common_oof_single_class")
    for record, oof in candidates:
        clipped = np.clip(expit(oof[common]), 1e-6, 1 - 1e-6)
        loss = np.where(labels[common] == 1, -np.log(clipped), -np.log1p(-clipped))
        record["loss"] = float(np.average(loss, weights=equal_study_weights(studies[common])))
    best_loss = min(record["loss"] for record, _ in candidates)
    selected, oof = min((row for row in candidates if row[0]["loss"] - best_loss <= 1e-12),
                        key=lambda row: (row[0]["K"], row[0]["C"]))
    return selected, oof, audit


def run_combat_two_stage(train_values, train_labels, train_studies, gene_ids, *, heldout_study,
                         load_heldout_predictors, heldout_labels: GuardedHeldoutLabels):
    """Development-only audit. Load held-out predictors after A, and labels only after B is sealed."""
    train_values = np.asarray(train_values, dtype=float)
    train_labels, train_studies = np.asarray(train_labels), np.asarray(train_studies)
    gene_ids = tuple(gene_ids)
    if (train_values.ndim != 2 or train_values.shape != (len(train_labels), len(gene_ids))
            or train_studies.shape != train_labels.shape or train_labels.ndim != 1
            or len(set(gene_ids)) != len(gene_ids) or np.unique(train_studies).size != 2
            or heldout_study in train_studies or not np.isin(train_labels, (0, 1)).all()):
        raise NotEstimable("invalid_combat_development_fold")
    usable = 5 * np.isfinite(train_values).sum(axis=1) >= 4 * len(gene_ids)
    genes_a, corrected_a, report_a = _combat_common(train_values, train_studies)
    selected, selection_oof, candidates = _combat_choose_recipe(corrected_a, train_labels, train_studies,
                                                                tuple(gene_ids[j] for j in genes_a), usable)
    policy_oof = np.full(train_labels.shape, np.nan)
    replay_folds = []
    for source in np.unique(train_studies):
        fit_rows = usable & (train_studies != source)
        validation_rows = usable & (train_studies == source)
        fit = fit_screened_l2(corrected_a[fit_rows], train_labels[fit_rows], train_studies[fit_rows],
                              tuple(gene_ids[j] for j in genes_a), selected["K"], selected["C"])
        policy_oof[validation_rows] = (fit["intercept"] +
                                       (corrected_a[validation_rows][:, fit["features"]] - fit["means"])
                                       @ fit["coefficients"])
        replay_folds.append({"validation_study": str(source), "fit_row_n": int(fit_rows.sum()),
                             "validation_row_n": int(validation_rows.sum()),
                             "selected_feature_sha256": sha256_bytes(canonical_json(fit["genes"]))})
    platt, binary, grey, oof_prob = lock_oof_probability_map(policy_oof, train_labels, train_studies, use_platt=True)
    _, stage_a_blob, stage_a_sha = frozen_stage_lock(selected["K"], selected["C"], platt, binary, grey)

    outer = np.asarray(load_heldout_predictors(), dtype=float)
    if outer.ndim != 2 or outer.shape[1] != len(gene_ids):
        raise NotEstimable("invalid_combat_heldout_predictor_shape")
    n_train = len(train_labels)
    genes_b, corrected_b, report_b = _combat_common(np.concatenate((train_values, outer)),
                                                      np.r_[train_studies, np.repeat(heldout_study, len(outer))])
    refit = fit_screened_l2(corrected_b[:n_train][usable], train_labels[usable], train_studies[usable],
                           tuple(gene_ids[j] for j in genes_b), selected["K"], selected["C"])
    stage_b = {**json.loads(stage_a_blob), "base": refit, "stage_a_sha256": stage_a_sha,
               "stage_b_lock_complete": True, "scope": "transductive_development_audit_not_deployable",
               "common_feature_sha256": sha256_bytes(canonical_json([gene_ids[j] for j in genes_b]))}
    stage_b_blob = canonical_json(stage_b)
    stage_b_sha = sha256_bytes(stage_b_blob)
    reads_before = heldout_labels.allowed_reads
    heldout_labels._release_after_seal(stage_a_blob, stage_a_sha, stage_b_blob, stage_b_sha)
    labels = heldout_labels.read()
    if labels.shape != (len(outer),) or not np.isin(labels, (0, 1)).all():
        raise NotEstimable("invalid_combat_heldout_labels")
    outer_usable = 5 * np.isfinite(outer).sum(axis=1) >= 4 * len(gene_ids)
    logits = np.full(len(outer), np.nan)
    logits[outer_usable] = (refit["intercept"] + (corrected_b[n_train:][outer_usable][:, refit["features"]]
                                                  - refit["means"]) @ refit["coefficients"])
    probabilities = np.clip(expit(platt["intercept"] + platt["slope"] * logits), 1e-6, 1 - 1e-6)
    cuts = (-1., 0.) if grey["cuts"] is None else grey["cuts"]
    actions = [action_from_probability(prob, binary["threshold"], cuts) for prob in probabilities]
    return {"stage_a_bytes": stage_a_blob, "stage_a_sha256": stage_a_sha, "stage_b_bytes": stage_b_blob,
            "stage_b_sha256": stage_b_sha, "stage_a_combat": report_a, "stage_b_combat": report_b,
            "selection_candidates": candidates, "selection_oof_logits": selection_oof,
            "calibration_policy_oof_logits": policy_oof, "selection_oof_source": "grid_search_inner_two_source_oof",
            "calibration_policy_oof_source": "independent_frozen_K_C_inner_two_source_replay",
            "selection_oof_sha256": sha256_bytes(canonical_json(selection_oof.tolist())),
            "calibration_policy_oof_sha256": sha256_bytes(canonical_json(policy_oof.tolist())),
            "replay_executed": True, "replay_fold_count": len(replay_folds), "replay_folds": replay_folds,
            "calibration_policy_input_sha256": sha256_bytes(canonical_json(policy_oof.tolist())),
            "selected_oof_probabilities": oof_prob,
            "stage_a_common_genes": [gene_ids[j] for j in genes_a],
            "stage_b_common_genes": [gene_ids[j] for j in genes_b], "heldout_labels": labels,
            "heldout_logits": logits, "heldout_probabilities": probabilities, "heldout_actions": actions,
            "heldout_label_reads_before_seal": reads_before, "heldout_label_reads_after_seal": heldout_labels.allowed_reads}


def ranking_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels)
    if (s.ndim != 1 or s.size == 0 or s.shape != y.shape or not np.isfinite(s).all()
            or set(np.unique(y)) != {0, 1}):
        raise NotEstimable("auroc_single_class_or_invalid_denominator")
    return float((rankdata(s, method="average")[y == 1].sum() - np.sum(y == 1) * (np.sum(y == 1) + 1) / 2)
                 / (np.sum(y == 1) * np.sum(y == 0)))


def average_precision_tie_blocks(scores: np.ndarray, labels: np.ndarray) -> float:
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=np.int8)
    if (s.ndim != 1 or s.shape != y.shape or not np.isfinite(s).all()
            or not np.isin(y, (0, 1)).all() or not s.size):
        raise NotEstimable("average_precision_no_positive_or_invalid_denominator")
    if not np.any(y == 1):
        raise NotEstimable("average_precision_no_positive_or_invalid_denominator")
    if np.all(y == 1):
        return 1.0
    order = np.argsort(-s, kind="mergesort")
    sorted_scores, sorted_y = s[order], y[order]
    block_end = np.r_[np.flatnonzero(sorted_scores[1:] != sorted_scores[:-1]) + 1, len(s)]
    cumulative_tp = np.cumsum(sorted_y)[block_end - 1]
    cumulative_fp = block_end - cumulative_tp
    precision = cumulative_tp / (cumulative_tp + cumulative_fp)
    recall_increment = np.diff(np.r_[0.0, cumulative_tp / np.sum(y)])
    return float(np.sum(recall_increment * precision))


def brier_score(probabilities: np.ndarray, labels: np.ndarray) -> float:
    p = np.asarray(probabilities, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    if p.ndim != 1 or p.shape != y.shape or p.size == 0 or not np.isfinite(p).all() or not np.isin(y, (0, 1)).all():
        raise NotEstimable("brier_invalid_denominator")
    return float(np.mean((p - y) ** 2))


def ece_10(probabilities: np.ndarray, labels: np.ndarray) -> float:
    p = np.asarray(probabilities, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    if p.ndim != 1 or p.shape != y.shape or p.size == 0 or not np.isfinite(p).all():
        raise NotEstimable("ece_invalid_denominator")
    total = 0.0
    for index in range(10):
        selected = (p >= index / 10.0) & ((p < (index + 1) / 10.0) if index < 9 else (p <= 1.0))
        if selected.any():
            total += selected.mean() * abs(float(p[selected].mean() - y[selected].mean()))
    return float(total)


def calibration_slope_citl(probabilities: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
    p = np.asarray(probabilities, dtype=np.float64)
    y = np.asarray(labels, dtype=np.float64)
    if (p.ndim != 1 or p.shape != y.shape or not np.isfinite(p).all() or not np.isin(y, (0, 1)).all()
            or min(np.sum(y == 0), np.sum(y == 1)) < 10):
        raise NotEstimable("calibration_class_count_or_single_class")
    clipped = np.clip(p, 1e-6, 1.0 - 1e-6)
    logits = np.log(clipped) - np.log1p(-clipped)
    if not np.isfinite(logits).all() or np.ptp(logits) == 0:
        raise NotEstimable("calibration_constant_probability")
    if np.max(logits[y == 1]) <= np.min(logits[y == 0]) or np.max(logits[y == 0]) <= np.min(logits[y == 1]):
        raise NotEstimable("calibration_separation")

    design = np.column_stack((np.ones(len(y), dtype=np.float64), logits))
    coefficients = np.zeros(2, dtype=np.float64)
    converged = False
    for _ in range(100):
        linear = design @ coefficients
        fitted = expit(linear)
        gradient = design.T @ (fitted - y)
        if np.linalg.norm(gradient, ord=np.inf) < 1e-9:
            converged = True
            break
        curvature = fitted * (1.0 - fitted)
        hessian = (design.T * curvature) @ design
        if not np.isfinite(hessian).all() or np.linalg.det(hessian) <= 1e-18:
            raise NotEstimable("calibration_slope_singular_or_separated")
        step = np.linalg.solve(hessian, gradient)
        objective = float(np.sum(np.logaddexp(0.0, linear) - y * linear))
        directional = float(np.dot(gradient, step))
        fraction = 1.0
        for _line_search in range(60):
            candidate = coefficients - fraction * step
            candidate_linear = design @ candidate
            candidate_objective = float(np.sum(np.logaddexp(0.0, candidate_linear) - y * candidate_linear))
            if np.isfinite(candidate_objective) and candidate_objective <= objective - 1e-4 * fraction * directional:
                coefficients = candidate
                break
            fraction *= 0.5
        else:
            raise NotEstimable("calibration_slope_linesearch_failed")
    if not converged:
        linear = design @ coefficients
        if np.linalg.norm(design.T @ (expit(linear) - y), ord=np.inf) >= 1e-8:
            raise NotEstimable("calibration_slope_nonconvergence_or_separation")

    target_events = float(y.sum())
    if not 0 < target_events < len(y):
        raise NotEstimable("calibration_citl_single_class")
    low, high = -60.0, 60.0
    for _ in range(160):
        intercept = (low + high) / 2.0
        predicted = float(expit(intercept + logits).sum())
        if predicted < target_events:
            low = intercept
        else:
            high = intercept
    citl = (low + high) / 2.0
    if not math.isfinite(citl):
        raise NotEstimable("calibration_citl_nonfinite")
    return float(coefficients[1]), float(citl)


def action_from_probability(probability: float | None, binary_cut: float,
                            grey_cuts: tuple[float, float]) -> tuple[str, str]:
    if probability is None or not math.isfinite(probability):
        return "A", "A"
    low, high = grey_cuts
    if probability >= binary_cut:
        binary = "H"
    else:
        binary = "L"
    if probability <= low:
        grey = "L"
    elif probability >= high:
        grey = "H"
    else:
        grey = "A"
    return binary, grey


def fixed_action_dca(labels: np.ndarray, actions: np.ndarray, pt: float,
                     grey_cost: float | None = None) -> tuple[float, float]:
    y = np.asarray(labels, dtype=np.int8)
    a = np.asarray(actions)
    if y.ndim != 1 or a.shape != y.shape or y.size == 0 or not np.isin(y, (0, 1)).all():
        raise NotEstimable("dca_invalid_denominator")
    if not 0.0 < pt < 1.0 or not set(np.unique(a)) <= {"H", "A", "L"}:
        raise ValueError("invalid DCA threshold/action")
    referred = a != "L"
    tp, fp = int(np.sum(referred & (y == 1))), int(np.sum(referred & (y == 0)))
    ratio = pt / (1.0 - pt)
    prevalence = float(y.mean())
    nb_policy = tp / len(y) - fp / len(y) * ratio
    nb_all = prevalence - (1.0 - prevalence) * ratio
    net_reduction = 100.0 * (nb_policy - nb_all) / ratio
    if grey_cost is not None:
        if not 0.0 <= grey_cost <= 1.0:
            raise ValueError("invalid hypothetical grey action weight")
        tp_eff = np.sum((y == 1) & (a == "H")) + grey_cost * np.sum((y == 1) & (a == "A"))
        fp_eff = np.sum((y == 0) & (a == "H")) + grey_cost * np.sum((y == 0) & (a == "A"))
        nb_policy = tp_eff / len(y) - fp_eff / len(y) * ratio
        net_reduction = 100.0 * (nb_policy - nb_all) / ratio
    return float(nb_policy), float(net_reduction)


SUPPRESSION = "<5 (suppressed_privacy_and_anti_reconstruction)"


def suppress_linear_counts(cell_keys: tuple[str, ...], counts: tuple[int, ...],
                           equations: tuple[tuple[tuple[int, float], ...], ...],
                           threshold: int = 5) -> tuple[dict[str, object], set[str]]:
    """Suppress primary small cells and complements across every published margin equation."""
    if len(cell_keys) != len(counts) or len(set(cell_keys)) != len(cell_keys) or not cell_keys:
        raise ValueError("invalid aggregate-cell keys")
    if threshold < 1 or any(not isinstance(count, int) or count < 0 for count in counts):
        raise ValueError("invalid aggregate counts or threshold")
    constraints = []
    for equation in equations:
        terms = tuple(dict(equation).items())
        indices = tuple(index for index, coefficient in terms if coefficient != 0)
        if (len(indices) < 2 or any(index < 0 or index >= len(counts) for index in indices)
                or any(not np.isfinite(coefficient) for _, coefficient in terms)):
            raise ValueError("invalid margin equation")
        constraints.append(indices)
    masked = {index for index, count in enumerate(counts) if count < threshold}
    while True:
        previous = len(masked)
        for equation in constraints:
            if masked.intersection(equation):
                masked.update(equation)
        if len(masked) == previous:
            break
    output = {key: (SUPPRESSION if index in masked else counts[index])
              for index, key in enumerate(cell_keys)}
    return output, {cell_keys[index] for index in masked}


def suppress_crosstab(counts: np.ndarray, threshold: int = 5) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, object]:
    """Publish a 2-D table only when all row/column/grand margins are disclosure-safe."""
    values = np.asarray(counts, dtype=np.int64)
    if values.ndim != 2 or values.size == 0 or np.any(values < 0) or threshold < 1:
        raise ValueError("invalid small-cell table")
    row_count, column_count = values.shape
    equations: list[tuple[int, ...]] = []
    for row in range(row_count):
        cells = tuple(range(row * column_count, (row + 1) * column_count))
        equations.append(((row_count * column_count + row, 1.0),
                          *((index, -1.0) for index in cells)))
    for column in range(column_count):
        cells = tuple(row * column_count + column for row in range(row_count))
        equations.append(((row_count * column_count + row_count + column, 1.0),
                          *((index, -1.0) for index in cells)))
    grand_index = row_count * column_count + row_count + column_count
    equations.append(((grand_index, 1.0), *((row_count * column_count + row, -1.0)
                                             for row in range(row_count))))
    equations.append(((grand_index, 1.0), *((row_count * column_count + row_count + column, -1.0)
                                             for column in range(column_count))))
    flat_cells = tuple(int(value) for value in values.ravel())
    row_margins = tuple(int(value) for value in values.sum(axis=1))
    column_margins = tuple(int(value) for value in values.sum(axis=0))
    all_counts = (*flat_cells, *row_margins, *column_margins, int(values.sum()))
    keys = tuple([*(f"cell_{index}" for index in range(values.size)),
                  *(f"row_total_{index}" for index in range(row_count)),
                  *(f"column_total_{index}" for index in range(column_count)), "grand_total"])
    output, hidden = suppress_linear_counts(keys, all_counts, tuple(equations), threshold)
    mask = np.array([keys[index] in hidden for index in range(values.size)], dtype=bool).reshape(values.shape)
    redacted = values.astype(object)
    redacted[mask] = SUPPRESSION
    row_totals = np.array([output[f"row_total_{index}"] for index in range(row_count)], dtype=object)
    column_totals = np.array([output[f"column_total_{index}"] for index in range(column_count)], dtype=object)
    return redacted, mask, row_totals, column_totals, output["grand_total"]


def validate_sweeney_library(values: np.ndarray, row_symbols: list[str],
                             unique_targets: dict[str, int | tuple[int, ...] | list[int]], *,
                             expected_rows: tuple[str, ...]) -> None:
    x = np.asarray(values, dtype=np.float64)
    if x.ndim != 2 or not all(x.shape) or not np.isfinite(x).all() or np.any(x < 0):
        raise NotEstimable("bridge_negative_nonfinite_or_nonpositive_library")
    with np.errstate(over="ignore"):
        totals = x.sum(axis=0)
    if not np.isfinite(totals).all() or np.any(totals <= 0):
        raise NotEstimable("bridge_negative_nonfinite_or_nonpositive_library")
    if (len(row_symbols) != x.shape[0] or len(set(row_symbols)) != len(row_symbols)
            or tuple(row_symbols) != expected_rows or any(not symbol.strip() for symbol in row_symbols)):
        raise NotEstimable("bridge_incomplete_or_ambiguous_assay_rows")
    required = ("GBP5", "DUSP3", "KLF2")
    for gene in required:
        target = unique_targets.get(gene)
        if isinstance(target, (tuple, list)):
            if len(target) != 1:
                raise NotEstimable(f"bridge_missing_or_ambiguous_target_{gene}")
            target = target[0]
        if not isinstance(target, int) or not 0 <= target < len(row_symbols) or row_symbols[target] != gene:
            raise NotEstimable(f"bridge_missing_or_ambiguous_target_{gene}")
        if row_symbols.count(gene) != 1:
            raise NotEstimable(f"bridge_missing_or_ambiguous_target_{gene}")


@dataclass(frozen=True)
class N1Prediction:
    rank: tuple[float, ...]
    mask: tuple[bool, ...]
    raw_logit: float | None
    probability: float | None
    binary_action: str
    grey_action: str
    reason: str


def n1_predict(values: np.ndarray, selected: tuple[int, ...], coefficients: tuple[float, ...],
               intercept: float, means: tuple[float, ...], *, platt: tuple[float, float] | None,
               binary_cut: float, grey_cuts: tuple[float, float], minimum_universe_n: int = 0,
               universe_n: int | None = None) -> N1Prediction:
    raw = np.asarray(values, dtype=np.float64)
    if raw.ndim != 1:
        raise ValueError("N=1 predictor rejects multi-column input")
    ranks, mask = sample_rank(raw)
    m = int(mask.sum())
    if universe_n is not None and not meets_coverage(m, universe_n):
        return N1Prediction(tuple(ranks), tuple(mask), None, None, "A", "A", "ABSTAIN_LOW_UNIVERSE_COVERAGE")
    observed = [j for j, feature in enumerate(selected) if mask[feature]]
    if len(observed) / len(selected) < 0.8:
        return N1Prediction(tuple(ranks), tuple(mask), None, None, "A", "A", "ABSTAIN_LOW_FEATURE_COVERAGE")
    beta = np.asarray(coefficients, dtype=np.float64)
    center = np.asarray(means, dtype=np.float64)
    if beta.shape != center.shape or beta.shape != (len(selected),):
        raise ValueError("invalid locked feature dimensions")
    observed_weight = float(np.sum(np.abs(beta[observed])))
    if len(observed) < len(selected) and observed_weight == 0:
        return N1Prediction(tuple(ranks), tuple(mask), None, None, "A", "A", "ABSTAIN_ZERO_OBSERVED_WEIGHT")
    multiplier = float(np.sum(np.abs(beta)) / observed_weight) if len(observed) < len(selected) else 1.0
    logit = float(intercept + multiplier * np.sum(beta[observed] * (ranks[np.asarray(selected)[observed]] - center[observed])))
    if platt is None:
        probability = float(expit(logit))
    else:
        probability = float(expit(platt[0] + platt[1] * logit))
    probability = min(max(probability, 1e-6), 1.0 - 1e-6)
    binary, grey = action_from_probability(probability, binary_cut, grey_cuts)
    return N1Prediction(tuple(ranks), tuple(mask), logit, probability, binary, grey, "SCORED")


def locked_child_bytes(**params: Any) -> bytes:
    return canonical_json(params)


CHILDREN = ("SS-Rank-L2-Platt", "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt",
            "Sweeney3-GeneSet-DevRefit-v2", "Ablation-TrainZScore-L2")


def build_oof_child_lock(model_id, *, fit_base, raw_oof_logits, labels, studies):
    """Bind a named child to its fitted base and its own calibration/OOF policies."""
    if model_id not in CHILDREN:
        raise ValueError("unknown_inductive_child")
    try:
        base = fit_base()
    except NotEstimable as exc:
        reason, failure_stage = str(exc), "base_fit"
    else:
        try:
            platt, binary, grey, _ = lock_oof_probability_map(raw_oof_logits, labels, studies,
                                                              use_platt=model_id != CHILDREN[1])
        except NotEstimable as exc:
            reason, failure_stage = str(exc), "calibration_or_policy"
        else:
            return {"model_id": model_id, "status": "estimable", "reason_code": "", "base": base,
                    "platt": platt, "binary": binary, "grey": grey}
    return {"model_id": model_id, "status": "not_estimable", "reason_code": reason,
            "failure_stage": failure_stage, "base": None, "platt": None, "binary": None, "grey": None}


def seal_inductive_bundle(development_n, children):
    if development_n not in (974, 770) or tuple(child["model_id"] for child in children) != CHILDREN:
        raise ValueError("invalid_inductive_bundle_identity_or_order")
    child_records = [{"model_id": child["model_id"], "sha256": sha256_bytes(canonical_json(child)),
                      "lock": child} for child in children]
    return canonical_json({"development_n": development_n, "children": child_records,
                           "blocks_e3_gate": development_n == 974 and children[0]["status"] != "estimable"})


def map_column(values, groups, assay_n):
    column = np.asarray(values, dtype=np.float64)
    if column.ndim != 1:
        raise ValueError("N=1 predictor rejects multi-column input")
    if column.shape != (assay_n,):
        raise ValueError("single-column mapping requires the locked assay length")
    mapped_indices = []
    for indices in groups:
        normalized = tuple(int(index) for index in indices)
        if (len(set(normalized)) != len(normalized)
                or any(index < 0 or index >= assay_n for index in normalized)):
            raise ValueError("invalid or ambiguous gene mapping")
        mapped_indices.extend(normalized)
    if len(set(mapped_indices)) != len(mapped_indices):
        raise ValueError("ambiguous probe-to-gene mapping")
    mapped = np.full(len(groups), np.nan)
    for gene_index, probe_indices in enumerate(groups):
        if probe_indices:
            observed = column[np.asarray(probe_indices, dtype=int)]
            finite = observed[np.isfinite(observed)]
            if finite.size:
                mapped[gene_index] = np.median(finite)
    return mapped


def locked_logit(values, base, *, coverage_minimum=0.8):
    if base["kind"] == "pairs":
        pairs = np.asarray(base["pairs"], dtype=int)
        paired = values[pairs]
        valid = np.isfinite(paired).all(axis=1)
        if int(valid.sum()) / len(pairs) < coverage_minimum:
            return None, None, "ABSTAIN_LOW_FEATURE_COVERAGE"
        left, right = paired[valid].T
        score = float(np.mean((left > right) + 0.5 * (left == right)))
        clipped = float(np.clip(score, 1e-6, 1 - 1e-6))
        return float(np.log(clipped) - np.log1p(-clipped)), score, "SCORED"
    selected = np.asarray(base["features"], dtype=int)
    data = values[selected]
    mask = np.isfinite(data)
    if int(mask.sum()) / len(selected) < coverage_minimum:
        return None, None, "ABSTAIN_LOW_FEATURE_COVERAGE"
    beta = np.asarray(base["coefficients"], dtype=float)
    means = np.asarray(base["means"], dtype=float)
    if base["kind"] == "train_z":
        data[mask] = ((data[mask] - np.asarray(base["scale_means"])[mask])
                      / np.asarray(base["scales"])[mask])
    observed_weight = float(np.abs(beta[mask]).sum())
    if not mask.all() and observed_weight == 0:
        return None, None, "ABSTAIN_ZERO_OBSERVED_WEIGHT"
    scale = 1.0 if mask.all() else float(np.abs(beta).sum()) / observed_weight
    logit = float(base["intercept"] + scale * np.dot(beta[mask], data[mask] - means[mask]))
    if not math.isfinite(logit):
        return None, None, "ABSTAIN_NONFINITE_LOGIT"
    return logit, logit, "SCORED"


def score_child(values, child, *, groups=None, assay_n=None):
    column = map_column(values, groups, assay_n) if groups is not None else np.asarray(values, dtype=np.float64)
    if column.ndim != 1:
        raise ValueError("single-sample score requires one column")
    rank, mask = sample_rank(column)
    base = child.get("base")
    if child["status"] != "estimable":
        reason = child.get("reason_code", "child_not_estimable")
        return rank, mask, None, None, None, "A", "A", f"ABSTAIN_CHILD_NOT_ESTIMABLE:{reason}"
    if not meets_coverage(int(mask.sum()), len(mask)):
        return rank, mask, None, None, None, "A", "A", "ABSTAIN_LOW_UNIVERSE_COVERAGE"
    representation = rank if base["kind"] in ("rank", "pairs") else column
    logit, order, reason = locked_logit(representation, base)
    if logit is None:
        return rank, mask, None, None, None, "A", "A", reason
    platt = child["platt"]
    probability = float(np.clip(expit(logit if platt is None else platt["intercept"] + platt["slope"] * logit),
                                1e-6, 1 - 1e-6))
    grey_cuts = child["grey"]["cuts"]
    binary, grey = action_from_probability(probability, child["binary"]["threshold"],
                                           (-1.0, 0.0) if grey_cuts is None else grey_cuts)
    return rank, mask, logit, order, probability, binary, grey, reason


def score_batch(columns, child, *, groups=None, assay_n=None):
    matrix = np.asarray(columns, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError("batch input must be features by samples")
    return [score_child(matrix[:, index], child, groups=groups, assay_n=assay_n)
            for index in range(matrix.shape[1])]

