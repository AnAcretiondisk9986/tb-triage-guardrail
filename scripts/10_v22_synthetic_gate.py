"""Step-1 v2.2 synthetic-only preflight. Does not import real-data loaders."""

from __future__ import annotations

import json
import hashlib
import math
import os
from pathlib import Path
import platform
import sys
import importlib.util
import warnings
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.linear_model._linear_loss import LinearModelLoss
from sklearn._loss.loss import HalfBinomialLoss
from threadpoolctl import threadpool_limits

import phase3_v22_core as v22_core
from phase3_v22_core import (
    MIN_VALID_N,
    CHILDREN,
    SAP_SHA256,
    SUPPRESSION,
    UNIVERSE_N,
    NotEstimable,
    action_from_probability,
    average_precision_tie_blocks,
    brier_score,
    build_oof_child_lock,
    canonical_json,
    calibration_slope_citl,
    combat_parametric_eb,
    ece_10,
    fit_platt,
    fit_weighted_l2,
    fit_screened_l2,
    fixed_action_dca,
    install_synthetic_file_fence,
    GuardedHeldoutLabels,
    map_column,
    meets_coverage,
    n1_predict,
    ranking_auc,
    run_combat_two_stage,
    sample_rank,
    score_batch,
    score_child,
    seal_inductive_bundle,
    sha256_bytes,
    suppress_crosstab,
    suppress_linear_counts,
    validate_stage_b_handoff,
    validate_sweeney_library,
    validate_stage_b_reuse,
    validate_combat_parameters,
    weighted_l2_objective_gradient,
)


ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parents[1]))
OUT = ROOT / "logs" / "v2.2" / "synthetic_gate_results_run6.json"
TESTS: list[dict[str, object]] = []
AUDIT_OPENED_PATHS: list[str] = []
AUDIT_DENIED_PATHS: list[str] = []
CORE_MODULES = ("scripts/phase3_v22_core.py", "scripts/10_v22_synthetic_gate.py")


def check(test_id, function):
    try:
        result = function()
        if result is False:
            raise AssertionError("test function returned false")
        TESTS.append({"id": test_id, "status": "PASS", "details": result if result is not None else "assertions passed"})
    except Exception as exc:
        TESTS.append({"id": test_id, "status": "FAIL", "details": f"{type(exc).__name__}: {exc}"})


def require_error(exception_type, operation, expected):
    try:
        operation()
    except exception_type as error:
        assert str(error) == expected, (str(error), expected)
        return str(error)
    raise AssertionError(f"expected {exception_type.__name__}: {expected}")


def count_status(value, target):
    if isinstance(value, dict):
        return int(value.get("status") == target) + sum(count_status(item, target) for item in value.values())
    if isinstance(value, (tuple, list)):
        return sum(count_status(item, target) for item in value)
    return 0


def objective_gradient_test():
    x = np.array([[-2.0, 0.5], [-0.3, 1.1], [0.7, -1.4], [2.2, 0.4], [0.2, 0.9]], dtype=np.float64)
    y = np.array([0, 0, 1, 1, 1], dtype=np.float64)
    w = np.array([1.5, 1.5, 0.5, 0.5, 1.0], dtype=np.float64)
    c_value = 0.37
    theta = np.array([-0.23, 0.51, -0.81], dtype=np.float64)
    direct_loss, direct_grad = weighted_l2_objective_gradient(theta, x, y, w, c_value)
    reference_objective = LinearModelLoss(HalfBinomialLoss(), fit_intercept=True)
    library_loss, library_gradient = reference_objective.loss_gradient(
        np.r_[theta[1:], theta[0]], x, y, sample_weight=w, l2_reg_strength=1 / (c_value * w.sum()))
    assert abs(direct_loss - library_loss * w.sum()) <= 1e-12
    assert np.max(np.abs(direct_grad - np.r_[library_gradient[-1], library_gradient[:-1]] * w.sum())) <= 1e-12
    expected_loss = float(np.sum(w * (np.logaddexp(0.0, theta[0] + x @ theta[1:])
                                      - y * (theta[0] + x @ theta[1:])))
                          + np.dot(theta[1:], theta[1:]) / (2.0 * c_value))
    assert abs(direct_loss - expected_loss) <= 1e-12
    epsilon = 1e-6
    finite = np.empty_like(theta)
    for j in range(len(theta)):
        delta = np.zeros_like(theta)
        delta[j] = epsilon
        plus = weighted_l2_objective_gradient(theta + delta, x, y, w, c_value)[0]
        minus = weighted_l2_objective_gradient(theta - delta, x, y, w, c_value)[0]
        finite[j] = (plus - minus) / (2 * epsilon)
    assert np.max(np.abs(finite - direct_grad)) < 2e-8
    with threadpool_limits(limits=1):
        reference = LogisticRegression(C=c_value, solver="lbfgs", fit_intercept=True,
                                       max_iter=2000, tol=1e-12, random_state=20261203).fit(x, y, sample_weight=w)
    ref_theta = np.concatenate((reference.intercept_, reference.coef_.ravel()))
    ref_loss, ref_grad = weighted_l2_objective_gradient(ref_theta, x, y, w, c_value)
    assert np.max(np.abs(ref_grad)) < 2e-6
    assert ref_loss < direct_loss
    custom = fit_weighted_l2(x, y, w, c_value, tol=1e-12)
    custom_theta = np.r_[custom.intercept, custom.coefficients]
    custom_loss, custom_grad = weighted_l2_objective_gradient(custom_theta, x, y, w, c_value)
    assert custom.converged and abs(custom_loss - ref_loss) < 2e-7
    assert np.max(np.abs(custom_grad)) < 2e-6
    assert np.max(np.abs(custom_theta - ref_theta)) <= 1e-8
    mean = np.average(x, axis=0, weights=w)
    centered_intercept = theta[0] + np.dot(theta[1:], mean)
    assert np.max(np.abs(theta[0] + x @ theta[1:]
                          - (centered_intercept + (x - mean) @ theta[1:]))) < 1e-12
    return {"sum_loss": direct_loss, "finite_difference_gradient_max_abs": float(np.max(np.abs(finite - direct_grad))),
            "sklearn_probe_objective_diff": abs(direct_loss - library_loss * w.sum()),
            "optimum_coefficient_diff": float(np.max(np.abs(custom_theta - ref_theta))),
            "custom_fit_gradient_max_abs": float(np.max(np.abs(custom_grad)))}


def combat_math_and_stage_test():
    rng = np.random.default_rng(20261203)
    batches = np.repeat(np.array(["A", "B", "C"]), 12)
    means = {"A": -2.0, "B": 0.0, "C": 2.0}
    rows = []
    for name in ("A", "B", "C"):
        for _ in range(12):
            rows.append(means[name] + rng.normal(size=12))
    x = np.asarray(rows, dtype=np.float64)
    corrected, audit = combat_parametric_eb(x, batches)
    assert corrected.shape == x.shape and np.isfinite(corrected).all() and audit["converged"]
    assert np.isfinite(audit["gamma_hat"]).all() and np.isfinite(audit["gamma_star"]).all()
    assert np.isfinite(audit["gamma_bar"]).all()
    assert np.min(audit["gamma_hat"]) < 0 and np.max(audit["gamma_hat"]) > 0
    assert np.min(audit["gamma_star"]) < 0 and np.max(audit["gamma_star"]) > 0
    validate_combat_parameters(np.array([-1.0, 0.0, 1.0]), np.array([0.0, -0.5, 0.5]),
                               np.array([0.0, 1.0, -1.0]), np.ones(3), np.ones(3), np.ones(3), np.ones(2))
    for invalid in (np.array([0.0, -1.0]), np.array([np.nan, 1.0])):
        try:
            validate_combat_parameters(np.array([-1.0]), np.array([0.0]), np.array([1.0]),
                                       invalid, np.ones(1), np.ones(1), np.ones(1))
            raise AssertionError("invalid Combat scale passed")
        except NotEstimable:
            pass
    try:
        validate_combat_parameters(np.array([np.inf]), np.array([0.0]), np.array([1.0]),
                                   np.ones(1), np.ones(1), np.ones(1), np.ones(1))
        raise AssertionError("nonfinite signed location passed")
    except NotEstimable:
        pass
    for name in ("delta_hat", "delta_star", "var_pooled"):
        value = audit[name]
        assert np.isfinite(value).all() and np.all(value > 0)
    sample_n, gene_n = 80, 210
    ids = tuple(f"SYN_{index:03d}" for index in range(gene_n))
    train_studies = np.repeat(["mock_A", "mock_B"], sample_n)
    labels = np.tile(np.arange(sample_n) % 2, 2)
    outer_labels = np.arange(sample_n) % 2
    synthetic_batches = []
    for batch_index, outcomes in enumerate((*np.split(labels, 2), outer_labels)):
        matrix = rng.normal(size=(sample_n, gene_n)) * rng.uniform(.75, 1.25, gene_n)
        matrix += rng.normal(loc=batch_index - 1, scale=.35, size=gene_n)
        matrix[:, -28:] += (outcomes[:, None] - .5) * .72
        synthetic_batches.append(matrix)
    synthetic_batches[2][0, -1] = np.nan
    events = []
    handoff = {}
    real_freeze = v22_core.frozen_stage_lock
    real_fit_screened_l2 = v22_core.fit_screened_l2
    replay_calls = []

    def track_freeze(*args):
        lock, blob, digest = real_freeze(*args)
        assert not events
        assert sha256_bytes(blob) == digest
        events.append("stage_a_sealed")
        return lock, blob, digest

    def track_screened_l2(*args, **kwargs):
        replay_calls.append({"rows": int(len(args[0])), "selected_K": int(args[4]), "selected_C": float(args[5])})
        return real_fit_screened_l2(*args, **kwargs)

    def load_outer_labels():
        assert events == ["stage_a_sealed", "heldout_predictors_loaded", "stage_b_validated"]
        events.append("heldout_labels_loaded")
        return outer_labels

    guard = GuardedHeldoutLabels(load_outer_labels)
    guard_reason = "combat_heldout_labels_locked"
    guard_probe = {name: require_error(PermissionError, operation, guard_reason) for name, operation in (
        ("read", guard.read), ("index", lambda: guard[0]), ("array_conversion", lambda: np.asarray(guard)),
        ("iterate", lambda: iter(guard)), ("length", lambda: len(guard)))}

    def load_outer_predictors():
        assert events == ["stage_a_sealed"] and guard.allowed_reads == 0
        guard_probe["during_stage_b"] = require_error(PermissionError, guard.read, guard_reason)
        events.append("heldout_predictors_loaded")
        return synthetic_batches[2]

    def track_handoff(blob, digest, lock, *, audit_lock_complete):
        assert events == ["stage_a_sealed", "heldout_predictors_loaded"] and guard.allowed_reads == 0
        validate_stage_b_handoff(blob, digest, lock, audit_lock_complete=audit_lock_complete)
        handoff.update(lock)
        events.append("stage_b_validated")

    with (patch.object(v22_core, "frozen_stage_lock", side_effect=track_freeze),
          patch.object(v22_core, "fit_screened_l2", side_effect=track_screened_l2),
          patch.object(v22_core, "validate_stage_b_handoff", side_effect=track_handoff), threadpool_limits(limits=1)):
        result = run_combat_two_stage(np.concatenate(synthetic_batches[:2]), labels, train_studies, ids,
                                      heldout_study="mock_C", load_heldout_predictors=load_outer_predictors,
                                      heldout_labels=guard)
    stage_a, stage_a_hash = result["stage_a_bytes"], result["stage_a_sha256"]
    stage_a_lock = json.loads(stage_a)
    stage_b = json.loads(result["stage_b_bytes"])
    assert stage_b == handoff and sha256_bytes(result["stage_b_bytes"]) == result["stage_b_sha256"]
    validate_stage_b_reuse(stage_a, stage_a_hash, canonical_json({key: stage_b[key] for key in stage_a_lock}))
    assert result["stage_a_combat"]["batch_ids"] == ("mock_A", "mock_B")
    assert result["stage_b_combat"]["batch_ids"] == ("mock_A", "mock_B", "mock_C")
    assert result["stage_a_common_genes"] == list(ids) and result["stage_b_common_genes"] == list(ids[:-1])
    assert len(stage_b["base"]["genes"]) == stage_a_lock["K"]
    assert stage_b["base"]["genes"] != list(ids[:stage_a_lock["K"]])
    assert any(gene in ids[-28:-1] for gene in stage_b["base"]["genes"])
    candidates = result["selection_candidates"]
    assert len(candidates) == 24
    feasible = [candidate for candidate in candidates if candidate["status"] == "estimable"]
    min_loss = min(candidate["loss"] for candidate in feasible)
    assert (stage_a_lock["K"], stage_a_lock["C"]) == min(
        (candidate["K"], candidate["C"]) for candidate in feasible if candidate["loss"] - min_loss <= 1e-12)
    binary, grey = stage_a_lock["binary"], stage_a_lock["grey"]
    prob = result["selected_oof_probabilities"]
    selection_oof = result["selection_oof_logits"]
    policy_oof = result["calibration_policy_oof_logits"]
    assert result["replay_executed"] is True and result["replay_fold_count"] == 2
    assert len(result["replay_folds"]) == 2 and len(replay_calls) == 51
    assert result["selection_oof_source"] == "grid_search_inner_two_source_oof"
    assert result["calibration_policy_oof_source"] == "independent_frozen_K_C_inner_two_source_replay"
    assert result["selection_oof_sha256"] == sha256_bytes(canonical_json(selection_oof.tolist()))
    assert result["calibration_policy_oof_sha256"] == sha256_bytes(canonical_json(policy_oof.tolist()))
    assert np.array_equal(selection_oof, policy_oof, equal_nan=True)
    assert np.isfinite(policy_oof).all()
    assert result["selection_oof_sha256"] == result["calibration_policy_oof_sha256"]
    assert result["calibration_policy_input_sha256"] == result["calibration_policy_oof_sha256"]
    assert np.isfinite(prob).all() and stage_a_lock["platt"]["slope"] > 0
    cuts = np.unique(np.r_[0., prob, np.nextafter(prob, np.inf), 1.])
    reference_binary = min((-int(np.sum((prob < cut) & (labels == 0))), cut) for cut in cuts
                           if 10 * int(np.sum((prob < cut) & (labels == 1))) <= int(labels.sum()))
    assert binary["threshold"] == reference_binary[1] and binary["status"] == "feasible"
    reference_grey = []
    for low in range(5, 96):
        low_mask = prob <= low / 100
        if 10 * int(np.sum(low_mask & (labels == 1))) > int(labels.sum()):
            continue
        for high in range(low + 1, 96):
            high_mask = prob >= high / 100
            high_n = int(high_mask.sum())
            abstain = len(prob) - int(low_mask.sum()) - high_n
            if 100 * abstain <= 35 * len(prob) and high_n and 2 * (labels[high_mask] == 1).sum() >= high_n:
                reference_grey.append((-int(np.sum(low_mask & (labels == 0))), abstain, high - low, low, high))
    assert reference_grey and grey["status"] == "feasible"
    assert grey["cuts"] == [cut / 100 for cut in min(reference_grey)[3:]]
    assert result["heldout_label_reads_before_seal"] == 0 and result["heldout_label_reads_after_seal"] == 1
    assert len(guard_probe) == guard.denied_reads
    assert np.array_equal(result["heldout_labels"], outer_labels) and np.isfinite(result["heldout_logits"]).all()
    binary_table = {action: [sum(row[0] == action and label == cls
                                 for row, label in zip(result["heldout_actions"], outer_labels.tolist(), strict=True))
                             for cls in (0, 1)] for action in ("H", "A", "L")}
    assert sum(sum(counts) for counts in binary_table.values()) == sample_n
    tamper_values = {"K": stage_b["K"] + 1, "C": stage_b["C"] * 2,
                     "platt": {**stage_b["platt"], "slope": stage_b["platt"]["slope"] + .1},
                     "binary": {**binary, "threshold": np.nextafter(binary["threshold"], np.inf)},
                     "grey": {**grey, "status": "tampered"}}
    tamper_results = {name: {"status": "PASS", "refusal": require_error(NotEstimable, lambda:
                       validate_stage_b_handoff(stage_a, stage_a_hash, {**stage_b, name: value}, audit_lock_complete=True),
                       "combat_stage_a_frozen_recipe_or_policy_changed")} for name, value in tamper_values.items()}
    require_error(NotEstimable, lambda: validate_stage_b_handoff(stage_a, stage_a_hash, stage_b,
                                                                 audit_lock_complete=False), "combat_stage_b_lock_not_complete")
    require_error(NotEstimable, lambda: validate_stage_b_reuse(stage_a, "0" * 64, stage_a),
                  "combat_stage_a_calibration_or_policy_lock_changed")
    require_error(NotEstimable, lambda: combat_parametric_eb(x[:8], np.repeat(["A", "B"], 4)),
                  "combat_batch_below_minimum")
    assert combat_parametric_eb.__code__.co_argcount == 2
    return {"train_only_and_joint_transform": "PASS", "events": events,
            "stage_a_selected_K_C": [stage_a_lock["K"], stage_a_lock["C"]],
            "stage_a_candidate_n": len(candidates), "stage_a_feasible_candidate_n": len(feasible),
            "stage_a_full_lock_sha256": stage_a_hash, "stage_a_full_lock": stage_a_lock,
            "stage_a_oof_sha256": sha256_bytes(canonical_json(prob.tolist())),
            "selection_oof_source": result["selection_oof_source"],
            "calibration_policy_oof_source": result["calibration_policy_oof_source"],
            "selection_oof_sha256": result["selection_oof_sha256"],
            "calibration_policy_oof_sha256": result["calibration_policy_oof_sha256"],
            "calibration_policy_input_sha256": result["calibration_policy_input_sha256"],
            "replay_executed": result["replay_executed"], "replay_fold_count": result["replay_fold_count"],
            "replay_folds": result["replay_folds"],
            "stage_b_audit_lock_sha256": result["stage_b_sha256"], "stage_b_full_lock_handoff": "byte_exact_PASS",
            "stage_a_common_gene_n": len(ids), "stage_b_common_gene_n": len(ids) - 1,
            "stage_b_rescreen_genes": stage_b["base"]["genes"], "heldout_label_guard_probes": guard_probe,
            "heldout_label_reads_before_stage_b_complete": result["heldout_label_reads_before_seal"],
            "heldout_label_reads_after_complete": result["heldout_label_reads_after_seal"],
            "heldout_eval_n": sample_n, "heldout_binary_3x2_od_tb": binary_table,
            "tamper_refusals": tamper_results, "iterations": audit["iterations"],
            "gamma_hat_min_max": [float(audit["gamma_hat"].min()), float(audit["gamma_hat"].max())],
            "gamma_star_min_max": [float(audit["gamma_star"].min()), float(audit["gamma_star"].max())],
            "labels_in_combat_api": False}


def coverage_test():
    actual = np.zeros(UNIVERSE_N, dtype=bool)
    actual[:MIN_VALID_N - 1] = True
    assert not meets_coverage(int(actual.sum()))
    actual[MIN_VALID_N - 1] = True
    assert meets_coverage(int(actual.sum())) and int(actual.sum()) == MIN_VALID_N
    assert (5 * 13463 < 4 * 16829) and (5 * 13464 >= 4 * 16829)
    assert not meets_coverage(79, 100) and meets_coverage(80, 100)
    ranks, mask = sample_rank(np.r_[np.zeros(5), np.nan])
    assert np.isnan(ranks[-1]) and not mask[-1] and np.all(np.isfinite(ranks[:-1]))
    return {"universe_n": UNIVERSE_N, "minimum": MIN_VALID_N, "13463": "abstain", "13464": "pass",
            "synthetic_100": {"79": "abstain", "80": "pass"}}


def statistical_formula_test():
    scores = np.array([-2.0, -1.0, -1.0, 0.0, 1.5, 1.5, 2.0, 2.0])
    y = np.array([0, 0, 1, 0, 1, 0, 1, 1])
    auc = ranking_auc(scores, y)
    ap = average_precision_tie_blocks(scores, y)
    blocks = {}
    for score, label in zip(scores, y, strict=True):
        blocks.setdefault(float(score), []).append(int(label))
    cum_tp = cum_fp = 0
    ap_direct = 0.0
    prior_recall = 0.0
    for score in sorted(blocks, reverse=True):
        block = blocks[score]
        cum_tp += sum(block)
        cum_fp += len(block) - sum(block)
        recall = cum_tp / int(y.sum())
        precision = cum_tp / (cum_tp + cum_fp)
        ap_direct += (recall - prior_recall) * precision
        prior_recall = recall
    assert abs(ap - ap_direct) < 1e-12 and 0 <= auc <= 1
    assert average_precision_tie_blocks(np.array([0.0, 0.0, 2.0, 2.0]), np.array([0, 1, 0, 1])) == 0.5
    p = np.array([0.02, 0.12, 0.28, 0.52, 0.77, 0.97, 0.3, 0.8])
    assert abs(brier_score(p, y) - np.mean((p - y) ** 2)) < 1e-15
    assert 0 <= ece_10(p, y) <= 1
    calibration_z = np.repeat([-math.log(3) - 0.4, math.log(3) - 0.4], 20)
    calibration_p = 1.0 / (1.0 + np.exp(-calibration_z))
    calibration_y = np.repeat([0, 1, 0, 1], [15, 5, 5, 15])
    slope, citl = calibration_slope_citl(calibration_p, calibration_y)
    assert abs(slope - 1.0) <= 1e-9 and abs(citl - 0.4) <= 1e-12
    assert fit_platt(calibration_z, calibration_y, np.ones(len(calibration_y))).slope > 0
    perfect_platt_y = np.tile(np.array([0, 1], dtype=np.int8), 12)
    shared_platt_logits = np.tile(np.array([-.8, -.2, .3, 1.]), 6)
    shared_platt_studies = np.repeat(["fit_A", "fit_B"], 12)
    shared_base = {"kind": "rank", "features": [0, 1], "coefficients": [.25, -.15],
                   "means": [.4, .6], "intercept": -.05}
    raw_shared = shared_platt_logits.copy()
    platt_optimizer_calls = []
    real_minimize = v22_core.minimize

    def forced_platt_nonconvergence(function, initial, **kwargs):
        platt_optimizer_calls.append("called")
        return SimpleNamespace(success=False, x=np.asarray(initial), fun=1.0)

    shared_base_fit_hashes = []

    def fitted_shared_base():
        shared_base_fit_hashes.append(sha256_bytes(canonical_json(shared_base)))
        return shared_base

    with patch.object(v22_core, "minimize", side_effect=forced_platt_nonconvergence):
        failed_platt = build_oof_child_lock("SS-Rank-L2-Platt", fit_base=fitted_shared_base,
                                            raw_oof_logits=shared_platt_logits, labels=perfect_platt_y,
                                            studies=shared_platt_studies)
    assert platt_optimizer_calls == ["called"]
    assert failed_platt["status"] == "not_estimable"
    assert failed_platt["reason_code"] == "platt_optimizer_nonconvergence"
    assert failed_platt["failure_stage"] == "calibration_or_policy"
    failed_platt_blob = canonical_json(failed_platt)
    failed_platt_sha = sha256_bytes(failed_platt_blob)
    restored_failed_platt = json.loads(failed_platt_blob)
    assert canonical_json(restored_failed_platt) == failed_platt_blob
    refused = score_child(np.linspace(-1., 1., 10), restored_failed_platt)
    refused_again = score_child(np.linspace(-1., 1., 10), restored_failed_platt)
    assert refused[7] == "ABSTAIN_CHILD_NOT_ESTIMABLE:platt_optimizer_nonconvergence"
    assert refused[2:] == refused_again[2:]
    raw_shared_child = build_oof_child_lock("SS-Rank-L2-Raw", fit_base=fitted_shared_base,
                                            raw_oof_logits=raw_shared, labels=perfect_platt_y,
                                            studies=shared_platt_studies)
    assert raw_shared_child["status"] == "estimable" and raw_shared_child["platt"] is None
    assert raw_shared_child["base"] == shared_base
    assert shared_base_fit_hashes == [sha256_bytes(canonical_json(shared_base))] * 2
    assert np.array_equal(raw_shared, shared_platt_logits)
    assert failed_platt["failure_stage"] == "calibration_or_policy"
    success_children = [raw_shared_child]
    for model_id in CHILDREN[2:]:
        def base_for_model(model_id=model_id):
            if model_id == CHILDREN[2]:
                return {"kind": "pairs", "pairs": [[0, 1], [2, 3], [4, 5], [6, 7], [8, 9]]}
            feature_order = [0, 1, 2] if model_id == CHILDREN[3] else [0, 1, 2, 3, 4]
            base = {"kind": "rank" if model_id == CHILDREN[3] else "train_z", "features": feature_order,
                    "coefficients": [.2] * len(feature_order), "means": [0.] * len(feature_order), "intercept": .1}
            if base["kind"] == "train_z":
                base.update(scale_means=[0.] * len(feature_order), scales=[1.] * len(feature_order))
            return base
        success_children.append(build_oof_child_lock(model_id, fit_base=base_for_model,
                                                     raw_oof_logits=shared_platt_logits, labels=perfect_platt_y,
                                                     studies=shared_platt_studies))
    failed_primary_bundle = [failed_platt, *success_children]
    failed_primary_bytes = seal_inductive_bundle(974, failed_primary_bundle)
    failed_primary = json.loads(failed_primary_bytes)
    assert failed_primary["blocks_e3_gate"] is True
    boundary_results = {}
    for case_name, pp, yy, expected in (
            ("all_positive", np.linspace(0.1, 0.9, 20), np.ones(20, dtype=int), {"ap": 1.0, "auc": "not_estimable"}),
            ("all_negative", np.linspace(0.1, 0.9, 20), np.zeros(20, dtype=int), {"ap": "not_estimable", "auc": "not_estimable"}),
            ("empty", np.array([], dtype=float), np.array([], dtype=int), {"ap": "not_estimable", "auc": "not_estimable"}),
            ("constant_probability", np.full(20, 0.5), np.r_[np.zeros(10, dtype=int), np.ones(10, dtype=int)], None),
            ("separated", np.linspace(0.1, 0.9, 20), np.r_[np.ones(10, dtype=int), np.zeros(10, dtype=int)], None)):
        if expected is None:
            try:
                calibration_slope_citl(pp, yy)
                raise AssertionError("single-class, constant or separated calibration was estimable")
            except NotEstimable:
                boundary_results[case_name] = "not_estimable"
            continue
        if expected["ap"] == "not_estimable":
            ap_result = require_error(NotEstimable, lambda: average_precision_tie_blocks(pp, yy),
                                      "average_precision_no_positive_or_invalid_denominator")
        else:
            ap_result = average_precision_tie_blocks(pp, yy)
            assert ap_result == expected["ap"]
        if expected["auc"] == "not_estimable":
            auc_result = require_error(NotEstimable, lambda: ranking_auc(pp, yy),
                                       "auroc_single_class_or_invalid_denominator")
        else:
            auc_result = ranking_auc(pp, yy)
        boundary_results[case_name] = {"ap": ap_result if isinstance(ap_result, str) else float(ap_result),
                                       "auc": auc_result if isinstance(auc_result, str) else float(auc_result)}
    labels = np.array([1, 0, 1, 0, 1, 0], dtype=int)
    action = np.array(["H", "H", "A", "A", "L", "L"])
    pt = 0.2
    nb, reduction = fixed_action_dca(labels, action, pt)
    tp, fp = 2, 2
    ratio = pt / (1.0 - pt)
    nb_expected = tp / 6.0 - fp / 6.0 * ratio
    nb_all = 0.5 - 0.5 * ratio
    assert abs(nb - nb_expected) < 1e-14
    assert abs(reduction - 100.0 * (nb_expected - nb_all) / ratio) < 1e-12
    nb_grey, reduction_grey = fixed_action_dca(labels, action, pt, grey_cost=0.5)
    tp_eff, fp_eff = 1.5, 1.5
    nb_grey_expected = tp_eff / 6.0 - fp_eff / 6.0 * ratio
    assert abs(nb_grey - nb_grey_expected) < 1e-12 and math.isfinite(reduction_grey)
    try:
        ranking_auc(np.array([0.2, 0.3]), np.array([1, 1]))
        raise AssertionError("single-class AUROC was estimable")
    except NotEstimable:
        pass
    return {"auroc_unclipped": auc, "ap_tie_blocks": ap, "ap_auroc_boundary_cases": boundary_results,
            "fit_platt_success_false": {"reason_code": failed_platt["reason_code"], "sha256": failed_platt_sha,
                                        "raw_independent_status": raw_shared_child["status"],
                                        "raw_oof_unchanged": bool(np.array_equal(raw_shared, shared_platt_logits)),
                                        "shared_base_fit_calls": len(shared_base_fit_hashes),
                                        "shared_base_sha256": shared_base_fit_hashes[0],
                                        "blocks_e3_gate": failed_primary["blocks_e3_gate"]},
            "brier": brier_score(p, y),
            "ece_10": ece_10(p, y), "calibration_slope": slope, "citl": citl,
            "fixed_action_nb": nb, "fixed_action_net_reduction": reduction}


def bridge_guard_test():
    expected = ("GBP5", "DUSP3", "KLF2", "OTHER")
    rows = list(expected)
    good = np.array([[0, 2, 1], [3, 1, 2], [5, 4, 3], [1, 3, 0]], dtype=np.float64)
    valid_targets = {"GBP5": 0, "DUSP3": 1, "KLF2": 2}
    validate_sweeney_library(good, rows, valid_targets, expected_rows=expected)
    cases = {"missing_other_row": (good[:-1], rows[:-1], valid_targets),
             "missing_target": (good, rows, {"GBP5": 0, "DUSP3": 1}),
             "ambiguous_target": (good, rows, {**valid_targets, "GBP5": [0, 1]}),
             "duplicated_row": (good, rows[:-1] + ["KLF2"], valid_targets),
             "wrong_row": (good, rows, {**valid_targets, "GBP5": 1}),
             "negative_total": (-good, rows, valid_targets)}
    for name, value in (("negative_value", -1), ("nan", np.nan), ("inf", np.inf)):
        altered = good.copy()
        altered[0, 0] = value
        cases[name] = (altered, rows, valid_targets)
    zero = good.copy()
    zero[:, 0] = 0
    cases["zero_total"] = (zero, rows, valid_targets)
    for name, (values, symbols, targets) in cases.items():
        try:
            validate_sweeney_library(values, symbols, targets, expected_rows=expected)
            raise AssertionError(f"invalid bridge input passed: {name}")
        except NotEstimable:
            pass
    return {"valid_fixture": "PASS", "refusals": list(cases)}


def small_cell_test():
    source = np.array([[1, 9], [6, 8]], dtype=np.int64)
    output, mask, row_totals, col_totals, grand_total = suppress_crosstab(source)
    assert mask[0, 0] and mask[0, 1] and mask[1, 0] and mask[1, 1]
    assert output[0, 0] == SUPPRESSION and output[0, 1] == SUPPRESSION and row_totals[0] == SUPPRESSION
    assert col_totals[0] == SUPPRESSION and col_totals[1] == SUPPRESSION and grand_total == SUPPRESSION
    source2 = np.array([[1, 8, 20], [10, 14, 18]], dtype=np.int64)
    output2, mask2, rows2, cols2, grand2 = suppress_crosstab(source2)
    assert mask2[0, 0] and mask2[0, 2] and output2[0, 0] == SUPPRESSION
    assert np.all(rows2.astype(str)[np.any(mask2, axis=1)] == SUPPRESSION)
    assert np.all(cols2.astype(str)[np.any(mask2, axis=0)] == SUPPRESSION)
    assert grand2 == SUPPRESSION
    cells = ("overall", "hiv_positive", "hiv_negative", "unknown")
    counts = (40, 20, 19, 1)
    equations = (((0, 1.0), (1, -1.0), (2, -1.0), (3, -1.0)),)
    public, hidden = suppress_linear_counts(cells, counts, equations)
    assert {"unknown", "hiv_negative", "hiv_positive", "overall"} <= hidden
    assert all(public[cell] == SUPPRESSION for cell in hidden)
    return {"2x2_complementary_cells_margins_and_grand_total": "PASS",
            "overall_hiv_positive_hiv_negative_unknown": "PASS",
            "suppressed_cells": sorted(hidden)}


def n1_invariance_and_negative_control_test():
    sample = np.array([-4., 0., 1., 1., 2., 3., -2., 4., 5., 2.])
    identity_groups = tuple((index,) for index in range(len(sample)))
    features = [0, 1, 2, 3, 4]
    common = {"kind": "rank", "features": features, "coefficients": [.3, -.4, .2, .5, .2],
              "intercept": .17, "means": [.1, .5, .5, .7, .4]}
    representations = [common, common,
                       {"kind": "pairs", "pairs": [[0, 1], [2, 3], [4, 5], [6, 7], [8, 9]]},
                       {**common, "features": [0, 1, 2], "coefficients": [.3, -.4, .2], "means": [.1, .5, .7]},
                       {**common, "kind": "train_z", "scale_means": [0.] * 5, "scales": [2.] * 5}]
    differences, comparisons = [], 0
    complete = []
    for bundle_id in ("974_sim", "770_sim"):
        for model, representation in zip(CHILDREN, representations, strict=True):
            child = {"model_id": model, "status": "estimable", "reason_code": "",
                     "base": representation,
                     "platt": None if model == CHILDREN[1] else {"intercept": -.1, "slope": .8},
                     "binary": {"threshold": .5}, "grey": {"cuts": [.2, .8]}}
            base_prediction = score_child(sample, child, groups=identity_groups, assay_n=len(sample))
            assert base_prediction[7] == "SCORED", (bundle_id, model, base_prediction[7])
            assert np.any(sample < 0) and np.any(sample == 0) and np.any(sample[2:] == sample[3])
            constant_prediction = score_child(np.zeros_like(sample), child, groups=identity_groups, assay_n=len(sample))
            assert constant_prediction[7] == "SCORED" and np.all(constant_prediction[0] == .5)
            probability = base_prediction[4]
            for offset in (-1e-9, 0., 1e-9):
                cut = probability + offset
                locked = {**child, "binary": {"threshold": cut}, "grey": {"cuts": [0.0, cut]}}
                one = score_child(sample, locked, groups=identity_groups, assay_n=len(sample))
                expected_binary = "H" if offset <= 0 else "L"
                assert one[5] == expected_binary, (bundle_id, model, offset, one[5])
                assert one[6] == ("H" if offset <= 0 else "A")
                low_locked = {**locked, "grey": {"cuts": [cut, 1.0]}}
                low_result = score_child(sample, low_locked, groups=identity_groups, assay_n=len(sample))
                assert low_result[6] == ("L" if offset >= 0 else "A")
                restored = json.loads(canonical_json(locked))
                columns = np.column_stack((sample * 11 + 3, sample, sample[::-1] + 1e4, np.zeros_like(sample)))
                cases = ((columns[:, 1:2], 0), (columns[:, :2], 1),
                         (columns, 1), (columns[:, ::-1], 2))
                for batch, selected_column in cases:
                    outputs = score_batch(batch, restored, groups=identity_groups, assay_n=len(sample))
                    result = outputs[selected_column]
                    assert np.array_equal(one[0], result[0], equal_nan=True)
                    assert np.array_equal(one[1], result[1]) and one[5:] == result[5:]
                    differences.extend(abs(one[index] - result[index]) for index in (2, 3, 4))
                    comparisons += 1
            serialized = json.loads(canonical_json(child))
            assert score_child(sample, serialized, groups=identity_groups, assay_n=len(sample))[5:] == base_prediction[5:]

            high = np.full(UNIVERSE_N, np.nan)
            high[:MIN_VALID_N] = np.arange(MIN_VALID_N, dtype=float)
            low = high.copy()
            low[MIN_VALID_N - 1] = np.nan
            rejected = score_child(low, child)
            accepted = score_child(high, child)
            assert rejected[7] == "ABSTAIN_LOW_UNIVERSE_COVERAGE", (bundle_id, model, rejected[7])
            assert accepted[7] == "SCORED", (bundle_id, model, accepted[7])

            under = sample.copy()
            missing_indices = (0, 2) if representation["kind"] != "pairs" else (0, 2)
            under[list(missing_indices)] = np.nan
            missing = score_child(under, child, groups=identity_groups, assay_n=len(sample))
            assert missing[7] == "ABSTAIN_LOW_FEATURE_COVERAGE", (bundle_id, model, missing[7])

            mapping_with_gaps = tuple(() if index in missing_indices else (index,)
                                      for index in range(len(sample)))
            map_missing = score_child(sample, child, groups=mapping_with_gaps, assay_n=len(sample))
            assert map_missing[7] == "ABSTAIN_LOW_FEATURE_COVERAGE", (bundle_id, model, map_missing[7])
            try:
                ambiguous = list(identity_groups)
                ambiguous[1] = (0,)
                score_child(sample, child, groups=tuple(ambiguous), assay_n=len(sample))
                raise AssertionError(f"ambiguous mapping accepted for {bundle_id}/{model}")
            except ValueError as error:
                assert "ambiguous" in str(error)

            if representation["kind"] == "pairs":
                pair_sample = np.r_[sample, np.arange(10, dtype=float)]
                pair_groups = tuple((index,) for index in range(len(pair_sample)))
                absent = pair_sample.copy()
                absent[0] = np.nan
                at_eighty = score_child(absent, child, groups=pair_groups, assay_n=len(pair_sample))
                pair_rank = sample_rank(absent)[0]
                available_pairs = np.asarray(representation["pairs"], dtype=int)
                available_mask = np.isfinite(pair_rank[available_pairs]).all(axis=1)
                pair_sides = pair_rank[available_pairs[available_mask]]
                expected_pair_mean = float(np.mean((pair_sides[:, 0] > pair_sides[:, 1]) +
                                                   .5 * (pair_sides[:, 0] == pair_sides[:, 1])))
                assert at_eighty[7] == "SCORED" and at_eighty[3] == expected_pair_mean
                three_of_five = pair_sample.copy()
                three_of_five[[0, 2, 4]] = np.nan
                under_pair = score_child(three_of_five, child, groups=pair_groups, assay_n=len(pair_sample))
                assert under_pair[7] == "ABSTAIN_LOW_FEATURE_COVERAGE"
                equal_pair = score_child(np.zeros_like(pair_sample), child, groups=pair_groups, assay_n=len(pair_sample))
                assert equal_pair[3] == .5
                boundary = {"at_80": at_eighty[7], "at_80_pair_mean": at_eighty[3],
                            "independent_expected_pair_mean": expected_pair_mean,
                            "below_80": under_pair[7], "equal_pairs_midvote": equal_pair[3],
                            "zero_weight": {"status": "not_applicable",
                                            "reason": "equal_weight_pair_votes_have_no_feature_weights"}}
                zero_weight = boundary["zero_weight"]
                nonfinite_logit = {"status": "not_applicable",
                                   "reason": "bounded_pair_vote_cannot_produce_nonfinite_logit"}
            elif model == CHILDREN[3]:
                base3 = {**child, "base": {**representation, "features": [0, 1, 2],
                                              "coefficients": [.3, -.4, .2], "means": [.1, .5, .7]}}
                all_three = score_child(sample, base3, groups=identity_groups, assay_n=len(sample))
                exactly_two_values = sample.copy()
                exactly_two_values[2] = np.nan
                two_three = score_child(exactly_two_values, base3, groups=identity_groups, assay_n=len(sample))
                assert all_three[7] == "SCORED" and two_three[7] == "ABSTAIN_LOW_FEATURE_COVERAGE"
                boundary = {"full_3_of_3": all_three[7], "below_80_2_of_3": two_three[7],
                            "four_of_five": {"status": "not_applicable",
                                             "reason": "fixed_three_gene_signature_has_no_five_feature_set"},
                            "zero_weight": {"status": "not_applicable",
                                            "reason": "fixed_three_gene_signature_fails_80_percent_before_weight_check"}}
                zero_weight = "not_applicable_three_features_any_missing_breaches_80pct_before_weight_check"
                bad_intercept = {**base3, "base": {**base3["base"], "intercept": math.inf}}
                nonfinite_result = score_child(sample, bad_intercept, groups=identity_groups, assay_n=len(sample))
                assert nonfinite_result[7] == "ABSTAIN_NONFINITE_LOGIT"
                nonfinite_logit = nonfinite_result[7]
            else:
                at_eighty_values = sample.copy()
                at_eighty_values[4] = np.nan
                four_of_five = score_child(at_eighty_values, child, groups=identity_groups, assay_n=len(sample))
                below_values = sample.copy()
                below_values[[3, 4]] = np.nan
                three_of_five = score_child(below_values, child, groups=identity_groups, assay_n=len(sample))
                assert four_of_five[7] == "SCORED" and three_of_five[7] == "ABSTAIN_LOW_FEATURE_COVERAGE"
                selected_indices = np.asarray(representation["features"])
                mask = np.isfinite(at_eighty_values[selected_indices])
                beta_values = np.asarray(representation["coefficients"])
                scale_value = np.abs(beta_values).sum() / np.abs(beta_values[mask]).sum()
                value_data = sample_rank(at_eighty_values)[0] if representation["kind"] == "rank" else at_eighty_values
                selected_data = value_data[selected_indices]
                if representation["kind"] == "train_z":
                    selected_data = ((selected_data - np.asarray(representation["scale_means"])) /
                                     np.asarray(representation["scales"]))
                expected = representation["intercept"] + scale_value * np.dot(
                    beta_values[mask], selected_data[mask] - np.asarray(representation["means"])[mask])
                assert abs(four_of_five[2] - expected) <= 1e-12, (bundle_id, model, four_of_five[2], expected)
                zero_child = json.loads(canonical_json(child))
                zero_child["base"]["coefficients"] = [1., 0., 0., 0., 0.][:len(zero_child["base"]["features"])]
                zero_map = tuple(() if index == zero_child["base"]["features"][0] else (index,)
                                 for index in range(len(sample)))
                zero_result = score_child(sample, zero_child, groups=zero_map, assay_n=len(sample))
                assert zero_result[7] == "ABSTAIN_ZERO_OBSERVED_WEIGHT", (bundle_id, model, zero_result[7])
                zero_at_eighty = sample.copy()
                zero_at_eighty[0] = np.nan
                zero_at_eighty_result = score_child(zero_at_eighty, zero_child, groups=identity_groups,
                                                    assay_n=len(sample))
                assert zero_at_eighty_result[7] == "ABSTAIN_ZERO_OBSERVED_WEIGHT"
                zero_weight = zero_result[7]
                boundary = {"at_80": four_of_five[7], "at_80_logit": four_of_five[2],
                            "independent_expected_logit": float(expected),
                            "max_abs_diff": abs(four_of_five[2] - expected),
                            "below_80": three_of_five[7], "zero_weight_at_80": zero_at_eighty_result[7]}
                bad_intercept = {**child, "base": {**child["base"], "intercept": math.inf}}
                nonfinite_result = score_child(sample, bad_intercept, groups=identity_groups, assay_n=len(sample))
                assert nonfinite_result[7] == "ABSTAIN_NONFINITE_LOGIT"
                nonfinite_logit = nonfinite_result[7]
            try:
                score_child(sample.reshape(-1, 1), child, groups=identity_groups, assay_n=len(sample))
                raise AssertionError(f"multi-column input accepted for {bundle_id}/{model}")
            except ValueError as error:
                assert "multi-column input" in str(error)

            failure_labels = (np.zeros(24, dtype=np.int8) if model != CHILDREN[1]
                              else np.tile(np.array([0, 1], dtype=np.int8), 12))
            if model == CHILDREN[1]:
                failure_logits = np.full(24, np.nan)
            failure_studies = np.repeat(["fit_A", "fit_B"], 12)
            failure_logits = (np.linspace(-2., 2., 24) if model in (CHILDREN[0], CHILDREN[2])
                              else np.full(24, np.nan))
            deterministic_failure_base = {"kind": "rank", "features": [0, 1, 2, 3, 4],
                                           "coefficients": [0.1, -0.2, 0.3, -0.4, 0.5],
                                           "means": [0.] * 5, "intercept": .1}
            def failed_base(model_id=model):
                return deterministic_failure_base
            failure = build_oof_child_lock(model, fit_base=failed_base, raw_oof_logits=failure_logits,
                                           labels=failure_labels, studies=failure_studies)
            assert failure["status"] == "not_estimable"
            assert failure["model_id"] == model
            raw_reference = build_oof_child_lock(
                CHILDREN[1], fit_base=lambda: deterministic_failure_base,
                raw_oof_logits=failure_logits, labels=np.tile(np.array([0, 1], dtype=np.int8), 12),
                studies=failure_studies)
            if model == CHILDREN[0]:
                assert raw_reference["status"] == "estimable" and raw_reference["platt"] is None
                assert failure["status"] == "not_estimable" and failure["model_id"] != raw_reference["model_id"]
            failure_bytes = canonical_json(failure)
            failure_digest = sha256_bytes(failure_bytes)
            assert canonical_json(json.loads(failure_bytes)) == failure_bytes
            assert failure["status"] == "not_estimable" and failure["reason_code"]
            if model in (CHILDREN[0], CHILDREN[2]):
                assert failure["failure_stage"] == "calibration_or_policy"
                assert failure["reason_code"] == "platt_class_count_below_10"
            if model == CHILDREN[1]:
                assert failure["failure_stage"] == "calibration_or_policy"
                assert failure["reason_code"] == "policy_missing_class_or_scoreable_oof"
            if model in (CHILDREN[3], CHILDREN[4]):
                assert failure["failure_stage"] == "calibration_or_policy"
                assert failure["reason_code"] == "platt_missing_scoreable_study"
            failure_prediction = score_child(sample, failure)
            second_failure_prediction = score_child(sample, failure)
            assert np.array_equal(failure_prediction[0], second_failure_prediction[0], equal_nan=True)
            assert np.array_equal(failure_prediction[1], second_failure_prediction[1])
            assert failure_prediction[2:] == second_failure_prediction[2:]
            assert failure_prediction[7] == f"ABSTAIN_CHILD_NOT_ESTIMABLE:{failure['reason_code']}"
            complete.append({"bundle": bundle_id, "child": model, "estimable_n1": "PASS",
                             "universe_13463": rejected[7], "universe_13464": accepted[7],
                             "feature_missing_gt20pct": missing[7], "missing_mapping_gt20pct": map_missing[7],
                             "zero_observed_weight": zero_weight,
                             "multi_column_api": "hard_rejected", "ambiguous_mapping": "hard_rejected",
                             "not_estimable_hash": failure_digest, "not_estimable_reason": failure_prediction[7],
                             "not_estimable_failure_stage": failure["failure_stage"],
                             "platt_failure_does_not_fallback_to_raw": {"status": "PASS", "reason": "Platt fails as its own hashed lock; Raw remains a separate arm"} if model == CHILDREN[0] else
                                                                       {"status": "not_applicable", "reason": "non-Platt arm; no Raw substitution is defined"},
                             "not_estimable_deterministic": "PASS", "cut_offsets": [-1e-9, 0, 1e-9],
                             "serialization_batch_order_sizes": "PASS", "selected_feature_coverage": boundary,
                             "constant_sample": constant_prediction[7], "nonfinite_logit": nonfinite_logit,
                             "ties_mid_ranks_true_zero_finite_negative": "PASS"})
    failure_children = []
    for model in CHILDREN:
        one_child = next(item for item in complete if item["child"] == model)
        failure_blob = canonical_json({"model_id": model, "status": "not_estimable",
                                       "reason_code": one_child["not_estimable_reason"].split(":", 1)[1],
                                       "failure_stage": one_child["not_estimable_failure_stage"],
                                       "base": None, "platt": None, "binary": None, "grey": None})
        failure_children.append(json.loads(failure_blob))
    simulation_bundle_results = []
    successful_children = []
    for model in CHILDREN:
        def estimable_base(model_id=model):
            if model_id == CHILDREN[2]:
                return {"kind": "pairs", "pairs": [[0, 1], [2, 3], [4, 5], [6, 7], [8, 9]]}
            features = [0, 1, 2] if model_id == CHILDREN[3] else [0, 1, 2, 3, 4]
            base_kind = "rank" if model_id in (CHILDREN[0], CHILDREN[1], CHILDREN[3]) else "train_z"
            base = {"kind": base_kind, "features": features, "coefficients": [.2] * len(features),
                    "means": [0.] * len(features), "intercept": -.1}
            if base_kind == "train_z":
                base.update(scale_means=[0.] * len(features), scales=[1.] * len(features))
            return base
        success_labels = np.tile(np.array([0, 1], dtype=np.int8), 24)
        success_studies = np.repeat(["fit_A", "fit_B"], 24)
        success_logits = np.tile(np.array([-.8, -.2, .3, 1.]), 12)
        successful_children.append(build_oof_child_lock(model, fit_base=estimable_base,
                                                        raw_oof_logits=success_logits,
                                                        labels=success_labels, studies=success_studies))
    assert all(child["status"] == "estimable" for child in successful_children)
    primary_failed_bundle = [failure_children[0], *successful_children[1:]]
    assert primary_failed_bundle[0]["model_id"] == CHILDREN[0]
    assert primary_failed_bundle[0]["status"] == "not_estimable"
    assert all(child["status"] == "estimable" for child in primary_failed_bundle[1:])
    for n, bundle_children in ((974, primary_failed_bundle), (770, successful_children)):
        bundle_blob = seal_inductive_bundle(n, bundle_children)
        bundle = json.loads(bundle_blob)
        assert sha256_bytes(bundle_blob) == sha256_bytes(canonical_json(bundle))
        assert bundle["blocks_e3_gate"] is (n == 974)
        simulation_bundle_results.append({"bundle": f"{n}_sim", "sha256": sha256_bytes(bundle_blob),
                                          "blocks_e3_gate": bundle["blocks_e3_gate"],
                                          "children": [{"model_id": record["lock"]["model_id"],
                                                        "status": record["lock"]["status"],
                                                        "reason_code": record["lock"].get("reason_code", ""),
                                                        "sha256": record["sha256"]}
                                                       for record in bundle["children"]]})
    assert simulation_bundle_results[0]["children"][0]["model_id"] == CHILDREN[0]
    assert simulation_bundle_results[0]["children"][0]["status"] == "not_estimable"
    assert simulation_bundle_results[0]["blocks_e3_gate"] is True
    try:
        map_column(sample, ((0,), (0,), *((i,) for i in range(2, len(sample)))), assay_n=len(sample))
        raise AssertionError("cross-gene ambiguous map passed")
    except ValueError as error:
        assert "ambiguous" in str(error)

    present = np.isfinite(sample)
    transformed_alone = sample - np.nanmean(sample)
    companion = sample[::-1] + 10
    pooled = np.column_stack((sample, companion))
    transformed_joint = pooled - np.nanmean(pooled, axis=1, keepdims=True)
    negative_control_detected = not np.array_equal(
        sample_rank(transformed_alone)[0], sample_rank(transformed_joint[:, 0])[0], equal_nan=True)
    assert negative_control_detected
    assert max(differences) <= 1e-12
    return {"simulated_lock_bundles": ["974_sim", "770_sim"], "children_per_bundle": len(CHILDREN),
            "bundle_child_cases": complete, "estimable_matrix_rows": len(complete),
            "not_estimable_matrix_rows": len(complete), "universe_boundary_cases": 2 * len(complete),
            "not_estimable_lock_bundles": simulation_bundle_results,
            "all_children_not_estimable_lock_hashes": {child["child"]: child["not_estimable_hash"]
                                                        for child in complete[:5]},
            "platt_failure_reason": "platt_class_count_below_10", "raw_no_fallback": "PASS",
            "serialization_comparisons": comparisons, "max_abs_diff": max(differences),
            "cross_gene_ambiguous_mapping": "hard_rejected",
            "batch_dependent_negative_control": "reliably_detected" if negative_control_detected else "FAILED"}


def version_summary():
    import importlib.metadata as metadata
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
            "scikit_learn": sklearn.__version__, "implementation": metadata.version("threadpoolctl")}


def file_fence_test():
    root_text = str(ROOT).casefold()
    assert "explore" not in root_text and "探索" not in root_text
    try:
        sys.audit("open", str(ROOT / "data" / "__v22_synthetic_denial_probe__"), "r", os.O_RDONLY)
        raise AssertionError("would allow an unlisted project input")
    except PermissionError:
        pass
    return {"only_allowed_output": OUT.relative_to(ROOT).as_posix(),
            "unlisted_project_input_denied": True, "real_data_access": False}


def main() -> int:
    os.chdir(ROOT)
    access_trace = install_synthetic_file_fence(OUT, extra_sources=(Path(__file__).resolve(),))
    sap_path = ROOT / "protocol" / "PRE_REGISTERED_SAP_v2.2.md"
    sap_sha = sha256_bytes(sap_path.read_bytes())
    assert sap_sha == SAP_SHA256
    prior_logs = {
        "logs/v2.2/synthetic_gate_results_run4_failed.json": "15deab96f2c74f54776cc1f3a03c68ff8bee61297b0c76730acfdff559574b29",
        "logs/v2.2/synthetic_gate_results_run1_failed.json": "29fb41f657807d569f1c3f238552ef20fa2c5f8d8fe52667550ed6708ca13784",
        "logs/v2.2/synthetic_gate_results.json": "006c8658dc0d67c4f0b449684fddc5a302edc129f2c37e2cd12f986da0843732",
        "logs/v2.2/synthetic_gate_results_run2.json": "62182853fc2e5825a84951b8459603a7175b1187f9aa7d269c43ae38a9b4271d",
        "logs/v2.2/synthetic_gate_results_run3.json": "27fb581f255bc95b4b8c63b7dccfd8c54e3f2560baecf1d67a2e04ea4c87f4f0",
        "logs/v2.2/synthetic_gate_results_run4_failed.json": "15deab96f2c74f54776cc1f3a03c68ff8bee61297b0c76730acfdff559574b29",
        "logs/v2.2/synthetic_gate_results_run4.json": "649ff84773684adce06810a217c4c7a39f23a5c868b6c73adb9c84c94b80f537",
        "logs/v2.2/synthetic_gate_results_run5_failed.json": "5b3a1803e9aacb0dfd000767975be18622224332c11fcae7ce50b1c7af56c621",
        "logs/v2.2/synthetic_gate_results_run5_failed2.json": "68f257bad15c2bb3055d77bef7de9fa41288701aaa0a0504f92c6f348cb11826",
        "logs/v2.2/synthetic_gate_results_run5_attempt3_failed.json": "acd35447123cbbd2011cb5278d05a11dd1b03447b23778fda61053c22c9d1985",
        "logs/v2.2/synthetic_gate_results_run9.json": "faea4c97669f9fcb5aae0db0962c3c7253c97b0e49d59d463be29718ff540116",
        "logs/v2.2/synthetic_gate_results_run5.json": "291a93d2ba144cc1aa6c2a8a7481cd22fa391135ff98b66179628ad55fcd2c76",
        "logs/v2.2/synthetic_gate_results_run6_failed.json": "78cea3d132b923a864dd978751ebde679b12c24272d0071b70b878962fb01ba3",
        "logs/v2.2/synthetic_gate_results_run6_initial.json": "b5ca7d193ed7cad800c9d1e41959fcfc2c4eb803197fd25e7876aed1c11d6321",
    }
    before_hashes = {name: sha256_bytes((ROOT / name).read_bytes()) for name, digest in prior_logs.items() if digest}
    assert all(before_hashes[name] == digest for name, digest in prior_logs.items() if digest)
    prior_logs = before_hashes
    denied_probe_count = len(access_trace["denied_probes"])
    try:
        open("synthetic-probe/data/GSE12345_matrix.txt.gz", "rb")
        raise AssertionError("synthetic protected-path probe was allowed")
    except PermissionError:
        assert len(access_trace["denied_probes"]) == denied_probe_count + 1
        access_trace["denied_probes"][-1].update(status="denied_before_open", via="builtins.open")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check("01_process_file_fence_and_output_allowlist", file_fence_test)
        check("02_sum_loss_objective_gradient_sklearn_centering", objective_gradient_test)
        check("03_combat_empirical_bayes_signed_gamma_and_stage_lock", combat_math_and_stage_test)
        check("04_coverage_exact_integer_boundaries", coverage_test)
        check("05_statistics_tie_blocks_calibration_fixed_action_dca", statistical_formula_test)
        check("06_bridge_input_refusals", bridge_guard_test)
        check("07_small_cell_complementary_suppression", small_cell_test)
        check("08_n1_invariance_boundaries_and_batched_negative_control", n1_invariance_and_negative_control_test)
    passed = sum(test["status"] == "PASS" for test in TESTS)
    failed = sum(test["status"] == "FAIL" for test in TESTS)
    core_hashes = {name: sha256_bytes((ROOT / name).read_bytes()) for name in CORE_MODULES}
    forbidden_path_tokens = tuple(token.casefold() for token in
                                  ("/data/", "/manifests/", "/results/", "/logs/phase3a/", "E-MTAB-8290", "gse", "gsm"))
    assert all(not any(token in path.replace("\\", "/").casefold() for token in forbidden_path_tokens)
               for path in access_trace["opened_paths"])
    after_hashes = {name: sha256_bytes((ROOT / name).read_bytes()) for name in before_hashes}
    assert after_hashes == before_hashes
    output_absolute = str(OUT.resolve())
    if output_absolute not in access_trace["opened_paths"]:
        access_trace["opened_paths"].append(output_absolute)
    report = {"stage": "synthetic_preflight_only", "authorized_sap_sha256": SAP_SHA256,
              "command": f'"{sys.executable}" -B "{(ROOT / "scripts/10_v22_synthetic_gate.py").as_posix()}"',
              "assertions_enabled": not sys.flags.optimize,
              "sap_v22_sha256": sap_sha,
              "status": "PASS" if failed == 0 and passed == len(TESTS) == 8 and not sys.flags.optimize else "FAIL",
              "test_count": len(TESTS), "passed": passed, "failed": failed, "skipped": 0,
              "not_applicable": sum(count_status(test.get("details", {}), "not_applicable") for test in TESTS),
              "exit_code": 0 if failed == 0 and passed == len(TESTS) == 8 and not sys.flags.optimize else 1,
              "runtime_file_guard": {"opened_paths": access_trace["opened_paths"],
                                     "denied_probes": access_trace["denied_probes"],
                                     "zero_real_development_paths": True, "zero_e3_paths": True},
              "module_sha256": core_hashes,
              "previous_run_logs_sha256_before_after": {name: {"before": before_hashes[name],
                                                               "after": after_hashes[name], "unchanged": True}
                                                        for name in before_hashes},
              "versions": version_summary(), "tests": TESTS,
              "real_data_access": False, "e3_access": False, "result_access": False}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(report, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    with OUT.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(payload)
        handle.flush()
        os.fsync(handle.fileno())
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return int(report["exit_code"])


if __name__ == "__main__":
    raise SystemExit(main())
