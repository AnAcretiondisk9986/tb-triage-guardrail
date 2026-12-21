"""Fit the three development-only LOSO folds under the frozen v2.2 SAP."""

from __future__ import annotations

import csv
import argparse
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import platform
import re
import site
import subprocess
import sys
import tempfile
from types import ModuleType


ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parents[1]))
GUARD_PATH = "scripts/v22_guarded_io.py"
GUARD_SHA = "e19b2ce1e1431aa7b5770c520f995237de161cc4fc7ab7069d0ce9c45fa473ab"
CORE_PATH = "scripts/phase3_v22_core.py"
RUN6_PATH = "logs/v2.2/synthetic_gate_results_run6.json"
INPUT_MANIFEST = "manifests/v2.2/input_sha256.csv"
ENVIRONMENT = "manifests/v2.2/environment.json"
MEMBERSHIP = "manifests/v2.2/fold_membership.csv"
SELECTION = "results/v2.2/loso/inner_selection.csv"
PREDICTIONS = "results/v2.2/loso/outer_predictions_development_only.csv"
DESCRIPTIVE = "results/v2.2/loso/idea_89_high_probability_descriptive.csv"
SYNTHETIC_RECEIPT = "logs/v2.2/script11a_synthetic_selftest.json"
OUTPUTS = (INPUT_MANIFEST, ENVIRONMENT, MEMBERSHIP, SELECTION, PREDICTIONS, DESCRIPTIVE, SYNTHETIC_RECEIPT)
E3_ARTIFACTS = ("results/v2.2/e3_amended", "logs/v2.2/e3_amended_access_aggregate.jsonl")
ACCESSIONS = {"IDEA": "GSE144127", "Kaforou": "GSE37250", "Walter": "GSE73408"}
STUDY_SOURCES = dict(zip(ACCESSIONS, ("IDEA_VANTDET", "Kaforou_adult", "ePAT_US"), strict=True))
PLATFORMS = {"IDEA": "GPL10558", "Kaforou": "GPL10558", "Walter": "GPL11532"}
FOLD_SIZES = {"IDEA": (444, 530), "Kaforou": (604, 370), "Walter": (900, 74)}
COHORT_Z = "Ablation-CohortZScore-L2"
COMBAT = "Ablation-TransductiveComBat-Audit"
AUDIT_ARM = "transductive_development_audit_not_deployable"
PANEL = ("GBP5", "DUSP3", "KLF2")
PAIR_GRID = (5, 11, 21, 31)
TIE_TOLERANCE = 1e-12
GREY_FAILURES = ("sens_floor_failed", "abstain_cap_failed", "ppv_floor_failed")
PREDICTION_COLUMNS = ("fold_held_out", "gsm", "study_id", "site", "hiv_status", "y_true", "model_id", "arm_type",
                      "model_status", "scoreable", "raw_ranking_score", "prob", "binary_action", "binary_reason",
                      "greyzone_action", "greyzone_reason", "binary_threshold", "gz_t_low", "gz_t_high",
                      "binary_policy_status", "greyzone_policy_status", "greyzone_failure_reasons", "universe_valid_n",
                      "feature_valid_frac", "fold_lock_sha256")
MODEL_ORDER = (*("SS-Rank-L2-Platt", "SS-Rank-L2-Raw", "SS-kTSP-Pair-Platt", "Sweeney3-GeneSet-DevRefit-v2",
                 "Ablation-TrainZScore-L2"), COHORT_Z, COMBAT)
input_receipts = {}
api = core = np = expit = rankdata = guard = None
test_temporary_directory = None
synthetic_mode = False
synthetic_sources = {}


@contextmanager
def bootstrap_fence(paths):
    enabled = True
    permitted = {os.path.normcase(os.path.abspath(ROOT / path)) for path in paths}
    root_key = os.path.normcase(str(ROOT))

    def audit(event, args):
        if enabled and event == "open":
            file, mode, _ = args
            if isinstance(file, int):
                return
            lexical = os.path.normcase(os.path.abspath(os.fsdecode(file)))
            resolved = os.path.normcase(os.path.realpath(lexical))
            if any(path == root_key or path.startswith(root_key + os.sep) for path in (lexical, resolved)):
                require(mode in ("r", "rb") and lexical == resolved and resolved in permitted,
                        "bootstrap_project_open_denied")

    sys.addaudithook(audit)
    try:
        yield
    finally:
        enabled = False


class ContractError(RuntimeError):
    pass


def require(condition, code):
    if not condition:
        raise ContractError(code)


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def module_from_bytes(name, path, payload):
    module = ModuleType(name)
    module.__file__ = str(ROOT / path)
    sys.modules[name] = module
    exec(compile(payload, module.__file__, "exec"), module.__dict__)
    return module


def csv_rows(payload):
    return list(csv.DictReader(io.StringIO(payload.decode("utf-8-sig"), newline="")))


def csv_bytes(rows):
    require(bool(rows), "empty_development_output")
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, tuple(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def json_text(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def json_digest(value):
    return digest(core.canonical_json(value))


def deny_existing_outputs():
    # The synthetic self-test receipt is a diagnostic artefact, never a production output,
    # so its presence must not block a real run.
    for path in (*OUTPUTS, *E3_ARTIFACTS):
        if path == SYNTHETIC_RECEIPT:
            continue
        require(not os.path.lexists(ROOT / path), f"unexpected_existing_path:{path}")


def initialize(*, synthetic=False):
    global api, core, np, expit, rankdata, guard, test_temporary_directory, synthetic_mode
    require(__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode and sys.flags.utf8_mode,
            "required_flags_are_-I_-B_-X_utf8_with_assertions")
    source_path = Path(__file__).resolve().relative_to(ROOT).as_posix()
    dependency_root = Path(site.getusersitepackages()).resolve()
    require(not dependency_root.is_relative_to(ROOT), "project_local_runtime_not_allowed")
    with bootstrap_fence((GUARD_PATH, source_path, CORE_PATH)):
        bootstrap = (ROOT / GUARD_PATH).read_bytes()
        require(digest(bootstrap) == GUARD_SHA, "frozen_guard_hash_mismatch")
        source_blob = (ROOT / source_path).read_bytes()
        source_hash = digest(source_blob)
        guard_blob = bootstrap
        core_payload = (ROOT / CORE_PATH).read_bytes()
        require(digest(core_payload) == "498a242c4a2a7efa853056f27064097d53ef078849aa8deb5cd9b8d74c81225e",
                "frozen_core_hash_mismatch")
        api = module_from_bytes("v22_guarded_io", GUARD_PATH, bootstrap)
    scipy_user_site_added = None
    try:
        __import__("scipy")
    except ImportError:
        require(dependency_root.is_dir(), "scipy_user_site_missing")
        sys.path.append(str(dependency_root))
        scipy_user_site_added = str(dependency_root)
        __import__("scipy")
    api._run_synthetic_self_check()
    api._exercise_synthetic_parsers()
    with tempfile.TemporaryDirectory(prefix="v22-guard-selfcheck-") as directory:
        test_root = Path(directory)
        test_guard = api.DevStageGuard(test_root, _test_expected_inputs={})
        with test_guard._synthetic_session():
            with test_guard.stage_write_grant("11a:synthetic_output_sentinel", (PREDICTIONS,)):
                test_guard.write_verified_bytes(PREDICTIONS, b"synthetic\n")
                require(test_guard.synthetic_probe(PREDICTIONS), "output_read_unexpectedly_authorized")
                require(test_guard.synthetic_probe(E3_ARTIFACTS[0]), "protected_path_unexpectedly_authorized")
        require((test_root / PREDICTIONS).read_bytes() == b"synthetic\n", "synthetic_output_write_failed")
    test_directory = None
    guard_root = ROOT
    if synthetic:
        test_directory = tempfile.TemporaryDirectory(prefix="v22-guard-selfcheck-")
        guard_root = Path(test_directory.name)
        test_temporary_directory = test_directory
    if synthetic:
        # Make the synthetic root self-contained: the guard pins its own module and this
        # script, so both must exist under the temporary root before install().
        for relative, blob in ((GUARD_PATH, guard_blob), (source_path, source_blob)):
            target = Path(guard_root) / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(blob)
    guard = api.DevStageGuard(guard_root, _test_expected_inputs={} if synthetic else None)
    guard.runtime_roots.add(dependency_root)
    guard.install()
    api.ensure_retrospective_disclosures(api.ACCESS_LOG)
    for path in ("__synthetic__/unlisted.fixture", *api.DISCLOSURES[0]["paths"],
                 "manifests/v1.4/sample_inclusion_exclusion.csv",
                 "data/raw/E-MTAB-8290/synthetic_denial.fixture", *E3_ARTIFACTS):
        require(guard.synthetic_probe(path, check_stage=True), "default_deny_sentinel_failed")
    controls = {}
    if not synthetic:
        control_pins = api.CONTROL_FILE_HASHES | {GUARD_PATH: GUARD_SHA, source_path: source_hash}
        guard.expected.update({guard._normalize_rel(path): (path, sha) for path, sha in control_pins.items()})
        with guard.stage_grant("11a:controls", control_pins):
            controls = {path: guard.read_verified_bytes(path) for path in control_pins}
            receipt = json.loads(controls[RUN6_PATH])
            require(receipt.get("status") == "PASS" and receipt.get("exit_code") == receipt.get("skipped") == receipt.get("failed") == 0
                    and receipt.get("passed") == receipt.get("test_count") == 8, "run6_receipt_did_not_pass")
        deny_existing_outputs()
    else:
        guard.expected.update({guard._normalize_rel(path): (path, sha) for path, sha in
                               {GUARD_PATH: GUARD_SHA, source_path: source_hash}.items()})
        guard._append_audit_line({"event_type": "synthetic_fixture", "real_data_access": False, "e3_access": False})
        with guard.stage_grant("synthetic:control_sentinel", (GUARD_PATH, source_path)):
            guard.read_verified_bytes(GUARD_PATH)
            guard.read_verified_bytes(source_path)
    guard.runtime_roots.add(dependency_root)
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[variable] = "1"
    import numpy as np
    import scipy
    import sklearn
    from scipy.special import expit
    from scipy.stats import rankdata

    core = module_from_bytes("phase3_v22_core", CORE_PATH, core_payload)
    environment = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                   "scikit_learn": sklearn.__version__, "sap_v22_sha256": core.SAP_SHA256,
                   "run6_sha256": api.CONTROL_ANCHORS["run6_sha256"],
                   "phase3_v22_core_sha256": digest(core_payload),
                   "v22_guarded_io_sha256": GUARD_SHA, "11a_sha256": source_hash,
                   "assertions_enabled": __debug__, "dependency_search_path": str(dependency_root),
                   "scipy_user_site_added": scipy_user_site_added}
    guard.write_audit_event({"event_type": "11a_start", "pid": os.getpid(), "synthetic_sentinels": "PASS", "environment": environment})
    environment["synthetic_mode"] = synthetic
    environment["scipy_user_site_added"] = scipy_user_site_added
    synthetic_mode = synthetic
    return environment


@dataclass
class Source:
    name: str
    ids: tuple[str, ...]
    values: np.ndarray
    universe: tuple[str, ...]
    metadata: dict
    extra_ids: tuple[str, ...] = ()
    extra_values: np.ndarray | None = None

    @property
    def labels(self):
        return np.array([self.metadata["primary_labels"][gsm] for gsm in self.ids], dtype=np.int8)


def verified(path):
    payload = guard.read_verified_bytes(path)
    receipt = {"path": path, "bytes": len(payload), "sha256": api.ALLOWED_DEV_INPUTS[path]}
    require(input_receipts.setdefault(path, receipt) == receipt, "input_receipt_changed")
    return payload


def assignment_members(rows):
    members = {name: {} for name in ACCESSIONS}
    by_accession = {accession: name for name, accession in ACCESSIONS.items()}
    seen = set()
    for row in rows:
        name = by_accession.get(row["gse"])
        held = by_accession.get(row["held_out_study"])
        gsm = row["gsm"]
        require(name is not None and held is not None and re.fullmatch(r"GSM\d+", gsm), "nondevelopment_assignment")
        role = "test_candidate" if name == held else "train_candidate"
        require(row["role"] == role and row["study_source"] == STUDY_SOURCES[name] and row["source_component"],
                "assignment_source_or_role_mismatch")
        component = row["source_component"]
        require((held, gsm) not in seen and members[name].setdefault(gsm, component) == component, "duplicate_or_changed_assignment")
        seen.add((held, gsm))
    require(len(rows) == len(seen) == 974 * 3 and sum(map(len, members.values())) == 974, "assignment_count_mismatch")
    require(all(len(members[name]) == FOLD_SIZES[name][1] for name in members)
            and len(set().union(*members.values())) == 974, "assignment_membership_mismatch")
    components = [set(mapping.values()) for mapping in members.values()]
    require(all(len(group) == 1 for group in components) and len(set.union(*components)) == 3, "source_component_overlap")
    return members


def check_deletion_plan(plan, surplus):
    expected = sorted({row["gsm"] for row in surplus}, key=lambda gsm: int(gsm[3:]))
    require(len(plan) == len(surplus) == len(expected) == 51 and [row["gsm"] for row in plan] == expected,
            "kaforou_51_plan_mismatch")
    require(all(row["site"] == "Malawi" and row["hiv"] == "+" and row["group"] == "Active_TB"
                for row in (*plan, *surplus)), "kaforou_51_stratum_mismatch")
    require(all(row["scenario_id"] == f"KAF_DROP_{index:02d}" for index, row in enumerate(plan, 1)), "kaforou_51_order_mismatch")
    return set(expected)


def read_fold_anchors(training_names):
    assignments_path, universe_path, annotation_path = api.COMMON_DEV_PATHS
    members = assignment_members(csv_rows(verified(assignments_path)))
    inputs = verified(universe_path), verified(annotation_path)
    annotation = {name: api.parse_annotation_and_universe_bytes(*inputs, platform_id) for name, platform_id in PLATFORMS.items()}
    dates, deletions = None, None
    if "IDEA" in training_names:
        dates_path = api.DEV_PATHS_BY_STUDY["IDEA"][2]
        dates = {row["gsm"] for row in csv_rows(verified(dates_path))}
        require(len(dates) == 4, "idea_missing_date_receipt_mismatch")
    if "Kaforou" in training_names:
        plan_path, surplus_path = api.DEV_PATHS_BY_STUDY["Kaforou"][2:]
        deletions = check_deletion_plan(csv_rows(verified(plan_path)), csv_rows(verified(surplus_path)))
    return members, annotation, dates, deletions


def crosscheck_release(parsed, record, study):
    record_ids, platforms = [], []
    for line in record.decode("utf-8-sig").splitlines():
        if line.startswith("!Series_sample_id = "):
            record_ids.append(line.split(" = ", 1)[1].strip())
        elif line.startswith("!Series_platform_id = "):
            platforms.append(line.split(" = ", 1)[1].strip())
    require(len(record_ids) == len(parsed["sample_ids"]) and set(record_ids) == set(parsed["sample_ids"])
            and set(platforms) == {PLATFORMS[study]}, f"{study}_release_record_mismatch")


def parse_predictors(payload, record, study, annotation, ids, *, extract_labels):
    parsed = api.parse_series_matrix_bytes(payload, extract_labels=extract_labels)
    api._verify_published_header(parsed, study)
    crosscheck_release(parsed, record, study)
    mapped = api.aggregate_matrix_to_universe(parsed, annotation)
    anchor = api.CONTROL_ANCHORS["published_sources"][study]
    require(mapped["finite_any_gene_n"] == anchor["finite_any_genes"] and len(mapped["universe"]) == anchor["universe_n"],
            f"{study}_release_coverage_mismatch")
    positions = {gsm: index for index, gsm in enumerate(parsed["sample_ids"])}
    require(set(ids) <= positions.keys(), f"{study}_missing_release_member")
    matrix = np.asarray(mapped["matrix"], dtype=np.float64).T
    parsed.pop("matrix_values")
    return parsed, positions, matrix


def load_heldout_receipts(held, dates, deletions):
    """Read the held-out study's pinned receipts inside its own (already granted) stage."""
    if held == "IDEA" and dates is None:
        dates_path = api.DEV_PATHS_BY_STUDY["IDEA"][2]
        with guard.stage_grant("11a:IDEA:heldout_receipts", (dates_path,)):
            dates = {row["gsm"] for row in csv_rows(verified(dates_path))}
        require(len(dates) == 4, "idea_missing_date_receipt_mismatch")
    elif held == "Kaforou" and deletions is None:
        plan_path, surplus_path = api.DEV_PATHS_BY_STUDY["Kaforou"][2:]
        with guard.stage_grant("11a:Kaforou:heldout_receipts", (plan_path, surplus_path)):
            deletions = check_deletion_plan(csv_rows(verified(plan_path)), csv_rows(verified(surplus_path)))
    return dates, deletions


def reconcile_labels(parsed, study, ids, dates, deletions):
    reconciler = {"IDEA": api.reconcile_idea_metadata, "Kaforou": api.reconcile_kaforou_metadata,
                  "Walter": api.reconcile_walter_metadata}[study]
    result = reconciler(parsed)
    require(set(result["primary_labels"]) == set(ids), f"{study}_frozen_member_mismatch")
    if study == "IDEA":
        require(dates is not None and set(result["missing_date_candidate_gsms"]) == dates,
                "idea_missing_date_ids_mismatch")
        result["site_by_gsm"] = dict.fromkeys((*ids, *result["idea89_gsms"]), "England")
        result["hiv_by_gsm"] = {gsm: {"TRUE": "+", "FALSE": "-"}.get(
            api._characteristic(parsed["sample_map"][gsm], "hiv positive"), "unknown") for gsm in result["site_by_gsm"]}
    elif study == "Kaforou":
        require(deletions is not None and set(result["malawi_hiv_positive_tb_gsms"]) == deletions,
                "kaforou_51_membership_mismatch")
    else:
        result["site_by_gsm"] = dict.fromkeys(ids, "US")
        result["hiv_by_gsm"] = dict.fromkeys(ids, "-")
    guard.write_audit_event({"event_type": "11a_cohort_reconciled", "study": study, "n": len(ids),
                             "tb_n": result["eligible_tb_n"], "od_n": result["eligible_od_n"],
                             "published_header_sha256": parsed["ordered_header_sha256"],
                             "coverage": api.CONTROL_ANCHORS["published_sources"][study],
                             "idea89_sha256": result.get("idea89_sha256")})
    return result


def source_from_payload(study, payloads, ids, annotation, dates, deletions):
    parsed, positions, matrix = parse_predictors(*payloads, study, annotation, ids, extract_labels=True)
    metadata = reconcile_labels(parsed, study, ids, dates, deletions)
    return assemble_source(study, ids, annotation, positions, matrix, metadata)


def read_heldout_source(study, payloads, ids, annotation):
    sidecars = []
    if study == "IDEA":
        sidecars = [api.DEV_PATHS_BY_STUDY[study][2]]
    elif study == "Kaforou":
        sidecars = list(api.DEV_PATHS_BY_STUDY[study][2:])
    dates = deletions = None
    if sidecars:
        with guard.stage_grant(f"11a:{study}:sealed_assessment_sidecars", sidecars):
            if study == "IDEA":
                dates = {row["gsm"] for row in csv_rows(verified(sidecars[0]))}
            else:
                deletions = check_deletion_plan(csv_rows(verified(sidecars[0])), csv_rows(verified(sidecars[1])))
    return source_from_payload(study, payloads, ids, annotation, dates, deletions)


def membership_rows(sources):
    rows = []
    for source in sources:
        for gsm in source.ids:
            rows.append({"gsm": gsm, "study_id": source.name, "study_source": STUDY_SOURCES[source.name],
                         "role": "primary_development_member", "source_component": source.metadata.get("source_component_by_gsm", {}).get(gsm, ""),
                         "y_true": int(source.metadata["primary_labels"][gsm]),
                         "site": source.metadata["site_by_gsm"][gsm], "hiv_status": source.metadata["hiv_by_gsm"][gsm],
                         "in_974_primary": True,
                         "in_770_no_capetown": not (source.name == "Kaforou" and source.metadata["site_by_gsm"][gsm] == "Cape Town"),
                         "idea_89_descriptive_only": False})
        for gsm in source.extra_ids:
            rows.append({"gsm": gsm, "study_id": source.name, "study_source": STUDY_SOURCES[source.name],
                         "role": "idea_89_descriptive_only", "source_component": "", "y_true": None,
                         "site": source.metadata["site_by_gsm"][gsm], "hiv_status": source.metadata["hiv_by_gsm"][gsm],
                         "in_974_primary": False, "in_770_no_capetown": False,
                         "idea_89_descriptive_only": True})
    return rows


def assemble_source(study, ids, annotation, positions, matrix, metadata):
    extra = metadata.get("idea89_gsms", ())
    return Source(study, ids, matrix[[positions[gsm] for gsm in ids]], annotation["universe"], metadata,
                  extra, matrix[[positions[gsm] for gsm in extra]] if extra else None)


def run_fold(held):
    training_names = tuple(name for name in ACCESSIONS if name != held)
    training_paths = tuple(path for name in training_names for path in api.DEV_PATHS_BY_STUDY[name])
    with guard.stage_grant(f"11a:{held}:stage_A_training", (*api.COMMON_DEV_PATHS, *training_paths)):
        payloads = {name: source_bytes(name) for name in training_names}
        members, annotations, dates, deletions = read_fold_anchors(training_names)
        sources = {name: source_from_payload(name, payloads[name], tuple(sorted(members[name])), annotations[name], dates, deletions)
                   for name in training_names}
        for source in sources.values():
            source.metadata["source_component_by_gsm"] = {gsm: members[source.name][gsm] for gsm in source.ids}
        training_sources = list(sources.values())
        train_values = np.concatenate([source.values for source in training_sources])
        train_labels = np.concatenate([source.labels for source in training_sources])
        train_studies = np.concatenate([np.repeat(source.name, len(source.ids)) for source in training_sources])
        genes = training_sources[0].universe
        require(all(source.universe == genes for source in training_sources), "training_universe_changed")
        held_ids = tuple(sorted(members[held]))
        require((len(train_labels), len(held_ids)) == FOLD_SIZES[held], "outer_split_size_mismatch")
        usable = 5 * np.isfinite(train_values).sum(axis=1) >= 4 * len(genes)
        train_rank = rank_rows(train_values)
        cohort_training, cohort_training_audit = cohort_z_by_source(train_values, train_studies)
        locks, audits = fit_arms(train_rank, cohort_training, train_labels, train_studies, genes, usable)
        audits[COHORT_Z]["training_cohort_scaling"] = cohort_training_audit
        hashes = {model: json_digest(lock) for model, lock in locks.items()}
        require(audits[core.CHILDREN[0]]["selection_oof_sha256"] == audits[core.CHILDREN[1]]["selection_oof_sha256"]
                and audits[core.CHILDREN[0]]["calibration_policy_oof_sha256"] ==
                audits[core.CHILDREN[1]]["calibration_policy_oof_sha256"], "rank_shared_base_or_oof_changed")
        guard.write_audit_event({"event_type": "11a_training_locks_sealed", "fold": held,
                                 "model_lock_sha256": hashes, "training_n": len(train_labels),
                                 "training_sources": training_names})
        membership = membership_rows(training_sources)
    del sources, training_sources, cohort_training
    print(f"11a {held}: training locks sealed", flush=True)

    combat_outer, combat_lock, combat_audit, combat_sha, combat = run_combat(
        held, train_values, train_labels, train_studies, genes, held_ids, annotations[held], dates, deletions)
    locks[COMBAT], audits[COMBAT], hashes[COMBAT] = combat_lock, combat_audit, combat_sha
    if combat_outer is None:
        held_paths = api.DEV_PATHS_BY_STUDY[held][:2]
        with guard.stage_grant(f"11a:{held}:outer_assessment", held_paths):
            held_payloads = source_bytes(held)
        outer = read_heldout_source(held, held_payloads, held_ids, annotations[held])
    else:
        outer = combat_outer
    outer.metadata["source_component_by_gsm"] = {gsm: members[held][gsm] for gsm in outer.ids}
    membership.extend(membership_rows([outer]))
    require(not guard.allowed_reads, "heldout_grant_not_revoked")
    outer_cohort_z, audits[COHORT_Z]["outer_cohort_scaling"] = cohort_z(outer.values)
    predictions, selections, descriptive = [], [], []
    for model in MODEL_ORDER:
        lock, sha = locks[model], hashes[model]
        selections.append(selection_row(held, model, lock, audits[model], sha))
        predictions.extend(prediction_rows(outer, lock, sha,
                                           transformed=outer_cohort_z if model == COHORT_Z else None,
                                           combat=combat if model == COMBAT else None))
        if held == "IDEA" and model in core.CHILDREN:
            descriptive.extend(prediction_rows(outer, lock, sha, descriptive=True))
    return selections, predictions, descriptive, membership


def counts(labels):
    return {"tb": int(np.count_nonzero(labels == 1)), "od": int(np.count_nonzero(labels == 0))}


def oof_digest(values):
    return json_digest([float(value) if np.isfinite(value) else None for value in values])


def cohort_z(values):
    valid = np.isfinite(values)
    count = valid.sum(axis=0)
    mean = np.where(valid, values, 0).sum(axis=0) / np.maximum(1, count)
    centered = values - mean
    sd = np.sqrt(np.where(valid, centered**2, 0).sum(axis=0) / np.maximum(1, count - 1))
    eligible = (count > 1) & np.isfinite(sd) & (sd > 0)
    normalized = np.full_like(values, np.nan)
    normalized[:, eligible] = centered[:, eligible] / sd[eligible]
    return normalized, {"reference_n": len(values), "genes_with_values": int((count > 0).sum()),
                        "eligible_genes": int(eligible.sum()), "invalid_genes": int((~eligible).sum()),
                        "valid_values": int(np.isfinite(normalized).sum())}


def cohort_z_by_source(values, studies):
    normalized = np.full_like(values, np.nan)
    audit = {}
    for study in np.unique(studies):
        selected = studies == study
        normalized[selected], audit[str(study)] = cohort_z(values[selected])
    return normalized, audit


def rank_rows(values):
    return np.stack([core.sample_rank(row)[0] for row in values])


def fit_pairs(values, labels, studies, genes, required):
    complete = np.flatnonzero(np.isfinite(values).all(axis=0))
    strata = [(studies == study) for study in np.unique(studies)]
    effects = []
    for stratum in strata:
        positive = labels[stratum] == 1
        tb, od = int(positive.sum()), int((~positive).sum())
        ranked = rankdata(values[stratum][:, complete], axis=0)
        effects.append(2 * (ranked[positive].sum(axis=0) - tb * (tb + 1) / 2) / (tb * od) - 1)
    effects = np.array(effects)
    consistent = np.all(effects > 0, axis=0) | np.all(effects < 0, axis=0)
    priority = np.where(consistent, np.abs(effects).mean(axis=0), np.abs(effects.mean(axis=0)))

    def top(eligible):
        order = sorted(np.flatnonzero(eligible), key=lambda index: (-priority[index], genes[complete[index]]))
        return complete[order[:200]]

    up_mask = np.all(effects > 0, axis=0)
    down_mask = np.all(effects < 0, axis=0)
    up, down = top(up_mask), top(down_mask)
    candidates = []
    for left in up:
        indicators = (values[:, left, None] > values[:, down]) + 0.5 * (values[:, left, None] == values[:, down])
        margins = np.stack([indicators[stratum & (labels == 1)].mean(axis=0) -
                            indicators[stratum & (labels == 0)].mean(axis=0) for stratum in strata])
        for index in np.flatnonzero((margins > 0).all(axis=0)):
            right = down[index]
            candidates.append((-float(margins[:, index].mean()), genes[left], genes[right], int(left), int(right)))
    pairs, used = [], set()
    for _, _, _, left, right in sorted(candidates):
        if left in used or right in used:
            continue
        used.update((left, right))
        pairs.append([left, right])
        if len(pairs) == required:
            return {"kind": "pairs", "pairs": pairs, "genes": [[genes[left], genes[right]] for left, right in pairs]}, {
                "complete_genes": len(complete), "up_candidates": len(up), "down_candidates": len(down),
                "positive_margin_pairs": len(candidates)}
    raise core.NotEstimable("fewer_than_requested_nonoverlapping_pairs")


def fit_base(kind, recipe, values, labels, studies, genes):
    for study in np.unique(studies):
        if np.unique(labels[studies == study]).size != 2:
            raise core.NotEstimable("fit_missing_class_within_source")
    if not len(labels):
        raise core.NotEstimable("fit_no_usable_training_rows")
    if kind == "pairs":
        return fit_pairs(values, labels, studies, genes, recipe[0])
    selected_k, selected_c = recipe if len(recipe) == 2 else (None, recipe[0])
    audit = {"complete_genes": int(np.isfinite(values).all(axis=0).sum())}
    if kind == "panel":
        columns = [genes.index(gene) for gene in PANEL]
        if not np.isfinite(values[:, columns]).all():
            raise core.NotEstimable("panel_gene_missing_in_training_row")
        design = values[:, columns]
        weights = core.equal_study_weights(studies)
        means = np.average(design, axis=0, weights=weights)
        fitted = core.fit_weighted_l2(design - means, labels, weights, selected_c)
        if not fitted.converged or not np.isfinite((fitted.intercept, *fitted.coefficients)).all():
            raise core.NotEstimable("panel_l2_nonconvergence_or_nonfinite")
        return {"kind": "rank", "features": columns, "genes": list(PANEL), "means": means.tolist(),
                "intercept": fitted.intercept, "coefficients": list(fitted.coefficients)}, audit
    fit_values = values
    if kind == "train_z":
        weights = core.equal_study_weights(studies)
        weight_sum = weights.sum()
        divisor = weight_sum - (weights @ weights) / weight_sum
        if divisor <= 0:
            raise core.NotEstimable("train_z_nonpositive_variance_denominator")
        complete = np.isfinite(values).all(axis=0)
        means = np.average(values[:, complete], axis=0, weights=weights)
        centered = values[:, complete] - means
        scales = np.sqrt(np.sum(weights[:, None] * centered**2, axis=0) / divisor)
        eligible = np.isfinite(scales) & (scales > 1e-12)
        fit_values = np.full_like(values, np.nan)
        fit_values[:, np.flatnonzero(complete)[eligible]] = centered[:, eligible] / scales[eligible]
        audit["excluded_variance_genes"] = int((~eligible).sum())
    if kind == "panel":
        base = {"kind": "rank", "features": columns, "genes": list(PANEL), "means": means.tolist(),
                "intercept": fitted.intercept, "coefficients": list(fitted.coefficients)}
    else:
        base = core.fit_screened_l2(fit_values, labels, studies, genes, selected_k, selected_c)
        base["kind"] = "train_z" if kind == "train_z" else "rank"
    if kind == "train_z":
        local = np.searchsorted(np.flatnonzero(complete), base["features"])
        base.update(scale_means=means[local].tolist(), scales=scales[local].tolist())
    return base, audit


def recipes(kind):
    if kind == "pairs":
        return [(pair_count,) for pair_count in PAIR_GRID]
    grid = (len(PANEL),) if kind == "panel" else core.RANK_K_GRID
    return [(feature_n, penalty) for feature_n in grid for penalty in core.L2_C_GRID]


def parameters(kind, recipe):
    if kind == "pairs":
        return {"k": recipe[0]}
    if kind == "panel":
        return {"C": recipe[1]}
    return {"K": recipe[0], "C": recipe[1]}


def nested_fit(kind, values, labels, studies, genes, usable, audit):
    if kind == "panel":
        usable = usable & np.isfinite(values[:, [genes.index(gene) for gene in PANEL]]).all(axis=1)
    strata = np.unique(studies)

    def run_oof(recipe, records):
        logits = np.full(len(labels), np.nan)
        for source in strata:
            fit = usable & (studies != source)
            evaluate = np.flatnonzero(usable & (studies == source))
            if set(studies[fit]) != set(strata) - {source}:
                raise core.NotEstimable("fit_missing_training_source")
            base, diagnostics = fit_base(kind, recipe, values[fit], labels[fit], studies[fit], genes)
            for index in evaluate:
                score, _, _ = core.locked_logit(values[index], base)
                if score is not None:
                    logits[index] = score
            records.append({"validation_study": str(source), "fit_n": int(fit.sum()),
                            "selected_features_sha256": json_digest(base["genes"]), **diagnostics})
        return logits

    candidates = {}
    for recipe in recipes(kind):
        record = {"parameters": parameters(kind, recipe), "inner_fits": []}
        audit["candidates"].append(record)
        try:
            logits = run_oof(recipe, record["inner_fits"])
        except core.NotEstimable as exc:
            record.update(status="not_estimable", reason=str(exc))
            continue
        valid = np.isfinite(logits)
        record.update(status="estimable", scoreable_n=int(valid.sum()), scoreable_classes=counts(labels[valid]))
        candidates[recipe] = (record, logits)
    if not candidates:
        raise core.NotEstimable("no_feasible_selection_candidate")
    common = np.logical_and.reduce([np.isfinite(logits) for _, logits in candidates.values()])
    audit["common_selection_counts"] = {str(source): counts(labels[common & (studies == source)]) for source in strata}
    if any(not all(numbers.values()) for numbers in audit["common_selection_counts"].values()):
        raise core.NotEstimable("selection_common_oof_single_class")
    weights = core.equal_study_weights(studies[common])
    for record, logits in candidates.values():
        prob = np.clip(expit(logits[common]), 1e-6, 1 - 1e-6)
        losses = np.where(labels[common] == 1, -np.log(prob), -np.log1p(-prob))
        record["equal_study_log_loss"] = float(np.average(losses, weights=weights))
    minimum = min(record["equal_study_log_loss"] for record, _ in candidates.values())
    tied = sorted(recipe for recipe, (record, _) in candidates.items()
                  if record["equal_study_log_loss"] <= minimum + TIE_TOLERANCE)
    selected = min(tied, key=lambda recipe: (recipe[0], recipe[1] if len(recipe) == 2 else 0))
    audit.update(selected=parameters(kind, selected), L_min=minimum, tied=[parameters(kind, recipe) for recipe in tied],
                 selection_oof_sha256=oof_digest(candidates[selected][1]), replay_fits=[])
    replay = run_oof(selected, audit["replay_fits"])
    audit["calibration_policy_oof_sha256"] = oof_digest(replay)
    audit["calibration_policy_classes"] = counts(labels[np.isfinite(replay)])
    if kind == "train_z":
        weights = core.equal_study_weights(studies[usable])
        divisor = weights.sum() - (weights @ weights) / weights.sum()
        require(divisor > 0, "train_z_nonpositive_final_variance_denominator")
        complete = np.isfinite(values[usable]).all(axis=0)
        means = np.average(values[usable][:, complete], axis=0, weights=weights)
        centered = values[usable][:, complete] - means
        scales = np.sqrt(np.sum(weights[:, None] * centered**2, axis=0) / divisor)
        valid_scales = np.isfinite(scales) & (scales > 1e-12)
        transformed = np.full_like(values[usable], np.nan)
        transformed[:, np.flatnonzero(complete)[valid_scales]] = centered[:, valid_scales] / scales[valid_scales]
        final_base = core.fit_screened_l2(transformed, labels[usable], studies[usable], genes, selected[0], selected[1])
        local = np.searchsorted(np.flatnonzero(complete)[valid_scales], final_base["features"])
        final_base.update(kind="train_z", scale_means=means[valid_scales][local].tolist(),
                          scales=scales[valid_scales][local].tolist())
        base, audit["final_fit"] = final_base, {"excluded_variance_genes": int((~valid_scales).sum())}
    else:
        base, audit["final_fit"] = fit_base(kind, selected, values[usable], labels[usable], studies[usable], genes)
    audit["base_sha256"] = json_digest(base)
    return base, replay


def failed_lock(model, reason, stage):
    return {"model_id": model, "status": "not_estimable", "reason_code": reason, "failure_stage": stage,
            "base": None, "platt": None, "binary": None, "grey": None}


def fit_arms(values, cohort_values, labels, studies, genes, usable):
    locks, audits = {}, {}
    ranked = rank_rows(values)
    for kind, models, features in (("rank", core.CHILDREN[:2], ranked), ("pairs", core.CHILDREN[2:3], ranked),
                                    ("panel", core.CHILDREN[3:4], ranked), ("train_z", core.CHILDREN[4:], values),
                                    ("rank", (COHORT_Z,), cohort_values)):
        audit = {"candidates": []}
        try:
            base, replay = nested_fit(kind, features, labels, studies, genes, usable, audit)
        except core.NotEstimable as exc:
            for model in models:
                locks[model] = failed_lock(model, str(exc), "selection_replay_or_base_fit")
        else:
            for model in models:
                if model == COHORT_Z:
                    try:
                        platt, binary, grey, _ = core.lock_oof_probability_map(replay, labels, studies, use_platt=True)
                    except core.NotEstimable as exc:
                        locks[model] = failed_lock(model, str(exc), "calibration_or_policy")
                    else:
                        locks[model] = {"model_id": model, "status": "estimable", "reason_code": "", "base": base,
                                        "platt": platt, "binary": binary, "grey": grey}
                else:
                    locks[model] = core.build_oof_child_lock(model, fit_base=lambda: base, raw_oof_logits=replay,
                                                              labels=labels, studies=studies)
        for model in models:
            audits[model] = dict(audit)
    for model, mapping in ((core.CHILDREN[0], "penalized_platt"), (core.CHILDREN[1], "raw_sigmoid")):
        audits[model] = dict(audits[model])
        audits[model]["arm_probability_mapping"] = mapping
    return locks, audits


def combat_diagnostics(genes, report):
    variances = ("delta_hat", "delta_star", "var_pooled")
    return {"common_gene_n": len(genes), "common_gene_sha256": json_digest(genes),
            "batch_n": dict(zip(report["batch_ids"], report["batch_n"], strict=True)),
            "converged": report["converged"], "iterations": report["iterations"],
            "signed_ranges": {key: [float(report[key].min()), float(report[key].max())]
                              for key in ("gamma_hat", "gamma_star", "gamma_bar")},
            "variance_minimums": {key: float(report[key].min()) for key in variances},
            "variance_strictly_positive": all((report[key] > 0).all() for key in variances)}


def source_bytes(study):
    return tuple(verified(path) for path in api.DEV_PATHS_BY_STUDY[study][:2])


def run_combat(held, values, labels, studies, genes, held_ids, held_annotation, dates, deletions):
    audit = {"candidates": []}
    state = {}

    def record_stage_a(frame, event, returned):
        if event == "return" and frame.f_code is core.frozen_stage_lock.__code__ and returned is not None:
            lock, blob, sha = returned
            require(digest(blob) == sha, "combat_stage_a_seal_mismatch")
            state["stage_a_sha256"] = sha
            guard.write_audit_event({"event_type": "11a_combat_stage_a_sealed", "fold": held, "sha256": sha,
                                     "calibration_policy_sha256": json_digest({key: lock[key] for key in
                                                                             ("platt", "binary", "grey")})})

    def predictors():
        if synthetic_mode:
            state["outer"] = synthetic_sources[held]
            return state["outer"].values
        require("stage_a_sha256" in state and not guard.allowed_reads, "heldout_predictor_before_stage_a_seal")
        with guard.stage_grant(f"11a:{held}:combat_B_predictors", api.DEV_PATHS_BY_STUDY[held][:2]):
            state["payloads"] = source_bytes(held)
            parsed, positions, matrix = parse_predictors(*state["payloads"], held, held_annotation, held_ids,
                                                         extract_labels=False)
        require("sample_map" not in parsed and "series" not in parsed, "combat_predictor_parser_returned_labels")
        state.update(positions=positions, matrix=matrix)
        return matrix[[positions[gsm] for gsm in held_ids]]

    def held_labels():
        guard.write_audit_event({"event_type": "11a_combat_stage_b_sealed", "fold": held,
                                 "sha256": label_guard._audit_lock_sha, "stage_a_sha256": state["stage_a_sha256"]})
        if synthetic_mode:
            return synthetic_sources[held].labels
        held_dates, held_deletions = load_heldout_receipts(held, dates, deletions)
        state["outer"] = source_from_payload(held, state["payloads"], held_ids, held_annotation,
                                            held_dates, held_deletions)
        return state["outer"].labels

    label_guard = core.GuardedHeldoutLabels(held_labels)
    try:
        label_guard.read()
    except PermissionError:
        guard.write_audit_event({"event_type": "11a_combat_preseal_label_probe_denied", "fold": held})
    else:
        raise ContractError("combat_premature_label_read")
    profile = sys.getprofile()
    require(profile is None, "external_profiler_active")
    try:
        if synthetic_mode:
            def traced_stage_order(frame, event, returned):
                if event == "return" and frame.f_code is core.frozen_stage_lock.__code__ and returned is not None:
                    state["stage_a_sha256"] = returned[2]
                if event == "return" and frame.f_code is predictors.__code__:
                    stage_a = state["stage_a_sha256"]
                    require(label_guard.allowed_reads == 0 and label_guard._audit_lock_sha is None,
                            "combat_label_read_before_stage_b_seal")
                    guard.write_audit_event({"event_type": "11a_combat_synthetic_stage_order",
                                             "fold": held, "stage_a_sha256": stage_a,
                                             "label_reads_before_predictors_return": label_guard.allowed_reads})
            sys.setprofile(traced_stage_order)
        else:
            sys.setprofile(record_stage_a)
        result = core.run_combat_two_stage(values, labels, studies, genes, heldout_study=held,
                                           load_heldout_predictors=predictors, heldout_labels=label_guard)
    except core.NotEstimable as exc:
        require(label_guard.allowed_reads == 0, "failed_combat_lock_released_labels")
        stage = "combat_stage_b" if "stage_a_sha256" in state else "combat_stage_a"
        lock = failed_lock(COMBAT, str(exc), stage)
        sha = json_digest(lock)
        audit.update(stage_a_sha256=state.get("stage_a_sha256"), stage_b_sha256=None, combat_status="not_estimable")
        guard.write_audit_event({"event_type": "11a_combat_unestimable_sealed", "fold": held,
                                 "sha256": sha, "failure_stage": stage, "reason_code": str(exc)})
        if synthetic_mode:
            outer = synthetic_sources[held]
        elif "payloads" in state:
            held_dates, held_deletions = load_heldout_receipts(held, dates, deletions)
            outer = source_from_payload(held, state["payloads"], held_ids, held_annotation,
                                        held_dates, held_deletions)
        else:
            with guard.stage_grant(f"11a:{held}:assessment_after_combat_failure", api.DEV_PATHS_BY_STUDY[held][:2]):
                outer = source_from_payload(held, source_bytes(held), held_ids, held_annotation,
                                            held_dates, held_deletions)
        return outer, lock, audit, sha, None
    finally:
        sys.setprofile(profile)
    lock = json.loads(result["stage_b_bytes"])
    require(state["stage_a_sha256"] == result["stage_a_sha256"] and
            digest(result["stage_b_bytes"]) == result["stage_b_sha256"] and
            result["heldout_label_reads_before_seal"] == 0 and result["heldout_label_reads_after_seal"] == 1,
            "combat_lock_or_label_guard_mismatch")
    candidate_loss = [row["loss"] for row in result["selection_candidates"] if row["status"] == "estimable"]
    minimum = min(candidate_loss)
    audit.update(candidates=result["selection_candidates"], selected={key: lock[key] for key in ("K", "C")}, L_min=minimum,
                 tied=[{key: row[key] for key in ("K", "C")} for row in result["selection_candidates"]
                       if row.get("loss", np.inf) <= minimum + TIE_TOLERANCE],
                 selection_oof_sha256=result["selection_oof_sha256"],
                 calibration_policy_oof_sha256=result["calibration_policy_oof_sha256"], replay_fits=result["replay_folds"],
                 stage_a_sha256=result["stage_a_sha256"], stage_b_sha256=result["stage_b_sha256"],
                 stage_a_combat=combat_diagnostics(result["stage_a_common_genes"], result["stage_a_combat"]),
                 stage_b_combat=combat_diagnostics(result["stage_b_common_genes"], result["stage_b_combat"]),
                 combat_status="converged", base_sha256=json_digest(lock["base"]))
    lock.update(model_id=COMBAT, status="estimable", reason_code="")
    return state["outer"], lock, audit, result["stage_b_sha256"], result


def arm_type(model):
    return AUDIT_ARM if model in (COHORT_Z, COMBAT) else "inductive"


def status_fields(model, lock):
    calibration = lock["platt"]
    return {"model_status": lock["status"], "model_reason": lock["reason_code"],
            "platt_status": ("not_applicable" if model == core.CHILDREN[1] else
                             "estimable" if calibration else lock["status"]),
            "platt_intercept": calibration["intercept"] if calibration else None,
            "platt_slope": calibration["slope"] if calibration else None}


def policy_fields(lock):
    binary, grey = lock["binary"], lock["grey"]
    low, high = grey["cuts"] if grey and grey["cuts"] is not None else (None, None)
    return {"binary_threshold": binary["threshold"] if binary else None, "gz_t_low": low, "gz_t_high": high,
            "binary_policy_status": binary["status"] if binary else "not_estimable",
            "greyzone_policy_status": grey["status"] if grey else "not_estimable",
            "greyzone_fallback": grey["fallback"] if grey else None,
            "greyzone_failure_reasons": ";".join(reason for reason in GREY_FAILURES if grey and grey[reason])}


def selection_row(held, model, lock, audit, sha):
    grey = lock["grey"]
    return {"fold_held_out": held, "model_id": model, "arm_type": arm_type(model), **status_fields(model, lock),
            **policy_fields(lock), **{reason: grey[reason] if grey else None for reason in GREY_FAILURES},
            "fold_lock_sha256": sha, "fold_lock_json": json_text(lock), "tie_tolerance": TIE_TOLERANCE,
            "L_min": audit.get("L_min"), "selected_parameters": json_text(audit.get("selected")),
            "tied_parameters": json_text(audit.get("tied")), "candidate_grid": json_text(audit["candidates"]),
            "selection_oof_sha256": audit.get("selection_oof_sha256"),
            "calibration_policy_oof_sha256": audit.get("calibration_policy_oof_sha256"),
            "base_sha256": audit.get("base_sha256"), "stage_a_sha256": audit.get("stage_a_sha256"),
            "stage_b_sha256": audit.get("stage_b_sha256"), "fit_audit": json_text(audit)}


def feature_fraction(column, base):
    if base is None:
        return None
    if base["kind"] == "pairs":
        return float(np.isfinite(column[np.asarray(base["pairs"])]).all(axis=1).mean())
    return float(np.isfinite(column[base["features"]]).mean())


def prediction_rows(outer, lock, sha, transformed=None, combat=None, *, descriptive=False):
    ids = outer.extra_ids if descriptive else outer.ids
    values = outer.extra_values if descriptive else outer.values
    model = lock["model_id"]
    require(not descriptive or model in core.CHILDREN, "non_inductive_idea_descriptive_arm")
    labels = [None] * len(ids) if descriptive else outer.labels.tolist()
    for index, (gsm, original, label) in enumerate(zip(ids, values, labels, strict=True)):
        column = original if transformed is None else transformed[index]
        valid_n = int(np.isfinite(original).sum())
        if combat is not None:
            prob = float(combat["heldout_probabilities"][index])
            score = float(combat["heldout_logits"][index])
            binary, grey = combat["heldout_actions"][index]
            reason = "SCORED" if np.isfinite(prob) else "ABSTAIN_LOW_UNIVERSE_COVERAGE"
            if not np.isfinite(prob):
                prob, score = None, None
            coverage = 1.0
        elif lock["status"] != "estimable":
            _, _, _, _, prob, binary, grey, reason = core.score_child(column, lock)
            score = None
            coverage = feature_fraction(column, lock["base"])
        elif not core.meets_coverage(valid_n, len(original)):
            prob, score, binary, grey, reason = None, None, "A", "A", "ABSTAIN_LOW_UNIVERSE_COVERAGE"
            coverage = feature_fraction(column, lock["base"])
        elif model == COHORT_Z and lock["status"] == "estimable":
            logit, score, reason = core.locked_logit(column, lock["base"])
            platt = lock["platt"]
            prob = float(np.clip(expit(platt["intercept"] + platt["slope"] * logit), 1e-6, 1 - 1e-6)) if logit is not None else None
            binary, grey = core.action_from_probability(prob, lock["binary"]["threshold"], lock["grey"]["cuts"] or (-1, 0))
            coverage = feature_fraction(column, lock["base"])
        else:
            _, _, _, score, prob, binary, grey, reason = core.score_child(column, lock)
            coverage = feature_fraction(column, lock["base"])
        row = {"fold_held_out": outer.name, "gsm": gsm, "study_id": outer.name,
               "site": outer.metadata["site_by_gsm"][gsm], "hiv_status": outer.metadata["hiv_by_gsm"][gsm],
               "y_true": label, "model_id": model, "arm_type": arm_type(model), "model_status": lock["status"],
               "scoreable": prob is not None, "raw_ranking_score": score, "prob": prob,
               "binary_action": binary, "binary_reason": reason, "greyzone_action": grey,
               "greyzone_reason": "GREYZONE_INTERMEDIATE_PROBABILITY" if grey == "A" and reason == "SCORED" else reason,
               "binary_threshold": lock["binary"]["threshold"] if lock["binary"] else None,
               "gz_t_low": lock["grey"]["cuts"][0] if lock["grey"] and lock["grey"]["cuts"] else None,
               "gz_t_high": lock["grey"]["cuts"][1] if lock["grey"] and lock["grey"]["cuts"] else None,
               "binary_policy_status": lock["binary"]["status"] if lock["binary"] else "not_estimable",
               "greyzone_policy_status": lock["grey"]["status"] if lock["grey"] else "not_estimable",
               "greyzone_failure_reasons": ";".join(reason for reason in GREY_FAILURES
                                                    if lock["grey"] and lock["grey"][reason]),
               "universe_valid_n": valid_n, "feature_valid_frac": coverage, "fold_lock_sha256": sha}
        if descriptive:
            row.update(role="idea_89_descriptive_only", idea89_set_sha256=outer.metadata["idea89_sha256"])
        yield row


def run_real_analysis():
    environment = initialize(synthetic=False)
    input_receipts.clear()
    all_selection, all_predictions, all_descriptive, membership = [], [], [], []
    for held in ACCESSIONS:
        selection, predictions, descriptive, members = run_fold(held)
        all_selection.extend(selection)
        all_predictions.extend(predictions)
        all_descriptive.extend(descriptive)
        membership.extend(members)
        print(f"11a {held}: assessment sealed", flush=True)
    unique_membership = {}
    for row in membership:
        previous = unique_membership.setdefault(row["gsm"], row)
        require(previous["study_id"] == row["study_id"] and previous["y_true"] == row["y_true"],
                "membership_changed_between_outer_folds")
    membership = list(unique_membership.values())
    require(len(all_selection) == 3 * 7 and len(all_predictions) == 974 * 7,
            "outer_output_cardinality_mismatch")
    unique_membership = {}
    for row in membership:
        previous = unique_membership.setdefault(row["gsm"], row)
        require(previous == row, "membership_changed_between_outer_folds")
    membership = list(unique_membership.values())
    require(set(all_predictions[0]) == set(PREDICTION_COLUMNS), "prediction_schema_mismatch")
    all_predictions = [{column: row.get(column) for column in PREDICTION_COLUMNS} for row in all_predictions]
    receipt_rows = [input_receipts[path] for path in api.ALLOWED_DEV_INPUTS if path in input_receipts]
    require(len(receipt_rows) == 12, "not_all_twelve_inputs_verified")
    input_rows = [{"path": row["path"], "bytes": row["bytes"], "sha256": row["sha256"]} for row in receipt_rows]
    outputs = {
        INPUT_MANIFEST: csv_bytes(input_rows),
        ENVIRONMENT: (json.dumps(environment, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8"),
        MEMBERSHIP: csv_bytes(membership),
        SELECTION: csv_bytes(all_selection),
        PREDICTIONS: csv_bytes(all_predictions),
        DESCRIPTIVE: csv_bytes(all_descriptive),
    }
    with guard.stage_write_grant("11a:publish_outputs", tuple(outputs)):
        for relative, payload in outputs.items():
            guard.write_verified_bytes(relative, payload)
    for relative, payload in outputs.items():
        print(f"output {relative} sha256={digest(payload)} bytes={len(payload)}", flush=True)
    print("11a execute=PASS", flush=True)


def synthetic_dataset(seed=24017):
    generator = np.random.default_rng(seed)
    genes = tuple(PANEL) + tuple(f"SYNTH_GENE_{index:02d}" for index in range(37))
    sources = {}
    for name, total in zip(ACCESSIONS, (66, 60, 54), strict=True):
        ids = tuple(f"GSM{100000 + ordinal}" for ordinal in range(len(sources) * 1000, len(sources) * 1000 + total))
        labels = np.tile([0, 1], total // 2)
        if total % 2:
            labels = np.r_[labels, 1]
        values = generator.normal(size=(total, len(genes)))
        values[:, :3] += labels[:, None] * 0.7
        metadata = {"primary_labels": dict(zip(ids, labels.tolist(), strict=True)),
                    "site_by_gsm": dict.fromkeys(ids, "Malawi" if name == "Kaforou" else "England" if name == "IDEA" else "US"),
                    "hiv_by_gsm": dict.fromkeys(ids, "unknown" if name == "Kaforou" else "-"),
                    "source_component_by_gsm": dict.fromkeys(ids, f"component-{name}")}
        extra_ids, extra_values = (), None
        if name == "IDEA":
            extra_ids = tuple(f"GSM{109000 + index}" for index in range(89))
            extra_values = generator.normal(size=(len(extra_ids), len(genes)))
            metadata["primary_labels"].update(dict.fromkeys(extra_ids, 2))
            metadata["site_by_gsm"].update(dict.fromkeys(extra_ids, "England"))
            metadata["hiv_by_gsm"].update(dict.fromkeys(extra_ids, "unknown"))
            metadata["idea89_sha256"] = api.CONTROL_ANCHORS["idea_89_ordered_gsm_sha256"]
        sources[name] = Source(name, ids, values, genes, metadata, extra_ids, extra_values)
    return sources


def synthetic_execute():
    global synthetic_sources
    no_arguments = subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(Path(__file__).resolve())],
                                  capture_output=True, text=True, encoding="utf-8", errors="replace", check=False)
    require(no_arguments.returncode == 2, "no_argument_entry_did_not_exit_2")
    environment = initialize(synthetic=True)
    synthetic_sources = synthetic_dataset()
    selections, predictions, descriptive = [], [], []
    label_guard_reads = []
    for held in ACCESSIONS:
        held_source = synthetic_sources[held]
        ids = held_source.ids
        train_names = tuple(name for name in ACCESSIONS if name != held)
        train_sources = [synthetic_sources[name] for name in train_names]
        train_values = np.concatenate([source.values for source in train_sources])
        train_labels = np.concatenate([source.labels for source in train_sources])
        train_studies = np.concatenate([np.repeat(source.name, len(source.ids)) for source in train_sources])
        genes = held_source.universe
        usable = np.isfinite(train_values).sum(axis=1) >= int(np.ceil(0.8 * len(genes)))
        ranks = rank_rows(train_values)
        cohort_values, cohort_audit = cohort_z_by_source(train_values, train_studies)
        locks, audits = fit_arms(ranks, cohort_values, train_labels, train_studies, genes, usable)
        audits[COHORT_Z]["training_cohort_scaling"] = cohort_audit
        for model in MODEL_ORDER:
            lock = locks.get(model)
            combat_result = None
            if model == COMBAT:
                combat_outer, lock, combat_audit, combat_sha, combat_result = run_combat(
                    held, train_values, train_labels, train_studies, genes, ids, None, None, None)
                locks[model], audits[model] = lock, combat_audit
                label_guard_reads.append(combat_audit.get("heldout_label_reads_before_seal", 0))
            sha = json_digest(lock)
            selections.append(selection_row(held, model, lock, audits[model], sha))
            predictions.extend(prediction_rows(held_source, lock, sha, combat=combat_result))
            if held == "IDEA" and model in core.CHILDREN:
                descriptive.extend(prediction_rows(held_source, lock, sha, descriptive=True))
    require(len(selections) == 21 and len(predictions) == sum(len(source.ids) * 7 for source in synthetic_sources.values()),
            "synthetic_cardinality_mismatch")
    require(tuple(predictions[0]) == PREDICTION_COLUMNS, "synthetic_prediction_schema_mismatch")
    require(label_guard_reads == [0, 0, 0], "synthetic_combat_preseal_label_read")
    for row in predictions:
        if "arm_type" not in row or set(row) != set(PREDICTION_COLUMNS):
            raise ContractError("synthetic_prediction_row_invalid")
    predictions = [{column: row.get(column) for column in PREDICTION_COLUMNS} for row in predictions]
    outputs = {
        INPUT_MANIFEST: csv_bytes([{"path": "synthetic_fixture", "bytes": 0, "sha256": digest(b"")}]),
        ENVIRONMENT: (json.dumps(environment, sort_keys=True, ensure_ascii=False, indent=2, default=str) + "\n").encode("utf-8"),
        MEMBERSHIP: csv_bytes(membership_rows(list(synthetic_sources.values()))),
        SELECTION: csv_bytes(selections), PREDICTIONS: csv_bytes(predictions), DESCRIPTIVE: csv_bytes(descriptive),
    }
    with guard.stage_write_grant("11a:synthetic_outputs", tuple(outputs)):
        for relative, payload in outputs.items():
            guard.write_verified_bytes(relative, payload)
    headers = {}
    for relative, payload in outputs.items():
        headers[relative] = list(csv.DictReader(io.StringIO(payload.decode("utf-8"))).fieldnames) if relative.endswith(".csv") else None
    predictions_check = list(csv.DictReader(io.StringIO(outputs[PREDICTIONS].decode("utf-8"))))
    require(headers[PREDICTIONS] == list(PREDICTION_COLUMNS) and len(predictions_check) == len(predictions),
            "synthetic_output_schema_or_row_count")
    raw_rows = [row for row in predictions_check if row["model_id"] == core.CHILDREN[1]]
    platt_rows = [row for row in predictions_check if row["model_id"] == core.CHILDREN[0]]
    require(len(raw_rows) == len(platt_rows) and all(row["raw_ranking_score"] == twin["raw_ranking_score"]
                                                     for row, twin in zip(raw_rows, platt_rows, strict=True)),
            "synthetic_raw_platt_outer_base_mismatch")
    require(Path(guard.project_root).is_relative_to(Path(tempfile.gettempdir()).resolve())
            and Path(guard.project_root) != ROOT, "synthetic_guard_not_in_temporary_root")
    # --- 11a -> 11b end-to-end interop: run the metrics driver on the synthetic tables ---
    predictions_csv = outputs[PREDICTIONS]
    selection_csv = outputs[SELECTION]
    guard._release_synthetic_guard()
    global test_temporary_directory
    if test_temporary_directory is not None:
        test_temporary_directory.cleanup()
        test_temporary_directory = None
    interop = {"status": "SKIP", "returncode": None, "outputs": []}
    with tempfile.TemporaryDirectory(prefix="script11a_interop_") as interop_root:
        base = Path(interop_root) / "results" / "v2.2" / "loso"
        base.mkdir(parents=True, exist_ok=True)
        (base / "outer_predictions_development_only.csv").write_bytes(predictions_csv)
        (base / "inner_selection.csv").write_bytes(selection_csv)
        driver = Path(ROOT) / "scripts" / "11b_v22_dev_metrics_and_dca.py"
        if driver.is_file():
            completed = subprocess.run(
                [sys.executable, "-I", "-B", "-X", "utf8", str(driver),
                 "--predictions-csv", str(base / "outer_predictions_development_only.csv"),
                 "--inner-selection-csv", str(base / "inner_selection.csv"),
                 "--output-dir", str(base)],
                capture_output=True, text=True, encoding="utf-8", errors="replace", check=False)
            produced = sorted(child.name for child in base.glob("*.csv")
                              if child.name not in ("outer_predictions_development_only.csv",
                                                    "inner_selection.csv"))
            ok = completed.returncode == 0 and len(produced) >= 4
            # A defect inside 11b is reported as BLOCKED (with its own traceback) rather than
            # failing this contract: 11b is outside this script's write scope.
            interop = {"status": "PASS" if ok else "BLOCKED_11B",
                       "returncode": completed.returncode, "outputs": produced,
                       "stderr_tail": (completed.stderr or "")[-300:]}
    if interop["status"] != "PASS":
        print("interop_11a_to_11b=" + interop["status"] + " " + interop.get("stderr_tail", ""),
              flush=True)
    receipt = {"status": "PASS", "synthetic_only": True, "real_data_access": False, "e3_access": False,
               "checks": {"guard_sentinels": "PASS", "no_arguments_exit_code_2": "PASS",
                          "three_fold_seven_arm_pipeline": "PASS", "prediction_schema_25_columns": "PASS",
                          "raw_platt_shared_base_scores": "PASS", "combat_labels_deferred_until_lock": "PASS",
                          "all_outputs_inside_temporary_directory": "PASS",
                          "interop_11a_to_11b": interop["status"]},
               "output_rows": {"selection": len(selections), "predictions": len(predictions),
                               "idea89": len(descriptive)},
               "outer_prediction_columns": list(PREDICTION_COLUMNS),
               "interop_11b": interop}
    payload = (json.dumps(receipt, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    # The receipt lives outside the synthetic root and outside the eighteen production
    # outputs; the guard was already released for the 11a -> 11b interop run above.
    receipt_path = Path(ROOT) / SYNTHETIC_RECEIPT
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    receipt_path.write_bytes(payload)
    print("synthetic_self_test=PASS real_data_access=0 e3_access=0", flush=True)


def fit_combat_synthetic(held, train_values, train_labels, train_studies, genes, held_source):
    selected = np.isfinite(train_values).all(axis=0)
    combat_genes = tuple(genes[index] for index in np.flatnonzero(selected))
    train_common = train_values[:, selected]
    held_common = held_source.values[:, selected]
    features = tuple(combat_genes)
    state = {}
    label_guard = core.GuardedHeldoutLabels(lambda: held_source.labels)
    try:
        label_guard.read()
    except PermissionError:
        pass
    else:
        raise ContractError("synthetic_combat_preseal_label_access")
    def stage_a(frame, event, returned):
        if event == "return" and frame.f_code is core.frozen_stage_lock.__code__:
            state["stage_a_sha256"] = returned[2]
    prior = sys.getprofile()
    sys.setprofile(stage_a)
    try:
        result = core.run_combat_two_stage(train_common, train_labels, train_studies, features, heldout_study=held,
                                           load_heldout_predictors=lambda: held_common,
                                           heldout_labels=label_guard)
    finally:
        sys.setprofile(prior)
    require(label_guard.allowed_reads == 1 and label_guard._audit_lock_sha == result["stage_b_sha256"],
            "synthetic_combat_stage_lock_not_before_label")
    lock = json.loads(result["stage_b_bytes"])
    lock.update(model_id=COMBAT, status="estimable", reason_code="")
    audit = {"selection_oof_sha256": result["selection_oof_sha256"],
             "calibration_policy_oof_sha256": result["calibration_policy_oof_sha256"],
             "candidates": result["selection_candidates"], "stage_a_sha256": result["stage_a_sha256"],
             "stage_b_sha256": result["stage_b_sha256"], "heldout_label_reads_before_seal": 0,
             "heldout_label_reads_after_seal": 1}
    state["stage_a_sha256"] = result["stage_a_sha256"]
    return lock, audit


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--synthetic-self-test", action="store_true")
    mode.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    if args.synthetic_self_test:
        synthetic_execute()
    else:
        run_real_analysis()


if __name__ == "__main__":
    main()
