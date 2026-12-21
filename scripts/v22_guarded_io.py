from __future__ import annotations

import builtins
import contextlib
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
from statistics import median
import sys
import tempfile
from collections import Counter, defaultdict
from contextvars import ContextVar
from itertools import chain
from math import isfinite
from typing import Any, Iterable


PROJECT_ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parent.parent))
ACCESS_LOG = "logs/v2.2/dev_access.jsonl"
ALLOWED_DEV_INPUTS = {
    "data/raw/GSE144127_series_matrix.txt.gz": "12cf4bc2d7695e5ec0b125a53a13984fe5fb904c8679ab6ef4df913b44340850",
    "data/raw/GSE144127_series_record.txt": "dd3d044f913ab416068e6ab67a933a71428e0d0276a28657115cdaa36c7048dd",
    "data/raw/GSE37250_series_matrix.txt.gz": "1920710b719d9f4e28b658538239c3a2721fac77815b2c292c2c5866da64f243",
    "data/raw/GSE37250_series_record.txt": "46c6867c2f0b8f12d97267b4e5464e0d2d546306d3bd7fb08e1045b70a005c00",
    "data/raw/GSE73408_series_matrix.txt.gz": "39ec5d8cd3c33197b9608e386ebd50c4f4c685b0c52524a800b4100c988b3144",
    "data/raw/GSE73408_series_record.txt": "35cfba914c665540697dd9f2b386149999d70f1490b20616a4e0b691ecfae351",
    "manifests/v1.4/loso_candidate_assignments.csv": "fb9664c76f8ec3be369d06944da20e3f8a3f3098b6f7b46ecf3aa0fad77fa8e7",
    "manifests/v1.4/idea_date_missing.csv": "0cf6cb316e5171eaa95f4040c49ed98d9768ab2d93d6ead80f94d365a9521b11",
    "manifests/v1.4/kaforou_51_deletion_plan.csv": "f078a0d014f00e7150b95b39bd274572cca71daab06dc300c7ea778be7d7c4f2",
    "manifests/v1.3/kaforou_surplus_plausible_gsms.csv": "bf53bcfab6547a087b38233f1a8f1ae9664079bb1a91f52c242ec890073349d1",
    "manifests/v1.2/frozen_annotation_universe.csv": "46a5249738fe3a15d79a13ac157743721bc9e452486e5eccf4497305f1281735",
    "manifests/v1.4/annotation_targets.csv": "3a8c98a08b2cfcb31837da7f14b06621624ce259a197028c7f067ac0d431a4a6",
}
CONTROL_ANCHORS = {
    "sap_v2_2_sha256": "3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481",
    "run6_sha256": "193a9db76db48e4203fcc59d2bc010252146d2b416ce8342ba11b77fbd44b5fb",
    "phase3_v22_core_sha256": "498a242c4a2a7efa853056f27064097d53ef078849aa8deb5cd9b8d74c81225e",
    "idea_89_ordered_gsm_sha256": "13ea94b60e81e3889fc0c1f813c72121e007f9b53060d471fe3639b23480a47f",
    "study_header_sha256": {
        "IDEA": "af9a7e5f579482eeff3b407d02ebddc0aead9f644c7aa6179d800739e4155d7a",
        "Kaforou": "8f93dfe96c1b417103351be1354c58bd45950672669542801fa34ebda8809b79",
        "Walter": "4a830960f90513dedf715c55d7fc791d5d2e3b6e8c42b4baac5bd93fdc08374e",
    },
    "study_header_hash_encoding": "sha256(UTF-8, ordered GSM keys joined by LF with terminal LF)",
    "published_sources": {
        "IDEA": {"columns": 628, "finite_any_genes": 14149, "universe_n": 16829},
        "Kaforou": {"columns": 537, "finite_any_genes": 16829, "universe_n": 16829},
        "Walter": {"columns": 109, "finite_any_genes": 16789, "universe_n": 16829},
    },
    "dev_dev_edges": {
        "IDEA|Kaforou": "sourced_no_overlap",
        "IDEA|Walter": "sourced_no_overlap",
        "Kaforou|Walter": "sourced_no_overlap",
    },
    "cross_study_exact_specimen_links": {},
}
CONTROL_FILE_HASHES = {
    "protocol/PRE_REGISTERED_SAP_v2.0.md": "40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7",
    "protocol/PRE_REGISTERED_SAP_v2.1.md": "78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c",
    "protocol/PRE_REGISTERED_SAP_v2.2.md": CONTROL_ANCHORS["sap_v2_2_sha256"],
    "logs/v2.2/synthetic_gate_results_run6.json": CONTROL_ANCHORS["run6_sha256"],
    "scripts/phase3_v22_core.py": CONTROL_ANCHORS["phase3_v22_core_sha256"],
}
ALL_PINNED_FILES = ALLOWED_DEV_INPUTS | CONTROL_FILE_HASHES

# The eighteen SAP-declared development artefacts.  Nothing else may ever be written.
ALLOWED_DEV_OUTPUTS = {
    "manifests/v2.2/input_sha256.csv",
    "manifests/v2.2/environment.json",
    "manifests/v2.2/fold_membership.csv",
    "manifests/v2.2/locked_model_children_sha256.csv",
    "manifests/v2.2/phase3_n1_acceptance.json",
    "manifests/v2.2/dev_results_sha256.csv",
    "models/v2.2/locked_primary_bundle_v2.2.json",
    "models/v2.2/locked_no_capetown_bundle_v2.2.json",
    "results/v2.2/loso/inner_selection.csv",
    "results/v2.2/loso/outer_metrics.csv",
    "results/v2.2/loso/outer_actions_aggregate.csv",
    "results/v2.2/loso/outer_predictions_development_only.csv",
    "results/v2.2/loso/ablation_metrics.csv",
    "results/v2.2/loso/dca.csv",
    "results/v2.2/loso/idea_89_high_probability_descriptive.csv",
    "results/v2.2/sensitivity/kaforou_51way_long.csv",
    "results/v2.2/sensitivity/kaforou_51way_summary.csv",
    "reports/PHASE3_V2_2_DEV_REPORT.md",
}

# Permanent write denial, checked before any grant is honoured.
DENIED_WRITE_PREFIXES = (
    "results/v2.2/e3_amended",
    "logs/v2.2/e3_amended_access_aggregate.jsonl",
    "protocol/",
    "data/",
    "manifests/v1.",
    "logs/phase3a/",
    "results/e3_locked/",
)

# Only these parents may ever be created by an authorised write stage.
ALLOWED_WRITE_DIRS = (
    "manifests",
    "manifests/v2.2",
    "models",
    "models/v2.2",
    "results",
    "results/v2.2",
    "results/v2.2/loso",
    "results/v2.2/sensitivity",
    "reports",
)
STUDIES = ("IDEA", "Kaforou", "Walter")
DEV_PATHS_BY_STUDY = {
    "IDEA": ("data/raw/GSE144127_series_matrix.txt.gz",
             "data/raw/GSE144127_series_record.txt",
             "manifests/v1.4/idea_date_missing.csv"),
    "Kaforou": ("data/raw/GSE37250_series_matrix.txt.gz", "data/raw/GSE37250_series_record.txt",
                "manifests/v1.4/kaforou_51_deletion_plan.csv",
                "manifests/v1.3/kaforou_surplus_plausible_gsms.csv"),
    "Walter": ("data/raw/GSE73408_series_matrix.txt.gz",
               "data/raw/GSE73408_series_record.txt"),
}
COMMON_DEV_PATHS = ("manifests/v1.4/loso_candidate_assignments.csv",
                    "manifests/v1.2/frozen_annotation_universe.csv",
                    "manifests/v1.4/annotation_targets.csv")


DISCLOSURES = (
    {
        "event_id": "retrospective_disclosure_A",
        "event_type": "retrospective_disclosure",
        "evidence_kind": "executor_report_and_independent_content_review",
        "text": "据执行员补报，在安装 Step 2/3 专用护栏之前的盘点中，`phase3a_data.edges()` 经 `read_csv(EDGES)` 整体读取并解析 `manifests/v1.4/provenance_edges.csv`，随后仅输出 `len(e)=66`；`exact_links()` 整体读取 `manifests/public_identity_links.csv`。此外，此前曾只读 `manifests/v1.4/phase3_results_sha256.csv`、`manifests/v1.4/raw_files_sha256.csv`、`manifests/v1.4/evidence_artifact_sha256.csv` 和 `logs/phase3a/phase3_analysis_lock.json`。独立评审核验：第一份含 Turner E3 的研究级溯源元数据，不含受保护的逐人数据或评估结果；第二份仅含非 E3 GEO 技术重测标本链接；后四份是历史路径、预存摘要及锁元数据，读取它们不等于打开或现场哈希所指目标。据执行员确认，该次盘点及停步期间未启动 Step 2/3，未访问或现场哈希 E3 原始矩阵、SDRF、逐人数据或受保护结果，未创建 E3 产物、收据或日志。这里披露的是六项历史或非白名单读取，不声称从未读取含 E3 引用或研究级元数据的文件；也不将执行员陈述冒充历史机器迹线。",
        "paths": [
            "manifests/v1.4/provenance_edges.csv",
            "manifests/public_identity_links.csv",
            "manifests/v1.4/phase3_results_sha256.csv",
            "manifests/v1.4/raw_files_sha256.csv",
            "manifests/v1.4/evidence_artifact_sha256.csv",
            "logs/phase3a/phase3_analysis_lock.json",
        ],
        "confirmed_concurrent_development_inventory": [],
        "inventory_evidence_status": "No additional paths independently confirmed for this event; separate reads are listed in B and C.",
        "historical_timestamp_recorded": False,
        "runtime_trace": False,
    },
    {
        "event_id": "retrospective_disclosure_B",
        "event_type": "retrospective_disclosure",
        "evidence_kind": "executor_report",
        "text": "据执行员披露，安装专用默认拒绝护栏与运行合成哨兵前，曾用 PowerShell 对 12 项已核定纯开发白名单文件计算 SHA-256（12/12 匹配，未解析矩阵或标签，未读取白名单外文件或 E3，未拟合模型），不并入此前六项记录，不冒充实时迹线，也不替代护栏内按折正式验哈希。",
        "paths": list(ALLOWED_DEV_INPUTS),
        "reported_result": "12/12 hashes matched",
        "historical_timestamp_recorded": False,
        "runtime_trace": False,
    },
    {
        "event_id": "retrospective_disclosure_C",
        "event_type": "retrospective_disclosure",
        "evidence_kind": "executor_report",
        "text": "据执行员披露，启用专用护栏并通过合成哨兵后，曾在 `-I -B -S` 进程中运行临时格式探针，读取并哈希三份纯开发清单，并在未先核验 IDEA 压缩矩阵 SHA-256 的情况下读取其 `!Sample_` 元数据。探针计划扫描至表达矩阵起始标记，因 Windows 控制台编码错误退出，未持久化访问迹线，无法确认是否到达标记。未复用探针内容作为分析依据。据执行员报告，该探针未读取白名单外文件或 E3。此事件与 A、B 独立记录。",
        "paths": [
            "manifests/v1.4/loso_candidate_assignments.csv",
            "manifests/v1.2/frozen_annotation_universe.csv",
            "manifests/v1.4/annotation_targets.csv",
            "data/raw/GSE144127_series_matrix.txt.gz",
        ],
        "known_read_extent": "The probe hashed the three listed CSV files and read IDEA sample metadata before matrix verification. Reaching the expression-table start was not verified.",
        "hash_before_matrix_metadata_read": False,
        "runtime_trace_persisted": False,
        "runtime_trace": False,
        "historical_timestamp_recorded": False,
    },
)


class _AccessDenied(PermissionError):
    pass


class DevStageGuard:
    """Install once, initialize disclosures, and grant only the current fold's pinned files."""

    _active: DevStageGuard | None = None

    def __init__(self, project_root: str | os.PathLike[str] = PROJECT_ROOT,
                 audit_log_path: str | os.PathLike[str] = ACCESS_LOG, *,
                 _test_expected_inputs: dict[str, str] | None = None):
        self.project_root = Path(project_root).resolve()
        self.root_key = os.path.normcase(os.path.realpath(self.project_root))
        self.audit_rel = self._normalize_rel(os.fspath(audit_log_path))
        if self.audit_rel != ACCESS_LOG:
            raise ValueError("the audit log must use the designated development path")
        self.audit_path = self.project_root / ACCESS_LOG
        pins = ALL_PINNED_FILES
        if _test_expected_inputs is not None:
            if (not self.project_root.is_relative_to(Path(tempfile.gettempdir()).resolve())
                    or not self.project_root.name.startswith("v22-guard-selfcheck-")):
                raise ValueError("fixture pins require a temporary synthetic root")
            pins = _test_expected_inputs
        if any(not re.fullmatch(r"[0-9a-f]{64}", digest) for digest in pins.values()):
            raise ValueError("input pins must be complete SHA-256 digests")
        self.expected = {self._normalize_rel(path): (path, digest) for path, digest in pins.items()}
        self.allowed_reads: set[str] = set()
        self.allowed_writes: set[str] = {self.audit_rel}
        self.stage_name = "startup_default_deny"
        self.events: list[dict[str, Any]] = []
        self._internal_read = ContextVar("validated_input_path", default=None)
        self._internal_log = ContextVar("audit_log_access", default=False)
        self._internal_write = ContextVar("authorised_output_write", default=None)
        self.write_grants: set[str] = set()
        self._probing = ContextVar("synthetic_denial_probe", default=False)
        self._installed = False
        self._failed = False
        self._test_root = self.project_root if _test_expected_inputs is not None else None
        self._original_builtin_open = builtins.open
        self._original_io_open = io.open
        self._original_path_open = Path.open
        self.runtime_roots = {Path(sys.base_prefix).resolve(), Path(sys.prefix).resolve()}

    @staticmethod
    def _normalize_rel(value: str) -> str:
        normalized = value.replace("\\", "/")
        path = Path(normalized)
        if path.anchor or ":" in normalized or any(part in ("", ".", "..") for part in normalized.split("/")):
            raise ValueError(f"path must be a normalized relative path: {value}")
        return os.path.normcase(normalized).replace("\\", "/").casefold()

    def _resolve(self, file: Any) -> tuple[Path, str | None]:
        path = Path(os.fsdecode(os.fspath(file)))
        lexical = Path(os.path.abspath(path))
        resolved = path.resolve()
        lexical_key = os.path.normcase(os.path.abspath(lexical))
        resolved_key = os.path.normcase(os.path.realpath(resolved))
        inside = lambda candidate: candidate == self.root_key or candidate.startswith(self.root_key + os.sep)
        if not (inside(lexical_key) or inside(resolved_key)):
            return resolved, None
        if not inside(lexical_key) or not inside(resolved_key):
            raise PermissionError("path alias crosses project-root boundary")
        lexical_rel = os.path.relpath(lexical_key, self.root_key).replace("\\", "/")
        resolved_rel = os.path.relpath(resolved_key, self.root_key).replace("\\", "/")
        if lexical_rel != resolved_rel:
            raise PermissionError("symlink/reparse alias is denied")
        return resolved, resolved_rel.casefold()

    @staticmethod
    def _is_write(mode: str = "r", flags: int | None = None) -> bool:
        return any(char in mode for char in "wax+") or bool(flags and flags & (os.O_WRONLY | os.O_RDWR | os.O_APPEND | os.O_CREAT | os.O_TRUNC))

    def _check(self, file: Any, mode: str = "r", flags: int | None = None) -> None:
        if isinstance(file, int):
            self._deny("file-descriptor opens are denied by the project guard")
        try:
            path, rel = self._resolve(file)
        except PermissionError as exc:
            self._deny(str(exc))
        write = self._is_write(mode, flags)
        if rel is None:
            if not write and any(path.is_relative_to(root) for root in self.runtime_roots):
                return
            self._deny("outside-project file access is denied")
        if write:
            granted = self._internal_write.get()
            allowed = ((self._internal_log.get() and rel == self.audit_rel and rel in self.allowed_writes)
                       or (granted is not None and granted == rel and rel in self.write_grants
                           and rel in ALLOWED_DEV_OUTPUTS
                           and not any(rel.startswith(prefix) for prefix in DENIED_WRITE_PREFIXES)))
        else:
            allowed = (self._internal_read.get() == rel and rel in self.allowed_reads) or (self._internal_log.get() and rel == self.audit_rel)
        self.events.append({"event": "guard_open", "stage": self.stage_name, "path": rel,
                            "operation": "write" if write else "read", "allowed": allowed})
        if not allowed:
            if not self._internal_log.get() and not self._probing.get():
                self._append_audit_line({"event_type": "project_open_denied", "stage": self.stage_name,
                                         "path": rel, "operation": "write" if write else "read"})
            self._deny(f"default-deny project path: {rel}")

    def _deny(self, message: str) -> None:
        if not self._probing.get():
            self._failed = True
        raise _AccessDenied(message)

    def _builtin_open(self, file, mode="r", *args, **kwargs):
        self._check(file, mode)
        return self._original_builtin_open(file, mode, *args, **kwargs)

    def _io_open(self, file, mode="r", *args, **kwargs):
        self._check(file, mode)
        return self._original_io_open(file, mode, *args, **kwargs)

    def _audit_hook(self, event: str, args: tuple[Any, ...]) -> None:
        if not self._installed:
            return
        if event == "open" and args:
            mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
            flags = args[2] if len(args) > 2 and isinstance(args[2], int) else None
            self._check(args[0], mode, flags)
        elif event == "os.mkdir":
            _, relative = self._resolve(args[0])
            authorised = (self._internal_log.get() and relative in {"logs", "logs/v2.2"}) or (
                self._internal_write.get() is not None and relative in ALLOWED_WRITE_DIRS)
            if relative is not None and not authorised:
                self._deny("directory creation denied by project guard")
        elif event in {"subprocess.Popen", "os.system", "os.startfile", "os.exec", "socket.connect"}:
            self._failed = True
            raise PermissionError(f"process/network access denied: {event}")
        elif event in {"os.remove", "os.rename", "os.replace", "os.rmdir"}:
            paths = [arg for arg in args if isinstance(arg, (str, bytes, os.PathLike))]
            if any(self._resolve(path)[1] is not None for path in paths):
                self._failed = True
                raise PermissionError(f"project filesystem mutation denied: {event}")

    def install(self) -> None:
        if self._installed:
            return
        if DevStageGuard._active is not None:
            raise RuntimeError("only one development guard may be installed in a process")
        builtins.open = self._builtin_open
        io.open = self._io_open

        def guarded_path_open(path, mode="r", *args, **kwargs):
            self._check(path, mode)
            return self._original_path_open(path, mode, *args, **kwargs)

        Path.open = guarded_path_open
        sys.addaudithook(self._audit_hook)
        self._installed = True
        DevStageGuard._active = self

    def _release_synthetic_guard(self) -> None:
        if self._test_root is None:
            raise PermissionError("production guard remains installed until process exit")
        self._installed = False
        DevStageGuard._active = None
        builtins.open = self._original_builtin_open
        io.open = self._original_io_open
        Path.open = self._original_path_open

    @contextlib.contextmanager
    def _synthetic_session(self):
        if self._test_root is None:
            raise PermissionError("synthetic sessions require a temporary fixture root")
        self.install()
        try:
            yield self
        finally:
            self._release_synthetic_guard()

    @contextlib.contextmanager
    def stage_grant(self, stage_name: str, allowed_rel_paths: Iterable[str]):
        if not self._installed or self._failed:
            raise PermissionError("an installed, healthy guard is required before granting access")
        normalized = {self._normalize_rel(path) for path in allowed_rel_paths}
        unknown = normalized - set(self.expected)
        if unknown:
            self._failed = True
            raise PermissionError(f"stage includes non-whitelisted inputs: {sorted(unknown)}")
        old_stage, old_reads = self.stage_name, self.allowed_reads
        self.stage_name, self.allowed_reads = stage_name, normalized
        try:
            self._append_audit_line({"event_type": "stage_grant", "stage": stage_name, "paths": sorted(normalized)})
            yield self
        finally:
            self.stage_name, self.allowed_reads = old_stage, old_reads
            self.events.append({"event": "stage_revoke", "stage": stage_name})
            self._append_audit_line({"event_type": "stage_revoke", "stage": stage_name})

    def _validate_output_rel(self, rel_path: str) -> str:
        relative = self._normalize_rel(rel_path)
        if any(relative.startswith(prefix) for prefix in DENIED_WRITE_PREFIXES):
            self._failed = True
            raise PermissionError(f"denied output path: {rel_path}")
        if relative not in ALLOWED_DEV_OUTPUTS:
            self._failed = True
            raise PermissionError(f"path is outside the declared development outputs: {rel_path}")
        return relative

    @contextlib.contextmanager
    def stage_write_grant(self, stage_name: str, allowed_write_rel_paths: Iterable[str]):
        if not self._installed or self._failed:
            raise PermissionError("an installed, healthy guard is required before granting writes")
        normalized = {self._validate_output_rel(path) for path in allowed_write_rel_paths}
        old_stage, old_writes = self.stage_name, set(self.write_grants)
        self.stage_name, self.write_grants = stage_name, normalized
        try:
            for target in sorted(normalized):
                parent = Path(target).parent.as_posix()
                if parent in ALLOWED_WRITE_DIRS:
                    absolute = self.project_root / parent
                    if not absolute.exists():
                        token = self._internal_write.set(target)
                        try:
                            absolute.mkdir(parents=True, exist_ok=True)
                        finally:
                            self._internal_write.reset(token)
            self._append_audit_line({"event_type": "stage_write_grant", "stage": stage_name,
                                     "paths": sorted(normalized)})
            yield self
        finally:
            self.stage_name, self.write_grants = old_stage, old_writes
            self._append_audit_line({"event_type": "stage_write_revoke", "stage": stage_name})

    def write_verified_bytes(self, rel_path: str, data: bytes) -> str:
        relative = self._validate_output_rel(rel_path)
        if not self._installed or self._failed:
            raise PermissionError("an installed, healthy guard is required before writing outputs")
        if relative not in self.write_grants:
            self._deny(f"path not granted for writing in stage {self.stage_name}: {relative}")
        if not isinstance(data, (bytes, bytearray)):
            raise TypeError("write_verified_bytes accepts exact bytes only")
        payload = bytes(data)
        target = self.project_root / relative
        token = self._internal_write.set(relative)
        try:
            with self._original_builtin_open(target, "wb") as handle:
                handle.write(payload)
                handle.flush()
                os.fsync(handle.fileno())
        finally:
            self._internal_write.reset(token)
        digest = hashlib.sha256(payload).hexdigest()
        self._append_audit_line({"event_type": "output_write", "stage": self.stage_name,
                                 "path": relative, "bytes": len(payload), "sha256": digest})
        return digest

    def _append_audit_line(self, event: dict[str, Any]) -> None:
        token = self._internal_log.set(True)
        try:
            self.audit_path.parent.mkdir(parents=True, exist_ok=True)
            with self._original_builtin_open(self.audit_path, "a", encoding="utf-8", newline="\n") as handle:
                handle.write(json.dumps(event, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n")
                handle.flush()
        except Exception:
            self._failed = True
            raise
        finally:
            self._internal_log.reset(token)

    def read_verified_bytes(self, rel_path: str) -> bytes:
        relative = self._normalize_rel(rel_path)
        if not self._installed or self._failed:
            raise PermissionError("an installed, healthy guard is required before reading inputs")
        if relative not in self.allowed_reads:
            self._deny(f"path not granted in stage {self.stage_name}: {relative}")
        pinned_path, expected = self.expected[relative]
        path = self.project_root / pinned_path
        token = self._internal_read.set(relative)
        try:
            if self._resolve(path)[1] != relative:
                self._deny("input resolved outside its exact authorized path")
            with self._original_builtin_open(path, "rb") as handle:
                payload = handle.read()
        except Exception:
            self._failed = True
            raise
        finally:
            self._internal_read.reset(token)
        actual = hashlib.sha256(payload).hexdigest()
        event = {"event_type": "verified_input_read", "stage": self.stage_name,
                 "path": pinned_path, "sha256": actual, "expected_sha256": expected,
                 "sha256_match": actual == expected, "raw_bytes_read_once": True}
        self.events.append(event)
        self._append_audit_line(event)
        if actual != expected:
            self._failed = True
            raise ValueError(f"input SHA-256 mismatch: {relative}")
        return payload

    def read_existing_audit_log(self) -> bytes:
        if not self._installed:
            raise RuntimeError("install the default-deny guard before reading the access log")
        token = self._internal_log.set(True)
        try:
            with self._original_builtin_open(self.audit_path, "rb") as handle:
                return handle.read()
        except FileNotFoundError:
            return b""
        except Exception:
            self._failed = True
            raise
        finally:
            self._internal_log.reset(token)

    def write_audit_event(self, event: dict[str, Any]) -> None:
        if not self._installed:
            raise RuntimeError("install the default-deny guard before writing the access log")
        self._append_audit_line(event)

    def synthetic_probe(self, rel_path: str, *, check_stage: bool = False) -> bool:
        if not self._installed or self._failed:
            raise PermissionError("an installed, healthy guard is required before probing")
        relative = self._normalize_rel(rel_path)
        path = self.project_root / Path(relative)
        with self.expected_denial_probe():
            try:
                if check_stage:
                    token = self._internal_read.set(relative)
                    try:
                        sys.audit("open", os.fspath(path), "rb", os.O_RDONLY)
                    finally:
                        self._internal_read.reset(token)
                else:
                    sys.audit("open", os.fspath(path), "rb", os.O_RDONLY)
            except _AccessDenied:
                self._append_audit_line({"event_type": "synthetic_denied_probe", "path": rel_path,
                                         "stage": self.stage_name, "stage_checked": check_stage, "denied": True})
                return True
        self._failed = True
        raise AssertionError("synthetic guard probe unexpectedly authorized a path")

    @contextlib.contextmanager
    def expected_denial_probe(self):
        token = self._probing.set(True)
        try:
            yield
        finally:
            self._probing.reset(token)


def ensure_retrospective_disclosures(log_path: str | os.PathLike[str]) -> None:
    guard = DevStageGuard._active
    if guard is None:
        raise RuntimeError("install the development guard before initializing its access log")
    target = Path(log_path)
    if not target.is_absolute():
        target = guard.project_root / target
    if target.resolve() != guard.audit_path.resolve():
        raise PermissionError("disclosures may only be appended to the configured access log")
    existing_bytes = guard.read_existing_audit_log()
    existing = {}
    if existing_bytes:
        for line in existing_bytes.decode("utf-8").splitlines():
            if not line.strip():
                continue
            record = json.loads(line)
            if record.get("event_type") == "retrospective_disclosure":
                event_id = record["event_id"]
                if event_id in existing:
                    raise ValueError("duplicate historical disclosure in access log")
                existing[event_id] = record
    for disclosure in DISCLOSURES:
        event_id = disclosure["event_id"]
        if event_id not in existing:
            guard.write_audit_event(disclosure)
        elif existing[event_id] != disclosure:
            raise ValueError(f"access log disclosure differs from its frozen entry: {event_id}")


def parse_series_matrix_bytes(gz_bytes: bytes, extract_labels: bool = True) -> dict[str, Any]:
    if not isinstance(gz_bytes, bytes):
        raise TypeError("GEO parser accepts verified bytes only")
    sample_fields: dict[str, list[list[str]]] = defaultdict(list)
    series_fields: dict[str, list[str]] = defaultdict(list)
    sample_ids: list[str] = []
    probe_ids: list[str] = []
    matrix_values: list[list[float | None]] = []
    with gzip.GzipFile(fileobj=io.BytesIO(gz_bytes), mode="rb") as binary:
        if not extract_labels:
            for line in binary:
                if line.rstrip(b"\r\n") == b"!series_matrix_table_begin":
                    break
            else:
                raise ValueError("GEO matrix table start was not found")
        with io.TextIOWrapper(binary, encoding="utf-8", errors="replace", newline="") as text:
            lines = text if extract_labels else chain(("!series_matrix_table_begin\n",), text)
            reader = csv.reader(lines, delimiter="\t", strict=True)
            for row in reader:
                if not row:
                    continue
                key, *values = row
                if key == "!series_matrix_table_begin":
                    header = next(reader, [])
                    if not header or header[0] != "ID_REF":
                        raise ValueError("GEO matrix header must start with ID_REF")
                    sample_ids = header[1:]
                    if not sample_ids or len(sample_ids) != len(set(sample_ids)) or not all(re.fullmatch(r"GSM\d+", gsm) for gsm in sample_ids):
                        raise ValueError("GEO matrix has missing or duplicate ordered GSM keys")
                    if extract_labels and sample_fields.get("geo_accession") != [sample_ids]:
                        raise ValueError("GEO sample metadata and matrix ordered GSM keys differ")
                    for data_row in reader:
                        if data_row and data_row[0] == "!series_matrix_table_end":
                            break
                        if not data_row:
                            continue
                        if len(data_row) != len(header):
                            raise ValueError("GEO expression row has the wrong number of columns")
                        probe_ids.append(data_row[0])
                        try:
                            matrix_values.append([None if token.strip().casefold() in {"", "na", "nan", "null"} else float(token)
                                                  for token in data_row[1:]])
                        except ValueError:
                            raise ValueError("GEO expression contains a nonnumeric value") from None
                    else:
                        raise ValueError("GEO expression table has no end marker")
                    break
                if extract_labels and key.startswith("!Sample_"):
                    sample_fields[key[8:]].append(values)
                elif extract_labels and key.startswith("!Series_"):
                    series_fields[key[8:]].extend(values)
    if not sample_ids or not probe_ids or len(probe_ids) != len(set(probe_ids)):
        raise ValueError("GEO matrix has missing keys or duplicate probe rows")
    result: dict[str, Any] = {
        "sample_ids": sample_ids,
        "ordered_header_sha256": hashlib.sha256(("\n".join(sample_ids) + "\n").encode("utf-8")).hexdigest(),
        "probe_ids": probe_ids,
        "matrix_values": matrix_values,
        "extract_labels": extract_labels,
    }
    if extract_labels:
        if any(len(row) != len(sample_ids) for repeated in sample_fields.values() for row in repeated):
            raise ValueError("GEO sample metadata row width differs from ordered sample header")
        sample_map: dict[str, dict[str, Any]] = {}
        for index, gsm in enumerate(sample_ids):
            fields = {key: [row[index] for row in repeated] for key, repeated in sample_fields.items()}
            characteristics: dict[str, list[str]] = defaultdict(list)
            for key in ("characteristics_ch1", "characteristics_ch2"):
                for value in fields.get(key, []):
                    label, separator, detail = value.partition(":")
                    field_name = (key[-3:] + ":" + label.strip().lower()) if separator else key
                    field_value = detail.strip() if separator else value
                    if field_value.strip() and field_value not in characteristics[field_name]:
                        characteristics[field_name].append(field_value)
            sample_map[gsm] = {"fields": fields, "characteristics": dict(characteristics)}
        result.update({"series": dict(series_fields), "sample_map": sample_map})
    return result


def _field(sample: dict[str, Any], name: str) -> str:
    return " | ".join(dict.fromkeys(value.strip() for value in sample.get("fields", {}).get(name, []) if value.strip()))


def _characteristic(sample: dict[str, Any], *names: str) -> str:
    chars = sample.get("characteristics", {})
    return " | ".join(dict.fromkeys(value.strip() for name in names for value in chars.get("ch1:" + name, []) if value.strip()))


def reconcile_idea_metadata(parsed: dict[str, Any]) -> dict[str, Any]:
    if not parsed.get("extract_labels"):
        raise ValueError("IDEA label reconciliation requires the full metadata mode")
    _verify_published_header(parsed, "IDEA")
    primary: dict[str, int] = {}
    high_probability: list[str] = []
    missing_date_candidates: dict[str, int] = {}
    underage_candidates: dict[str, int] = {}
    for gsm, sample in parsed["sample_map"].items():
        if _field(sample, "organism_ch1") != "Homo sapiens":
            raise ValueError("IDEA matrix contains a non-human sample")
        age_text = _characteristic(sample, "age")
        match = re.fullmatch(r"\s*(\d+)\s*", age_text)
        adult = match is not None and int(match.group(1)) >= 18
        date = _characteristic(sample, "sampledate at t0")
        code = _characteristic(sample, "dosanjh")
        diagnosis = _characteristic(sample, "diagnosis")
        culture = _characteristic(sample, "culture result").casefold()
        is_tb = code == "1" and diagnosis == "Active TB" and culture == "positive"
        is_od = code in {"4A", "4B", "4C", "4D"}
        if is_tb or is_od:
            if not adult:
                if match is None:
                    raise ValueError("IDEA candidate age is not a deposited integer")
                underage_candidates[gsm] = int(is_tb)
            elif not date:
                missing_date_candidates[gsm] = int(is_tb)
            if adult and date:
                primary[gsm] = 1 if is_tb else 0
        if code == "2" and adult and date:
            high_probability.append(gsm)
    counts = Counter(primary.values())
    if counts != Counter({1: 207, 0: 323}):
        raise ValueError(f"IDEA frozen primary denominator mismatch: {dict(counts)}")
    if len(high_probability) != 89:
        raise ValueError("IDEA descriptive set does not contain 89 eligible rows")
    ordered_89 = sorted(high_probability, key=lambda value: value.encode("utf-8"))
    idea89_sha = hashlib.sha256(("\n".join(ordered_89) + "\n").encode("utf-8")).hexdigest()
    if idea89_sha != CONTROL_ANCHORS["idea_89_ordered_gsm_sha256"]:
        raise ValueError("IDEA 89 ordered GSM digest mismatch")
    if Counter(missing_date_candidates.values()) != {0: 2, 1: 2} or Counter(underage_candidates.values()) != {0: 2, 1: 3}:
        raise ValueError("IDEA frozen timing/age exclusion counts mismatch")
    return {"primary_labels": primary, "idea89_gsms": tuple(ordered_89), "idea89_sha256": idea89_sha,
            "eligible_tb_n": counts[1], "eligible_od_n": counts[0],
            "missing_date_candidate_gsms": tuple(sorted(missing_date_candidates)),
            "underage_candidate_gsms": tuple(sorted(underage_candidates))}


def reconcile_kaforou_metadata(parsed: dict[str, Any]) -> dict[str, Any]:
    if not parsed.get("extract_labels"):
        raise ValueError("Kaforou label reconciliation requires the full metadata mode")
    _verify_published_header(parsed, "Kaforou")
    primary: dict[str, int] = {}
    strata: dict[str, Counter[int]] = {"Cape Town": Counter(), "Malawi": Counter()}
    site_by_gsm, hiv_by_gsm = {}, {}
    ltbi_n = 0
    titles = set()
    hiv_tb_malawi: list[str] = []
    for gsm, sample in parsed["sample_map"].items():
        disease = next((value.casefold() for name in ("disease state", "disease status", "illness", "group")
                        if (value := _characteristic(sample, name))), "")
        label = 1 if disease in {"active tuberculosis", "active tuberculosis (culture confirmed)"} else 0 if disease in {"other disease", "other disease (igra +)"} else None
        raw_site = _characteristic(sample, "geographical region")
        site = {"South Africa": "Cape Town", "Malawi": "Malawi"}.get(raw_site)
        hiv = {"hiv positive": "+", "hiv negative": "-"}.get(_characteristic(sample, "hiv status").casefold(), "unknown")
        tissue = _characteristic(sample, "cell type", "tissue") or _field(sample, "source_name_ch1")
        title = _field(sample, "title")
        if site is None or hiv == "unknown" or "whole blood" not in tissue.casefold() or not title or title in titles:
            raise ValueError("Kaforou release metadata failed site/HIV/tissue/title reconciliation")
        titles.add(title)
        if label is None:
            if disease not in {"ltbi", "latent tb infection", "latent tb"}:
                raise ValueError("Kaforou release has an unrecognized disease group")
            ltbi_n += 1
            continue
        primary[gsm] = label
        site_by_gsm[gsm], hiv_by_gsm[gsm] = site, hiv
        strata[site][label] += 1
        if site == "Malawi" and hiv == "+" and label == 1:
            hiv_tb_malawi.append(gsm)
    counts = Counter(primary.values())
    if counts != Counter({1: 195, 0: 175}) or ltbi_n != 167:
        raise ValueError("Kaforou total/TB/OD frozen denominator mismatch")
    expected = {"Cape Town": Counter({1: 93, 0: 111}), "Malawi": Counter({1: 102, 0: 64})}
    if strata != expected or len(hiv_tb_malawi) != 51:
        raise ValueError("Kaforou geographic/HIV frozen strata mismatch")
    return {"primary_labels": primary, "eligible_tb_n": counts[1], "eligible_od_n": counts[0],
            "site_by_gsm": site_by_gsm, "hiv_by_gsm": hiv_by_gsm, "ltbi_excluded_n": ltbi_n,
            "site_class_counts": {site: dict(counts_by_class) for site, counts_by_class in strata.items()},
            "malawi_hiv_positive_tb_gsms": tuple(sorted(hiv_tb_malawi, key=lambda value: int(value[3:])))}


def reconcile_walter_metadata(parsed: dict[str, Any]) -> dict[str, Any]:
    if not parsed.get("extract_labels"):
        raise ValueError("Walter label reconciliation requires the full metadata mode")
    _verify_published_header(parsed, "Walter")
    primary: dict[str, int] = {}
    ltbi_n = 0
    for gsm, sample in parsed["sample_map"].items():
        if _field(sample, "organism_ch1") != "Homo sapiens":
            raise ValueError("Walter matrix contains a non-human sample")
        group = _characteristic(sample, "clinical group")
        age_text = _characteristic(sample, "age")
        age_match = re.fullmatch(r"\s*(\d+)\s*", age_text)
        adult = age_match is not None and int(age_match.group(1)) >= 18
        if group == "LTBI" and adult:
            ltbi_n += 1
        if group in {"TB", "PNA"} and adult:
            primary[gsm] = int(group == "TB")
    counts = Counter(primary.values())
    if len(parsed["sample_ids"]) != 109 or counts != Counter({1: 35, 0: 39}) or ltbi_n != 35:
        raise ValueError("Walter frozen adult TB/PNA/LTBI denominator mismatch")
    return {"primary_labels": primary, "eligible_tb_n": counts[1], "eligible_od_n": counts[0], "ltbi_excluded_n": ltbi_n}


def _verify_published_header(parsed: dict[str, Any], study: str) -> None:
    expected = CONTROL_ANCHORS["published_sources"][study]
    if len(parsed.get("sample_ids", ())) != expected["columns"]:
        raise ValueError(f"{study} published ordered matrix header column count mismatch")
    if parsed.get("ordered_header_sha256") != CONTROL_ANCHORS["study_header_sha256"][study]:
        raise ValueError(f"{study} published ordered matrix header digest mismatch")


def parse_annotation_and_universe_bytes(universe_bytes: bytes, annot_bytes: bytes,
                                        platform: str, *, require_frozen_anchor: bool = True) -> dict[str, Any]:
    if platform not in {"GPL10558", "GPL11532"}:
        raise ValueError("Only the two frozen development platforms may be instantiated")
    if require_frozen_anchor:
        if hashlib.sha256(universe_bytes).hexdigest() != ALLOWED_DEV_INPUTS["manifests/v1.2/frozen_annotation_universe.csv"]:
            raise ValueError("Frozen universe byte hash mismatch")
        if hashlib.sha256(annot_bytes).hexdigest() != ALLOWED_DEV_INPUTS["manifests/v1.4/annotation_targets.csv"]:
            raise ValueError("Frozen annotation byte hash mismatch")
    universe_rows = list(csv.DictReader(io.TextIOWrapper(io.BytesIO(universe_bytes), encoding="utf-8-sig", newline="")))
    universe = [row["symbol"] for row in universe_rows]
    if len(universe) != 16829 or universe != sorted(set(universe)):
        raise ValueError("Frozen annotation universe ordering or size mismatch")
    gene_index = {symbol: index for index, symbol in enumerate(universe)}
    target_rows = csv.DictReader(io.TextIOWrapper(io.BytesIO(annot_bytes), encoding="utf-8-sig", newline=""))
    identifier_to_gene: dict[str, tuple[str, str]] = {}
    ambiguous: set[str] = set()
    for row in target_rows:
        if row.get("platform") != platform:
            continue
        identifier, symbol = row.get("identifier", ""), row.get("symbol", "")
        if not identifier or symbol not in gene_index:
            continue
        basis = row.get("basis_or_release_id", "")
        prior = identifier_to_gene.get(identifier)
        if prior is not None and prior != (symbol, basis):
            ambiguous.add(identifier)
        else:
            identifier_to_gene[identifier] = (symbol, basis)
    for identifier in ambiguous:
        identifier_to_gene.pop(identifier, None)
    gene_to_probes: dict[str, list[str]] = defaultdict(list)
    for identifier, (symbol, _basis) in identifier_to_gene.items():
        gene_to_probes[symbol].append(identifier)
    return {"platform": platform, "universe": tuple(universe), "identifier_to_gene_index": {
                identifier: {"gene_index": gene_index[symbol], "basis_or_release_id": basis}
                for identifier, (symbol, basis) in identifier_to_gene.items()},
            "gene_to_probe_ids": {symbol: tuple(sorted(probes)) for symbol, probes in gene_to_probes.items()},
            "ambiguous_probe_ids": tuple(sorted(ambiguous))}


def aggregate_matrix_to_universe(parsed: dict[str, Any], annotation: dict[str, Any]) -> dict[str, Any]:
    """Collapse finite probe values to their mapped frozen symbols with probe-wise medians."""
    row_ids = parsed.get("probe_ids")
    raw_rows = parsed.get("matrix_values")
    if row_ids is None or raw_rows is None:
        raise ValueError("expression aggregation requires a verified parsed matrix")
    if len(row_ids) != len(raw_rows) or len(row_ids) != len(set(row_ids)):
        raise ValueError("expression matrix has duplicate or malformed probe rows")
    if annotation.get("platform") not in {"GPL10558", "GPL11532"}:
        raise ValueError("expression aggregation platform is outside the approved Dev platforms")
    universe = annotation["universe"]
    n_samples = len(parsed["sample_ids"])
    missing = float("nan")
    output = [[missing] * n_samples for _ in universe]
    mapped_rows: dict[int, list[int]] = defaultdict(list)
    mapping = annotation["identifier_to_gene_index"]
    for row_index, probe_id in enumerate(row_ids):
        mapped = mapping.get(probe_id)
        if mapped is not None:
            mapped_rows[mapped["gene_index"]].append(row_index)
    if any(len(row) != n_samples for row in raw_rows):
        raise ValueError("parsed expression matrix dimensions disagree with the pinned header")
    for gene_index, probe_rows in mapped_rows.items():
        probes = [raw_rows[index] for index in probe_rows]
        if len(probes) == 1:
            output[gene_index] = [value if value is not None and isfinite(value) else missing for value in probes[0]]
            continue
        for sample_index, column in enumerate(zip(*probes, strict=True)):
            finite = [value for value in column if value is not None and isfinite(value)]
            if finite:
                output[gene_index][sample_index] = median(finite)
    return {"universe": universe, "sample_ids": tuple(parsed["sample_ids"]), "matrix": output,
            "groups": tuple(tuple(mapped_rows.get(index, ())) for index in range(len(universe))),
            "finite_any_gene_n": sum(any(map(isfinite, output[index])) for index in mapped_rows),
            "mapped_gene_n": len(mapped_rows), "ambiguous_probe_ids": annotation["ambiguous_probe_ids"]}


def _synthetic_gzip() -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(["!Sample_geo_accession", "GSM100", "GSM101"])
    writer.writerow(["!Sample_characteristics_ch1", "diagnosis: Active TB", "diagnosis: OD"])
    writer.writerow(["!series_matrix_table_begin"])
    writer.writerow(["ID_REF", "GSM100", "GSM101"])
    writer.writerow(["probeA", "1.25", "2.50"])
    writer.writerow(["probeB", "NA", "-1"])
    writer.writerow(["!series_matrix_table_end"])
    return gzip.compress(buffer.getvalue().encode("utf-8"), mtime=0)


def _run_synthetic_self_check() -> None:
    assert len(ALLOWED_DEV_INPUTS) == 12
    assert all(re.fullmatch(r"[0-9a-f]{64}", digest) for digest in ALLOWED_DEV_INPUTS.values())
    assert all("E-MTAB-8290" not in path for path in ALLOWED_DEV_INPUTS)
    with tempfile.TemporaryDirectory(prefix="v22-guard-selfcheck-") as temp:
        root = Path(temp)
        (root / "data/raw").mkdir(parents=True)
        (root / "logs/v2.2").mkdir(parents=True)
        good = _synthetic_gzip()
        held = b"synthetic heldout bytes\n"
        tampered_expected = b"expected bytes\n"
        (root / "data/raw/train.bin").write_bytes(good)
        (root / "data/raw/held.bin").write_bytes(held)
        (root / "data/raw/tampered.bin").write_bytes(b"tampered bytes\n")
        synthetic_expected = {
            "data/raw/train.bin": hashlib.sha256(good).hexdigest(),
            "data/raw/held.bin": hashlib.sha256(held).hexdigest(),
            "data/raw/tampered.bin": hashlib.sha256(tampered_expected).hexdigest(),
        }
        guard = DevStageGuard(root, ACCESS_LOG, _test_expected_inputs=synthetic_expected)
        with guard._synthetic_session():
            _exercise_synthetic_guard(root, guard, good, held)

    # A fresh root and guard for the write assertions: the tamper test above deliberately
    # marks its guard unhealthy, which must not leak into the write stage.
    with tempfile.TemporaryDirectory(prefix="v22-guard-selfcheck-") as temp_write:
        write_root = Path(temp_write)
        (write_root / "data/raw").mkdir(parents=True)
        (write_root / "logs/v2.2").mkdir(parents=True)
        (write_root / "data/raw/train.bin").write_bytes(good)
        write_guard = DevStageGuard(write_root, ACCESS_LOG, _test_expected_inputs={
            "data/raw/train.bin": hashlib.sha256(good).hexdigest()})
        with write_guard._synthetic_session():
            ensure_retrospective_disclosures(write_guard.audit_path)
            _exercise_synthetic_write_guard(write_root, write_guard)


def _exercise_synthetic_guard(root, guard, good, held):
    ensure_retrospective_disclosures(guard.audit_path)
    for path in ("data/raw/train.bin", "data/raw/E-MTAB-8290/protected_matrix.tsv",
                 "manifests/public_identity_links.csv", "manifests/v1.4/sample_inclusion_exclusion.csv",
                 "results/loso/fold_lock.json"):
        assert guard.synthetic_probe(path, check_stage=True)
    with guard.stage_grant("training_fold", ["data/raw/train.bin"]):
        assert guard.synthetic_probe("data/raw/held.bin", check_stage=True)
        for opener in (builtins.open, io.open, Path.open, gzip.open):
            with guard.expected_denial_probe():
                try:
                    opener(root / "data/raw/train.bin", "rb")
                except _AccessDenied:
                    pass
                else:
                    raise AssertionError("direct open bypassed verified read")
        verified = guard.read_verified_bytes("data/raw/train.bin")
        assert verified == good
        assert parse_series_matrix_bytes(verified, extract_labels=False)["matrix_values"] == [[1.25, 2.5], [None, -1.0]]
    assert guard.synthetic_probe("data/raw/train.bin", check_stage=True)
    with guard.stage_grant("heldout_fold", ["data/raw/held.bin"]):
        assert guard.read_verified_bytes("data/raw/held.bin") == held
        assert guard.synthetic_probe("data/raw/train.bin", check_stage=True)
    ensure_retrospective_disclosures(guard.audit_path)
    audit = [json.loads(line) for line in guard.read_existing_audit_log().decode("utf-8").splitlines()]
    disclosures = [event for event in audit if event.get("event_type") == "retrospective_disclosure"]
    assert disclosures == audit[:3] == list(DISCLOSURES)
    probes = [event for event in audit if event["event_type"] == "synthetic_denied_probe"]
    assert len(probes) == 8 and all(event["denied"] and event["stage_checked"] for event in probes)
    assert {event["stage"] for event in probes} == {"startup_default_deny", "training_fold", "heldout_fold"}
    assert not any(event["event_type"] == "project_open_denied" for event in audit)
    assert [event["path"] for event in audit if event.get("event_type") == "verified_input_read"] == [
        "data/raw/train.bin", "data/raw/held.bin"]
    with guard.stage_grant("tamper_test", ["data/raw/tampered.bin"]):
        try:
            guard.read_verified_bytes("data/raw/tampered.bin")
        except ValueError as exc:
            assert "SHA-256 mismatch" in str(exc)
        else:
            raise AssertionError("tampered bytes were not rejected")
    assert guard._failed
    last_events = [json.loads(line) for line in guard.read_existing_audit_log().decode("utf-8").splitlines()]
    assert last_events[-2]["event_type"] == "verified_input_read" and not last_events[-2]["sha256_match"]
    print("default_deny=PASS stage_isolation=PASS single_stream=PASS tamper_rejection=PASS disclosures=PASS")


def _exercise_synthetic_write_guard(root, guard):
    """Four write-guard assertions on the same throwaway root."""
    assert len(ALLOWED_DEV_OUTPUTS) == 18
    assert not any("E-MTAB-8290" in path for path in ALLOWED_DEV_OUTPUTS)
    assert not set(ALLOWED_DEV_OUTPUTS) & set(ALLOWED_DEV_INPUTS)
    target_rel = "models/v2.2/locked_primary_bundle_v2.2.json"
    payload = b'{"synthetic": "bundle"}\n'
    with guard.stage_write_grant("write_stage", [target_rel]):
        digest = guard.write_verified_bytes(target_rel, payload)
        # stat only: the guard denies project reads outside a read stage, so size is the
        # observable here; the digest is returned by write_verified_bytes itself.
        assert os.stat(guard.project_root / target_rel).st_size == len(payload)
        assert digest == hashlib.sha256(payload).hexdigest()
    audit = [json.loads(line) for line in guard.read_existing_audit_log().decode("utf-8").splitlines()]
    events = [event for event in audit if event.get("event_type") == "output_write"]
    assert events and events[-1]["path"] == target_rel and events[-1]["sha256"] == digest
    print("write_grant=PASS output_write_logged=PASS", end=" ")

    with guard.expected_denial_probe():
        try:
            guard.write_verified_bytes(target_rel, b"again")
        except _AccessDenied:
            pass
        else:
            raise AssertionError("writing after the stage closed was allowed")
    print("post_stage_write_denied=PASS", end=" ")

    denied = ["results/v2.2/e3_amended/restricted_marker.json", "data/raw/train.bin",
              "manifests/v1.4/annotation_targets.csv", "results/v2.2/loso/not_declared.csv"]
    for rel in denied:
        with guard.expected_denial_probe():
            try:
                with guard.stage_write_grant("denied_stage", [rel]):
                    pass
            except PermissionError:
                pass
            else:
                raise AssertionError(f"denied output path was granted: {rel}")
    print("e3_and_undeclared_grant_denied=PASS", end=" ")

    banned_dir = guard.project_root / "results" / "v2.2" / "e3_amended"
    with guard.expected_denial_probe():
        token = guard._internal_write.set("results/v2.2/loso/dca.csv")
        try:
            banned_dir.mkdir(parents=True, exist_ok=True)
        except (_AccessDenied, PermissionError):
            pass
        else:
            raise AssertionError("mkdir of the E3 output directory was allowed")
        finally:
            guard._internal_write.reset(token)
    assert not banned_dir.exists()
    print("e3_mkdir_denied=PASS")


def _exercise_synthetic_parsers():
    payload = _synthetic_gzip()
    parsed = parse_series_matrix_bytes(payload, extract_labels=False)
    assert parsed["sample_ids"] == ["GSM100", "GSM101"]
    assert parsed["probe_ids"] == ["probeA", "probeB"]
    assert parsed["matrix_values"] == [[1.25, 2.5], [None, -1.0]]
    assert parsed["ordered_header_sha256"] == hashlib.sha256(b"GSM100\nGSM101\n").hexdigest()
    assert not {"sample_map", "series", "characteristics", "labels"}.intersection(parsed)
    parsed_full = parse_series_matrix_bytes(payload)
    assert parsed_full["matrix_values"] == parsed["matrix_values"]
    assert parsed_full["sample_map"]["GSM100"]["characteristics"]["ch1:diagnosis"] == ["Active TB"]
    malformed_metadata = gzip.decompress(payload).replace(
        b"!Sample_characteristics_ch1\tdiagnosis: Active TB\tdiagnosis: OD\n",
        b'!Sample_characteristics_ch1\t"\xff unterminated\n')
    assert b"\xff unterminated" in malformed_metadata
    malformed_payload = gzip.compress(malformed_metadata, mtime=0)
    assert parse_series_matrix_bytes(malformed_payload, extract_labels=False) == parsed
    try:
        parse_series_matrix_bytes(malformed_payload)
    except csv.Error:
        pass
    else:
        raise AssertionError("full parser did not reject malformed sample metadata")
    universe_bytes = ("ordinal,symbol\n" + "".join(f"{index + 1},GENE{index:05d}\n" for index in range(16829))).encode("utf-8")
    annotations = ("platform,identifier,symbol,basis_or_release_id\n"
                   "GPL11532,probeA,GENE00000,releaseA\n"
                   "GPL11532,probeB,GENE00000,releaseB\n"
                   "GPL11532,probeC,GENE00001,releaseC\n"
                   "GPL11532,probeD,GENE00001,releaseD\n"
                   "GPL11532,probeD,GENE00002,releaseD\n").encode("utf-8")
    mapped = parse_annotation_and_universe_bytes(universe_bytes, annotations, "GPL11532", require_frozen_anchor=False)
    parsed.update(probe_ids=["probeA", "probeB", "probeC", "probeD"],
                  matrix_values=[[1.0, 0.0], [3.0, -4.0], [float("inf"), None], [42.0, 42.0]])
    collapsed = aggregate_matrix_to_universe(parsed, mapped)
    assert collapsed["matrix"][0] == [2.0, -2.0]
    assert not any(map(isfinite, collapsed["matrix"][1]))
    assert collapsed["finite_any_gene_n"] == 1
    assert collapsed["ambiguous_probe_ids"] == ("probeD",)
    print("geo_full=PASS geo_predictors_only=PASS annotation_median=PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("self-check requires assertions enabled")
    _run_synthetic_self_check()
    _exercise_synthetic_parsers()
    print("synthetic_guard_self_check=PASS; real_data_reads=0; e3_reads=0")
