"""Public test suite for tb-triage-guardrail N=1 inference and CLI contracts."""

from __future__ import annotations

import importlib.util
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import tb_triage_guardrail as pkg  # noqa: E402
from tb_triage_guardrail import cli  # noqa: E402

PRIMARY_BUNDLE = REPO_ROOT / "models" / "v2.2" / "locked_primary_bundle_v2.2.json"
NO_CAPETOWN_BUNDLE = REPO_ROOT / "models" / "v2.2" / "locked_no_capetown_bundle_v2.2.json"
CLI_WRAPPER = REPO_ROOT / "tools" / "tb_triage_cli.py"


def _aligned_universe_from_bundles(*bundles: dict) -> list[str]:
    """Build a 16,829-gene synthetic universe aligned to every locked child's feature indices."""
    mapped: dict[int, str] = {}
    for bundle in bundles:
        for rec in bundle["children"]:
            base = rec["lock"]["base"]
            if base["kind"] == "pairs":
                for (i_l, i_r), (g_l, g_r) in zip(base["pairs"], base["genes"], strict=True):
                    for idx, sym in ((int(i_l), str(g_l)), (int(i_r), str(g_r))):
                        if idx in mapped and mapped[idx] != sym:
                            raise AssertionError(f"Index conflict at {idx}: {mapped[idx]} vs {sym}")
                        mapped[idx] = sym
            else:
                for idx, sym in zip(base["features"], base["genes"], strict=True):
                    idx_i, sym_s = int(idx), str(sym)
                    if idx_i in mapped and mapped[idx_i] != sym_s:
                        raise AssertionError(f"Index conflict at {idx_i}: {mapped[idx_i]} vs {sym_s}")
                    mapped[idx_i] = sym_s
    used = set(mapped.values())
    universe: list[str] = []
    for idx in range(cli.UNIVERSE_N):
        if idx in mapped:
            universe.append(mapped[idx])
        else:
            sym = f"SYN{idx:05d}"
            while sym in used:
                sym += "_X"
            used.add(sym)
            universe.append(sym)
    return universe


def _write_universe_csv(path: Path, universe: list[str]) -> None:
    lines = ["ordinal,symbol"] + [f"{i + 1},{sym}" for i, sym in enumerate(universe)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_synthetic_patient_values(
    universe: list[str],
    *,
    seed: int = 20261210,
    overrides: dict[str, float | None] | None = None,
) -> dict[str, float | None]:
    rng = random.Random(seed)
    values: dict[str, float | None] = {
        sym: round(rng.uniform(4.0, 9.5), 6) for sym in universe
    }
    if overrides:
        values.update(overrides)
    return values


def _write_patient_tsv(
    path: Path,
    universe: list[str],
    values: dict[str, float | None],
    *,
    extra_columns: list[str] | None = None,
) -> None:
    header = ["gene_symbol", "patient_expr"] + (extra_columns or [])
    lines = ["\t".join(header)]
    for sym in universe:
        val = values.get(sym)
        tok = "" if val is None else repr(val)
        row = [sym, tok] + ["1.0" for _ in (extra_columns or [])]
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_cli_subprocess(args: list[str], *, cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    existing = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = str(SRC_DIR) if not existing else f"{SRC_DIR}{os.pathsep}{existing}"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-B", "-m", "tb_triage_guardrail", *args],
        cwd=str(cwd or REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


class TestPublicCLIAndBundles(unittest.TestCase):
    """Verify public bundles, N=1 invariance, CLI contract, and refusals."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.primary = cli.load_bundle(PRIMARY_BUNDLE)
        cls.no_capetown = cli.load_bundle(NO_CAPETOWN_BUNDLE)
        cls.universe = _aligned_universe_from_bundles(cls.primary, cls.no_capetown)
        cls.base_values = _make_synthetic_patient_values(cls.universe, seed=101)
        cls._temp_dir = tempfile.TemporaryDirectory(prefix="tb_pub_tests_")
        cls.universe_csv = Path(cls._temp_dir.name) / "universe.csv"
        _write_universe_csv(cls.universe_csv, cls.universe)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._temp_dir.cleanup()

    def test_locked_bundles_all_inductive_arms_schema(self) -> None:
        required_keys = {
            "model_id",
            "child_sha256",
            "universe_n",
            "universe_valid_n",
            "feature_valid_n",
            "raw_logit",
            "probability",
            "binary_action",
            "binary_reason",
            "greyzone_action",
            "greyzone_reason",
            "clinical_disclaimer",
        }
        with tempfile.TemporaryDirectory() as td:
            patient_path = Path(td) / "patient.tsv"
            _write_patient_tsv(patient_path, self.universe, self.base_values)
            for bundle_path, bundle in ((PRIMARY_BUNDLE, self.primary), (NO_CAPETOWN_BUNDLE, self.no_capetown)):
                for model_id in pkg.INDUCTIVE_MODELS:
                    with self.subTest(bundle=bundle_path.name, model=model_id):
                        proc = _run_cli_subprocess(
                            [
                                "--bundle",
                                str(bundle_path),
                                "--input",
                                str(patient_path),
                                "--universe",
                                str(self.universe_csv),
                                "--model",
                                model_id,
                            ]
                        )
                        self.assertEqual(proc.returncode, cli.EXIT_OK, proc.stderr or proc.stdout)
                        payload = json.loads(proc.stdout)
                        self.assertTrue(required_keys.issubset(payload.keys()))
                        self.assertEqual(payload["model_id"], model_id)
                        self.assertEqual(payload["universe_n"], cli.UNIVERSE_N)
                        self.assertEqual(payload["universe_valid_n"], cli.UNIVERSE_N)
                        self.assertEqual(payload["binary_reason"], "SCORED")
                        self.assertEqual(payload["greyzone_reason"], "SCORED")
                        self.assertIn(payload["binary_action"], ("H", "L", "A"))
                        self.assertIn(payload["greyzone_action"], ("H", "L", "A"))
                        self.assertIsInstance(payload["raw_logit"], float)
                        self.assertGreaterEqual(payload["probability"], cli.CLIP_LO)
                        self.assertLessEqual(payload["probability"], cli.CLIP_HI)
                        self.assertIn("Research triage decision-support tool", payload["clinical_disclaimer"])
                        record = cli.select_child(bundle, model_id)
                        self.assertEqual(payload["child_sha256"], cli.verify_child_sha(record))

    def test_strict_n1_invariance_alone_vs_mixed_batch(self) -> None:
        """A patient scored alone must match (<1e-12) when reordered or evaluated in a mixed batch."""
        target_values = dict(self.base_values)
        target_values[self.universe[0]] = 0.0
        target_values[self.universe[1]] = -2.75
        target_values[self.universe[2]] = 5.5
        target_values[self.universe[3]] = 5.5
        target_values[self.universe[4]] = None

        cohort_batch = [
            target_values,
            _make_synthetic_patient_values(
                self.universe,
                seed=202,
                overrides={s: 1000.0 for s in self.universe[:5000]},
            ),
            _make_synthetic_patient_values(
                self.universe,
                seed=303,
                overrides={s: None for s in self.universe[:4000]},
            ),
            _make_synthetic_patient_values(
                self.universe,
                seed=404,
                overrides={s: -500.0 for s in self.universe[1000:6000]},
            ),
        ]

        with tempfile.TemporaryDirectory() as td:
            shuffled_universe = list(self.universe)
            random.Random(999).shuffle(shuffled_universe)
            patient_tsv = Path(td) / "single_shuffled.tsv"
            _write_patient_tsv(patient_tsv, shuffled_universe, target_values)
            parsed_values, cols = cli.parse_patient_table(patient_tsv)
            self.assertEqual(cols, 1)

            for bundle_path, bundle in ((PRIMARY_BUNDLE, self.primary), (NO_CAPETOWN_BUNDLE, self.no_capetown)):
                bundle_universe = cli.load_universe(bundle, self.universe_csv)
                for model_id in pkg.INDUCTIVE_MODELS:
                    record = cli.select_child(bundle, model_id)
                    lock = record["lock"]
                    solo = cli.score_child(lock, bundle_universe, parsed_values)
                    batch_scores = [
                        cli.score_child(lock, bundle_universe, col)
                        for col in reversed(cohort_batch)
                    ]
                    target_from_batch = batch_scores[-1]
                    self.assertEqual(solo["reason"], target_from_batch["reason"])
                    self.assertEqual(solo["binary_action"], target_from_batch["binary_action"])
                    self.assertEqual(solo["greyzone_action"], target_from_batch["greyzone_action"])
                    if solo["reason"] == "SCORED":
                        self.assertLess(abs(solo["raw_logit"] - target_from_batch["raw_logit"]), 1e-12)
                        self.assertLess(abs(solo["probability"] - target_from_batch["probability"]), 1e-12)
                    proc = _run_cli_subprocess(
                        [
                            "--bundle",
                            str(bundle_path),
                            "--input",
                            str(patient_tsv),
                            "--universe",
                            str(self.universe_csv),
                            "--model",
                            model_id,
                        ]
                    )
                    self.assertEqual(proc.returncode, cli.EXIT_OK, proc.stderr)
                    out = json.loads(proc.stdout)
                    self.assertEqual(out["binary_action"], solo["binary_action"])
                    self.assertEqual(out["greyzone_action"], solo["greyzone_action"])
                    self.assertLess(abs(out["probability"] - solo["probability"]), 1e-12)

    def test_multi_column_patient_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            multi_tsv = Path(td) / "two_patients.tsv"
            _write_patient_tsv(multi_tsv, self.universe[:100], self.base_values, extra_columns=["patient_2"])
            proc = _run_cli_subprocess(
                [
                    "--bundle",
                    str(PRIMARY_BUNDLE),
                    "--input",
                    str(multi_tsv),
                    "--universe",
                    str(self.universe_csv),
                ]
            )
            self.assertEqual(proc.returncode, cli.EXIT_INPUT)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["code"], "multi_column_input_rejected")

    def test_bundle_integrity_and_transductive_refusals(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            patient_tsv = Path(td) / "patient.tsv"
            _write_patient_tsv(patient_tsv, self.universe, self.base_values)

            tampered = json.loads(PRIMARY_BUNDLE.read_text(encoding="utf-8"))
            tampered["children"][0]["sha256"] = "0" * 64
            tampered_path = Path(td) / "tampered.json"
            tampered_path.write_bytes(cli.canonical_json(tampered))
            proc = _run_cli_subprocess(
                [
                    "--bundle",
                    str(tampered_path),
                    "--input",
                    str(patient_tsv),
                    "--universe",
                    str(self.universe_csv),
                ]
            )
            self.assertEqual(proc.returncode, cli.EXIT_BUNDLE)
            self.assertIn("child_lock_sha256_mismatch", proc.stdout)

            proc_trans = _run_cli_subprocess(
                [
                    "--bundle",
                    str(PRIMARY_BUNDLE),
                    "--input",
                    str(patient_tsv),
                    "--universe",
                    str(self.universe_csv),
                    "--model",
                    "Ablation-CohortZScore-L2",
                ]
            )
            self.assertEqual(proc_trans.returncode, cli.EXIT_BUNDLE)
            self.assertIn("transductive_arm_rejected", proc_trans.stdout)

            proc_unk = _run_cli_subprocess(
                [
                    "--bundle",
                    str(PRIMARY_BUNDLE),
                    "--input",
                    str(patient_tsv),
                    "--universe",
                    str(self.universe_csv),
                    "--model",
                    "NonExistent-Model",
                ]
            )
            self.assertEqual(proc_unk.returncode, cli.EXIT_BUNDLE)
            self.assertIn("unknown_model_id", proc_unk.stdout)

    def test_coverage_boundaries_and_sweeney3_strictness(self) -> None:
        record = cli.select_child(self.primary, "SS-Rank-L2-Platt")
        low_cov: dict[str, float | None] = {sym: None for sym in self.universe}
        for sym in self.universe[:13463]:
            low_cov[sym] = self.base_values[sym]
        res_low = cli.score_child(record["lock"], self.universe, low_cov)
        self.assertEqual(res_low["reason"], "ABSTAIN_LOW_UNIVERSE_COVERAGE")
        out_low = cli.build_output(record["lock"], record["sha256"], self.universe, low_cov, res_low)
        self.assertEqual(out_low["binary_action"], "A")
        self.assertEqual(out_low["greyzone_action"], "A")

        pass_cov: dict[str, float | None] = {sym: None for sym in self.universe}
        for sym in self.universe[:13464]:
            pass_cov[sym] = self.base_values[sym]
        res_pass = cli.score_child(record["lock"], self.universe, pass_cov)
        self.assertNotEqual(res_pass["reason"], "ABSTAIN_LOW_UNIVERSE_COVERAGE")

        swe_record = cli.select_child(self.primary, "Sweeney3-GeneSet-DevRefit-v2")
        swe_genes = swe_record["lock"]["base"]["genes"]
        swe_missing = dict(self.base_values)
        swe_missing[swe_genes[0]] = None
        res_swe = cli.score_child(swe_record["lock"], self.universe, swe_missing)
        self.assertEqual(res_swe["reason"], "ABSTAIN_LOW_FEATURE_COVERAGE")

    def test_benchmark_and_synthetic_self_test_and_wrapper(self) -> None:
        proc_bench = _run_cli_subprocess(["--benchmark"])
        self.assertEqual(proc_bench.returncode, cli.EXIT_OK, proc_bench.stderr)
        bench = json.loads(proc_bench.stdout)
        self.assertEqual(bench["mode"], "synthetic_benchmark")
        self.assertEqual(bench["universe_n"], cli.UNIVERSE_N)
        self.assertEqual(bench["iterations"], 100)
        self.assertGreater(bench["median_ms_per_patient"], 0.0)

        proc_st_stdout = _run_cli_subprocess(["--synthetic-self-test"])
        self.assertEqual(proc_st_stdout.returncode, cli.EXIT_OK, proc_st_stdout.stderr)
        st_payload = json.loads(proc_st_stdout.stdout)
        self.assertEqual(st_payload["status"], "PASS")
        self.assertFalse(st_payload["real_data_access"])

        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "selftest_receipt.json"
            proc_st_file = _run_cli_subprocess(
                ["--synthetic-self-test", "--selftest-out", str(out_json)]
            )
            self.assertEqual(proc_st_file.returncode, cli.EXIT_OK, proc_st_file.stderr)
            self.assertTrue(out_json.is_file())
            receipt = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(receipt["status"], "PASS")
            self.assertLessEqual(receipt["parity_max_abs_diff"], 1e-12)

            proc_wrap = subprocess.run(
                [sys.executable, "-B", str(CLI_WRAPPER), "--benchmark"],
                cwd=td,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc_wrap.returncode, cli.EXIT_OK, proc_wrap.stderr)
            wrap_bench = json.loads(proc_wrap.stdout)
            self.assertEqual(wrap_bench["universe_n"], cli.UNIVERSE_N)

    @unittest.skipUnless(
        importlib.util.find_spec("numpy") is not None
        and (REPO_ROOT / "scripts" / "phase3_v22_core.py").is_file(),
        "Reference parity requires numpy and scripts/phase3_v22_core.py",
    )
    def test_parity_with_phase3_v22_core_on_real_bundles(self) -> None:
        import numpy as np  # noqa: PLC0415

        scripts_dir = str(REPO_ROOT / "scripts")
        if scripts_dir not in sys.path:
            sys.path.insert(0, scripts_dir)
        import phase3_v22_core as core  # noqa: PLC0415

        col = np.asarray([self.base_values.get(sym) for sym in self.universe], dtype=np.float64)
        for bundle in (self.primary, self.no_capetown):
            bundle_universe = cli.load_universe(bundle, self.universe_csv)
            for model_id in pkg.INDUCTIVE_MODELS:
                lock = cli.select_child(bundle, model_id)["lock"]
                ref = core.score_child(col, lock)
                ours = cli.score_child(lock, bundle_universe, self.base_values)
                self.assertEqual(ours["reason"], ref[7])
                self.assertEqual(ours["binary_action"], ref[5])
                self.assertEqual(ours["greyzone_action"], ref[6])
                self.assertLessEqual(abs(ours["raw_logit"] - float(ref[2])), 1e-12)
                self.assertLessEqual(abs(ours["probability"] - float(ref[4])), 1e-12)


if __name__ == "__main__":
    unittest.main()
