# tb-triage-guardrail

Single-sample ($N=1$) blood-transcriptomic active tuberculosis (TB vs. symptomatic other diseases) triage and empirical grey-zone abstention framework with WHO Target Product Profile (TPP) contextual framing.

> **Research Use Disclaimer:** `tb-triage-guardrail` is a research triage decision-support tool derived from development-stage locked models. It is **not** an independent diagnostic, **not** WHO-TPP certified, and never a standalone treatment decision. All outputs require qualified clinical review.

## Key Features

- **Strict Single-Sample ($N=1$) Inference Contract**: Zero cohort normalization or cross-sample batch dependency at inference time. Each patient expression column is ranked independently across the frozen 16,829-gene universe ($u_j = (r_j - 0.5)/m$) with exact integer coverage guardrails ($5m \ge 4 \times 16829$, i.e. $\ge 13{,}464$ valid genes). Multi-column inputs are rejected deterministically.
- **Zero-Dependency Runtime CLI**: `tb-triage-guardrail` uses only the Python standard library (`>=3.10`) for clinical inference, SHA-256 lock verification, and abstention checks—zero `numpy`, `scipy`, `pandas`, or `scikit-learn` imports on the inference path.
- **Three-Zone Empirical Triage & Deterministic Abstention**: Outputs raw logit, calibrated (or raw) probability, binary decision (`H` / `L` / `A`), and empirical grey-zone decision (`H` = high-risk referral, `A` = grey-zone/abstain review, `L` = low-risk deferral) along with explicit abstention codes (`ABSTAIN_LOW_UNIVERSE_COVERAGE`, `ABSTAIN_LOW_FEATURE_COVERAGE`, `ABSTAIN_ZERO_OBSERVED_WEIGHT`).
- **Cryptographic Lock Verification**: Every child lock (`SS-Rank-L2-Platt`, `SS-Rank-L2-Raw`, `SS-kTSP-Pair-Platt`, `Sweeney3-GeneSet-DevRefit-v2`, `Ablation-TrainZScore-L2`) is verified against its canonical-JSON SHA-256 digest before scoring; transductive arms (`Ablation-CohortZScore-L2`, `Ablation-TransductiveComBat-Audit`) are rejected at the boundary.

## Installation

Clone the public repository and install the zero-dependency CLI package directly from the repository root:

```bash
git clone https://github.com/AnAcretiondisk9986/tb-triage-guardrail.git
cd tb-triage-guardrail
pip install .
```

For editable development installation or running scientific development analysis dependencies (`scripts/`):

```bash
pip install -e ".[dev]"
# or install pinned development analysis dependencies:
pip install -r requirements.txt
```

## Quick Start

### 1. Run the Synthetic Self-Test and Benchmark

```bash
tb-triage-guardrail --synthetic-self-test
tb-triage-guardrail --benchmark
```

Optionally write the self-test receipt JSON to a custom path:

```bash
tb-triage-guardrail --synthetic-self-test --selftest-out /tmp/tb_cli_selftest.json
```

### 2. Score a Single-Patient Expression Table ($N=1$)

Input files must be CSV or TSV with one gene symbol column (`gene_symbol`, `gene`, `symbol`, or `hgnc_symbol`) and **exactly one** numeric expression column. Because the locked v2.2 bundles store integer feature indices relative to the 16,829-gene universe without embedding all 16,829 symbol names, supply a 16,829-row universe CSV (`symbol` column) via `--universe`:

```bash
tb-triage-guardrail \
  --bundle models/v2.2/locked_primary_bundle_v2.2.json \
  --input path/to/single_patient.tsv \
  --universe path/to/universe.csv \
  --model SS-Rank-L2-Platt
```

The compatibility wrapper `tools/tb_triage_cli.py` and module invocation `python -m tb_triage_guardrail` accept identical flags.

### 3. Run the Public Test Suite

```bash
python -B -m unittest discover -s tests -v
```

## Repository Contents

This public release separates approved public evaluation outputs (**Tier A**) from development-stage reproducible assets (**Tier B**) and the MIT inference package:

- **`src/tb_triage_guardrail/` & `tools/tb_triage_cli.py`**: Pure-stdlib $N=1$ inference package and compatibility CLI entrypoint.
- **`tests/test_cli_public.py`**: Automated unit tests (7 tests) verifying locked bundles, output schema, strict $N=1$ invariance, integrity refusals, coverage boundaries, and numerical parity using programmatically constructed bundle-aligned synthetic universes.
- **`models/v2.2/`**: Locked inductive development model bundles (`locked_primary_bundle_v2.2.json`, $n=974$; `locked_no_capetown_bundle_v2.2.json`, $n=770$).
- **`results/v2.2/e3_amended_recovery_public/` & `figures/v2.2/fig6_e3_amended_public.{png,pdf}` & `reports/PHASE3_V2_2_E3_AMENDED_REPORT.md` & `manifests/v2.2/public_release_sha256.csv` (Tier A)**: Approved public amended external transportability aggregates, two-panel Figure 6, and public summary report (`v2.0_amended_evaluation`, 11 SHA-256-pinned public artifacts).
- **`results/v2.2/loso/` & `results/v2.2/sensitivity/` & `figures/v2.2/fig1*`–`fig5*` & `reports/PHASE3_V2_2_DEV_REPORT.md` (Tier B)**: Pure-development LOSO metrics, ablations, DCA curves, Kaforou 51-way leave-one-out sensitivity results, development figures, and development report.
- **`protocol/` & `scripts/` & `manifests/v2.2/` (Tier B)**: Pre-registered statistical analysis plans and diffs, sanitized pure-development modeling/verification/plotting scripts (supporting `TB_TRIAGE_ROOT` environment override), and SHA-256 manifests (`manifests/v2.2/export_sha256.csv`).

## Public Snapshot Scope & Reproducibility Boundary

This repository is a self-contained public verification and inference snapshot rather than a raw-cohort data mirror:

- **Directly executable out of the box**:
  1. **Public cryptographic manifest verification**: `manifests/v2.2/export_sha256.csv` verifies all 115 exported repository files (the 114 core public export assets plus `CITATION.cff`), and `manifests/v2.2/public_release_sha256.csv` verifies the 11 SHA-256-pinned Tier A public evaluation deliverables. (`manifests/v2.2/dev_results_sha256.csv` provides historical reconciliation against 27 original internal development milestone assets: 24 paths are present in this snapshot—16 exact SHA-256 matches and 8 sanitized/path-parameterized copies—while 3 internal raw-cohort/external-gate assets are excluded.)
  2. **MIT zero-dependency CLI inference (`tb-triage-guardrail`)**: Pure-stdlib single-sample ($N=1$) scoring on caller-supplied patient tables and caller-supplied 16,829-row universe symbol files.
  3. **Built-in synthetic self-test & benchmark**: `tb-triage-guardrail --synthetic-self-test` (9 stdlib verification checks) and `tb-triage-guardrail --benchmark` (100 synthetic single-sample scorings for local overhead profiling).
  4. **Automated unit test suite**: `python -B -m unittest discover -s tests -v` (7 tests verifying bundle integrity, strict $N=1$ invariance, multi-column/transductive refusals, coverage boundaries, and numerical parity).
- **Not included (no out-of-the-box raw cohort rebuild)**: Raw GEO/ArrayExpress expression matrices (`GSE144127`, `GSE37250`, `GSE73408`, `E-MTAB-8290`), the pre-packaged 16,829-gene `universe.csv`, and frozen HGNC/GPL/Ensembl raw annotation inputs are omitted. Full end-to-end reconstruction from raw cohorts requires independently downloading those public datasets and frozen annotation tables referenced by `scripts/03a_build_annotation_universe.py`.

## Privacy and Data Governance Statement

To protect participant privacy and prevent joint disclosure or cell-count reconstruction:

- Raw cohort expression matrices, interim caches, internal run logs, governance/authorization artifacts, and restricted external-evaluation or unredacted internal tables are **not included** in this public release.
- Consistent with `reports/PHASE3_V2_2_E3_AMENDED_REPORT.md`, **HIV-stratified aggregate counts are withheld from this public release** to prevent joint disclosure, and suppressed cells in public aggregate tables must not be interpreted as zero.
- The external evaluation assets are labeled `v2.0_amended_evaluation` and represent an archived amended transportability evaluation rather than fresh independent confirmation, treatment-naive performance evidence, or WHO-TPP clinical certification.

## Author, Contact & Citation

- **Author**: Yingkun Huang
- **Affiliation**: Wenzhou Medical University, Wenzhou, Zhejiang 325035, China
- **Email**: [HuangYingkun0822@wmu.edu.cn](mailto:HuangYingkun0822@wmu.edu.cn)
- **Repository**: [https://github.com/AnAcretiondisk9986/tb-triage-guardrail](https://github.com/AnAcretiondisk9986/tb-triage-guardrail)

If you use this software or public verification snapshot, please see [CITATION.cff](CITATION.cff) or cite:

> Huang, Y. (2026). *tb-triage-guardrail: Single-sample (N=1) blood-transcriptomic active tuberculosis triage and WHO-TPP grey-zone abstention CLI* (v0.1.0). Wenzhou Medical University, Wenzhou, Zhejiang 325035, China. https://github.com/AnAcretiondisk9986/tb-triage-guardrail

```bibtex
@software{huang_2026_tb_triage_guardrail,
  author       = {Huang, Yingkun},
  title        = {tb-triage-guardrail: Single-sample (N=1) blood-transcriptomic active tuberculosis triage and WHO-TPP grey-zone abstention CLI},
  year         = {2026},
  version      = {0.1.0},
  institution  = {Wenzhou Medical University, Wenzhou, Zhejiang 325035, China},
  email        = {HuangYingkun0822@wmu.edu.cn},
  url          = {https://github.com/AnAcretiondisk9986/tb-triage-guardrail},
  license      = {MIT}
}
```

## License

Released under the [MIT License](LICENSE).
Copyright (c) 2026 Yingkun Huang.
