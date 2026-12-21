# Protocol v2.3: Minimal E3 Recovery Appendix

**2026-12-04 | v2.3-DRAFT (PENDING L0 WRITTEN APPROVAL OF THIS EXACT SHA-256 AND
INDEPENDENT `Gate v2.3-E3-Recovery PASS`) | `decision_gate: RECOVERY_HELD`**

This documentation-only appendix incorporates the complete `PRE_REGISTERED_SAP_v2.2.md`
(SHA-256 `3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481`) and,
through it, v2.1 (`78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c`)
and v2.0 (`40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7`).
The effective protocol remains those pinned originals with only the six governance
provisions below added. This draft authorizes no E3 access, no code execution and no
artifact change until both approvals exist for this exact file hash.

## 1. Single-consumption rule: minimal directed revision

The first v2.2 channel is permanently frozen, byte-for-byte, as historical evidence:
`results/v2.2/e3_amended/<one-shot-receipt>`
(`d1051096499b036974833efdc3a1cb40b22731f8fd3962905e29268cae7c32e6`),
`logs/v2.2/e3_amended_access_aggregate.jsonl`
(`dc25fe9fe719218c84a97e58984e3288621fef79745e11b823a7a5fb3b82868b`),
`<internal-v22-gate-authorization>`
(`8dd424fbc29d3ff8366090b2c5864e34e9fd8d988005299c3b3168ef73562f3c`)
and `scripts/14_v22_evaluate_locked_e3_once.py`
(`d1b87e2fea41cc8d6d499faa7212695e03a4e438c4cdd64d4604a4442cc66233`)
must never be deleted, overwritten, retried or modified. After L0 approves this exact
SHA-256 in writing and an independent reviewer signs `Gate v2.3-E3-Recovery PASS`, one
single recovery passage is authorized through the NEW entry
`scripts/14b_v23_evaluate_locked_e3_recovery_once.py`. If the recovery passage fails
after its receipt exists, the amended evaluation is terminated permanently: there is no
third channel, no receipt repair, and no exception of any kind.

## 2. Failure-receipt semantics (approved wording)

The first channel is permanently characterized as: the single-use receipt was
consumed; the passage failed with `ExportLeak` because the whole-bytes anti-leakage
export scan falsely matched a >=12-digit decimal run inside one frozen child-lock
64-hex SHA-256 string (`92bb7e9aafac87dcdf66c7a86a26954876491975060cb499e47a69c198026dab`);
0 of 8 aggregate outputs were written. Authoritative wording (GPT, adjudication
message `msg_694ff80fc582`): 「已消费、因整字节防泄露扫描对预冻结子锁 64 位
SHA-256 哈希串内 16 位连续数字子串（`92bb7e9a...6954876491975060...`）误报而触发
`ExportLeak` 失败、0/8 聚合产物落盘；未观察到性能指标序列化或输出，但运行时曾
产生过进程内结果，且 E3 已访问」. The recovery receipt
`<internal-e3-recovery-dir>/<one-shot-receipt>` is created atomically
(`O_CREAT|O_EXCL`, fsync, read-back) before the first protected read and anchors
`sap_v23_sha256`, `prior_failed_script14_sha256`, `prior_failed_receipt_sha256`
(`d1051096...`), `prior_failed_log_sha256` (`dc25fe9f...`) and the preserved v1.4
receipt digest (`adc24ed7fabba08565c8d0b0a143544ad0089c0cb41fcd6c6728df4d851e4ca8`).

## 3. Data-processing scope (identical to SAP v2.2)

No retraining, no model, threshold, population or endpoint change of any kind. The
recovery passage reuses the same frozen 974/770 dual lock bundles (10/10 child
locks), the same 16,829-gene frozen universe and annotation maps, the same
181 -> 178 native Turner parsing with v1.4 ledger and coverage reconciliation, the
same no-row-deletion `sweeney_bridge` with the strict rank-equivalence assertion, the
same `<5` privacy suppression with complementary withholding (the `HIV_unknown` label
row stays visible with no counts), and exports zero patient-level data.

## 4. Exact recovery paths and output allowlist

Recovery authorization JSON: `<internal-v23-gate-authorization>`.
Recovery outputs: `<internal-e3-recovery-dir>/` containing exactly nine files
(`<one-shot-receipt>` plus the same eight pre-declared aggregate outputs). Recovery access
log: `<internal-e3-recovery-access-log>`. After, and only after,
the recovery passage completes, `scripts/15c_v23_generate_e3_recovery_report_and_
final_manifest.py` renders `reports/PHASE3_V2_2_E3_AMENDED_REPORT.md` and
`manifests/v2.2/final_results_sha256.csv` (covering the 27 frozen Dev artifacts, the
first-failure receipt/log/authorization, this appendix, `14b`/`15c`, the nine
recovery artifacts and the recovery log, 0 MISMATCH). Fig. 6
(`figures/v2.2/<restricted-original-fig6>.{png,pdf}`) is rendered by
`scripts/16_v22_generate_figures.py` with `--e3-dir` pointed at the recovery
directory.

## 5. Strict code-change boundary

Relative to `scripts/14` (`d1b87e2f...`), `scripts/14b` changes only: (a) the
whole-bytes export scan masks EXACTLY the gate-bound, pre-verified 64-character
lowercase-hex SHA-256 digest set (the ten child locks, two bundle digests,
`script_sha256`, `consumed_sha256`) with an equal-length placeholder before the
unchanged `(?<![\d.])\d{12,}(?![\d.])` scan; every unbound 12+ digit run, and every
sample- or patient-identifier pattern, still raises `ExportLeak`; and (b) added
pre-receipt, read-only verification of this file's on-disk SHA-256 and of the
first-failure receipt and log bytes. No scoring, ledger, calibration, suppression or
model logic is touched, as the line-level diff must show.

## 6. Mandatory deviation disclosure and claim boundary

Every output keeps `label == "v2.0_amended_evaluation"`. The final report and the
manuscript disclose, in chronological order: the v1.4 archived channel
(`adc24ed7...`), the v2.2 first channel consumed-then-failed exactly as worded in
section 2 (0/8 outputs, E3 accessed), and this v2.3 recovery channel. No fresh
independent confirmation, no treatment-naive or guaranteed pre-first-dose evidence,
no WHO-TPP attainment and no demonstrated clinical benefit is claimed anywhere.
