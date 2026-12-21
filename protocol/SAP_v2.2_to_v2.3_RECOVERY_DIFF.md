# SAP v2.2 -> v2.3 Recovery Diff (one page)

`PRE_REGISTERED_SAP_v2.3.md` (SHA-256
`8b8b99b42d10f4fca1959162fa4ddf9e237e14a3529731eaf9ff114fab5381d7`) is a purely
additive recovery appendix. It incorporates SAP v2.2 in full and changes ONLY the six
governance items below; every scientific, model and endpoint provision is unchanged.

| # | v2.2 provision | v2.3 recovery provision |
|---|---|---|
| 1 | One single E3 passage via `scripts/14`; consumption failure is terminal. | The failed first channel is frozen byte-for-byte forever (receipt `d1051096...`, log `dc25fe9f...`, gate `8dd424fb...`, `scripts/14` `d1b87e2f...`). After L0 approval of the v2.3 file hash and an independent `Gate v2.3-E3-Recovery PASS`, exactly ONE recovery passage via the new `scripts/14b`; a recovery-channel failure after its receipt is terminal with no third channel. |
| 2 | Receipt semantics: one-shot `<one-shot-receipt>` before the first protected read. | Same one-shot semantics at `<internal-e3-recovery-dir>/<one-shot-receipt>`, now also anchoring `sap_v23_sha256`, the prior failed script/receipt/log digests and the preserved v1.4 receipt; the first channel is characterized verbatim as consumed-then-`ExportLeak` (false >=12-digit match inside a frozen child-lock 64-hex digest), 0/8 outputs, E3 accessed. |
| 3 | Data-processing scope: frozen dual locks, universe, native parsing, ledgers, no-deletion bridge, `<5` suppression. | 100% identical; no retraining, no model/threshold/population/endpoint change. |
| 4 | Output allowlist: 8 aggregates + access log under `results/v2.2/e3_amended/`. | Same 8 aggregates + receipt under `<internal-e3-recovery-dir>/`; recovery gate at `<internal-v23-gate-authorization>`; recovery log at `<internal-e3-recovery-access-log>`; report/final-manifest via new `scripts/15c`; Fig. 6 via `scripts/16 --e3-dir`. |
| 5 | Export scan: whole-bytes identifier and `(?<![\d.])\d{12,}(?![\d.])` tripwire. | The scan itself is unchanged; `scripts/14b` masks EXACTLY the gate-bound verified 64-hex SHA-256 digest set (10 child locks, 2 bundles, script and consumed digests) with an equal-length placeholder before the scan; any unbound digit run or identifier pattern still trips `ExportLeak`. Added pre-receipt read-only verification of the v2.3 file hash and the frozen first-failure bytes. |
| 6 | Disclosure: amended evaluation, prior partial unblinding stated. | Chronological disclosure of all three channels (v1.4 archived `adc24ed7...`; v2.2 consumed-then-failed `d1051096...`; v2.3 recovery) in the report and manuscript; `label == "v2.0_amended_evaluation"` everywhere; no fresh-replication, treatment-naive, WHO-TPP or clinical-benefit claims. |

Zero changes to: the five inductive arms and two audit arms, the 974/770 lock bundles
and their ten child locks, the 16,829-gene universe, the 181 -> 178 eligibility flow,
the ledger and coverage reconciliations, the N=1 invariance acceptance, the
`<5` complementary suppression, and every endpoint, bootstrap and DCA definition.
