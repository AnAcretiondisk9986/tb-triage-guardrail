# SAP v2.4 to v2.4.1: Public-Release Diff

**2026-12-04 | DRAFT | `decision_gate: PUBLIC_RELEASE_HELD`**

Exact proposed addendum: `PRE_REGISTERED_SAP_v2.4.1_HIV_EXCLUSION_AND_SIGNED_GATE.md`, SHA-256 `734f18224e9d511998486d158b15a8433039b9b6ea736ffb6c380da8725e3df5`.

| Area | v2.4 | Proposed v2.4.1 |
| --- | --- | --- |
| Scope | Eight redacted aggregates plus the audit, Fig. 6 pair and report. | Implements L0 Plan A (`item36:e616`). Permanently restrict the entire HIV aggregate; remove all stratum-level contents from public files, figures, attachments and metadata. Exact public allowlist: seven aggregates plus audit, two Fig. 6 files, one report (11 total). No prior figure or governance file enters the public manifest. |
| Figure and report | Three figure panels, including HIV descriptive data. | Fig. 6 has two panels: five-arm paired bundle AUROC with 95% CIs, and Sweeney3-Log2CPM AUROC/AP with separate rank-equivalence annotations. The report states only that HIV-stratified counts are withheld to prevent joint disclosure; no denominators are restated and nothing previously public is claimed to be retracted. |
| Joint verification | Joint privacy and monotone redaction requirements. | Retain all zero-leak acceptance criteria. Account for documented external marginals, including HIV-related risk, across the remaining tables, figure and report; do not treat expectations as exact. Apply full-precision frozen threshold inequalities separately to `H` and `L` for every arm: grey `L` is bounded above by binary `L` only when `low < binary_cut`; otherwise the reverse constraint applies. Preserve the frozen `H` and fallback rules. |
| Authorization | Independent public-release authorization binding reviewed artifacts. | Require a detached Windows CNG ECDSA P-256/SHA-256 signature over the exact authorization bytes, pinned public-key fingerprint `f052ae36f44714f3b8dfc192005d2096cfd60571c0bdf7311d94e9917e7f18ef`, externally controlled launcher with verified byte copies, and second verification by both scripts. Bind all three steps to one authorization digest and reject mismatches before restricted reads or production writes. |
| Signing delegation | L0 approval and independent release review. | Request written L0 approval of these exact attachments, scope and fingerprint, and written delegation to `规划员·Neon` to sign only in exact accordance with the independent GPT `PASS`. Private key stays outside the repository and outside L2 custody; after documented delegation, no second L0 signature is required for a matching `PASS`. |

Unchanged: all frozen SAPs and study assets, no E3 source reread or re-evaluation, no change to continuous metrics, monotone withholding only, `v2.0_amended_evaluation` label and the original scientific and clinical claim limits. This draft does not permit production execution.
