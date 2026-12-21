# SAP v2.3 -> v2.4 Public-Release Addendum Diff (one page)

`PRE_REGISTERED_SAP_v2.4_PUBLIC_RELEASE_ADDENDUM.md` (SHA-256
`a62bd94f286f4e95f0f37ceaa6dfdd5672ba130df07082c04a82a154d23a3c00`) is a purely
additive public-release appendix. It incorporates SAP v2.0/v2.1/v2.2/v2.3 in full and
adds ONLY the following, with zero scientific recomputation.

| # | v2.3 provision | v2.4 addendum |
|---|---|---|
| 1 | Recovery receipt `15786d19…` and its 9 aggregates exist as the consumed recovery channel. | The recovery originals (`<internal-e3-recovery-dir>/` 9 files, access log `93354090…`, authorization `96534840…`, original Fig. 6 pair) are permanently `Restricted Internal-Only / Do Not Publish`; never re-run, re-open, modify or publish. No E3 re-read, no re-evaluation, no model/score/threshold/metric change. |
| 2 | `15c` refused the seal with `unsuppressed_small_cell` after the weighted DCA branch emitted derived referral quantities and associated net-benefit and interval columns outside the disclosure ledger. The ledger's complementary pass was inert. | Authorizes exactly one post-hoc, aggregate-layer, strictly MONOTONE privacy redaction (suppression may only be added; existing literals stay; no re-fill, re-round or substitution), plus a public Fig. 6 and one final seal. |
| 3 | One-time recovery passage consumed by `14b`. | Fixed execution order `15d --stage-public --execute` → `16b --execute` → `15d --seal --execute`, all hash-bound to this appendix and a new independent v2.4 authorization. |
| 4 | Recovery output allowlist (8 aggregates + receipt) and 15c seal gates. | Public allowlist: exactly nine files in `results/v2.2/e3_amended_recovery_public/` (8 redacted aggregates + `public_disclosure_audit.json`); public Fig. 6 pair; report; two manifests (positive public whitelist and independent internal restricted list). All cross-table privacy thresholds (`true_determined_sensitive_cells`, `bounds_unique_sensitive_cells`, `ratio_or_ci_reconstructible_cells`, `weighted_dca_bypass_rows`, `unsuppressed_small_cells`, `continuous_metrics_preserved`, `monotonic_suppression_only`, `audit_zero_leak`) must be measured 0/true on disk before and after the atomic publish. |
| 5 | Claim boundary `v2.0_amended_evaluation` with three-channel disclosure. | Same label; the public report adds the v2.3 recovery channel (receipt `15786d19…`), the `15c` seal refusal and this v2.4 zero-re-read post-hoc redaction, in chronological order. |

Zero changes to: the 974/770 dual locks and their ten child locks, the 16,829-gene
universe, the 181 -> 178 eligibility flow, all endpoint definitions, all continuous
metrics (preserved byte-for-byte), the `<5` complementary suppression semantics, and
the 27 frozen development assets.
