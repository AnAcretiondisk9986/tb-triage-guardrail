# Protocol v2.4: Public-Release Redaction Addendum (E8b-Seal / Do Not Publish ruling)

**2026-12-04 | v2.4-DRAFT (PENDING L0 WRITTEN APPROVAL OF THIS EXACT SHA-256 AND THE
INDEPENDENT PUBLIC-RELEASE GATE) | `decision_gate: PUBLIC_RELEASE_HELD`**

This addendum inherits, verbatim and permanently frozen: SAP v2.0
(`40ed5d98…`), v2.1 (`78f18497…`), v2.2 (`3893391e…`), v2.3 (`8b8b99b4…`), the 27
development assets (`dev_results_sha256.csv`, 27/27), the v1.4 archived channel
(receipt `adc24ed7…`), the v2.2 first-failure scene (`d1051096…` / `dc25fe9f…` /
`8dd424fb…` / `d1b87e2f…`), and the v2.3 recovery originals
(`<internal-e3-recovery-dir>/` 9 files, access log `93354090…`, authorization
`96534840…`, original Fig. 6 pair). Those originals are permanently `Restricted
Internal-Only / Do Not Publish`; they must never be re-run, re-opened for evaluation,
modified, deleted or published. This addendum authorizes NO E3 access and NO
re-evaluation: it authorizes exactly one POST-HOC, aggregate-only, monotone privacy
redaction plus a public Fig. 6 rendering and one final seal, all bound to this exact
hash and to a new independent authorization.

## 1. Zero re-evaluation, zero E3 re-read

No model, score, threshold, cohort, endpoint or continuous metric (AUROC, AP, Brier,
Sweeney3 bridge) is recomputed, re-derived or altered. The only permitted reads are the
eight aggregates already produced in `<internal-e3-recovery-dir>/` plus approved
governance/receipt/log/manifest files. `data/raw/`, `manifests/v1.4/` and
`results/e3_locked/` are never opened, read or hashed by this stage.

## 2. Trigger and scope of the redaction

`scripts/15c` correctly refused to seal because its live small-cell gate found
int-looking values in `dca_fixed_policy.csv`; independent inspection traced two
inherited output-suppression defects in `scripts/14b`: the `_dca_rows` `c_A = 0.5`
branch emits derived weighted referral quantities and associated net-benefit and
interval columns outside the disclosure ledger, and the `DisclosureLedger.resolve()` complementary pass is
inert (fixed-zero). The authorized remedy is therefore a strictly monotone,
aggregate-layer redaction: suppression may only be ADDED, never relaxed; no cell may be
re-filled, recomputed, re-rounded or substituted; every existing `<5 (suppressed_
privacy_and_anti_reconstruction)` literal stays.

## 3. Exact input/output allow-list and fixed order

Inputs: the eight aggregates in `<internal-e3-recovery-dir>/` and approved
governance files only. Fixed execution order, each step hash-bound to this addendum:
**Step 1** `15d --stage-public --execute` (full verification inside a restricted
staging area, then one atomic publish to
`results/v2.2/e3_amended_recovery_public/` with exactly nine files) → **Step 2**
`16b --execute` (renders only `figures/v2.2/fig6_e3_amended_public.{png,pdf}`; never
touches Fig. 1–5 or the restricted original Fig. 6) → **Step 3** `15d --seal --execute`
(joint re-verification, then one-shot seal of
`reports/PHASE3_V2_2_E3_AMENDED_REPORT.md`, `manifests/v2.2/public_release_sha256.csv`
[positive public whitelist only] and
`manifests/v2.2/internal_restricted_sha256.csv` [independent internal list]).

## 4. Cross-table privacy acceptance thresholds (all must hold, measured on disk)

`true_determined_sensitive_cells == 0`; `bounds_unique_sensitive_cells == 0`;
`ratio_or_ci_reconstructible_cells == 0`; `weighted_dca_bypass_rows == 0`;
`unsuppressed_small_cells == 0`; `continuous_metrics_preserved == true`;
`monotonic_suppression_only == true`; `audit_zero_leak == true`. Verification uses
exact rational rank (`rank(M + [e_v]) == rank(M)`), non-negative-integer capacity/bound
uniqueness per connected component (with the binary policy's `tb_a = od_a = a_total = 0`
and `hiv(locked_binary).a_count = 0` treated as KNOWN structural zeros that can never
serve as a complementary shield), all duplicated marginals linked across tables
(`abstain_n == action a_total`; `hiv.all.{h,a,l}_count == primary SS-Rank-L2-Platt
totals`; shared HIV layer totals; `n_total = tb_n + od_n`), the weighted
`c_A = 0.5` DCA equations (`TB_H + 0.5·TB_A`, `nb_policy`, intervals), and
ratio/Wilson-interval numerator reconstruction at rendering precision. Where modelling
cannot resolve a component, the entire block (including its totals) is conservatively
suppressed; no exemption is ever granted to preserve a metric. The legacy
`n1_replay_aggregate.json` fixed-zero `disclosure_audit` stays in the restricted
original and is never cited as pass evidence; the public copy points to
`public_disclosure_audit.json` (aggregate counters and booleans only, no cell
coordinates, derived values or solver witnesses).

## 5. Claim boundary and disclosure

Every public artifact keeps `label == "v2.0_amended_evaluation"`. The public report
discloses, in order: the v1.4 archived channel, the v2.2 consumed-then-failed channel,
the v2.3 recovery channel consumed by `14b` (receipt `15786d19…`), the `15c` privacy
seal refusal, and this v2.4 zero-re-read post-hoc monotone redaction. No fresh
replication, treatment-naive, WHO-TPP attainment or clinical-benefit claim is made
anywhere; the restricted originals remain permanently unpublished.
