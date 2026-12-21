# SAP v2.4.1: HIV Exclusion and Signed Public-Release Gate

**2026-12-04 | DRAFT: Exact-text approval and signing delegation pending | `decision_gate: PUBLIC_RELEASE_HELD`**

## 1. Inheritance and zero re-evaluation

This addendum implements L0 Plan A (`item36:e616`) only for the public release. The following remain frozen byte for byte:

| SAP or diff | SHA-256 |
| --- | --- |
| v2.0 | `40ed5d98221c871c16162b17cecfbd7432917bb525d1fdef400c804272202cb7` |
| v2.1 | `78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c` |
| v2.2 | `3893391e2448148b69b4ddff0ed98e814d7dccd0a5de6814cdec8832fe7e5481` |
| v2.3 | `8b8b99b42d10f4fca1959162fa4ddf9e237e14a3529731eaf9ff114fab5381d7` |
| v2.4 addendum | `a62bd94f286f4e95f0f37ceaa6dfdd5672ba130df07082c04a82a154d23a3c00` |
| v2.3 to v2.4 diff | `1682c42f0e6356054899fe84b3ae132beedfdf00ec451082d8f6bece80ac3542` |

Also frozen: all 27 development assets, the first-failure scene, all nine v2.3 recovery originals (receipt `15786d19e01ee64cc2f89a8b95bc1ed65b2642b475f346b8e1da8daca13f3b1d`), the recovery access log `93354090121cc39c323b359ed555872ba6f8767a1f6275f7937fa652b0484250`, recovery authorization `96534840bcb11ee5215b9466054687424a35b263dd3196828a743608fb100b4b`, and all 12 original figure files. No E3 source is reread. No evaluation, fitting, scoring, or endpoint calculation is repeated. AUROC, AP, Brier and Sweeney3 bridge continuous outputs remain unchanged. After authorization, the only recovery-table operations permitted are aggregate-only integrity checks and post hoc monotone disclosure control.

## 2. Exact public allowlist: 11 deliverables

`<withheld-hiv-aggregate>` is permanently `Restricted Internal-Only / Do Not Publish`. Exclude the entire table and its stratum-level contents from the public directory, figure, report, attachments, metadata and public manifest. There is no privacy exception.

The directory `results/v2.2/e3_amended_recovery_public/` contains exactly these eight files:

- `primary_aggregate.csv`
- `geography_aggregate.csv`
- `binary_actions_3x2.csv`
- `greyzone_actions_3x2.csv`
- `dca_fixed_policy.csv`
- `sweeney3_bridge.csv`
- `n1_replay_aggregate.json`
- `public_disclosure_audit.json`

The seven released aggregates retain all prior suppressions and may only receive additional withholding. The legacy fixed-zero replay audit is not release evidence.

- `figures/v2.2/fig6_e3_amended_public.png` and `figures/v2.2/fig6_e3_amended_public.pdf`: publication-quality, two panels only. Panel A pairs AUROC and 95% CIs for the five sub-arms of the 974 (`locked_primary`) and 770 (`locked_no_capetown`) bundles. Panel B shows Sweeney3-Log2CPM bridge AUROC and AP, separately annotating rank-equivalence count and maximum absolute difference. Figure content, hidden text and metadata must contain no HIV stratum count or equivalent quantity.
- `reports/PHASE3_V2_2_E3_AMENDED_REPORT.md`: the only HIV-specific statement is “To prevent joint disclosure, HIV-stratified aggregate counts are withheld from this public release”. Do not restate denominators or claim to retract information in earlier public materials.

The positive manifest `manifests/v2.2/public_release_sha256.csv` lists exactly the eight directory files, two Fig. 6 files and one report above; it lists neither itself nor any other file. `manifests/v2.2/internal_restricted_sha256.csv` separately lists restricted originals, including the nine recovery originals (with the HIV table), recovery log, v2.3 and v2.4.1 authorizations, detached signature, original Fig. 6 pair and first-failure scene. No restricted original, authorization, signature or internal manifest belongs to the public allowlist. The ten original Fig. 1–5 files remain byte-identical and are not listed in this release.

## 3. Joint privacy acceptance and exact threshold boundaries

Omitting the HIV table from publication does not remove HIV-related disclosure risk from the model. Jointly verify all seven released aggregates, both figure formats and the report, including independently available external marginals and applicable cross-table and cross-policy constraints. Treat documented exact external values as known to a reader; do not treat unverified expectations as fixed values. Do not mark an externally known denominator as a safe cell or claim its withholding as a privacy gain. The package must not add any way to determine protected information. Retain all v2.4 requirements for monotone withholding, continuous metric preservation and audit non-disclosure.

Release requires all five measured counters to be zero: `true_determined_sensitive_cells`, `bounds_unique_sensitive_cells`, `ratio_or_ci_reconstructible_cells`, `weighted_dca_bypass_rows` and `unsuppressed_small_cells`. Use independent verification of the on-disk release; withhold further or refuse if safety cannot be established.

Use the frozen full-precision values and comparison operators in `scripts/phase3_v22_core.py:750` and `scripts/phase3_v22_core.py:754`, not rounded display thresholds. Binary `H` means `p >= binary_cut`; grey `L` means `p <= low` and is tested before grey `H` (`p >= high`). Apply the following as separate set-inclusion constraints in the joint solver for every arm and in stratified synthetic fixtures:

- If `low < binary_cut`, `grey.L <= binary.L`; if `low >= binary_cut`, `binary.L <= grey.L`. Equality does not justify the former ordering.
- If `high >= binary_cut`, `grey.H <= binary.H`.
- Under `all_refer_fallback`, `grey.L == 0` and `grey.A == binary.A`; unscoreable observations remain `A` under both policies.

## 4. Independent Windows CNG trust root and controlled launch

Use only OS-native Windows CNG (`bcrypt.dll`) through controlled `ctypes` calls for the signature operation: `ECDSA_P256` (`BCRYPT_ECDSA_P256_ALGORITHM`) with SHA-256. No third-party Python cryptography package or hand-written cryptographic primitive is permitted. The signed message is the exact original UTF-8 byte stream of `<internal-v24-gate-authorization>`, without reserialization, newline normalization or an embedded signature. Verify the SHA-256 digest of those exact bytes and strictly reject duplicate JSON keys at every level.

| Required JSON field | Exact value |
| --- | --- |
| `project` | `TB_WHO_TPP_Triage` |
| `purpose` | `v2.4.1-public-release-authorization` |
| `schema` | `v2.4.1-e3-public-release-gate-authorization-1` |
| `release_scope` | `v2.4.1_hiv_excluded_7tables_2panel_fig6_11public` |

The sole production public key is this 72-byte `BCRYPT_ECCPUBLIC_BLOB` (144 lowercase hex digits):

`4543533120000000c4055553bab3fe6d38b4fdb17b0b888e8b50196df76281615eb940688b515cdc5cc6256bbb81de612a5763f7a43a6dd1c2588227dfce3c5797ea19d03caa4bde`

SHA-256 of the decoded public blob: `f052ae36f44714f3b8dfc192005d2096cfd60571c0bdf7311d94e9917e7f18ef`. The detached signature is `<internal-v24-gate-signature>`: exactly the 64-byte raw `r || s` encoded as 128 lowercase hex digits followed by a single LF. It is not a public deliverable. The signature and public key are not supplied as trust anchors by the JSON itself; no authorization self-hash or circular hash dependency is used.

L0 is asked to approve the exact v2.4.1 addendum and diff, the release scope and fingerprint, and to delegate signing in writing to `规划员·Neon`, an L1 governance scheduler independent of L2 build and execution identities. The private key remains outside the repository in `<internal-governance-ref>/keys\`; it must never enter the repository or be given to L2. The delegate may sign only a payload that matches the formal independent `PASS` of `评审员兼后端总设计师 ·GPT` field for field: the exact `gate_v24_public_release_ref`, every required L0 approval (including the final written v2.4.1 approval), the exact v2.4 and v2.4.1 addendum and diff digests, the exact `15d` and `16b` script digests, the recovery anchors and the release scope. Once that written delegation is recorded, a matching independent `PASS` does not require L0 to return for a second signature.

All production runs must start through `<internal-governance-ref>/v24_verified_launcher.py`, a repository-external launcher managed by L1/L0 and not writable by L2. It verifies the authorization's raw bytes with its independently pinned production public key, checks the reviewed digests of the on-disk `15d` and `16b` bytes, and places those exact verified bytes in private temporary copies before executing them. It must not reopen an unverified repository script to execute it. Both scripts perform a second CNG verification. `stage-public`, `render-fig6` and `seal` run in that order and bind to the same SHA-256 of the authorization's original bytes, checked across steps. Missing or invalid signatures, script/key/authorization mismatches, direct production invocations outside this entry point, and test-root bypass attempts must exit nonzero before reading any restricted recovery table or writing any production artifact. Test roots are confined to isolated synthetic fixtures and cannot authorize production.

## 5. Reporting boundary

Retain `label == "v2.0_amended_evaluation"`. Disclose in order: v1.4 archive; v2.2 first consumption followed by failure; v2.3 recovery consumption; the `15c` privacy stop; and v2.4/v2.4.1 post hoc monotone withholding without rereading E3, including the decision to omit the HIV table in full. Do not broaden any scientific or clinical claim. This draft grants no production authorization.
