# SAP v2.1 to v2.2: Three Minimal Redlines

**2026-12-03 | Documentation only | DRAFT/HOLD**

This summary compares the unchanged `PRE_REGISTERED_SAP_v2.1.md` (SHA-256 `78f18497a29750e575bdf4e62b3edb53fed1cf52fc6efbf87888f453170b8f4c`) with `PRE_REGISTERED_SAP_v2.2.md`. The latter replaces only these clauses; the pinned v2.1 and v2.0 provisions otherwise remain binding.

| Patch | v2.1 baseline | v2.2 replacement |
|---|---|---|
| 1. ComBat stages and signed location | §2.2, lines 53 and 55: the validity wording could reject signed locations, and the joint transform left policy refitting ambiguous. | Accept any finite `gamma_hat`, `gamma_star`, and `gamma_bar`; require positive variance/scale terms and positive denominators. Stage A uses only the two training studies to choose `(K, C)` and freeze Platt and the two policies. Stage B uses three studies for unlabeled ComBat, refits only the screened base model with training labels and frozen `(K, C)`, and verifies byte-identical calibrator and policy reuse before reading held-out labels. Report scale transfer and non-deployability; never use this audit in the primary model or E3. |
| 2. Common DCA referral event | §3.2, line 105: binary referrals used `H`, three-way referrals used `H+A`. | Both use `Refer=H+A`, `Defer=L`, including abstentions and unscoreable rows in referral counts and `N`. Keep 3×2 reconciliation, standard net reduction, and the separate hypothetical `c_A=0.5` sensitivity. |
| 3. Paired Raw/Platt base and synthetic preflight | §2.2, §2.4 and §2.5, lines 53, 77 and 85: pre-approval test wording conflicted with the implementation hold, and arm independence did not explicitly except the common base fit. | Raw and Platt share the feature screen, chosen `(K, C)`, refitted model and original OOF logits; fit and lock policies independently from `raw_prob` and `platt_prob`, with no implicit fallback. Implement and pass every synthetic test after exact-hash Dev approval and before reading/fitting real development data. Map the existing output allowlist to `v2.2` directories, bundle and report names; preserve prior artifacts and the one-time E3 authorization and consumption rules. |
