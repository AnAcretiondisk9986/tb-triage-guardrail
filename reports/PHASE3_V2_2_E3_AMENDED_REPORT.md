# Phase 3 amended evaluation: public-release report

Evaluation label: `v2.0_amended_evaluation`. This is the archived amended evaluation, not an
independent replication or evidence of clinical utility or target attainment.

1. The v1.4 channel remains archived.
2. The v2.2 channel was consumed before an ExportLeak failure blocked publication.
3. The distinct v2.3 authorization allowed one recovery consumption by `14b`
   (frozen receipt SHA-256 `15786d19e01ee64cc2f89a8b95bc1ed65b2642b475f346b8e1da8daca13f3b1d`).
4. The `15c` seal was refused after the privacy check detected a disclosure risk.
5. The v2.4 through v2.4.2 release applies additional withholding only to the recovery aggregates.
   It neither reopens the source cohort nor re-evaluates models or modifies scores,
   thresholds, or continuous results. Restricted originals are not released.

The [public aggregates](../results/v2.2/e3_amended_recovery_public/) contain the two bundle comparisons,
action tables, fixed-policy decision curves, Sweeney3 bridge,
and the aggregate replay status. Blank or suppressed results must not be interpreted
as zero. The [public disclosure audit](../results/v2.2/e3_amended_recovery_public/public_disclosure_audit.json) binds the
released tables and records the post-redaction verification.

To prevent joint disclosure, HIV-stratified aggregate counts are withheld from this public release.

Figure 6: [PNG](../figures/v2.2/fig6_e3_amended_public.png) and
[PDF](../figures/v2.2/fig6_e3_amended_public.pdf).
