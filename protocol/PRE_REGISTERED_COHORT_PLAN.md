# Pre-registered cohort plan (internal)

This records the owner-approved internal Phase 1 assignment. It is not a formal public preregistration, publication acceptance, or approval to start modeling. Gate 1 remains pending. Planned roles are fixed even when deposit evidence differs from planning assumptions.

| Role | Accession | Expected platform |
| --- | --- | --- |
| Development / leave-one-cohort-out | GSE19491 | GPL6947 |
| Development / leave-one-cohort-out | GSE37250 | GPL10558 |
| Development / leave-one-cohort-out | GSE42834 | GPL10558 |
| Development / leave-one-cohort-out | GSE83456 | GPL10558 |
| Development / leave-one-cohort-out | GSE28623 | GPL4133 |
| Technical pairing only | GSE107991 | GPL20301 |
| Frozen E1 | GSE107994 | GPL20301 |
| Frozen E2a | GSE39939 | GPL10558 |
| Frozen E2b | GSE39940 | GPL10558 |
| Frozen E3 | GSE79362 | GPL11154 |

## Isolation rules

- E1, E2a, E2b, E3 remain frozen. No fitting, feature selection for modeling, scoring, association with outcomes, optimization of endpoints, or model performance calculations.
- GSE107991 is not an independent cohort. Treat links from deposited sample records as identity evidence and expression correlations as candidates only. Do not infer identity or shared visits from a rank alone.
- A baseline count in this audit is a count of rows passing documented descriptive eligibility rules, not a subject count, definitive analysis set, or proof of pretreatment. Preserve matrix availability independently.
- Keep clinical/culture-negative pediatric TB separate from confirmed TB; retain HIV and unknown categories, and preserve location differences (Karonga adults versus Blantyre children in Malawi).
- E3 is longitudinal progression risk, not cross-sectional symptomatic triage. Do not equate GEO bin or earliest observable sample with enrollment, and do not resolve windows or censoring during Phase 1.
- Gene annotation and probe collapse are for descriptive availability and identity QC only. Frozen expression is not used to estimate gene variability or select future model features.

## Evidence-based deviations and Gate 1

- The GSE19491 and GSE42834 records are SuperSeries, not single recruitment strata. Keep subseries membership, technical replicates and biological visits distinct.
- GSE28623 is deposited as one Cy3 channel (`gProcessedSignal` in the checked GSM), not a two-channel ratio. It still uses a different measurement scale; preserve the split and review its comparability before defining any modeling plan.
- GEO describes the GSE79362 supplementary workbook as raw splice-junction counts, not a gene abundance matrix. Use an authoritative, explicitly approved gene-level resource or revise the proposed use through Gate 1; do not silently substitute a computed gene abundance table.
- Exact prior panel membership and missing genes must be addressed before harmonized scoring can be considered. Cohort overlap candidates require review; absent high-rank hits do not establish independence.
- See the [audit report](../reports/PHASE1_DATA_AUDIT_REPORT.md) for measured discrepancies and outstanding evidence.
