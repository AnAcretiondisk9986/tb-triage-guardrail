"""Rebuild lineage and derive candidate and release ledgers under v1.3 scope."""
from collections import Counter
import json

import phase1d_registry
from phase1d_common import ACCESSIONS, DEV, E3, GAMBIA, KAFOROU, OUT, TECH, UK, WITHHELD, key, rows, stage_module, write
from phase1d_scope import COMPARISONS, EXTERNAL, contrast, members, validate


def main():
    module=stage_module('04_v12_provenance')
    module.build_registry=phase1d_registry.build
    code=module.main()
    if code:
        return code
    samples={key(row):row for row in rows(OUT/'sample_inclusion_exclusion.csv')}
    ledger=rows(OUT/'connected_component_splits.csv')
    for row in ledger:
        acc=row['gse']
        row['matrix_key']=samples[key(row)]['matrix_key']
        row['v13_role']=('primary_development_scope' if acc in DEV else 'frozen_primary_external_scope' if acc==E3 else
                         'withheld_non_primary' if acc in WITHHELD else 'technical_paired_only' if acc==TECH else
                         'quarantined_UK_bank' if acc in UK else 'secondary_non_OD_sensitivity')
        row['partition_v12']=row['partition']
        if acc in WITHHELD and row['partition'] in {'downgraded_low_coverage','external_withheld_boundary'}:
            row['partition']='withheld_non_primary'
        row['globally_linked_person_identity']='not_assessed_no_crosswalk'
    by_key={key(row):row for row in ledger}
    candidates=[row for row in ledger if row['primary_development_candidate']=='True']
    frozen=[row for row in ledger if row['external_independent_candidate']=='True']
    cutoff=json.loads((OUT/'kaforou_reconciliation.json').read_text(encoding='utf-8'))
    timing=json.loads((OUT/'turner_sampling_evidence.json').read_text(encoding='utf-8'))
    source_ok=cutoff['status']=='reconciled_verified_GSM'
    external_time=timing['status']=='strict_pretreatment_order_verified'
    cohort_cov={row['gse']:float(row['measured_fraction']) for row in rows(OUT/'platform_universe_coverage.csv')}
    sample_cov={(row['gse'],row['matrix_key']):int(row['valid_features'])/16829 for row in rows(OUT/'sample_universe_coverage.csv')}
    statuses={frozenset((row['left'],row['right'])):row['status'] for row in rows(OUT/'provenance_edges.csv')}
    assignments=[]
    counts=[]
    for comparison in COMPARISONS:
        train,test=contrast(candidates,frozen,comparison)
        current=[dict(comparison=comparison,side=side,gse=row['gse'],gsm=row['gsm'])
                 for side, subset in (('development',train),('assessment',test)) for row in subset]
        valid,detail=validate(comparison,current,members(train,test),by_key,statuses,cohort_cov,sample_cov)
        release=valid and source_ok and (comparison not in EXTERNAL or external_time)
        for assignment in current:
            assignment['released']=release
        assignments.extend(current)
        for side, subset in (('development',train),('assessment',test)):
            strata=Counter(row['label_stratum'] for row in subset)
            counts.append(dict(comparison=comparison,side=side,candidate_n=len(subset),candidate_TB=strata['Active_TB'],
                               candidate_OD=strata['OD'],released_n=len(subset) if release else 0,
                               source_cut_pass=valid,source_cut_detail=detail,
                               blockers='; '.join(reason for condition,reason in ((not source_ok,'Kaforou unresolved exact QC GSM'),
                                       (comparison in EXTERNAL and not external_time,'Turner strict pretreatment order unverified'),
                                       (not valid,'Comparison scope or source split failed')) if condition)))
    released_keys={key(row) for row in assignments if row['released']}
    for row in ledger:
        row['primary_released']=key(row) in released_keys
    write('connected_component_splits.csv',ledger)
    write('primary_comparison_assignments.csv',assignments)
    write('primary_comparison_denominators.csv',counts)
    summary=[]
    for accession in ACCESSIONS:
        cohort=[row for row in ledger if row['gse']==accession]
        active=[row for row in cohort if row['primary_development_candidate']=='True' or row['external_independent_candidate']=='True']
        classes=Counter(row['label_stratum'] for row in active)
        summary.append(dict(gse=accession,raw=len(cohort),role=cohort[0]['v13_role'],primary_candidate_n=len(active),
                            candidate_TB=classes['Active_TB'],candidate_OD=classes['OD'],
                            primary_released_n=sum(row['primary_released'] for row in cohort),
                            partitions=';'.join(f'{name}={n}' for name,n in sorted(Counter(row['partition'] for row in cohort).items()))))
    write('primary_cohort_release_flow.csv',summary)
    print(f'{len(ledger)} source ledger records; {len(assignments)} candidate comparison assignments; {len(released_keys)} released unique rows')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
