"""Rebuild lineage, scope eligibility, and metadata-only deletion membership."""
from collections import Counter
import json

from phase1d_scope import COMPARISONS, contrast, members, validate
from phase1e_common import E3, ELIGIBLE, ESTIMAND, KAFOROU, KAFO_NAME, OUT, REVIEW, V13, key, rows, stage, write
from phase1e_exceptions import authority_snapshot, deletion_plan, dry_run, expected_exceptions, validate_authority, validate_records, validate_scope


def load(name):
    return json.loads((OUT/name).read_text(encoding='utf-8'))


def main():
    validate_authority(authority_snapshot())
    stage('phase1d_registry')
    status=stage('04_v13_provenance').main()
    if status:
        return status
    unchanged=('benchmark_signature_registry.csv','benchmark_signature_platform_applicability.csv',
               'benchmark_excluded_pre_analysis.csv','sweeney3_sample_gene_availability.csv',
               'provenance_edges.csv','source_components.csv','correlation_candidates_only.csv','london_pairing.csv')
    if any((OUT/name).read_bytes()!=(V13/name).read_bytes() for name in unchanged):
        print('Rebuilt benchmark availability or lineage differs from v1.3')
        return 2
    clinical=rows(OUT/'sample_inclusion_exclusion.csv')
    splits=rows(OUT/'connected_component_splits.csv')
    lookup={key(row):row for row in splits}
    candidate=[row for row in splits if row['primary_development_candidate']=='True']
    frozen=[row for row in splits if row['external_independent_candidate']=='True']
    candidate_keys={key(row) for row in (*candidate,*frozen)}
    for row in splits:
        row['v14_role']=row['v13_role']
        row['v14_source_name']=KAFO_NAME if row['gse']==KAFOROU else row['gse']
        row['v14_estimand']=ESTIMAND if row['gse']==E3 else ''
        row['v14_scope_eligible']=str(key(row) in candidate_keys)
        row['v14_authorization']=REVIEW
    plan=deletion_plan(rows(OUT/'kaforou_surplus_plausible_gsms.csv'))
    dry_rows=dry_run(plan,candidate,frozen)
    write('kaforou_51_deletion_plan.csv',plan)
    write('kaforou_51_membership_dry_run.csv',dry_rows)
    validate_scope(clinical,splits,plan,[{name:str(value) for name,value in row.items()} for row in dry_rows],
                   load('kaforou_reconciliation.json'),load('turner_sampling_evidence.json'))
    coverage={row['gse']:float(row['measured_fraction']) for row in rows(OUT/'platform_universe_coverage.csv')}
    sample_coverage={(row['gse'],row['matrix_key']):int(row['valid_features'])/16829 for row in rows(OUT/'sample_universe_coverage.csv')}
    statuses={frozenset((row['left'],row['right'])):row['status'] for row in rows(OUT/'provenance_edges.csv')}
    assignments,denominators=[],[]
    for name in COMPARISONS:
        train,test=contrast(candidate,frozen,name)
        current=[dict(comparison=name,side=side,gse=row['gse'],gsm=row['gsm'])
                 for side,subset in (('development',train),('assessment',test)) for row in subset]
        valid,detail=validate(name,current,members(train,test),lookup,statuses,coverage,sample_coverage)
        if not valid:
            print(name,detail)
            return 2
        assignments.extend(dict(**row,scope_eligible=True,eligibility_status=ELIGIBLE,released=False,authorization=REVIEW) for row in current)
        for side,subset in (('development',train),('assessment',test)):
            classes=Counter(row['label_stratum'] for row in subset)
            denominators.append(dict(comparison=name,side=side,candidate_n=len(subset),candidate_TB=classes['Active_TB'],
                                     candidate_OD=classes['OD'],scope_eligible_n=len(subset),released_n=0,
                                     source_cut_pass=valid,source_cut_detail=detail,eligibility_status=ELIGIBLE,authorization=REVIEW))
    write('connected_component_splits.csv',splits)
    write('primary_comparison_assignments.csv',assignments)
    write('primary_comparison_denominators.csv',denominators)
    cohort=rows(OUT/'primary_cohort_release_flow.csv')
    counts=Counter(row['gse'] for row in splits if row['v14_scope_eligible']=='True')
    for row in cohort:
        row['scope_eligible_n']=counts[row['gse']]
        row['authorization']=REVIEW
        row['source_name']=KAFO_NAME if row['gse']==KAFOROU else row['gse']
    write('primary_cohort_release_flow.csv',cohort)
    records=expected_exceptions()
    validate_records(records)
    write('gate1_adjudicated_exceptions.csv',records)
    write('benchmark_attribution_v14.csv',[dict(benchmark=row['name'],v14_role=row['status'],
               evidence='unchanged_v1.3_applicability;_direct_reviewer_msg_70a0475014ea',authorization=REVIEW)
               for row in rows(OUT/'benchmark_signature_registry.csv')])
    print(f'{len(candidate)} eligible development and {len(frozen)} eligible frozen E3 rows; {len(plan)} metadata-only deletions; training not authorized')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
