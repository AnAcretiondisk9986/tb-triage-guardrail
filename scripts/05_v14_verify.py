"""Rerun the hard controls and adjudicate only the two signed limitations."""
import importlib
import json
import subprocess
import sys
from collections import Counter
from itertools import combinations

from phase1c_signature_fixture import fixture
from phase1d_registry import BRIDGE, PANEL, REFIT
from phase1d_scope import COMPARISONS, EXTERNAL, cape, contrast, members, validate
from phase1e_common import (ACCESSIONS, ANCHOR, DEV, ELIGIBLE, E3, GAMBIA, HISTORY, IDEA, KAFOROU, LOG, OUT, PRIMARY,
                            REVIEW, ROOT, TECH, UK, UNIVERSE_SHA, V13, WALTER, WITHHELD, dump, historical_checks,
                            key, project_file, rows, sha, write)
from phase1e_exceptions import (E3_CHECK, E3_FACT, KAF_CHECK, KAF_FACT, LIST, adjudicate, authority_snapshot,
                                require, validate_authority, validate_records, validate_scope)
from phase1e_regression import regressions

old = importlib.import_module('05_v12_verify')


def load(name):
    return json.loads((OUT/name).read_text(encoding='utf-8'))


def safety_tests(candidate, frozen, withheld, split_lookup, statuses, coverage, sample_coverage):
    name=EXTERNAL[1]
    train,test=contrast(candidate,frozen,name)
    expected=members(train,test)
    records=[dict(side=side,gse=acc,gsm=gsm) for side,acc,gsm in expected]

    def rejected(actual=records, wanted=expected, lookup=split_lookup, edges=statuses, per_sample=sample_coverage):
        return not validate(name,actual,wanted,lookup,edges,coverage,per_sample)[0]

    e1,e2=(next(row for row in withheld if row['gse']==acc) for acc in WITHHELD[:2])
    removed=next(row for row in candidate if cape(row))
    first=train[0]
    marker=(first['gse'],first['matrix_key'])
    shared=dict(split_lookup)
    shared[key(test[0])]=dict(test[0],source_component=first['source_component'])
    conflict=dict(statuses)
    conflict[frozenset((first['gse'],E3))]='credible_unresolved'
    def inserted(row):
        return [*records,dict(side='development',gse=row['gse'],gsm=row['gsm'])], expected+Counter({('development',*key(row)):1})

    controls={
        'negative_empty_comparison':rejected([]),
        'negative_missing_comparison_member':rejected(records[1:]),
        'negative_duplicate_comparison_member':rejected([*records,records[0]]),
        'negative_E1_in_primary':rejected(*inserted(e1)),
        'negative_E2_in_primary':rejected(*inserted(e2)),
        'negative_low_coverage_primary_member':rejected(per_sample={**sample_coverage,marker:0.79}),
        'negative_shared_source_component':rejected(lookup=shared),
        'negative_credible_external_lineage':rejected(edges=conflict),
        'negative_Cape_Town_reintroduction':rejected(*inserted(removed)),
    }
    return controls


def main():
    checks=[]
    def check(name, passed, detail=''):
        item=dict(assertion=name,status='PASS' if passed else 'FAIL',detail=detail)
        checks.append(item)
        print(item,flush=True)

    pins=rows(OUT/'raw_files_sha256.csv')
    active=[row for row in pins if row['status']=='verified' or row['required']=='True']
    check('active_asset_hashes',bool(active) and pins==rows(V13/'raw_files_sha256.csv') and all(row['status']=='verified' and
          old.hash_file(project_file(row['path']),row['sha256'],int(row['bytes'])) for row in active),f'{len(active)} file pins')
    history=historical_checks()
    check('immutable_historical_protocols_reports_and_manifests',bool(history) and all(row['observed']==row['sha256'] for row in history),f'{len(history)} checked')
    scope_pins=rows(OUT/'scope_evidence_sha256.csv')
    check('owner_e434_and_scope_relay_pinned',scope_pins==rows(V13/'scope_evidence_sha256.csv') and
          len(scope_pins)==2 and all(row['verified']=='True' and
          old.hash_file(project_file(row['path']),row['sha256'],int(row['bytes'])) for row in scope_pins))
    anchor=ANCHOR/'frozen_annotation_universe.csv'
    regen=OUT/anchor.name
    meta=load('annotation_universe.json')
    check('annotation_anchor_byte_identity_and_guards',anchor.read_bytes()==regen.read_bytes() and sha(anchor)==sha(regen)==UNIVERSE_SHA
          and meta['size']==len(rows(regen))==16829 and meta['sha256']==UNIVERSE_SHA and meta['matrix_guard'] and meta['label_guard']
          and bool(meta['verified_inputs']) and all(meta['verified_inputs'].values())
          and load('annotation_anchor_equality.json')==dict(identical=True,sha256=UNIVERSE_SHA,
              anchor=anchor.relative_to(ROOT).as_posix(),regenerated=regen.relative_to(ROOT).as_posix()))
    clinical=rows(OUT/'sample_inclusion_exclusion.csv')
    splits=rows(OUT/'connected_component_splits.csv')
    by_key={key(row):row for row in splits}
    coverage_rows=rows(OUT/'platform_universe_coverage.csv')
    coverage={row['gse']:float(row['measured_fraction']) for row in coverage_rows if row['status']=='measured'}
    sample_rows=rows(OUT/'sample_universe_coverage.csv')
    sample_coverage={(row['gse'],row['matrix_key']):int(row['valid_features'])/16829 for row in sample_rows}
    check('exact_sample_and_assay_joins',old.unique_keys(clinical,('gse','gsm'))==old.unique_keys(splits,('gse','gsm'))
          and old.unique_keys(clinical,('gse','matrix_key'))==old.unique_keys(sample_rows,('gse','matrix_key'))
          and {row['gse'] for row in clinical}==set(ACCESSIONS) and all(row['matrix_status']=='present' for row in clinical),f'{len(clinical)} rows')
    summaries=rows(OUT/'cohort_summary.csv')
    check('raw_and_partition_conservation',Counter(row['gse'] for row in clinical)=={row['gse']:int(row['raw']) for row in summaries}
          and all(int(row['raw'])==int(row['comparison_candidate_n'])+int(row['excluded_or_separate']) for row in summaries)
          and all(row['partition_reason'] and row['primary_category'] for row in clinical))
    strata=rows(OUT/'cohort_strata.csv')
    measured_strata=Counter(tuple(row[name] for name in ('gse','country_site','harmonized_group','diagnostic_confirmation','hiv_status','primary_category')) for row in clinical)
    expected_strata={tuple(row[name] for name in ('gse','site','group','reference','hiv','partition')):int(row['n']) for row in strata}
    check('reference_HIV_site_partition_conservation',measured_strata==expected_strata and len(strata)==len(expected_strata))
    check('IDEA_exact_date_age_and_reference_partition',Counter((row['primary_category'],row['harmonized_group']) for row in clinical if row['gse']==IDEA)=={
          ('excluded_age','Active_TB'):3,('excluded_age','OD'):2,('excluded_timing','Active_TB'):2,('excluded_timing','OD'):2,
          ('primary_candidate','Active_TB'):207,('primary_candidate','OD'):323,('sensitivity_clinical_TB','Active_TB'):89}
          and {row['gsm'] for row in rows(OUT/'idea_date_missing.csv')}=={'GSM4281021','GSM4281022','GSM4281246','GSM4281253'})
    walter=[row for row in clinical if row['gse']==WALTER]
    check('Walter_sourced_retrospective_window',Counter(row['harmonized_group'] for row in walter)=={'Active_TB':35,'OD':39,'LTBI':35}
          and all(row['age_group']=='Adult' and row['hiv_status']=='-' and not row['enrollment_timepoint_raw'] and
                  'not recorded' in row['collection_evidence_v13'] for row in walter))
    discrepancy=load('kaforou_reconciliation.json')
    plausible=rows(OUT/'kaforou_surplus_plausible_gsms.csv')
    strata=rows(OUT/'kaforou_site_hiv_group_reconciliation.csv')
    check('Kaforou_aggregate_discrepancy_localized',len(plausible)==len(old.unique_keys(plausible,('gsm',)))==51
          and sum(int(row['figure2_analyzed']) for row in strata)==536 and sum(int(row['geo_rows']) for row in strata)==537
          and [(row['site'],row['hiv'],row['group'],row['geo_minus_paper']) for row in strata if row['geo_minus_paper']!='0']==[('Malawi','+','Active_TB','1')])
    source_ok=discrepancy['status']=='reconciled_verified_GSM' and bool(discrepancy.get('verified_excluded_gsm'))
    check(KAF_CHECK,source_ok,f'One unmatched QC removal among {len(plausible)} plausible GSMs; no source crosswalk')
    check('UK_quarantine_technical_and_correlation_separation',sum(row['uk_quarantine']=='True' for row in splits)==1056
          and sum(row['v13_role']=='technical_paired_only' for row in splits)==54
          and len(rows(OUT/'correlation_candidates_only.csv'))==542 and len(rows(OUT/'london_pairing.csv'))==54
          and all(row['primary_released']=='False' for row in splits if row['gse'] in (*UK,TECH,GAMBIA)))
    links=rows(HISTORY/'public_identity_links.csv')
    check('technical_confirmed_specimen_edges',len(links)==54 and all(
          (left:=by_key[(link['gse_left'],link['gsm_left'])])['specimen_key']==by_key[(link['gse_right'],link['gsm_right'])]['specimen_key']
          and left['specimen_key'] and left['primary_released']=='False' for link in links))
    edges=rows(OUT/'provenance_edges.csv')
    statuses={frozenset((row['left'],row['right'])):row['status'] for row in edges}
    components={row['gse']:row['source_component'] for row in rows(OUT/'source_components.csv')}
    check('connected_source_graph_complete_and_consistent',len(statuses)==len(edges)==66 and
          set(statuses)=={frozenset(pair) for pair in combinations(ACCESSIONS,2)} and
          all(components[row['gse']]==row['source_component'] for row in splits) and
          all(components[row['left']]==components[row['right']] for row in edges if row['status'] in {'confirmed_overlap','credible_unresolved'}))
    candidate=[row for row in splits if row['primary_development_candidate']=='True']
    frozen=[row for row in splits if row['external_independent_candidate']=='True']
    withheld=[row for row in splits if row['gse'] in WITHHELD]
    check('withheld_E1_and_E2_not_primary',bool(withheld) and all(row['v13_role']=='withheld_non_primary' and row['primary_released']=='False' and
          row['primary_development_candidate']==row['external_independent_candidate']=='False' for row in withheld) and
          len({row['source_component'] for row in withheld if row['gse'] in WITHHELD[1:]})==1 and
          statuses[frozenset((IDEA,WITHHELD[0]))]=='no_evidence_only' and
          all(statuses[frozenset((KAFOROU,pediatric))]=='no_evidence_only' for pediatric in WITHHELD[1:]))
    check('primary_role_coverage_floor',set(coverage)==set(ACCESSIONS) and all(coverage[acc]>=.80 for acc in PRIMARY) and
          coverage[WITHHELD[0]]<.80 and coverage[TECH]<.80 and bool(candidate and frozen) and
          all(row['gse'] in PRIMARY and sample_coverage[(row['gse'],row['matrix_key'])]>=.80 for row in (*candidate,*frozen)),
          'IDEA/Kaforou/Walter/E3 only; withheld Leicester and technical coverage are not primary failures')
    test_ref=Counter(row['label_stratum'] for row in frozen)
    raw_e3=[row for row in clinical if row['gse']==E3]
    check('E3_person_reference_and_HIV_conservation',len(old.unique_keys(raw_e3,('subject_id_if_any',)))==181 and
          sum(row['hiv_status']=='+' for row in raw_e3)==44 and sum(row['hiv_status']=='unknown' for row in raw_e3)==1 and
          test_ref=={'Active_TB':54,'OD':124} and len(raw_e3)-len(frozen)==3 and
          all(row['harmonized_group']=='OD' and 'unknown' in row['reference_stratum'] for row in raw_e3 if row['primary_category']=='excluded_baseline'))
    turner=load('turner_sampling_evidence.json')
    timing_ok=turner['status']=='strict_pretreatment_order_verified'
    check(E3_CHECK,timing_ok,turner['audited_interpretation'])
    assignments=rows(OUT/'primary_comparison_assignments.csv')
    denominators=rows(OUT/'primary_comparison_denominators.csv')
    denominators_by_key={(row['comparison'],row['side']):row for row in denominators}
    check('all_predeclared_comparisons_present_once',set(row['comparison'] for row in assignments)==set(COMPARISONS)
          and len(denominators_by_key)==len(denominators)==2*len(COMPARISONS))
    scope_keys={key(row) for row in (*candidate,*frozen)}
    expected_scope={key(row):row for row in clinical if (row['gse'] in DEV and row['primary_category']=='primary_candidate')
                    or (row['gse']==E3 and row['primary_category']=='external_candidate')}
    release_matches=scope_keys==expected_scope.keys() and all(
        row['label_stratum']==expected_scope[key(row)]['harmonized_group'] and row['matrix_key']==expected_scope[key(row)]['matrix_key']
        and row['v14_role']==('primary_development_scope' if row['gse'] in DEV else 'frozen_primary_external_scope')
        for row in (*candidate,*frozen)) and all(row['primary_released']=='False' and row['v14_authorization']==REVIEW and
                        row['v14_scope_eligible']==str(key(row) in scope_keys) and row['v14_role']==row['v13_role'] for row in splits)
    external_boundaries=[]
    for name in COMPARISONS:
        train,test=contrast(candidate,frozen,name)
        records=[row for row in assignments if row['comparison']==name]
        result,details=validate(name,records,members(train,test),by_key,statuses,coverage,sample_coverage)
        check(f'candidate_source_boundary_{name}',result,f'{len(train)}/{len(test)} development/assessment; {details}')
        if name in EXTERNAL:
            external_boundaries.append(result)
        release_matches &= result and bool(records) and all(row['released']=='False' and row['scope_eligible']=='True'
                            and row['eligibility_status']==ELIGIBLE and row['authorization']==REVIEW for row in records)
        for side, subset in (('development',train),('assessment',test)):
            count=denominators_by_key[(name,side)]
            frequencies=Counter(row['label_stratum'] for row in subset)
            release_matches &= (int(count['candidate_n']),int(count['candidate_TB']),int(count['candidate_OD']),
                                int(count['scope_eligible_n']),int(count['released_n']))==(
                len(subset),frequencies['Active_TB'],frequencies['OD'],len(subset),0)
            release_matches &= count['source_cut_pass']=='True' and count['authorization']==REVIEW and count['eligibility_status']==ELIGIBLE
    released_keys={key(row) for row in assignments if row['released']=='True'}
    cohort_release=rows(OUT/'primary_cohort_release_flow.csv')
    cohort_counts=Counter(acc for acc,_ in scope_keys)
    check('release_matches_real_eligibility',release_matches and not released_keys and
          old.unique_keys(cohort_release,('gse',))=={(acc,) for acc in ACCESSIONS} and
          all(int(row['scope_eligible_n'])==int(row['primary_candidate_n'])==cohort_counts[row['gse']] and
              int(row['primary_released_n'])==0 and row['authorization']==REVIEW for row in cohort_release),
          'Exact comparison members and denominators; eligible in scope only, zero released for training')
    check('independent_external_boundaries',len(external_boundaries)==2 and all(external_boundaries),
          'E3 and no-Cape-Town source boundaries only; person crosswalk unavailable; timing and release checked separately')
    full=members(*contrast(candidate,frozen,EXTERNAL[0]))
    narrower=members(*contrast(candidate,frozen,EXTERNAL[1]))
    exc=full-narrower
    check('all_Kaforou_Cape_Town_rows_removed_from_development_only',narrower<=full and bool(exc) and
          exc==Counter(('development',*key(row)) for row in candidate if cape(row)))
    for name, result in safety_tests(candidate,frozen,withheld,by_key,statuses,coverage,sample_coverage).items():
        check(name,result)
    with (LOG/'05_replay.log').open('w',encoding='utf-8') as log:
        replay=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/phase1e_replay.py')],stdout=log,stderr=subprocess.STDOUT)
    replay_rows=rows(OUT/'encoding_replay.csv')
    check('label_blind_three_batch_replay',replay.returncode==0 and set(row['gse'] for row in replay_rows)==set(ACCESSIONS)
          and len(replay_rows)==12 and all(row['mask_exact']==row['value_exact']==row['manifest_access_guard']=='True'
          and float(row['max_abs_diff'])==0 and int(row['dimension'])==16829 for row in replay_rows))
    for name, result in old.negative_controls(active[0],clinical).items():
        check(name,result)
    registry=rows(OUT/'benchmark_signature_registry.csv')
    applicability=rows(OUT/'benchmark_signature_platform_applicability.csv')
    original=[row for row in applicability if row['benchmark']=='Sweeney3']
    masks=rows(OUT/'sweeney3_sample_gene_availability.csv')
    check('registry_and_only_three_predeclared_genes', {row['name']:row['status'] for row in registry}=={
          'Sweeney3':'published_formula_replayable',BRIDGE:'scale_bridged_sensitivity_only',REFIT:'published_gene_set_dev_refit'}
          and all(tuple(row['genes'].split(';'))==PANEL for row in registry)
          and {row['name'] for row in rows(OUT/'benchmark_excluded_pre_analysis.csv')}=={'Maertzdorf4','Sambarey10','RISK6','Roe3','Berry86'})
    check('benchmark_applicability_and_3_gene_availability',len(original)==len(ACCESSIONS) and
          old.unique_keys(masks,('gse','matrix_key'))==old.unique_keys(clinical,('gse','matrix_key')) and
          all(all(row[gene]=='True' for gene in PANEL) for row in masks if row['gse'] in PRIMARY) and
          all(row['mapped_gene_n']=='3' and row['incomplete_3_gene_columns']=='0' for row in original if row['gse'] in PRIMARY) and
          next(row for row in original if row['gse']==E3)['status']=='not_computable_raw_counts' and
          all(row['threshold_calibration']=='not_transportable_or_fitted' for row in applicability) and
          all((OUT/name).read_bytes()==(V13/name).read_bytes() for name in ('benchmark_signature_registry.csv',
              'benchmark_signature_platform_applicability.csv','benchmark_excluded_pre_analysis.csv','sweeney3_sample_gene_availability.csv')))
    allowed_extensions={'.csv','.json'}
    check('no_generated_real_score_or_model_artifacts',all(path.suffix in allowed_extensions for path in OUT.iterdir() if path.is_file()) and
          set(masks[0])=={'gse','matrix_key',*PANEL} and all(row[gene] in {'True','False'} for row in masks for gene in PANEL),
          'Stage outputs: availability masks, metadata and synthetic fixture only; no real score values')
    dump(OUT/'synthetic_sweeney_fixture.json',fixture())
    exceptions_ok=False
    additional=[]
    try:
        snapshot=authority_snapshot()
        validate_authority(snapshot)
        records=rows(OUT/'gate1_adjudicated_exceptions.csv')
        validate_records(records)
        require(all((OUT/project_file(path).name).read_bytes()==snapshot[path] for path in (KAF_FACT,E3_FACT,LIST)),
                'Active source limitation or plausible GSM evidence changed')
        plan=rows(OUT/'kaforou_51_deletion_plan.csv')
        dry_rows=rows(OUT/'kaforou_51_membership_dry_run.csv')
        validate_scope(clinical,splits,plan,dry_rows,discrepancy,turner)
        additional=regressions(snapshot,records,clinical,splits,plan,dry_rows,discrepancy,turner,checks)
        exceptions_ok=bool(additional) and all(item['status']=='PASS' for item in additional)
    except (OSError,ValueError,TypeError,KeyError) as error:
        additional.append(dict(assertion='live_authority_and_scope_validation',status='FAIL',detail=str(error)))
    else:
        additional.append(dict(assertion='live_authority_and_scope_validation',status='PASS',detail='Both original source facts remain unresolved'))
    inventory={row['assertion'] for row in rows(V13/'gate1_assertions.csv')}
    adjudicate(checks,inventory,exceptions_ok)
    write('gate1_exception_validation.csv',additional)
    failures=[item['assertion'] for item in checks if item['status']=='FAIL']
    write('gate1_assertions.csv',checks,fields=('assertion','status','detail','unadjudicated_status'))
    totals=Counter(item['status'] for item in checks)
    dump(OUT/'gate1_assertions.json',dict(reviewer_decision=REVIEW,status_totals=dict(totals),failures=failures,
         exception_validation=additional,assertions=checks))
    print(f'v1.4 actual assertion totals: {dict(totals)}; {REVIEW}',flush=True)
    return 0 if totals=={'PASS':48,'PASS_WITH_ADJUDICATED_LIMITATION':2} and exceptions_ok else 2


if __name__=='__main__':
    raise SystemExit(main())
