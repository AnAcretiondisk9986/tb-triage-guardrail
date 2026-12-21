"""Non-vacuous active evidence checks. Never a reviewer decision."""
import json
import subprocess
import sys
from collections import Counter
from itertools import combinations

import numpy as np

from phase1c_common import ACCESSIONS, ARCHIVE, DEV, E1, E2, E3, GAMBIA, HISTORY, LOG, OUT, ROOT, TECH, UK, dump, rows, sha, write
from phase1c_encoder import Encoder, MINIMUM_VALID
from phase1c_replay import differs
from phase1c_signature_fixture import fixture


def hash_file(path, digest, size=None):
    return path.is_file() and (size is None or path.stat().st_size==size) and sha(path)==digest


def unique_keys(records, fields):
    keys=[tuple(row.get(field,'') for field in fields) for row in records]
    if not keys or not all(all(key) for key in keys) or len(set(keys))!=len(keys):
        raise ValueError('Empty, missing or duplicate key')
    return set(keys)


def cuts(train, test):
    fields=('study_source','source_component','gsm','person_key','specimen_key')
    return {field: len({row[field] for row in train if row.get(field)} &
                       {row[field] for row in test if row.get(field)}) for field in fields}


def covered(record):
    return record.get('status')=='measured' and float(record['measured_fraction'])>=MINIMUM_VALID


def negative_controls(active, ledger):
    flow=[]
    for malformed in ([], ledger+[ledger[0]], [dict(ledger[0],gsm=''),*ledger[1:]]):
        try:
            unique_keys(malformed,('gse','gsm'))
            flow.append(False)
        except ValueError:
            flow.append(True)
    encoder=Encoder.prepare(['p1','p2','p3','p4'],{'p1':('A',''),'p2':('A',''),'p3':('B',''),'p4':('C','')},('A','B','C','D'))
    synthetic=np.array([-3.,-1.,-2.,np.inf])
    vector,mask=encoder.encode(synthetic)
    batch=np.column_stack([synthetic,np.array([-100.,-100.,99.,0.])])
    # A bad batch adapter rescales each row relative to its peers.
    scale=np.array([100.,100.,2.,1.])
    bad=encoder.encode(batch[:,0]/scale)
    counts=Encoder.prepare(['x','y'],{'x':('A','x'),'y':('B','y')},('A','B','C'),ensembl=True,counts=True)
    zero,zero_mask=counts.encode([0.,6.],ranks=False)
    try:
        encoder.encode(batch)
        batch_rejected=False
    except ValueError:
        batch_rejected=True
    leaks=cuts([dict(study_source='left_study',source_component='shared_bank',person_key='person',specimen_key='specimen',gsm='visit1')],
               [dict(study_source='right_study',source_component='shared_bank',person_key='person',specimen_key='specimen',gsm='visit2')])
    blocked=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/phase1c_signature_fixture.py'),active['path']],
                           capture_output=True,text=True,cwd=ROOT)
    return {
        'flow_duplicates_and_missing':all(flow),
        'corrupted_hash_rejected':not hash_file(ROOT/active['path'],'0'*64,int(active['bytes'])),
        'coverage_79_percent_rejected':not covered(dict(status='measured',measured_fraction=.79)),
        'cross_fold_source_person_specimen_detected':all(leaks[key]==1 for key in ('source_component','person_key','specimen_key')),
        'shared_batch_scaling_detected':differs((vector,mask),bad),
        'exactly_one_input_column':batch_rejected,
        'finite_negative_average_ties':np.array_equal(vector,[1.5,1.5,np.nan,np.nan],equal_nan=True),
        'zero_valid_nonfinite_missing':bool(zero[0]==0 and zero_mask[0] and not zero_mask[2] and np.isnan(zero[2])),
        'synthetic_Sweeney3_expected_2':fixture()['observed']==2,
        'Sweeney_fixture_rejects_file_input':blocked.returncode!=0 and 'accepts no arguments' in blocked.stderr,
    }


def main():
    assertions=[]
    def check(name, ok, detail='', failure='FAIL'):
        assertions.append(dict(assertion=name,status='PASS' if ok else failure,detail=detail))

    pins=rows(OUT/'raw_files_sha256.csv')
    active=[r for r in pins if r['status']=='verified' or r['required']=='True']
    pin_fail=[r['path'] for r in active if r['status']!='verified' or not hash_file(ROOT/r['path'],r['sha256'],int(r['bytes']))]
    check('active_asset_hashes',bool(active) and not pin_fail,f'{len(active)} checked; failures: {pin_fail}')
    check('unchanged_historical_protocols_and_reports',all(hash_file(ROOT/path,digest) for path,digest in ARCHIVE.items()))
    ledger=rows(OUT/'sample_inclusion_exclusion.csv')
    splits=rows(OUT/'connected_component_splits.csv')
    coverage=rows(OUT/'platform_universe_coverage.csv')
    edges=rows(OUT/'provenance_edges.csv')
    summaries=rows(OUT/'cohort_summary.csv')
    final_flow=rows(OUT/'final_role_flow.csv')
    sample_coverage=rows(OUT/'sample_universe_coverage.csv')
    strata=rows(OUT/'cohort_strata.csv')
    for keys, tally in ((('gse','country_site','harmonized_group','diagnostic_confirmation','hiv_status','primary_category'),ledger),
                        (('gse','site','group','reference','hiv','partition'),strata)):
        groups=Counter()
        for row in tally:
            groups[tuple(row[key] for key in keys)]+=int(row.get('n',1))
        if tally is ledger:
            expected_strata=groups
    check('reference_HIV_site_partition_conservation',bool(expected_strata) and groups==expected_strata)
    accession_counts=Counter(r['gse'] for r in ledger)
    matrix_counts=Counter(r['gse'] for r in ledger if r['matrix_status']=='present')
    check('flow_exact_partition_and_GSM_join',unique_keys(ledger,('gse','gsm'))==unique_keys(splits,('gse','gsm'))
          and all(r['primary_category'] and r['partition_reason'] for r in ledger)
          and set(accession_counts)==set(ACCESSIONS) and matrix_counts==accession_counts
          and {r['gse']:int(r['raw']) for r in summaries}==dict(accession_counts)
          and all(int(r['comparison_candidate_n'])+int(r['excluded_or_separate'])==int(r['raw']) for r in summaries),
          f'{len(ledger)} rows; twelve roles; complete release/matrix join')
    check('matrix_coverage_join',unique_keys(ledger,('gse','matrix_key'))==unique_keys(sample_coverage,('gse','matrix_key')))
    counts=Counter((r['gse'],r['partition']) for r in splits)
    declared=Counter()
    for row in final_flow:
        for item in row['partitions'].split(';'):
            partition, number=item.split('=')
            declared[row['gse'],partition]+=int(number)
    check('final_role_partitions_conserve_raw_and_released',counts==declared
          and len(unique_keys(final_flow,('gse',)))==len(ACCESSIONS)
          and {r['gse']:int(r['raw']) for r in final_flow}==dict(accession_counts)
          and all(int(r['released_loso_n'])==0 for r in final_flow))
    check('UK_all_raw_and_technical_separate',sum(r['uk_quarantine']=='True' for r in splits)==1056
          and accession_counts[TECH]==54 and accession_counts[UK[2]]==202
          and Counter(r['phase11_exclusion_reason'] for r in ledger if r['gse']==UK[1])['quarantined_title_design_conflict']==7,
          '498 + 356 + 202 quarantined raw rows, plus 54 technical-only reanalyses')
    links=rows(HISTORY/'public_identity_links.csv')
    by_key={(r['gse'],r['gsm']):r for r in splits}
    check('technical_links_do_not_cross',len(links)==54 and all(
          (left:=by_key[(link['gse_left'],link['gsm_left'])])['specimen_key']==(right:=by_key[(link['gse_right'],link['gsm_right'])])['specimen_key']
          and bool(left['specimen_key']) and left['study_source']==right['study_source']
          and left['primary_development_candidate']==right['primary_development_candidate']=='False' for link in links))
    candidate=[r for r in splits if r['primary_development_candidate']=='True']
    pair_status={frozenset((r['left'],r['right'])):r['status'] for r in edges}
    check('complete_source_edges',len(pair_status)==len(edges)==66 and set(pair_status)=={frozenset(pair) for pair in combinations(ACCESSIONS,2)})
    source_components={row['gse']:row['source_component'] for row in rows(OUT/'source_components.csv')}
    check('source_components_conserve_linked_accessions',set(source_components)==set(ACCESSIONS)
          and all(source_components[r['gse']]==r['source_component'] for r in splits)
          and all(source_components[r['left']]==source_components[r['right']] for r in edges
                  if r['status'] in {'confirmed_overlap','credible_unresolved'}))
    check('three_distinct_development_study_sources',len({r['study_source'] for r in candidate})==3 and
          all(pair_status[frozenset(pair)]=='sourced_no_overlap' for pair in combinations(DEV,2)),
          'Separate primary recruitment studies; participant IDs absent for Kaforou and Walter, not assumed disjoint')
    fold_results=[]
    for acc in DEV:
        train=[r for r in candidate if r['gse']!=acc]
        test=[r for r in candidate if r['gse']==acc]
        overlap=cuts(train,test)
        classes = ({r['label_stratum'] for r in train},{r['label_stratum'] for r in test})
        success=bool(train and test and not any(overlap.values()) and all(x=={'Active_TB','OD'} for x in classes)
                     and len({r['study_source'] for r in train})==2)
        check(f'candidate_cut_{acc}',success,f'train={len(train)}, test={len(test)}, overlaps={overlap}, blank person keys not evidence')
        fold_results.append(dict(held_out_study=acc,train_n=len(train),test_n=len(test),known_key_cut='PASS' if success else 'FAIL',
                                 release_status='withheld_pending_reference_timing_and_identity'))
    write('loso_fold_checks.csv',fold_results)
    e3=[r for r in splits if r['external_independent_candidate']=='True' and r['gse']==E3]
    sensitivity=[r for r in candidate if r['no_kaforou_cape_town']=='True']
    removed=[r for r in candidate if r['no_kaforou_cape_town']!='True']
    check('E3_primary_reference_counts',Counter(r['label_stratum'] for r in e3)=={'Active_TB':54,'OD':124} and len(e3)==178)
    check('E3_without_Kaforou_Cape_Town',bool(e3 and sensitivity and removed) and not any(cuts(sensitivity,e3).values())
          and all(r['gse']==DEV[1] and 'Cape Town' in r['site'] for r in removed)
          and {r['gse'] for r in sensitivity}==set(DEV),
          f'{len(sensitivity)} candidate train rows / {len(e3)} frozen E3 rows; remove {len(removed)} Cape Town primary candidates from all 300 raw Cape Town rows')
    check('external_isolation',bool(candidate and e3) and not any(cuts(candidate,e3).values())
          and not {r['gse'] for r in candidate}.intersection((E1,*E2,E3,*UK,TECH,GAMBIA))
          and len({r['study_source'] for r in splits if r['gse'] in E2})==1)
    comparisons=[]
    for external in (E1,*E2,E3):
        test=[r for r in splits if r['gse']==external and r['partition'] in
              {'external_frozen_E3','external_withheld_boundary','downgraded_low_coverage'}]
        partitions={r['partition'] for r in test}
        release_role={'external_frozen_E3':'frozen_pending_review',
                      'external_withheld_boundary':'support_only_no_independence_claim',
                      'downgraded_low_coverage':'retrospective_contact_sensitivity'}.get(
                          next(iter(partitions)),'withheld') if len(partitions)==1 else 'withheld'
        for left in DEV:
            train=[r for r in candidate if r['gse']==left]
            overlap=cuts(train,test)
            source_status=pair_status[frozenset((left,external))]
            comparisons.append(dict(development_study=left,external_study=external,development_n=len(train),
                               comparison_candidate_n=len(test),source_status=source_status,
                               known_key_cut='PASS' if train and test and not any(overlap.values()) else 'FAIL',
                               shared_source_components=overlap['source_component'],shared_public_people=overlap['person_key'],
                               shared_public_specimens=overlap['specimen_key'],release_role=release_role))
    write('external_comparison_checks.csv',comparisons)
    check('external_comparisons_have_nonempty_known_key_cuts',len(comparisons)==12 and
          all(row['known_key_cut']=='PASS' for row in comparisons))
    withheld=[f'{r["development_study"]}/{r["external_study"]}' for r in comparisons
              if r['source_status'] != 'sourced_no_overlap']
    check('independent_external_boundaries',not withheld,'Withhold '+', '.join(withheld))
    by_cohort={r['gse']:r for r in summaries}
    ledger_by_key={(r['gse'],r['gsm']):r for r in ledger}
    unverifiable=[r for r in candidate if not ledger_by_key[(r['gse'],r['gsm'])]['enrollment_timepoint_raw']
                  or not r['person_key']]
    source_counts_ok=int(by_cohort[DEV[1]]['raw'])==536
    check('primary_reference_timing_and_release_reconciliation',not unverifiable and source_counts_ok,
          f'{len(unverifiable)} candidates have no row-level participant or enrolment timing; Kaforou publication 536 vs GEO {by_cohort[DEV[1]]["raw"]}; Hoang paper also excludes missing dates, but 4 dates blank in GEO')
    meta=json.loads((OUT/'annotation_universe.json').read_text(encoding='utf-8'))
    universe_file=OUT/'frozen_annotation_universe.csv'
    universe=rows(universe_file)
    check('annotation_only_nonempty_and_reproducible',len(universe)==meta['size']>0
          and hash_file(universe_file,meta['sha256']) and all(meta['verified_inputs'].values())
          and meta['matrix_guard'] and meta['label_guard'])
    low=[r['gse'] for r in coverage if not covered(r)]
    check('primary_role_coverage_floor',len(coverage)==12 and not set(low).intersection((*DEV,E1,*E2,E3)),
          f'Below 80%: {low}; E1 146 moved to retrospective sensitivity, technical has no primary role')
    assessable={(r['gse'],r['matrix_key']) for r in sample_coverage if r['enough_valid']=='True'}
    check('retained_records_meet_single_sample_floor',all((r['gse'],ledger_by_key[(r['gse'],r['gsm'])]['matrix_key']) in assessable
          for r in (*candidate,*e3)) and bool(candidate and e3))
    check('E3_person_and_reference_conservation',len(unique_keys([r for r in ledger if r['gse']==E3],('subject_id_if_any',)))==181
          and Counter((r['primary_category'],r['harmonized_group']) for r in ledger if r['gse']==E3)=={
              ('external_candidate','Active_TB'):54,('external_candidate','OD'):124,('excluded_baseline','OD'):3})
    with (LOG/'05_replay.log').open('w',encoding='utf-8') as log:
        replay=subprocess.run([sys.executable,'-B',str(ROOT/'scripts/phase1c_replay.py')],stdout=log,stderr=subprocess.STDOUT)
    replay_rows=rows(OUT/'encoding_replay.csv')
    check('label_blind_three_batch_replay',replay.returncode==0 and set(r['gse'] for r in replay_rows)==set(ACCESSIONS)
          and len(replay_rows)==12 and all(r['status']=='pass' and r['mask_exact']==r['value_exact']=='True' and
                                           r['manifest_access_guard']=='True' and float(r['max_abs_diff'])==0 and
                                           int(r['dimension'])==len(universe) for r in replay_rows))
    for name,status in negative_controls(active[0],ledger).items():
        check(name,status)
    dump(OUT/'synthetic_sweeney_fixture.json',fixture())
    passed=all(row['status']=='PASS' for row in assertions)
    write('gate1_assertions.csv',assertions)
    dump(OUT/'gate1_assertions.json',dict(status='checks_complete' if passed else 'blocked',reviewer_decision='HOLD; unchanged',assertions=assertions))
    for item in assertions:
        print(item)
    return 0 if passed else 2


if __name__=='__main__':
    raise SystemExit(main())
