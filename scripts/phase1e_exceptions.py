"""Validate the two adjudications against pinned authority and measured scope."""
import hashlib
import json
import re
from collections import Counter

from phase1d_scope import COMPARISONS, EXTERNAL, cape, contrast, members
from phase1e_common import DEV, E3, ELIGIBLE, ESTIMAND, KAFOROU, KAFO_NAME, OUT, WITHHELD, key, project_file, rows

OWNER = 'logs/phase1e/owner_scope_approval_e445.json'
REVIEWER = 'logs/phase1e/reviewer_phase1d_msg_70a0475014ea.json'
PROTOCOL = 'protocol/PRE_REGISTERED_COHORT_PLAN_v1.4.md'
INDEX = 'reports/PHASE1D_GATE1_FINAL_EVIDENCE_INDEX.md'
LIST = 'manifests/v1.3/kaforou_surplus_plausible_gsms.csv'
KAF_FACT = 'manifests/v1.3/kaforou_reconciliation.json'
E3_FACT = 'manifests/v1.3/turner_sampling_evidence.json'
PINS = {
    OWNER:'ae1d7c11a7de0401af8b71213f11925afe3cf659da3785a93de75958f7044055',
    REVIEWER:'2c54261bfacd2781bca18c2e327c5c7f8871d317161b5f2afde721a797da26bf',
    PROTOCOL:'9a6c47940a3c93d1e94491786ae2d7804dac4a9b52520de5bdcebd48e85c3bae',
    INDEX:'cbdc9d53c01ba8e9072c7433f0ce94f35d005b9582d3c7280748f6c7bbd3b02f',
    LIST:'bf53bcfab6547a087b38233f1a8f1ae9664079bb1a91f52c242ec890073349d1',
    KAF_FACT:'8dbd9426e019a12e5707035453c6de72bd7f443eafb2bf387e82c33d5c65405d',
    E3_FACT:'1ae65841349989521139a4a635a6fb47c70fd728be33d0c60c6804f699eaa2de',
}
KAF_CHECK = 'Kaforou_exact_GSM_reconciliation'
E3_CHECK = 'E3_strict_pretreatment_sampling'
KAF_LIMIT = 'Figure S1 documents one unnamed QC removal; the exact public GSM is unresolved among 51 plausible records'
E3_LIMIT = 'Prospective enrollment blood is documented; blood-before-first-dose ordering is unverified'
NO_RUN = 'metadata_membership_only_no_analytical_scenario_executed'


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def authority_snapshot():
    return {path:project_file(path).read_bytes() for path in PINS}


def decision_pins(snapshot):
    return [dict(path=path, expected_sha256=pin, sha256=digest(snapshot[path]), bytes=len(snapshot[path]))
            for path,pin in PINS.items()]


def validate_identity(owner, reviewer, protocol):
    require(owner == dict(item=36,event='e445',actor='owner',
                          text='批准修订为「入组基线前瞻分诊外部验证（首剂先后不明）」并保留为主外部队列'),
            'Owner identity, item, event, or scope mismatch')
    require(reviewer.get('reviewer_session')=='orca_session_id:bot-group-member-0d1b6e83-02de-409f-a866-ad67e0aa0edb'
            and reviewer.get('transcript_session')=='orca_session_id:bot-group-member-36ecd5c4-b4aa-4b5a-aaad-d1b2d0abe0ae'
            and reviewer.get('message_id')=='msg_70a0475014ea'
            and reviewer.get('subject')==r'Re: Gate 1 终审裁决：Phase 1D 48/50 通过及最后 2 项公开库信息上限项（<repo-root>）'
            and reviewer.get('phase1d_index_sha256')==PINS[INDEX], 'Direct reviewer attribution mismatch')
    body=reviewer.get('body','')
    require(body.startswith('# decision_gate｜Phase 1D 最终裁决\n') and '[Payload:' not in body and '[Reply:' not in body
            and all(token in body for token in ('最终裁决：`decision_gate: HOLD`',PINS[INDEX],
                 '准许保留 51 条公开 Malawi HIV+ Active-TB 记录','须 L0 明确批准',
                 'Benchmark 最低充分性','只评估一次')), 'Reviewer decision text or body boundary mismatch')
    require(all(token in protocol for token in ('## E3-ENROLMENT:', '## KAFOROU-PUBLIC-RELEASE:', '## KAFOROU-51-WAY:',
                '## SPLIT-AND-CONFIRMATION:', '## ANCHOR-AND-BENCHMARK:', ESTIMAND, KAFO_NAME, PINS[LIST],
                'ascending integer GSM suffix', 'exactly once', 'range over the 51 deletions',
                'Do not pick the best result', 'No E3 predictions, scoring or outcomes are used',
                'once only', 'not permission to train')), 'Required v1.4 clauses or constraints missing')


def validate_authority(snapshot):
    require(set(snapshot)==set(PINS), 'Missing or unexpected authority input')
    for path,pin in PINS.items():
        require(digest(snapshot[path])==pin, f'Authority digest mismatch: {path}')
    validate_identity(json.loads(snapshot[OWNER]),json.loads(snapshot[REVIEWER]),snapshot[PROTOCOL].decode('utf-8-sig'))


def expected_exceptions():
    return [dict(check_id=check,protocol_version='v1.4',scope_route=route,unresolved_source_fact=fact,
                 constraints=constraints,authority_paths=';'.join(paths),authority_sha256=';'.join(PINS[path] for path in paths),
                 active_evidence=active) for check,route,fact,constraints,paths,active in (
        (KAF_CHECK,'reviewer_public_release_with_51_way_bound',KAF_LIMIT,
         'Retain all 537 deposited rows and all 51 candidates; no exact original QC claim; 51 preregistered development-only deletions after authorization',
         (REVIEWER,INDEX,PROTOCOL,KAF_FACT,LIST),'manifests/v1.4/kaforou_51_deletion_plan.csv;manifests/v1.4/kaforou_51_membership_dry_run.csv'),
        (E3_CHECK,'reviewer_conditional_scope_then_owner_e445',E3_LIMIT,
         'Sole external source; 54 TB and 124 definitive OD; three nondefinitive OD excluded; pre-dose status unverified; one locked assessment',
         (REVIEWER,OWNER,INDEX,PROTOCOL,E3_FACT),'manifests/v1.4/turner_sampling_evidence.json;manifests/v1.4/primary_comparison_denominators.csv'))]


def validate_records(records):
    expected={row['check_id']:row for row in expected_exceptions()}
    require(len(records)==2 and Counter(row.get('check_id') for row in records)==Counter(expected.keys()),
            'Exception registry must declare exactly the two adjudicated check IDs once')
    for row in records:
        require(row==expected[row['check_id']], f'Untrusted exception data for {row["check_id"]}')
        for path in (row['authority_paths']+';'+row['active_evidence']).split(';'):
            require(project_file(path).is_file(), f'Exception evidence file absent: {path}')


def deletion_plan(plausible):
    identifiers=[row['gsm'] for row in plausible]
    require(len(identifiers)==len(set(identifiers))==51 and all(re.fullmatch(r'GSM[0-9]+',value) for value in identifiers),
            'Expected exactly 51 distinct public GSMs')
    return [dict(scenario_id=f'KAF_DROP_{ordinal:02d}', gse=KAFOROU, gsm=identifier, site='Malawi', hiv='+', group='Active_TB',
                 order_rule='ascending_integer_GSM_suffix', phase1e_status=NO_RUN, e3_analytic_execution='prohibited')
            for ordinal,identifier in enumerate(sorted(identifiers,key=lambda value:int(value[3:])),1)]


def dry_run(plan,candidate,frozen):
    output=[]
    for scenario in plan:
        drop=key(scenario)
        removed=[row for row in candidate if key(row)==drop]
        require(len(removed)==1 and removed[0]['label_stratum']=='Active_TB' and not cape(removed[0]), 'Invalid deletion member')
        subset=[row for row in candidate if key(row)!=drop]
        for comparison in COMPARISONS:
            before_train,before_test=contrast(candidate,frozen,comparison)
            after_train,after_test=contrast(subset,frozen,comparison)
            before,after=members(before_train,before_test),members(after_train,after_test)
            affected_side='assessment' if comparison==f'LOSO_{KAFOROU}' else 'development'
            require(after<=before and before-after==Counter({(affected_side,*drop):1}), 'Deletion changed other members')
            require(all(row['gse'] in DEV for row in after_train), 'External cohort entered development')
            require(comparison not in EXTERNAL or after_test==before_test==frozen, 'Deletion changed frozen E3')
            output.append(dict(scenario_id=scenario['scenario_id'],comparison=comparison,dropped_gsm=scenario['gsm'],
                               affected_side=affected_side,development_before=len(before_train),development_after=len(after_train),
                               assessment_before=len(before_test),assessment_after=len(after_test),
                               comparison_scope='counterfactual_membership_only' if comparison in EXTERNAL else 'future_LOSO_bound',
                               other_rows_unchanged=True,phase1e_status=NO_RUN,e3_analytic_execution='prohibited'))
    return output


def validate_roles(clinical,splits):
    trial=[row for row in clinical if row['gse']==E3]
    binned=Counter((row['primary_category'],row['harmonized_group'],row['xpert_raw'].strip().lower()) for row in trial)
    excluded=Counter({xpert:count for (category,group,xpert),count in binned.items() if category=='excluded_baseline' and group=='OD'})
    require(len(trial)==181 and excluded=={'error':1,'no result':1,'not done':1}
            and all(row['v14_estimand']==ESTIMAND and row['v14_pre_dose_status']=='unverified' for row in trial),
            'E3 estimand or reference exclusions changed')
    eligible=[row for row in splits if row['gse']==E3 and row['external_independent_candidate']=='True']
    require(Counter(row['label_stratum'] for row in eligible)=={'Active_TB':54,'OD':124}
            and all(row['v14_estimand']==ESTIMAND and row['v14_role']=='frozen_primary_external_scope' for row in splits if row['gse']==E3)
            and all(row['v14_role']=='withheld_non_primary' and row['v14_scope_eligible']=='False'
                    for row in splits if row['gse'] in WITHHELD), 'External role or withheld logic changed')


def validate_scope(clinical,splits,plan,dry_rows,discrepancy,turner):
    require(discrepancy['status']=='unresolved_exact_gsm' and not discrepancy.get('verified_excluded_gsm')
            and discrepancy['geo']==537 and discrepancy['paper_analyzed']==536 and discrepancy['plausible']==51
            and discrepancy['geo_hiv_positive_malawi_TB']==51 and discrepancy['paper_hiv_positive_malawi_TB']==50,
            'Kaforou unresolved paper-versus-release facts changed')
    require(turner['status']=='strict_pretreatment_order_unverified', 'Original E3 timing limitation no longer matches')
    validate_roles(clinical,splits)
    candidate=[row for row in splits if row['primary_development_candidate']=='True']
    frozen=[row for row in splits if row['external_independent_candidate']=='True']
    kaf=[row for row in clinical if row['gse']==KAFOROU]
    targeted={key(row) for row in kaf if 'Malawi' in row['country_site'] and row['harmonized_group']=='Active_TB' and row['hiv_status']=='+'}
    require(len(kaf)==537 and len(targeted)==51 and all(row['v14_source_name']==KAFO_NAME for row in kaf), 'Kaforou public-release scope changed')
    reference=deletion_plan(rows(project_file(LIST)))
    require(plan==reference and {key(row) for row in reference}==targeted and targeted<={key(row) for row in candidate},
            'Deletion list no longer matches the pinned and retained stratum')
    require(len(candidate)==974 and Counter(row['gse'] for row in candidate)==dict(zip(DEV,(530,370,74)))
            and len(frozen)==178 and sum('Cape Town' in row['country_site'] for row in kaf)==300
            and sum(cape(row) for row in candidate)==204, 'Audited comparison counts changed')
    regenerated=dry_run(plan,candidate,frozen)
    require(dry_rows==[{name:str(value) for name,value in row.items()} for row in regenerated], 'Metadata deletion membership evidence differs')
    return True


def adjudicate(checks,inventory,exceptions_ok):
    originals={KAF_CHECK:KAF_LIMIT,E3_CHECK:E3_LIMIT}
    observed=Counter(item['assertion'] for item in checks)
    if not (len(inventory)==50 and observed==Counter(inventory) and originals.keys()<=inventory):
        return False
    if not exceptions_ok or any(item['status']!=('FAIL' if item['assertion'] in originals else 'PASS') for item in checks):
        return False
    for item in checks:
        if item['assertion'] in originals:
            item['unadjudicated_status']='FAIL'
            item['status']='PASS_WITH_ADJUDICATED_LIMITATION'
            item['detail']+=f'; signed v1.4 scope applies, source fact unchanged: {originals[item["assertion"]]}'
    return True
