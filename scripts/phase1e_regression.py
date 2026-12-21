"""Exercise the adjudication path with isolated, in-memory negative controls."""
import json

from phase1e_common import E3, WITHHELD
from phase1e_exceptions import (KAF_CHECK, OWNER, PROTOCOL, REVIEWER, adjudicate, validate_authority, validate_identity,
                                validate_records, validate_roles, validate_scope)


def regressions(snapshot,records,clinical,splits,plan,dry_rows,discrepancy,turner,checks):
    evidence=[]

    def rejected(name, validator, expected):
        try:
            validator()
        except ValueError as error:
            detail=str(error)
            passed=expected in detail
        else:
            detail='Unexpected acceptance'
            passed=False
        evidence.append(dict(assertion=name,status='PASS' if passed else 'FAIL',detail=detail))

    def amended(name, field, value):
        rejected(name,lambda:validate_records([{**records[0],field:value},records[1]]),'Untrusted exception data')

    for name,bad in (('missing_exception',records[1:]),('extra_exception',[*records,dict(check_id='unexpected')]),
                     ('duplicate_exception',[records[0],records[0]]),
                     ('wrong_check_binding',[dict(records[0],check_id='active_asset_hashes'),records[1]])):
        rejected(name,lambda:validate_records(bad),'exactly the two adjudicated check IDs')
    amended('swapped_authority_bindings','authority_paths',records[1]['authority_paths'])
    amended('mismatched_protocol_version','protocol_version','v1.3')
    amended('path_escape','active_evidence','../untrusted_scope')
    amended('stale_exception_digest','authority_sha256','0'*64)
    rejected('tampered_reviewer_bytes',lambda:validate_authority({**snapshot,REVIEWER:snapshot[REVIEWER]+b' '}),'Authority digest mismatch')
    rejected('missing_authority_input',lambda:validate_authority({path:data for path,data in snapshot.items() if path!=OWNER}),
             'Missing or unexpected authority input')
    owner=json.loads(snapshot[OWNER])
    reviewer=json.loads(snapshot[REVIEWER])
    protocol=snapshot[PROTOCOL].decode('utf-8-sig')
    rejected('wrong_owner_attribution',lambda:validate_identity(dict(owner,actor='unattributed'),reviewer,protocol),'Owner identity')
    rejected('wrong_reviewer_attribution',lambda:validate_identity(owner,dict(reviewer,reviewer_session='unattributed'),protocol),
             'Direct reviewer attribution')
    rejected('changed_protocol_bytes',lambda:validate_authority({**snapshot,PROTOCOL:snapshot[PROTOCOL]+b' '}),'Authority digest mismatch')
    rejected('missing_51_way_preregistration',lambda:validate_identity(owner,reviewer,protocol.replace('## KAFOROU-51-WAY:', '')),
             'Required v1.4 clauses')
    rejected('altered_E3_estimand',lambda:validate_roles([dict(row,v14_estimand='pretreatment') if row['gse']==E3 else row for row in clinical],splits),
             'E3 estimand or reference exclusions changed')
    rejected('altered_withheld_role',lambda:validate_roles(clinical,[dict(row,v14_role='primary') if row['gse'] in WITHHELD else row for row in splits]),
             'External role or withheld logic changed')
    for name,bad in (('missing_deletion',plan[1:]),('reordered_deletions',list(reversed(plan))),
                     ('modified_deletion',[dict(plan[0],gsm=plan[1]['gsm']),*plan[1:]])):
        rejected(name,lambda:validate_scope(clinical,splits,bad,dry_rows,discrepancy,turner),'Deletion list no longer matches')
    rejected('changed_membership_proof',lambda:validate_scope(clinical,splits,plan,dry_rows[1:],discrepancy,turner),
             'Metadata deletion membership evidence differs')
    inventory={item['assertion'] for item in checks}
    hard_failure=[dict(item,status='FAIL') if item['assertion']=='active_asset_hashes' else dict(item) for item in checks]
    for name,test_checks,valid in (('hard_check_failure_blocks_adjudication',hard_failure,True),
                                   ('missing_hard_check_blocks_adjudication',[dict(item) for item in checks[1:]],True),
                                   ('untrusted_authority_blocks_adjudication',[dict(item) for item in checks],False)):
        blocked=not adjudicate(test_checks,inventory,valid) and any(item['assertion']==KAF_CHECK and item['status']=='FAIL' for item in test_checks)
        evidence.append(dict(assertion=name,status='PASS' if blocked else 'FAIL',detail='Both limitations require all hard checks and signed scope'))
    return evidence
