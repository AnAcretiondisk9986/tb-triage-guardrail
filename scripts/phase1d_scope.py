"""Predeclared independent study-source split definitions and checks."""
from collections import Counter
from itertools import product

from phase1d_common import DEV, E3, KAFOROU, PRIMARY, WITHHELD, key

EXTERNAL=('E3_primary','E3_no_Kaforou_Cape_Town')
COMPARISONS=tuple(f'LOSO_{acc}' for acc in DEV)+EXTERNAL
CLASSES={'Active_TB','OD'}
CROSS_FIELDS=('gsm','person_key','specimen_key','study_source','source_component')


def cape(row):
    return row['gse']==KAFOROU and 'Cape Town' in row['site']


def contrast(candidate, frozen, name):
    if name in EXTERNAL:
        return [row for row in candidate if name==EXTERNAL[0] or not cape(row)], frozen
    held=name.removeprefix('LOSO_')
    return [row for row in candidate if row['gse']!=held], [row for row in candidate if row['gse']==held]


def members(train,test):
    return Counter((side,*key(row)) for side, records in (('development',train),('assessment',test)) for row in records)


def overlaps(train,test):
    return {field:len({row[field] for row in train if row.get(field)} & {row[field] for row in test if row.get(field)})
            for field in CROSS_FIELDS}


def validate(name, actual_rows, expected, ledger, pair_status, coverage, sample_coverage):
    actual=Counter((row['side'],*key(row)) for row in actual_rows)
    if not actual or actual!=expected or any(value!=1 for value in actual.values()):
        return False,'Empty, missing, duplicated, or unauthorized comparison members'
    train,test=[],[]
    for side, accession, sample in actual:
        row=ledger.get((accession,sample))
        if not row or accession not in PRIMARY or accession in WITHHELD or row['v13_role']=='withheld_non_primary':
            return False,'Primary comparison contains non-primary data'
        if coverage.get(accession,0)<0.80 or sample_coverage.get((accession,row['matrix_key']),0)<0.80:
            return False,'Primary comparison contains a sub-80% cohort or sample'
        if side=='development':
            train.append(row)
        elif side=='assessment':
            test.append(row)
        else:
            return False,'Invalid comparison side'
    if any({row['label_stratum'] for row in side}!=CLASSES for side in (train,test)):
        return False,'A side lacks a class'
    if name==EXTERNAL[1] and any(cape(row) for row in train):
        return False,'Kaforou Cape Town row retained in sensitivity'
    if name in EXTERNAL:
        if {row['gse'] for row in test}!={E3} or {row['gse'] for row in train}!=set(DEV):
            return False,'External source scope differs from protocol'
    else:
        held=name.removeprefix('LOSO_')
        if {row['gse'] for row in test}!={held} or {row['gse'] for row in train}!=set(DEV)-{held}:
            return False,'LOSO source scope differs from protocol'
    shared=overlaps(train,test)
    if any(shared.values()):
        return False,f'Documented crossing identifiers: {shared}'
    for left,right in product({row['gse'] for row in train},{row['gse'] for row in test}):
        if pair_status.get(frozenset((left,right)))!='sourced_no_overlap':
            return False,f'Unverified or conflicting study-source edge: {left} / {right}'
    return True,'No documented subject, specimen, study, or connected-source crossing; global person identity not assessed'
