"""Versioned audit outputs and fixed provenance anchors for Phase 1E."""
import hashlib
from functools import partial

import phase1d_common as previous
from phase1c_common import write as write_csv
from phase1d_common import (ACCESSIONS, ANCHOR, DEV, E3, GAMBIA, HISTORY, IDEA, KAFOROU, PRIMARY,
                            ROOT, TECH, UK, UNIVERSE_SHA, WALTER, WITHHELD, dump, key, rows, sha)

V13 = HISTORY/'v1.3'
OUT = HISTORY/'v1.4'
LOG = ROOT/'logs/phase1e'
write = partial(write_csv, folder=OUT)
ELIGIBLE = 'eligible_under_audited_scope_pending_formal_reviewer_authorization'
KAFO_NAME = 'GSE37250 public-release cohort'
ESTIMAND = 'enrolment-baseline prospective triage external transportability; per-sample pre-dose status unverified'
REVIEW = 'HOLD; formal independent reviewer authorization pending'
HISTORY_PIN = '920128b9ee5969c2661c3429c946c96789ebab5c00ff13d4f54b424983cf3305'


def project_file(relative):
    candidate = ROOT/relative
    resolved = candidate.resolve()
    if not resolved.is_relative_to(ROOT) or resolved.relative_to(ROOT).as_posix() != relative:
        raise ValueError(f'Noncanonical project path: {relative}')
    return resolved


def historical_checks():
    snapshot = LOG/'historical_before.csv'
    if sha(snapshot) != HISTORY_PIN:
        raise ValueError('Historical snapshot digest differs from the pre-edit pin')
    result = []
    for row in rows(snapshot):
        path = project_file(row['path'])
        prefix = row['comparison']=='prefix_append_only'
        if not path.is_file():
            observed = 'missing'
        elif prefix:
            with path.open('rb') as handle:
                observed = hashlib.sha256(handle.read(int(row['bytes']))).hexdigest()
        else:
            observed = sha(path)
        result.append(dict(**row, observed=observed))
    return result


def stage(name):
    module = previous.stage_module(name)
    module.OUT, module.LOG, module.write = OUT, LOG, write
    if hasattr(module,'stage_module'):
        module.stage_module = stage
    return module
