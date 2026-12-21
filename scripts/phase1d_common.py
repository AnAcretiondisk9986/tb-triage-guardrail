"""Versioned outputs; earlier stage modules remain read-only."""
from functools import partial
import importlib

import phase1c_common as previous
from phase1c_common import ACCESSIONS, DEV, E1, E2, E3, GAMBIA, HISTORY, PLAT, RAW, ROOT, TECH, UK, dump, rows, sha

ANCHOR = HISTORY / 'v1.2'
OUT = HISTORY / 'v1.3'
LOG = ROOT / 'logs/phase1d'
NEW = RAW / 'v1.3'
UNIVERSE_SHA = '46a5249738fe3a15d79a13ac157743721bc9e452486e5eccf4497305f1281735'
IDEA, KAFOROU, WALTER = DEV
PRIMARY = (*DEV, E3)
WITHHELD = (E1, *E2)
write = partial(previous.write, folder=OUT)


def historical_checks():
    result = []
    for row in rows(LOG/'historical_before.csv'):
        path = ROOT/row['path']
        result.append(dict(**row, observed=sha(path) if path.is_file() else 'missing'))
    return result


def stage_module(name):
    module = importlib.import_module(name)
    module.OUT = OUT
    module.LOG = LOG
    module.write = write
    return module


def key(row):
    return row['gse'], row['gsm']
