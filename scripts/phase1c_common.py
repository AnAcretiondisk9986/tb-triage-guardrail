"""Versioned outputs and immutable historical inputs."""
import csv
import hashlib
import json
import os
from pathlib import Path

ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parents[1]))
RAW = ROOT / 'data/raw'
HISTORY = ROOT / 'manifests'
OUT = HISTORY / 'v1.2'
LOG = ROOT / 'logs/phase1c'
DEV = ('GSE144127', 'GSE37250', 'GSE73408')
E3, E1 = 'E-MTAB-8290', 'GSE107994'
E2 = ('GSE39939', 'GSE39940')
GAMBIA = 'GSE28623'
UK = ('GSE19491', 'GSE42834', 'GSE83456')
TECH = 'GSE107991'
ACCESSIONS = (*DEV, E3, E1, *E2, GAMBIA, *UK, TECH)
PLAT = dict(zip(ACCESSIONS, ('GPL10558','GPL10558','GPL11532','Ensembl95','Ensembl86','GPL10558','GPL10558',
                              'GPL4133','GPL6947','GPL10558','GPL10558','Ensembl86')))
ARCHIVE = {
    'protocol/PRE_REGISTERED_COHORT_PLAN.md':'32f7d4b74fd4f960d35e93ccf3b55eb0457938dfc7f1a9eb035275b22d04fe7c',
    'protocol/PRE_REGISTERED_COHORT_PLAN_v1.1.md':'940de422ac45e9e2dff42aaabec6c497a07c39a4da5ae42a2621bc8d060dd692',
    'reports/PHASE1_DATA_AUDIT_REPORT.md':'4778f06d90c9389fd69d2dccbbf4724ad0717a682b53f4fdc7a28fa03e0a1147',
    'reports/PHASE1B_GATE1_EVIDENCE_INDEX.md':'e76bded43ec859b7e898a72bbc1cf8997f63ea3a65de825462b8493f0db3c089',
}


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def write(name, records, fields=None, folder=OUT):
    records = list(records)
    fields = fields or list(dict.fromkeys(key for entry in records for key in entry))
    path = folder / name
    temp = path.with_suffix(path.suffix + '.part')
    with temp.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    temp.replace(path)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
