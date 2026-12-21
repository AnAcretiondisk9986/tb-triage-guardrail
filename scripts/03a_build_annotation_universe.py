"""Isolated annotation-only universe builder. No clinical or matrix imports."""
import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from phase1c_common import OUT, RAW, ROOT, dump, sha, write

HGNC = 'hgnc_complete_set_2025-12-02.tsv'
ANNOTATIONS = dict((platform, f'{platform}.annot.gz') for platform in
                   ('GPL10558','GPL11532','GPL6947','GPL4133')) | {
    f'Ensembl{release}': f'Homo_sapiens.GRCh38.{release}.gtf.gz' for release in (86,95)}
CORE = ('GPL10558','GPL11532','Ensembl86','Ensembl95')


def gate_reads(allowed, writable):
    def guard(event, args):
        if event != 'open':
            return
        name, mode, flags = args
        if isinstance(name, int):
            raise PermissionError('Inherited descriptors outside annotation inputs')
        path = Path(name).resolve()
        write_mode = flags & 3
        if path not in (writable if write_mode else allowed):
            raise PermissionError(f'Annotation sandbox blocked {path.name}')
    return guard


def tokens(value):
    return set(t for t in re.split(r'\s*(?:///|//|;|\||,)\s*',value or '') if t and t!='---')


def approved(path):
    symbols, entrez, stable, alias = set(), defaultdict(set), defaultdict(set), defaultdict(set)
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle,delimiter='\t'):
            if row['status'] != 'Approved':
                continue
            symbol = row['symbol']
            symbols.add(symbol)
            for field, mapping in (('entrez_id',entrez),('ensembl_gene_id',stable)):
                if row[field]:
                    mapping[row[field]].add(symbol)
            for name in tokens(row['alias_symbol']) | tokens(row['prev_symbol']):
                alias[name].add(symbol)
    return symbols, entrez, stable, alias


def array(path, hgnc):
    symbols, entrez, _, alias = hgnc
    targets = defaultdict(set)
    with gzip.open(path,'rt',encoding='utf-8') as handle:
        header = next(line for line in handle if line.startswith('ID\t'))
        records = csv.DictReader((line for line in handle if not line.startswith(('#','!'))),
                                 fieldnames=header.rstrip().split('\t'),delimiter='\t')
        for row in records:
            ids, names = tokens(row['Gene ID']), tokens(row['Gene symbol'])
            by_symbol = set().union(*({name} if name in symbols else alias[name] for name in names))
            by_id = set().union(*(entrez[key] for key in ids))
            result = by_id or by_symbol
            if (len(ids)>1 or len(names)>1 or len(result)!=1 or (by_id and by_symbol and by_id!=by_symbol)
                    or (ids and not by_id)):
                targets[row['ID']].add(('', 'ambiguous_or_unmapped'))
            else:
                basis = 'Entrez' if ids else 'approved_symbol' if names <= symbols else 'unique_alias'
                targets[row['ID']].add((next(iter(result)), basis))
    return {key:next(iter(result)) if len(result)==1 else ('','ambiguous_release_records')
            for key,result in targets.items()}


def ensembl(path, hgnc):
    stable = hgnc[2]
    records = {}
    seen = set()
    with gzip.open(path,'rt',encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t',8)
            if fields[2]!='gene':
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"',fields[8]))
            if attrs.get('gene_biotype')!='protein_coding':
                continue
            gene, version = attrs['gene_id'], attrs['gene_version']
            hits = stable[gene]
            if gene in seen:
                raise ValueError(f'Duplicate Ensembl stable ID in GTF: {gene}')
            seen.add(gene)
            records[gene] = (next(iter(hits)) if len(hits)==1 else '', f'{gene}.{version}')
    return records


def main():
    pin = OUT/'annotation_pins.json'
    paths = {label:(RAW/'annotations'/name).resolve() for label,name in ANNOTATIONS.items()}
    paths['HGNC'] = (RAW/'annotations'/HGNC).resolve()
    outputs = ['annotation_targets.csv','frozen_annotation_universe.csv','annotation_universe.json']
    allowed = {*paths.values(), pin.resolve()}
    writable = {(OUT/name).resolve() for name in outputs} | {(OUT/(name+'.part')).resolve() for name in outputs}
    guard = gate_reads(allowed,writable)
    sys.addaudithook(guard)
    try:
        (RAW/'GSE144127_series_matrix.txt.gz').read_bytes()
    except PermissionError:
        matrix_guard = True
    else:
        raise RuntimeError('Matrix read guard failed')
    try:
        (OUT/'sample_inclusion_exclusion.csv').read_bytes()
    except PermissionError:
        label_guard = True
    else:
        raise RuntimeError('Label read guard failed')
    pins = json.loads(pin.read_text(encoding='utf-8'))
    checks = {}
    for label,path in paths.items():
        expected = pins.get(path.relative_to(ROOT).as_posix())
        checks[label] = bool(expected and path.is_file() and sha(path)==expected)
    mappings = {}
    if checks['HGNC']:
        hgnc = approved(paths['HGNC'])
        for label in ANNOTATIONS:
            if checks[label]:
                mappings[label] = (ensembl if label.startswith('Ensembl') else array)(paths[label], hgnc)
    support = {label:{symbol for symbol,_ in mapping.values() if symbol} for label,mapping in mappings.items()}
    universe = sorted(set.intersection(*(support[label] for label in CORE))) if set(CORE)<=set(support) else []
    write('annotation_targets.csv', (dict(platform=label,identifier=identifier,symbol=symbol,
                                         basis_or_release_id=base) for label,entries in sorted(mappings.items())
                                     for identifier,(symbol,base) in sorted(entries.items())),
          ['platform','identifier','symbol','basis_or_release_id'])
    destination = OUT/'frozen_annotation_universe.csv'
    write(destination.name,(dict(ordinal=i,symbol=symbol) for i,symbol in enumerate(universe,1)),['ordinal','symbol'])
    # Hash the canonical serialization in memory. Neither output nor any other file is readable here.
    import hashlib
    canonical = 'ordinal,symbol\n' + ''.join(f'{i},{symbol}\n' for i,symbol in enumerate(universe,1))
    summary = dict(size=len(universe),sha256=hashlib.sha256(canonical.encode()).hexdigest(),
                   source_platforms=CORE,verified_inputs=checks,support_counts={k:len(v) for k,v in support.items()},
                   source_hashes=pins,minimum_coverage=0.8,matrix_guard=matrix_guard,label_guard=label_guard)
    dump(OUT/'annotation_universe.json',summary)
    print(summary)
    return 0 if universe and all(checks.values()) else 2


if __name__=='__main__':
    raise SystemExit(main())
