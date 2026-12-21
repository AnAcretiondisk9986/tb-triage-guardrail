"""Describe human matrix values and HGNC availability; no outcome input."""

import csv
import gzip
import re
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
import pandas as pd
from openpyxl import load_workbook

from audit_common import (DEV, E3, INTERIM, PLATFORMS, RAW, ROLES, RNA_FILES, as_json, field, junction_headers, matrix_files,
                          normalize_id, parse_series, rna_sample_keys, verified_files, write_csv)
import turner_release as turner


PANELS = {
    'Sweeney3': 'GBP5 DUSP3 KLF2'.split(),
    'Maertzdorf4': 'GBP1 IFITM3 P2RY14 ID3'.split(),
    'Roe3': 'BATF2 GBP5 SCARF1'.split(),
    'RISK6': 'GBP2 FCGR1B SERPING1 TUBGCP6 TRMT2A SDR39U1'.split(),
    'Sambarey10': 'FCGR1A HK3 RAB13 RBBP8 IFI44L TIMM10 BCL6 SMARCD3 CYP4F3 SLPI'.split(),
}
HGNC = 'hgnc_complete_set_2025-12-02.tsv'
SCALES = {
    'GSE19491': 'Illumina deposited processed intensity; see GSM data_processing',
    'GSE37250': 'Illumina deposited processed intensity; see GSM data_processing',
    'GSE42834': 'Illumina deposited processed intensity; GEO documents log2 for normalized values',
    'GSE83456': 'Illumina quantile normalized and background-subtracted intensity; transform not established solely by this description',
    'GSE28623': 'Agilent single-channel, LOWESS/background-subtracted; exact VALUE definition in pinned sample record if available',
    'GSE39939': 'Illumina background-subtracted, quantile-normalized intensity; GEO does not state log base in processing line',
    'GSE39940': 'Illumina deposited processed intensity; see GSM data_processing',
    'GSE107991': 'GEO edgeR TMM-normalized log2 expression; CPM>2 in at least 5 samples prefilter',
    'GSE107994': 'GEO edgeR TMM-normalized log2 expression; CPM>2 in at least 5 samples prefilter',
    E3: turner.SCALE,
}


def hgnc_maps():
    symbols, entrez, ensembl, alias = {}, defaultdict(set), defaultdict(set), defaultdict(set)
    with (RAW / HGNC).open(encoding='utf-8-sig', newline='') as source:
        for row in csv.DictReader(source, delimiter='\t'):
            if row['status'] != 'Approved':
                continue
            gene = row['symbol']
            symbols[gene] = gene
            if row['entrez_id']:
                entrez[row['entrez_id']].add(gene)
            if row['ensembl_gene_id']:
                ensembl[row['ensembl_gene_id']].add(gene)
            for name in (row['alias_symbol'] + '|' + row['prev_symbol']).split('|'):
                if name:
                    alias[name].add(gene)
    return symbols, entrez, ensembl, alias


def tokens(value):
    return [word.strip() for word in re.split(r'\s*(?:///|//|;|\||,)\s*', value) if word.strip() not in {'', '---', 'NA'}]


def resolve(gene_ids, names, maps, ensembl_input=False):
    symbols, entrez, ensembl, alias = maps
    primary = ensembl if ensembl_input else entrez
    clean_ids = [re.sub(r'\.\d+$', '', value) if ensembl_input else value for value in gene_ids]
    id_hits = set().union(*(primary.get(value, set()) for value in clean_ids))
    name_hits = set().union(*({symbols[value]} if value in symbols else alias.get(value, set()) for value in names))
    if len(id_hits) > 1 or len(gene_ids) > 1:
        return '', 'one_to_many_identifier'
    if id_hits and name_hits and id_hits.isdisjoint(name_hits):
        return '', 'identifier_symbol_conflict'
    if len(name_hits) > 1 and (not id_hits or len(names) > 1):
        return '', 'ambiguous_symbol_or_alias'
    if id_hits:
        return next(iter(id_hits)), 'Ensembl_HGNC' if ensembl_input else 'Entrez_HGNC'
    if len(name_hits) == 1:
        return next(iter(name_hits)), 'approved_symbol_fallback' if any(value in symbols for value in names) else 'unique_alias_fallback'
    return '', 'unmapped'


def load_platform(platform, maps):
    annotation = RAW / f'{platform}.annot.gz'
    results = {}
    with gzip.open(annotation, 'rt', encoding='utf-8', newline='') as source:
        for line in source:
            if line.startswith('ID\t'):
                break
        else:
            raise ValueError(f'{platform}: GEO annotation header not found')
        rows = csv.DictReader((entry for entry in source if entry.strip() and not entry.startswith(('#','!'))),
                              fieldnames=next(csv.reader([line], delimiter='\t')), delimiter='\t')
        for row in rows:
            identifier = row['ID']
            result = resolve(tokens(row['Gene ID']), tokens(row['Gene symbol']), maps)
            if identifier in results and results[identifier] != result:
                results[identifier] = ('', 'conflicting_platform_rows')
            else:
                results[identifier] = result
    return results


def read_array(path):
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as source:
        for line in source:
            if line.strip() == '!series_matrix_table_begin':
                break
        header = next(csv.reader([source.readline()], delimiter='\t'))
        if not header or header[0] != 'ID_REF' or len(header) != len(set(header)):
            raise ValueError(f'{path.name}: invalid expression header')
        data = pd.read_csv(source, sep='\t', names=header, index_col='ID_REF', comment='!',
                           dtype={name: str if name == 'ID_REF' else np.float64 for name in header})
    if data.empty or not data.columns.is_unique or not data.index.is_unique:
        raise ValueError(f'{path.name}: empty or duplicate expression rows/columns')
    return list(map(str, data.index)), list(data.columns), data.to_numpy()


def read_rna(acc, pin, samples):
    book = load_workbook(RAW / RNA_FILES[acc], read_only=True, data_only=True)
    try:
        sheet = book.active
        rows = sheet.values
        header = [normalize_id(value) for value in next(rows)]
        matched = rna_sample_keys(acc, header, samples)
        if not header[:3] == ['Genes', 'Gene_name', 'Gene_biotype']:
            raise ValueError(f'{acc}: unexpected gene header {header[:3]}')
        pos_to_gsm = {pos: gsm for gsm, pos in matched.items()}
        columns = [pos_to_gsm.get(pos, f'unjoined:{header[pos]}') for pos in range(3, len(header))]
        ids, names = [], []
        values = np.empty((sheet.max_row - 1, len(header) - 3), dtype=np.float64)
        for i, row in enumerate(rows):
            ids.append(normalize_id(row[0]))
            names.append(normalize_id(row[1]))
            values[i, :] = [float(value) if value not in (None, '', 'NA', 'N/A') else np.nan for value in row[3:]]
        if len(ids) != values.shape[0] or len(set(ids)) != len(ids):
            raise ValueError(f'{acc}: gene identifier duplicates or row count discrepancy')
        return ids, names, columns, values, str(sheet.title)
    finally:
        book.close()


def stats(values):
    finite = values[np.isfinite(values)]
    total, valid = values.size, len(finite)
    negative = int(np.count_nonzero(finite < 0))
    return dict(raw_rows=values.shape[0], matrix_columns=values.shape[1], total_cells=total, finite_cells=valid,
                missing_or_nonfinite_cells=total-valid, negative_finite_cells=negative,
                finite_min=float(np.min(finite)) if valid else '', finite_median=float(np.median(finite)) if valid else '',
                finite_max=float(np.max(finite)) if valid else '', negative_fraction_of_finite=negative/valid if valid else '',
                missing_fraction_of_total=(total-valid)/total if total else '')


def collapse(values, mapping):
    groups = defaultdict(list)
    for index, (symbol, _) in enumerate(mapping):
        if symbol:
            groups[symbol].append(index)
    genes = sorted(groups)
    result = np.empty((len(genes), values.shape[1]), dtype=np.float64)
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', 'All-NaN slice encountered')
        for index, gene in enumerate(genes):
            picked = values[groups[gene], :]
            if len(groups[gene]) == 1:
                result[index, :] = np.where(np.isfinite(picked[0]), picked[0], np.nan)
            else:
                result[index, :] = np.nanmedian(np.where(np.isfinite(picked), picked, np.nan), axis=0)
    return genes, result


def main():
    pins = verified_files()
    maps = hgnc_maps() if HGNC in pins else None
    platforms = {}
    hgnc_maps_value = maps
    coverage, signatures, gaps = [], [], []
    available = {}
    INTERIM.mkdir(parents=True, exist_ok=True)
    for acc, platform in PLATFORMS.items():
        row = dict(kind='cohort', gse=acc, other_gse='', platform=platform, status='unverified', scale=SCALES[acc],
                   annotation_sha256=pins.get(f'{platform}.annot.gz', {}).get('sha256',''),
                   hgnc_sha256=pins.get(HGNC, {}).get('sha256',''))
        output = INTERIM / f'{acc}_identity.npz'
        output.unlink(missing_ok=True)
        try:
            if acc == E3:
                api = turner.api_records(pins)
                pairs, join_basis = turner.official_join(pins, api)
                inverse = {value: key for key, value in pairs.items()}
                data = pd.read_csv(turner.FOLDER / turner.MATRIX, sep='\t', index_col=0)
                identifiers = list(map(str, data.index))
                if not data.index.is_unique or not data.columns.is_unique or set(data.columns) != set(inverse) or not all(
                        re.fullmatch(r'ENSG\d+(?:\.\d+)?', item) for item in identifiers):
                    raise ValueError('Turner count file identifier/column contract not satisfied')
                values = data.to_numpy(dtype=np.float64)
                columns, names = [inverse[name] for name in data.columns], [''] * len(identifiers)
                if not np.isfinite(values).all() or np.any(values < 0) or not np.all(values.sum(axis=0) > 0):
                    raise ValueError('Invalid estimated count library')
                row.update(matrix_detail=join_basis, scale_evidence=turner.API)
            else:
                identifiers, names, columns, values, evidence, definition, detail = geo_matrix(acc, pins)
                row.update(scale_evidence=evidence, value_definition=definition, matrix_detail=detail)
            row.update(stats(values))
            if names is None and platform not in platforms and maps and f'{platform}.annot.gz' in pins:
                platforms[platform] = load_platform(platform, maps)
            if not maps or (names is None and platform not in platforms):
                raise ValueError('pinned HGNC or GEO annotation missing')
            mapping = ([resolve([identifier], [name] if name else [], maps, ensembl_input=True) for identifier, name in zip(identifiers, names)]
                       if names is not None else [platforms[platform].get(identifier, ('','probe_not_in_annotation')) for identifier in identifiers])
            replay_values = values * (1e6 / values.sum(axis=0)) if acc == E3 else values
            if acc == E3:
                row.update(scale_evidence=turner.API, matrix_detail=join_basis + '; single-sample library-normalized CPM solely for identity-only ranking; no learned transform')
            genes, collapsed = collapse(replay_values, mapping)
            row.update(status='measured', mapped_rows=sum(bool(symbol) for symbol, _ in mapping), collapsed_unique_genes=len(genes),
                       mapping_status_counts=as_json(dict(Counter(status for _, status in mapping))))
            available[acc] = set(genes)
            write_csv(f'{acc}_row_mapping.csv', ['row_id','hgnc_symbol','mapping_status'],
                      (dict(row_id=identifier, hgnc_symbol=symbol, mapping_status=status) for identifier,(symbol,status) in zip(identifiers,mapping)), INTERIM)
            np.savez(output, genes=np.asarray(genes), values=collapsed, gsm=np.asarray(columns))
            print(f'{acc}: {values.shape} -> {len(genes)} HGNC symbols', flush=True)
        except (OSError, ValueError, KeyError) as error:
            row['note'] = str(error)
            gaps.append(dict(stage=3, asset=acc, reason=str(error), needed='Verified human gene-level matrix and authoritative identifiers/annotation'))
            print(f'{acc}: {error}', flush=True)
        coverage.append(row)
        for panel, members in PANELS.items():
            can_measure = acc in available and members is not None
            panel_missing = [gene for gene in members or [] if gene not in available.get(acc,set())]
            sig = dict(gse=acc, signature=panel, status=('not_computable' if panel=='Sambarey10' and 'FCGR1A' in panel_missing else 'membership_verified_formula_unresolved' if panel=='Sambarey10' else 'membership_verified_target_unresolved' if panel=='RISK6' else 'formula_unresolved' if panel=='Roe3' else 'measured') if can_measure else ('panel_unresolved' if members is None else 'matrix_unverified'),
                       expected_n=len(members) if members is not None else '', present_n='', missing_genes='', requested_genes=';'.join(members or []),
                       alias_resolved_present_n='', alias_resolved_missing_genes='', historical_symbol_resolution='',
                       provenance=('Primary source reports member set; availability only, not a reconstruction of coefficients or publication assay/formula' if panel in {'Sambarey10','RISK6','Roe3'} else 'Requested panel; availability only, not a reconstruction of coefficients or publication assay') if members is not None else
                       'Exact Berry86 set not used without verification against Berry et al Nature 2010 publication supplement (PMID 20725040)')
            if can_measure:
                missing = [gene for gene in members if gene not in available[acc]]
                sig.update(present_n=len(members)-len(missing), missing_genes=';'.join(missing))
                historical = {} if panel == 'RISK6' else {gene: next(iter(maps[3][gene])) for gene in members if gene not in maps[0] and len(maps[3].get(gene, ())) == 1}
                canonical_missing = [gene for gene in members if historical.get(gene, gene) not in available[acc]]
                if panel == 'RISK6' and 'FCGR1BP' in maps[3] and len(maps[3]['FCGR1BP']) == 1:
                    canonical_missing = [gene for gene in canonical_missing if gene != 'FCGR1B']
                    historical['FCGR1B'] = 'FCGR1BP'
                sig.update(alias_resolved_present_n=len(members)-len(canonical_missing),
                           alias_resolved_missing_genes=';'.join(canonical_missing),
                    historical_symbol_resolution=';'.join(f'{old}=>{new}' for old,new in historical.items()))
                if panel == 'RISK6' and historical.get('FCGR1B') == 'FCGR1BP':
                    sig['provenance'] += '; FCGR1BP alias resolves to distinct approved HGNC gene ENSG00000198019; alias-resolved availability is not proof of RISK6 target specificity'
            signatures.append(sig)
    alias_map = maps[3] if maps else {}
    for sig in signatures:
        if sig['signature'] != 'RISK6' or sig.get('status') == 'matrix_unverified':
            continue
        alias = 'FCGR1BP'
    for kind, members in [('pairwise', pair) for pair in combinations(ROLES,2)] + [('development_intersection', DEV), ('all_ten_intersection', tuple(ROLES))]:
        missing_assets = [acc for acc in members if acc not in available]
        intersection = None if missing_assets else set.intersection(*(available[acc] for acc in members))
        coverage.append(dict(kind=kind, gse=members[0] if kind=='pairwise' else ';'.join(members), other_gse=members[1] if kind=='pairwise' else '',
                             status='unverified' if missing_assets else 'measured', intersection_genes=len(intersection) if intersection is not None else '',
                             note='Missing gene universe: ' + ';'.join(missing_assets) if missing_assets else 'Distinct shared HGNC symbols, not detection'))
    london_file = 'GSE19444_series_matrix.txt.gz'
    if 'GSE19491' not in available and maps and london_file in pins and 'GPL6947.annot.gz' in pins:
        identifiers, columns, values = read_array(RAW / london_file)
        london = parse_series(RAW / london_file)
        if set(columns) != set(london.samples) or set(columns) != set(london.matrix_ids):
            raise ValueError('GSE19444 GMT-to-matrix reconciliation failed')
        annotation = load_platform('GPL6947', maps)
        genes, collapsed = collapse(values, [annotation.get(identifier, ('', 'probe_not_in_annotation')) for identifier in identifiers])
        np.savez(INTERIM / 'GSE19444_identity.npz', genes=np.asarray(genes), values=collapsed, gsm=np.asarray(columns))
        coverage.append(dict(kind='technical_subset', gse='GSE19444', platform='GPL6947', status='measured',
                             collapsed_unique_genes=len(genes), note='London test subset only; not counted in the ten-cohort gene intersections', **stats(values)))
    else:
        (INTERIM / 'GSE19444_identity.npz').unlink(missing_ok=True)
    write_csv('platform_gene_coverage.csv', list(dict.fromkeys(key for entry in coverage for key in entry)), coverage)
    write_csv('benchmark_signature_gene_coverage.csv', list(signatures[0]), signatures)
    write_csv('stage03_gaps.csv', ['stage','asset','reason','needed'], gaps)
    return 2 if gaps else 0


def geo_matrix(acc, pins):
    files = matrix_files(acc, pins)
    if len(files) != 1:
        raise ValueError('single-platform complete Series Matrix missing or platform split unresolved')
    series = parse_series(files[0])
    evidence = '; '.join(dict.fromkeys(field(sample, 'data_processing') for sample in series.samples.values()))
    definition = ''
    if acc == 'GSE28623' and 'GSM709413_sample.txt' in pins:
        record = (RAW / 'GSM709413_sample.txt').read_text(encoding='utf-8')
        definition = next((line for line in record.splitlines() if line.startswith('#VALUE = ')), '')
    if acc in RNA_FILES:
        if RNA_FILES[acc] not in pins:
            raise ValueError('processed supplement workbook unavailable')
        identifiers, names, columns, values, worksheet = read_rna(acc, pins, series.samples)
        return identifiers, names, columns, values, evidence, definition, worksheet
    identifiers, columns, values = read_array(files[0])
    if set(columns) != set(series.matrix_ids):
        raise ValueError('numeric matrix columns do not match parsed GEO matrix header')
    return identifiers, None, columns, values, evidence, definition, ''


if __name__ == '__main__':
    raise SystemExit(main())
