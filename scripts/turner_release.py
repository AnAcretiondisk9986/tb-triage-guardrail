"""Read official Turner files or separately audited API-only metadata."""

import csv
import json
import re
from collections import defaultdict

from audit_common import E3, RAW, as_json


API = f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{E3}'
FOLDER = RAW / E3
MATRIX = 'ProcessedDataMatrix_counts.txt'
REQUIRED = (MATRIX, f'{E3}.idf.txt', f'{E3}.sdrf.txt')
SCALE = 'Kallisto/tximport estimated gene counts, human GRCh38 Ensembl release 95; coding genes retained per submitter'
EXTRA = ('culture_raw', 'xpert_raw', 'xpert_ultra_raw', 'ena_sample_accession', 'reference_stratum',
         'source_file', 'identification_status', 'archive_relations')


def nodes(value):
    if isinstance(value, dict):
        yield value
        yield from nodes(value.get('subsections', []))
    elif isinstance(value, list):
        for item in value:
            yield from nodes(item)


def api_records(pins):
    filename = f'{E3}.study.json'
    if filename not in pins:
        raise ValueError('BioStudies study metadata not verified')
    study = json.loads((FOLDER / filename).read_text(encoding='utf-8-sig'))
    if study['accno'] != E3:
        raise ValueError('BioStudies accession mismatch')
    result = {}
    for node in nodes(study['section']):
        if node.get('type') != 'Characteristics Table':
            continue
        values = {item['name'].lower(): item['value'] for item in node['attributes']}
        accessions = [item['value'].rsplit('/', 1)[-1] for field in node['attributes']
                      for item in field.get('valqual', []) if item['name'] == 'url']
        if len(accessions) != 1 or not re.fullmatch(r'ERS\d+', accessions[0]) or values.get('no. of samples') != '1' or accessions[0] in result:
            raise ValueError('Ambiguous API source-sample key')
        result[accessions[0]] = values
    declaration = next((item['value'] for node in nodes(study['section']) if node.get('type') == 'Samples'
                        for item in node['attributes'] if item['name'] == 'Sample count'), '')
    if not result or str(len(result)) != declaration:
        raise ValueError('API source rows do not reconcile with declared sample count')
    return result


def sdrf_records(pins, api):
    if f'{E3}.sdrf.txt' not in pins:
        return []
    with (FOLDER / f'{E3}.sdrf.txt').open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        sdrf_head, sdrf = next(reader), list(reader)
    if not sdrf or any(len(row) != len(sdrf_head) for row in sdrf):
        raise ValueError('Empty or ragged SDRF')
    mates = defaultdict(list)
    for fields in sdrf:
        row = dict(zip(sdrf_head, fields))
        mates[row['Source Name']].append(row)
    records = []
    for rows in mates.values():
        if (len(rows) != 2 or {row['Comment[LIBRARY_LAYOUT]'] for row in rows} != {'PAIRED'} or
            len({row['Comment[FASTQ_URI]'] for row in rows}) != 2 or
            any(rows[0][name] != rows[1][name] for name in sdrf_head
                if name not in {'Scan Name', 'Comment[FASTQ_URI]', 'Comment[SUBMITTED_FILE_NAME]'})):
            raise ValueError('SDRF mate rows do not resolve to one identical source and assay')
        records.append(rows[0])
    for name in ('Comment[ENA_SAMPLE]', 'Characteristics[individual]', 'Assay Name', 'Comment[ENA_RUN]'):
        keys = [row[name].strip() for row in records]
        if not all(keys) or len(set(keys)) != len(keys):
            raise ValueError(f'SDRF not one person per assay: {name}')
    if {row['Comment[ENA_SAMPLE]'] for row in records} != set(api):
        raise ValueError('SDRF and BioStudies metadata sample universes differ')
    for row in records:
        values = api[row['Comment[ENA_SAMPLE]']]
        for field in ('disease', 'sputum liquid culture', 'xpert mtb/rif', 'xpert ultra mtb/rif', 'hiv status'):
            name = 'Characteristics[' + ('HIV status' if field == 'hiv status' else field) + ']'
            if row[name].strip().lower() != values.get(field, '').strip().lower():
                raise ValueError(f'SDRF and API differ on {field}')
        if row['Derived Array Data File'] != MATRIX or row['Characteristics[organism]'] != 'Homo sapiens':
            raise ValueError('Unexpected SDRF derived matrix filename or organism')
    return records


def official_join(pins, api, sdrf=None):
    missing = [file for file in REQUIRED if file not in pins]
    if missing:
        raise ValueError('Missing verified official assets: ' + ', '.join(missing))
    with (FOLDER / f'{E3}.idf.txt').open(encoding='utf-8-sig', newline='') as handle:
        idf = list(csv.reader(handle, delimiter='\t'))
    if [row[1].strip() for row in idf if len(row) > 1 and row[0] == 'SDRF File'] != [f'{E3}.sdrf.txt']:
        raise ValueError('IDF SDRF filename does not match release')
    sdrf = sdrf if sdrf is not None else sdrf_records(pins, api)
    with (FOLDER / MATRIX).open(encoding='utf-8-sig', newline='') as handle:
        header = next(csv.reader(handle, delimiter='\t'))
    samples = header[1:]
    if not samples or len(samples) != len(set(samples)) or any(not item for item in samples):
        raise ValueError('Empty or repeated matrix column ID')
    individuals = [row['Characteristics[individual]'] for row in sdrf]
    if len(sdrf) != len(samples) or len(set(individuals)) != len(individuals) or set(individuals) != set(samples):
        raise ValueError('No exact once-only matrix-to-SDRF individual-identifier join')
    return {row['Comment[ENA_SAMPLE]']: row['Characteristics[individual]'] for row in sdrf}, 'exact once-only matrix column == SDRF Characteristics[individual]'


def strata(values):
    culture = values.get('sputum liquid culture', '').strip().lower()
    xpert = values.get('xpert mtb/rif', '').strip().lower()
    ultra = values.get('xpert ultra mtb/rif', '').strip()
    culture_bin = culture if culture in {'positive', 'negative'} else 'unknown'
    xpert_bin = {'mtb detected': 'positive', 'mtb not detected': 'negative'}.get(xpert, 'unknown')
    return culture, xpert, ultra, culture_bin, xpert_bin


def audit(pins):
    records = api_records(pins)
    sdrf = {row['Comment[ENA_SAMPLE]']: row for row in sdrf_records(pins, records)}
    try:
        pairs, join_basis = official_join(pins, records, list(sdrf.values()))
        join_gap = ''
    except (ValueError, StopIteration, KeyError) as error:
        pairs, join_basis, join_gap = {}, '', str(error)
    rows = []
    for key, values in records.items():
        raw = values.get('disease', '')
        group = {'tuberculosis': 'Active_TB', 'no tuberculosis': 'OD'}.get(raw, 'Other')
        raw_hiv = values.get('hiv status', '').strip()
        hiv = {'positive': '+', 'negative': '-'}.get(raw_hiv.lower(), 'unknown')
        age = values.get('age', '')
        culture, xpert, ultra, culture_bin, xpert_bin = strata(values)
        reference = f'culture_{culture_bin}|Xpert_{xpert_bin}'
        sample = sdrf.get(key, {})
        ref_agrees = ((group == 'Active_TB' and 'positive' in (culture_bin, xpert_bin)) or
                      (group == 'OD' and culture_bin == 'negative' and xpert_bin == 'negative'))
        adult = bool(re.fullmatch(r'(?:1[89]|[2-9]\d) year', age))
        eligible = bool(sample and ref_agrees and adult and culture != 'unknown' and xpert.strip().lower() not in {'no result','error'}
                        and 'PMID32178775_Turner_bioc.json' in pins)
        eligibility_reason = '' if eligible else 'E3 culture/Xpert reference missing or discordant' if sample else 'E3 official SDRF missing'
        rows.append(dict(gse=E3, gsm=key, platform='Illumina NextSeq 500', role='Frozen E3', source_title=sample.get('Source Name', key),
                         source_population='Symptomatic clinic adults (study methods)', subject_id_if_any=sample.get('Characteristics[individual]', ''),
                         subject_id_basis='SDRF Characteristics[individual]' if sample else '', source_specimen_id=key,
                         raw_disease_label=raw, harmonized_group=group, tb_subtype='NA', diagnostic_confirmation=reference,
                         hiv_status=hiv, hiv_raw=raw_hiv, age_group='Adult' if adult else 'NA',
                         age_raw=age, country_site='South Africa / Cape Town / Scottsdene', tissue_type='Whole blood',
                         treatment_timepoint='Enrollment per methods; individual date not deposited', eligible_baseline=eligible,
                         exclusion_reason=eligibility_reason,
                         baseline_evidence='Turner Methods and Figure 1: baseline blood in 181 paired participants; SDRF has unique individual/assay keys',
                         matrix_status='present' if key in pairs else 'unverified', matrix_key=pairs.get(key, ''), source_url=API,
                         culture_raw=culture, xpert_raw=xpert, xpert_ultra_raw=ultra, ena_sample_accession=key,
                         reference_stratum=reference, source_file=f'{E3}.study.json' + (f';{E3}.sdrf.txt' if sample else ''),
                         archive_relations=';'.join(sample.get(name, '') for name in ('Comment[BioSD_SAMPLE]', 'Comment[ENA_EXPERIMENT]', 'Comment[ENA_RUN]')) if sample else '',
                         identification_status='one SDRF person per assay' if sample else 'archive specimen only'))
    return rows, pairs, join_basis, join_gap
