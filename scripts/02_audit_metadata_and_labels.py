"""Document observations and cross-sectional baseline eligibility without modeling."""

import re
from collections import Counter, defaultdict

from audit_common import (CHILDREN, E3, PLATFORMS, RAW, ROLES, RNA_FILES, acs_sample_key, as_json, junction_headers,
                          characteristic, field, geo_url, matrix_files, parse_series, rna_sample_keys,
                          soft_record, verified_files, write_csv, xlsx_header)
import turner_release as turner


LABELS = {
    'ptb': 'Active_TB', 'eptb': 'Active_TB', 'tb': 'Active_TB', 'active_tb': 'Active_TB',
    'tuberculosis patients': 'Active_TB', 'active tuberculosis': 'Active_TB',
    'active tuberculosis (culture confirmed)': 'Active_TB', 'active tuberculosis (culture negative)': 'Active_TB',
    'ltbi': 'LTBI', 'latent': 'LTBI', 'latent tb': 'LTBI', 'latent tb infection': 'LTBI',
    'healthy donors latently infected with m. tuberculosis': 'LTBI',
    'control (bcg+)': 'Healthy', 'control (bcg-)': 'Healthy', 'control': 'Healthy', 'hc': 'Healthy',
    'healthy non-infected donors': 'Healthy', 'case (tb progressor)': 'Progressor',
    'control (non-progressor)': 'NonProgressor', 'ltbi_progressor': 'Progressor',
    **dict.fromkeys(('other disease', 'other disease (igra +)', 'sarcoid', 'active sarcoid',
                     'active sarcoidosis', 'non-active sarcoidosis', 'pneumonia', 'lung cancer',
                     'psle', 'asle', 'staph', 'strep', 'still'), 'OD'),
}
SAMPLE_FIELDS = ('gse gsm platform role source_title source_population source_subseries subject_id_if_any subject_id_basis '
                 'source_specimen_id candidate_subject_key candidate_visit_day raw_disease_label harmonized_group tb_subtype diagnostic_confirmation '
                 'hiv_status hiv_raw age_group age_raw country_site tissue_type treatment_timepoint enrollment_timepoint_raw '
                 'time_to_diagnosis_raw time_to_diagnosis_unit source_timing_bin eligible_baseline exclusion_reason '
                 'baseline_evidence source_outlier matrix_status matrix_key reanalysis_of source_url').split() + list(turner.EXTRA)


def one(sample, *names):
    return next((value for name in names if (value := characteristic(sample, name))), '')


def annotation(acc, gsm, sample, children, child_records, matrix, matrix_available, pins):
    src, title = field(sample, 'source_name_ch1'), field(sample, 'title')
    raw = one(sample, 'disease state', 'disease status', 'illness', 'group')
    if not raw and acc == 'GSE39939':
        source_label=field(sample,'source_name_ch1').lower()
        raw={'whole blood from patient with active tb':'active tuberculosis',
             'whole blood from patient with other disease':'other disease',
             'whole blood from patient with ltbi':'latent tb infection'}.get(source_label,'')
    healthy_control = characteristic(sample, 'healthy control')
    group = LABELS.get(raw.lower(), 'Other')
    if not raw and healthy_control:
        raw, group = f'healthy control: {healthy_control}', 'Healthy'
    if not raw and acc == 'GSE42834' and 'GSE42830' in children and re.match(r'^Sarcoid Sample\b', title, re.I):
        raw, group = 'Sarcoid (sample title; subseries overall design remains ambiguous)', 'OD'
    if acc == 'GSE42834' and 'sarcoid' in raw.lower():
        group = 'OD'
    raw_hiv = characteristic(sample, 'hiv status')
    hiv = {'hiv positive': '+', 'hiv negative': '-'}.get(raw_hiv.lower(), 'unknown')
    if acc == 'GSE39939':
        raw_hiv = characteristic(sample, 'hiv status')
        hiv = {'hiv positive': '+', 'hiv negative': '-'}.get(raw_hiv.lower(), 'unknown')
    if acc == 'GSE28623' and not raw_hiv:
        hiv, raw_hiv = '-', 'All subjects were HIV negative (GSE28623 Overall design)'
    elif acc == 'GSE107994' and not raw_hiv and 'PMID29921861_Singhania.xml' in pins:
        hiv, raw_hiv = '-', 'Shortlisted participants with positive HIV tests were excluded in PMID 29921861, Study cohorts for analysis'
    age = one(sample, 'age', 'age_at_baseline_visit')
    try:
        age_group = 'Adult' if float(age) >= 18 else 'Pediatric'
    except ValueError:
        age_group = {'GSE37250': 'Adult', 'GSE39939': 'Pediatric', 'GSE39940': 'Pediatric',
                     }.get(acc, 'NA')
    site = characteristic(sample, 'geographical region')
    if acc == 'GSE39939':
        try:
            age_group = 'Pediatric' if float(age) < 18 else 'Adult'
        except ValueError:
            age_group = 'Pediatric'
    if acc == 'GSE37250':
        site = {'South Africa': 'South Africa / Cape Town', 'Malawi': 'Malawi / Karonga'}.get(site, site)
    if acc == 'GSE39939':
        site='Kenya'
    if acc == 'GSE39940':
        site = {'South Africa': 'South Africa / Cape Town', 'Malawi': 'Malawi / Blantyre'}.get(site, site)
    if acc == 'GSE19491' and site == 'London':
        site = 'UK / London'
    if acc == 'GSE19491' and not site and re.search(r'\b(?:PTB|CON)_LON_', title, re.I):
        site = 'UK / London'
    if not site:
        site = {'GSE28623': 'The Gambia', 'GSE107991': 'UK / London', 'GSE107994': 'UK / Leicester',
                }.get(acc, '')
    if acc == 'GSE39939':
        site = 'Kenya'
    tissue = (one(sample, 'cell type', 'tissue') or src).strip()
    tissue_low = tissue.lower()
    if 'whole blood' in tissue_low or acc == 'GSE28623' or acc == 'GSE83456' and tissue_low == 'blood':
        tissue = 'Whole blood'
    elif 'neutrophil' in tissue_low:
        tissue = 'Neutrophils'
    elif 'monocyte' in tissue_low:
        tissue = 'Monocytes'
    elif re.search(r'\bt.?cells?\b|\bcd[48]\+?\s*cells?', tissue_low):
        tissue = 'CD4+ T cells' if 'cd4' in tissue_low else 'CD8+ T cells' if 'cd8' in tissue_low else 'T cells'
    subject = one(sample, 'patient_id', 'subject', 'subject id', 'participant id')
    subject_basis = 'GEO sample characteristic' if subject else ''
    specimen = characteristic(sample, 'barcode')
    if acc == 'GSE19491':
        bc = re.search(r'\bBC\d+\b', title, re.IGNORECASE)
        specimen = bc.group().upper() if bc else specimen
    timepoint = one(sample, 'time post initiation of treatment', 'timepoint_months', 'timepoint', 'time point')
    time_to_dx = one(sample, 'time to diagnosis', 'days to diagnosis', 'days to tb diagnosis')
    time_unit = 'days' if one(sample, 'days to diagnosis', 'days to tb diagnosis') else ''
    visit_raw = timepoint
    time_bin = characteristic(sample, 'bin')
    candidate_subject_key = candidate_visit_day = ''
    if not specimen and acc in {'GSE39939', 'GSE39940', 'GSE37250'}:
        specimen = title
    subtype = {'ptb': 'PTB', 'eptb': 'EPTB'}.get(raw.lower(), 'NA')
    site_type = characteristic(sample, 'tb_disease_type')
    if group == 'Active_TB' and site_type in {'Pulmonary', 'Non-Pulmonary'}:
        subtype = {'Pulmonary': 'PTB', 'Non-Pulmonary': 'EPTB'}[site_type]
    confirmation = 'NA' if group != 'Active_TB' else 'unknown'
    if 'culture confirmed' in raw or acc == 'GSE19491' and group == 'Active_TB':
        confirmation = 'culture confirmed (GEO definition)'
    elif 'culture negative' in raw:
        confirmation = 'culture negative / clinical'
    elif acc == 'GSE39939' and raw == 'active tuberculosis':
        confirmation='active TB; individual culture confirmation not deposited'
    elif acc == 'GSE28623' and group == 'Active_TB':
        confirmation = 'smear and chest X-ray positive (GEO design)'
    elif acc == 'GSE107994' and group == 'Active_TB' and 'PMID29921861_Singhania.xml' in pins:
        confirmation = 'culture confirmed (PMID 29921861, cohort methods)'
    if subtype == 'NA' and confirmation.startswith(('culture confirmed', 'culture negative')):
        subtype = 'Confirmed' if confirmation.startswith('culture confirmed') else 'Unconfirmed'
    treatment = one(sample, 'treatment', 'treament')
    if acc == 'GSE42834' and not site and 'PMID23940611_Bloom.xml' in pins:
        site = ('France / Lyon' if raw.lower() == 'lung cancer' else 'UK / London' if raw.lower() == 'pneumonia'
                else 'UK/France (recruitment study; individual site unresolved)')
        if age_group == 'NA':
            age_group = 'Adult'
    if acc == 'GSE83456' and not site and 'PMID27706152_Walter.xml' in pins:
        site = 'UK / London (center unresolved)'
    if acc == 'GSE19491' and not site and 'GSE19435' in children:
        site = 'UK / London' if re.search(r'\b(?:PTB|CON)_LON_', title, re.IGNORECASE) else ''
    outlier = characteristic(sample, 'outlier')
    is_baseline, reason, evidence = False, '', ''
    if acc == 'GSE107991':
        reason = 'technical reanalysis; not independent'
        evidence = 'GSE19444 UK Test Set whole-blood pretreatment, verified individually by GSM relation'
    elif acc == 'GSE42834' and 'GSE42831' in children and title.startswith('Sarcoid Sample'):
        reason = ('quarantined_title_design_conflict' if 'Pre-treatment' in title else
                  'GSE42831 treated' if 'immunosuppressive treatment' in title else 'GSE42831 time unresolved')
    elif acc == 'GSE42834' and 'GSE42830' in children and raw.strip().lower() == 'baseline':
        reason = 'GSE42830 Baseline-only disease designation unverified'
    elif tissue != 'Whole blood':
        reason = 'non-whole-blood tissue'
    elif group == 'Other':
        reason = 'ambiguous or missing cross-sectional disease label'
    elif acc == 'GSE107994':
        if group == 'Progressor':
            reason = 'E1 longitudinal progression arm'
        elif timepoint != 'Baseline':
            reason = 'not a GEO Baseline visit'
        elif age_group != 'Adult':
            reason = 'adult age not verified'
        else:
            is_baseline, evidence = True, ('GEO Baseline and pretreatment enrollment in PMID 29921861, cohort methods'
                                           if 'PMID29921861_Singhania.xml' in pins else 'GEO Baseline; individual clinical treatment unresolved')
    elif acc == 'GSE19491':
        if timepoint and timepoint != '0_months':
            reason = 'TB treatment follow-up'
        elif group in {'Active_TB', 'LTBI', 'Healthy'} and (site in {'UK / London', 'South Africa'} or timepoint == '0_months'):
            is_baseline, evidence = True, 'TB comparison arm with deposited site or 0_months pre-treatment whole-blood sample'
        elif 'GSE22098' in children and group in {'OD', 'Healthy'}:
            is_baseline, evidence = True, 'GSE22098 cross-sectional disease comparator/control; timing and recruitment site not established per GSM'
        else:
            reason = 'comparator arm or sampling baseline not verified'
    elif acc == 'GSE42834':
        if treatment and treatment.lower() != 'pre-treatment':
            reason = 'post-treatment observation'
        elif 'baseline' in title.lower() and not raw:
            reason = 'visit label lacks unambiguous disease designation'
        elif treatment.lower() == 'pre-treatment' or not one(sample, 'time (d)', 'response') and not re.search(r'follow.?up|post.treat', title, re.I):
            child_titles = ' '.join(' '.join(child_records[child].get('title', [])) for child in children if child in child_records)
            if re.search(r'cell.?specific|purified', child_titles, re.I):
                reason = 'whole-blood aliquot from cell-type study, independence not verified'
            else:
                is_baseline, evidence = True, 'descriptive first cross-sectional/pre-treatment candidate; see GEO subseries'
        else:
            reason = 'sampling or treatment timing unresolved'
    else:
        is_baseline, evidence = True, ('GSE28623 pre-chemotherapy for TB cases' if acc == 'GSE28623' else
                                       'GEO cross-sectional recruitment population; individual treatment time not deposited')
    source_urls = [geo_url(gsm), *(geo_url(child) for child in children)]
    ref = confirmation
    if acc == 'GSE107994' and group in {'Healthy','LTBI'}:
        group, ref = ('IGRA_negative_contact', 'IGRA-negative contact') if group == 'Healthy' else ('IGRA_positive_contact', 'IGRA-positive contact')
    if acc == 'GSE39940' and group == 'Active_TB':
        ref = confirmation = 'GEO Active TB; individual confirmation status unknown'
    if acc == 'GSE39939' and 'culture confirmed' in raw.lower():
        group = 'Active_TB'
        ref = confirmation = 'culture confirmed (GEO definition); main reference stratum'
    elif acc == 'GSE39939' and 'culture negative' in raw.lower():
        group = 'Active_TB'
        ref = confirmation = 'clinical/culture-negative sensitivity-only stratum (GEO label)'
        is_baseline, reason = False, 'clinical/culture-negative TB sensitivity-only; neither main positive nor negative'
    elif acc == 'GSE39939' and group == 'Active_TB':
        group, ref, confirmation = 'Other', 'pooled active TB; individual confirmation label missing', 'unknown'
        is_baseline, reason = False, 'unresolved pooled active-TB label; not main positive or negative'
    if acc == 'GSE39939' and group == 'OD':
        ref = 'Other disease (IGRA+)' if 'IGRA' in raw else 'Other disease (GEO definition)'
        if 'IGRA' in raw:
            confirmation = 'other disease, IGRA+ contact; remains OD, separate sensitivity stratum'
    if not matrix_available:
        matrix_status = 'unverified'
    else:
        matrix_status = 'present' if gsm in matrix else 'missing_column'
    return dict(gse=acc, gsm=gsm, platform=field(sample, 'platform_id'), role=ROLES[acc], source_title=title,
                source_population=src, source_subseries=';'.join(children), subject_id_if_any=subject, subject_id_basis=subject_basis,
                source_specimen_id=specimen, candidate_subject_key=candidate_subject_key, candidate_visit_day=candidate_visit_day,
                raw_disease_label=raw, harmonized_group=group, tb_subtype=subtype,
                diagnostic_confirmation=confirmation, hiv_status=hiv, hiv_raw=raw_hiv, age_group=age_group, age_raw=age,
                country_site=site or 'unknown', tissue_type=tissue or 'unknown', treatment_timepoint=treatment or timepoint or 'unknown',
                enrollment_timepoint_raw=visit_raw, time_to_diagnosis_raw=time_to_dx, time_to_diagnosis_unit=time_unit,
                source_timing_bin=time_bin, eligible_baseline=is_baseline, exclusion_reason=reason, baseline_evidence=evidence,
                source_outlier=outlier, matrix_status=matrix_status, matrix_key=matrix.get(gsm, ''),
                reanalysis_of=';'.join(re.findall(r'Reanalysis of:\s*(GSM\d+)', field(sample, 'relation'))), source_url=';'.join(source_urls),
                reference_stratum=ref, archive_relations=field(sample,'relation'))


def tally(rows, fields):
    return dict(Counter(' | '.join(str(row[fieldname]) for fieldname in fields) for row in rows))


def main():
    pins = verified_files()
    detail, summaries, cross, identities, formats, gaps = [], [], [], [], [], []
    for acc, role in ROLES.items():
        try:
            if acc == E3:
                e3_rows, e3_pairs, join_basis, gap = turner.audit(pins)
                if len(e3_pairs) != 181 or not join_basis.startswith('exact once-only matrix column'):
                    gaps.append(dict(stage=2, asset=acc, reason='Matrix-to-SDRF participant-key correspondence unverified',
                                     needed='Official matrix key must exactly equal one SDRF participant/source key'))
                detail.extend(e3_rows)
                baseline = [row for row in e3_rows if row['eligible_baseline']]
                note = gap
                for scope, selected in [('BioStudies_metadata', e3_rows), ('baseline_candidates', baseline)]:
                    for (site, group, hiv, confirmation), n in sorted(Counter(
                            (row['country_site'], row['harmonized_group'], row['hiv_status'], row['reference_stratum']) for row in selected).items()):
                        cross.append(dict(gse=acc, scope=scope, country_site=site, harmonized_group=group,
                                          hiv_status=hiv, diagnostic_confirmation=confirmation, n=n))
                summaries.append(dict(gse=acc, role=role, platform=PLATFORMS[acc], raw_count=len(e3_rows), baseline_count=len(baseline),
                                      matched_matrix_count=len(e3_pairs),
                                      source_groups=as_json(tally(e3_rows, ['raw_disease_label'])),
                                      hiv_crosstab=as_json(tally(e3_rows, ['hiv_status','raw_disease_label'])),
                                      eligible_groups=as_json(tally(baseline,['harmonized_group'])),
                                      site_groups=as_json(tally(e3_rows,['country_site','harmonized_group'])),
                                      hiv_site_groups=as_json(tally(e3_rows,['country_site','harmonized_group','hiv_status'])),
                                      excluded=as_json(tally([row for row in e3_rows if not row['eligible_baseline']], ['exclusion_reason'])),
                                      subject_id_missing=sum(not row['subject_id_if_any'] for row in e3_rows),
                                      hiv_unknown=sum(row['hiv_status']=='unknown' for row in e3_rows),status='partial' if note else 'measured', note=note))
                formats.append(dict(gse=acc, file=turner.MATRIX, metadata_n=len(e3_rows), mapped_gsm_n=len(e3_pairs),
                                    identifier_type='Ensembl gene ID release 95 (repository methods)', units=turner.SCALE,
                                    join_key=join_basis, processing_evidence=turner.API, status='verified' if len(e3_pairs)==181 else 'partial', provenance_note=note))
                if note:
                    gaps.append(dict(stage=2, asset=acc, reason=note, needed='Official assets and person/baseline/reference-standard crosswalk'))
                print(f'{acc}: {len(e3_rows)} repository records; {len(baseline) if not gap else "unverified"} baseline; {note or join_basis}', flush=True)
                continue
            paths = matrix_files(acc, pins)
            prefix = f'{acc}_metadata_prefix.gz'
            prefix_only = not paths and prefix in pins
            if not paths and not prefix_only:
                raise ValueError('verified GEO Series Matrix missing')
            source = [parse_series(RAW / prefix, prefix_only=True)] if prefix_only else [parse_series(path) for path in paths]
            raw, matrix = {}, {}
            for entry in source:
                if set(raw).intersection(entry.samples):
                    raise ValueError('GSM repeated across series matrix files')
                raw.update(entry.samples)
                if not prefix_only:
                    matrix.update({gsm: gsm for gsm in entry.matrix_ids})
            if not all(field(sample, 'organism_ch1') == 'Homo sapiens' for sample in raw.values()):
                raise ValueError('Series Matrix includes non-human or unverified material')
            if not set(matrix) <= set(raw):
                raise ValueError(f'GSM columns missing GEO metadata: {sorted(set(matrix) - set(raw))}')
            record = soft_record(acc, pins)
            pub_ids = set(record.get('sample_id', []))
            platforms = sorted({field(sample, 'platform_id') for sample in raw.values()})
            if not pub_ids or pub_ids != set(raw) or platforms != [PLATFORMS[acc]]:
                gaps.append(dict(stage=2, asset=acc, reason='GEO Series record GSM set unverified or differs, or platform mismatch',
                                 needed='Reconcile pinned independent GEO Series record and all platform files'))
            child_records = {child: soft_record(child, pins) for child in CHILDREN.get(acc, ())}
            memberships = defaultdict(list)
            for child, child_data in child_records.items():
                if not child_data:
                    gaps.append(dict(stage=2, asset=child, reason='Subseries record not available', needed='Pinned GEO Subseries SOFT'))
                for gsm in child_data.get('sample_id', []):
                    memberships[gsm].append(child)
            first = next(iter(raw.values()))
            processing = field(first, 'data_processing')
            if acc in RNA_FILES:
                book_header = xlsx_header(acc, pins)
                sheet, header = book_header if book_header else ('', [])
                key_map = rna_sample_keys(acc, header, raw)
                matrix = {gsm: header[position] for gsm, position in key_map.items()}
                start = 3
                extras = [value for position, value in enumerate(header[start:], start) if value and position not in set(key_map.values())]
                unmatched = sorted(set(raw)-set(matrix))
                tentative = {}
                formats.append(dict(gse=acc, file=RNA_FILES[acc], sheet=sheet, metadata_n=len(raw), mapped_gsm_n=len(matrix) if book_header else '',
                                    unmatched_gsm=as_json(unmatched) if book_header else '', matrix_only_keys=as_json(extras) if book_header else '',
                                    tentative_key_aliases=as_json(tentative),
                                    identifier_type='Ensembl gene ID',
                                    units='edgeR TMM-normalized log2 expression, CPM prefilter',
                                    provenance_note=('Workbook tab name says Voom/TMM; submitter describes edgeR/TMM log2. Exact final transform/pseudocount not resolved.'
                                                     if acc == 'GSE107994' and 'Voom' in sheet else ''),
                                    join_key='exact GEO Sample title',
                                    processing_evidence=processing, status='verified' if book_header and not extras and len(matrix)==len(raw) else 'partial'))
                if not book_header or extras or set(matrix) != set(raw):
                    gaps.append(dict(stage=2, asset=acc, reason='RNA workbook or complete one-to-one GSM join missing', needed='Pinned workbook and authoritative exact column crosswalk'))
                available = bool(book_header)
            else:
                available = bool(matrix)
                if set(matrix) != set(raw):
                    gaps.append(dict(stage=2, asset=acc, reason='Complete Series Matrix unavailable; metadata prefix only' if prefix_only else 'Series Matrix columns do not match samples',
                                     needed='Obtain complete expression matrix and reconcile every missing GSM'))
            rows = [annotation(acc, gsm, sample, memberships[gsm], child_records, matrix, available, pins) for gsm, sample in raw.items()]
            if acc == 'GSE42834':
                conflicts = [row for row in rows if row['source_subseries'] and 'GSE42831' in row['source_subseries'] and row['source_title'].startswith('Sarcoid Sample') and 'Pre-treatment' in row['source_title']]
                for row in conflicts:
                    row['exclusion_reason'] = 'quarantined_title_design_conflict'
                    row['eligible_baseline'] = False
                    row['harmonized_group'] = 'Other'
                    row['diagnostic_confirmation'] = 'title/design conflict; quarantined, no inference from expression'
                baseline_only = [row for row in rows if row['source_subseries'] and 'GSE42830' in row['source_subseries'] and 'baseline-only' in row['source_title'].lower()]
                for row in baseline_only:
                    row['eligible_baseline'] = False
                    row['exclusion_reason'] = 'GSE42830 Baseline-only record; no verified primary design evidence'
            if acc == 'GSE107994':
                for row in rows:
                    if row['harmonized_group'] in {'Healthy','LTBI'}:
                        row['harmonized_group']='Other' if row['harmonized_group']=='Healthy' else 'LTBI'
                        row['diagnostic_confirmation'] = 'IGRA contact stratum; not healthy community or OD'
                    if row['source_outlier']:
                        row['baseline_evidence'] = (row['baseline_evidence'] + '; source outlier retained; sensitivity-only flag').strip('; ')
            if acc == 'GSE19491':
                for row in rows:
                    if row['source_subseries']=='GSE22098' and row['harmonized_group']=='Healthy':
                        row['harmonized_group']='Healthy'
            base = [row for row in rows if row['eligible_baseline']]
            detail.extend(rows)
            for gsm, sample in raw.items():
                for linked in re.findall(r'Reanalysis of:\s*(GSM\d+)', field(sample, 'relation')):
                    identities.append(dict(gse_left='GSE19491', gsm_left=linked, gse_right=acc, gsm_right=gsm,
                                           identity_type='GEO_reanalysis_same_specimen', source=geo_url(gsm)))
            for scope, scope_rows in [('GEO_all', rows), ('baseline_candidates', base)]:
                counts = Counter((row['country_site'], row['harmonized_group'], row['hiv_status'], row['diagnostic_confirmation']) for row in scope_rows)
                for (site, group, hiv, confirmation), n in sorted(counts.items()):
                    cross.append(dict(gse=acc, scope=scope, country_site=site, harmonized_group=group,
                                      hiv_status=hiv, diagnostic_confirmation=confirmation, n=n))
            subject_counts = Counter(row['subject_id_if_any'] for row in rows if row['subject_id_if_any'])
            assert all(bool(row['exclusion_reason']) == (not row['eligible_baseline']) for row in rows)
            summaries.append(dict(gse=acc, role=role, platform=';'.join(platforms), raw_count=len(rows), geo_record_count=len(pub_ids) if record else '',
                                  baseline_count=len(base), matched_matrix_count=len(matrix) if available else '',
                                  matrix_only_gsms=as_json(sorted(set(matrix) - set(raw))),
                                  metadata_only_gsms=as_json(sorted(set(raw) - set(matrix))) if available else '',
                                  source_groups=as_json(tally(rows, ['raw_disease_label'])), eligible_groups=as_json(tally(base, ['harmonized_group'])),
                                  site_groups=as_json(tally(rows, ['country_site', 'harmonized_group'])),
                                  hiv_crosstab=as_json(tally(rows, ['country_site', 'harmonized_group', 'hiv_status'])),
                                  tissue_counts=as_json(tally(rows, ['tissue_type'])), excluded=as_json(tally([row for row in rows if not row['eligible_baseline']], ['exclusion_reason'])),
                                  subseries_counts=as_json({child: len(set(value.get('sample_id', []))) for child, value in child_records.items() if value}),
                                  subject_id_counts=as_json(dict(Counter(subject_counts.values()))), subject_id_missing=sum(not row['subject_id_if_any'] for row in rows),
                                  outlier_flag_count=sum(row['source_outlier'].lower() in {'yes','true','1'} for row in rows),
                                  unresolved_groups=sum(row['harmonized_group'] == 'Other' for row in rows),
                                  hiv_unknown=sum(row['hiv_status'] == 'unknown' for row in rows), status='measured', note=''))
            join_type = 'matrix'
            print(f'{acc}: {len(rows)} raw, {len(base)} baseline candidates, {len(matrix) if available else "unverified"} {join_type} joins', flush=True)
        except (OSError, ValueError, KeyError) as error:
            print(f'{acc}: {error}', flush=True)
            summaries.append(dict(gse=acc, role=role, platform='', status='unverified', note=str(error)))
            gaps.append(dict(stage=2, asset=acc, reason=str(error), needed='Obtain verified repository evidence and rerun'))
    assert len({(row['gse'], row['gsm']) for row in detail}) == len(detail)
    write_csv('sample_inclusion_exclusion.csv', SAMPLE_FIELDS, detail)
    write_csv('cohort_summary.csv', list(dict.fromkeys(key for row in summaries for key in row)), summaries)
    write_csv('cohort_strata.csv', ['gse','scope','country_site','harmonized_group','hiv_status','diagnostic_confirmation','n'], cross)
    write_csv('public_identity_links.csv', ['gse_left','gsm_left','gse_right','gsm_right','identity_type','source'], identities)
    write_csv('rna_matrix_provenance.csv', ['gse','file','sheet','metadata_n','mapped_gsm_n','unmatched_gsm','matrix_only_keys','tentative_key_aliases','identifier_type','units','provenance_note','join_key','processing_evidence','status'], formats)
    write_csv('stage02_gaps.csv', ['stage','asset','reason','needed'], gaps)
    return 2 if gaps else 0


if __name__ == '__main__':
    raise SystemExit(main())
