"""Reconcile public records, matrix headers, and mutually exclusive v1.2 flow."""
from collections import Counter

from audit_common import field, parse_series, soft_record
from phase1c_common import ACCESSIONS, DEV, E1, E2, E3, GAMBIA, HISTORY, OUT, PLAT, RAW, TECH, UK, rows, sha, write

ROLES = dict.fromkeys(DEV, 'development_candidate') | {
    E3:'frozen_symptomatic_adult', E1:'frozen_contact_transportability',
    E2[0]:'frozen_pediatric_confirmed_support', E2[1]:'frozen_pediatric_support_confirmation_unknown',
    GAMBIA:'secondary_non_OD_sensitivity', **dict.fromkeys(UK,'quarantined_UK_bank'), TECH:'technical_paired_only'}


def characteristic(sample, key):
    return ' | '.join(dict.fromkeys(sample['characteristics'].get('ch1:'+key, [])))


def official_new(acc, verified):
    matrix_name = f'{acc}_series_matrix.txt.gz'
    record_name = f'{acc}_series_record.txt'
    if not {matrix_name, record_name} <= verified:
        raise ValueError('Missing verified matrices or official record')
    parsed = parse_series(RAW/matrix_name)
    declared = soft_record(acc,{record_name:True})
    if (set(parsed.matrix_ids) != set(parsed.samples) or
            set(declared['sample_id']) != set(parsed.matrix_ids) or
            set(declared['platform_id']) != {PLAT[acc]} or
            len(parsed.samples) != len(declared['sample_id'])):
        raise ValueError('GSM universe or published platform mismatch')
    records = []
    for gsm, sample in parsed.samples.items():
        age = characteristic(sample,'age')
        adult = age.isdigit() and int(age)>=18
        if field(sample,'organism_ch1')!='Homo sapiens':
            raise ValueError('Expected only human host expression')
        if acc == DEV[0]:
            raw = characteristic(sample,'diagnosis')
            code = characteristic(sample,'dosanjh')
            culture = characteristic(sample,'culture result')
            person = characteristic(sample,'title')
            date = characteristic(sample,'sampledate at t0')
            subtype = characteristic(sample,'eptborptb')
            is_confirmed = code=='1' and culture.lower()=='positive' and raw=='Active TB'
            group = 'Active_TB' if code in {'1','2'} else 'OD' if code in {'4A','4B','4C','4D'} else 'Other'
            stratum = ('culture confirmed (GEO/Dosanjh 1)' if is_confirmed else
                       'highly probable clinical TB (Dosanjh 2)' if code=='2' else
                       'clinically adjudicated symptomatic non-TB (Dosanjh 4)' if group=='OD' else 'unresolved')
            category = ('excluded_age' if not adult else 'excluded_timing' if not date else
                        'primary_candidate' if is_confirmed or group=='OD' else
                        'sensitivity_clinical_TB' if code=='2' else 'excluded_unverified_reference')
            hiv_raw = characteristic(sample,'hiv positive')
            hiv = {'TRUE':'+','FALSE':'-'}.get(hiv_raw,'unknown')
            timing = 'pretreatment at enrolment (Hoang Methods); date in GEO'
            site = 'England / IDEA 10 NHS hospitals; individual centre not deposited'
            ref = 'Hoang et al. PMID 33508221 Methods, diagnostic categories and Figure 1; GEO characteristics'
        else:
            raw = characteristic(sample,'clinical group')
            group = {'TB':'Active_TB','PNA':'OD','LTBI':'LTBI'}.get(raw,'Other')
            stratum = {'TB':'sputum smear-positive and culture-confirmed pulmonary TB (ePAT Methods)',
                       'PNA':'symptomatic radiographic community-acquired pneumonia, QFT negative (ePAT Methods)',
                       'LTBI':'QFT-positive, no active TB symptoms/radiographic evidence (ePAT Methods)'}.get(raw,'unresolved')
            category = ('excluded_age' if not adult else 'primary_candidate' if raw in {'TB','PNA'} else
                        'separate_LTBI' if raw=='LTBI' else 'excluded_unverified_reference')
            # The study description supports group-level unit and reference only.
            code, culture, person, date = '', '', '', ''
            subtype = 'PTB' if raw=='TB' else ''
            hiv, hiv_raw = '-', 'Study inclusion required HIV-uninfected adults; no individual GEO value'
            timing = 'Clinical recruitment specimen; treatment interval not verified per GSM'
            site = 'US / Denver Health and Texas TB programs; individual centre not deposited'
            ref = 'Walter et al. PMID 26582831, Materials and Methods (ePAT); GEO clinical group'
        records.append(dict(gse=acc,gsm=gsm,platform=PLAT[acc],raw_disease_label=raw,harmonized_group=group,
                            diagnostic_confirmation=stratum,reference_code=code,culture_raw=culture,tb_subtype=subtype,
                            hiv_status=hiv,hiv_raw=hiv_raw,age_raw=age,age_group='Adult' if adult else 'Pediatric' if age else 'NA',
                            country_site=site,treatment_timepoint=timing,enrollment_timepoint_raw=date,tissue_type='Whole blood',
                            subject_id_if_any=person,subject_id_basis='deposited IDEA case key' if person else '',
                            source_specimen_id='',matrix_status='present',matrix_key=gsm,archive_relations=field(sample,'relation'),
                            source_url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}',baseline_evidence=ref,
                            release_baseline=True,primary_category=category,phase11_exclusion_reason=''))
    return records


def inherit(old):
    acc, group = old['gse'], old['harmonized_group']
    base = old['eligible_baseline']=='True'
    row = dict(old)
    if acc == DEV[1]:
        category = 'primary_candidate' if base and group in {'Active_TB','OD'} else 'separate_LTBI' if group=='LTBI' else 'excluded_baseline'
        row['diagnostic_confirmation'] = {
            'Active_TB':'culture-confirmed by study inclusion (Kaforou Methods); individual culture result not deposited',
            'OD':'symptomatic alternate diagnosis, no microbiologic TB, 26-week clinical follow-up (Kaforou Methods)',
        }.get(group, row['diagnostic_confirmation'])
    elif acc in UK:
        category = 'quarantined_UK_source' if base else 'excluded_baseline'
    elif acc == TECH:
        category = 'technical_only'
    elif acc == GAMBIA:
        category = 'non_OD_sensitivity' if base else 'excluded_baseline'
    elif acc == E2[0]:
        category = ('sensitivity_clinical_TB' if 'sensitivity-only' in old['diagnostic_confirmation'] else
                    'separate_LTBI' if group=='LTBI' else 'external_candidate' if base else 'excluded_baseline')
    elif acc == E2[1]:
        category = 'separate_LTBI' if group=='LTBI' else 'external_support_confirmation_unknown' if base else 'excluded_baseline'
    else:
        category = 'external_candidate' if base else 'excluded_baseline'
    row.update(release_baseline=base,primary_category=category,phase11_exclusion_reason=old['exclusion_reason'])
    return row


def main():
    pins = rows(OUT/'raw_files_sha256.csv')
    verified = {r['path'].split('/')[-1] for r in pins if r['status']=='verified' and sha(RAW.parent.parent/r['path'])==r['sha256']}
    records = [inherit(row) for row in rows(HISTORY/'sample_inclusion_exclusion.csv') if row['gse'] in ACCESSIONS]
    gaps = []
    for acc in (DEV[0],DEV[2]):
        try:
            records.extend(official_new(acc,verified))
        except (OSError,ValueError,KeyError) as exc:
            gaps.append(dict(gse=acc,reason=str(exc)))
    records.sort(key=lambda row:(ACCESSIONS.index(row['gse']),row['gsm']))
    for row in records:
        acc = row['gse']
        row['active_role'] = ROLES[acc]
        row['partition_reason'] = row['phase11_exclusion_reason'] or row['primary_category']
        if acc in UK and row['phase11_exclusion_reason']:
            row['partition_reason'] += '; accession also in the quarantined UK source block'
    write('sample_inclusion_exclusion.csv',records)
    summary = []
    strata = []
    for acc in ACCESSIONS:
        cohort = [r for r in records if r['gse']==acc]
        categories = Counter(r['primary_category'] for r in cohort)
        joins = sum(r['matrix_status']=='present' for r in cohort)
        keys = {(r['gse'],r['gsm']) for r in cohort if r['gsm']}
        if not cohort or len(keys)!=len(cohort) or joins!=len(cohort):
            gaps.append(dict(gse=acc,reason='Missing or non-unique public GSM/ERS rows, or incomplete matrix join'))
        if acc==DEV[0] and len({r['subject_id_if_any'] for r in cohort if r['subject_id_if_any']})!=len(cohort):
            gaps.append(dict(gse=acc,reason='IDEA public case key is missing or duplicated'))
        for (site, group, ref, hiv, category), n in sorted(Counter(
                (r['country_site'],r['harmonized_group'],r['diagnostic_confirmation'],r['hiv_status'],r['primary_category']) for r in cohort).items()):
            strata.append(dict(gse=acc,site=site,group=group,reference=ref,hiv=hiv,partition=category,n=n))
        candidate = [r for r in cohort if r['primary_category'] in {'primary_candidate','external_candidate','external_support_confirmation_unknown'}]
        summary.append(dict(gse=acc,role=ROLES[acc],platform=PLAT[acc],raw=len(cohort),matched_matrix=joins,
                            release_baseline=sum(r['release_baseline'] is True for r in cohort),
                            comparison_candidate_n=len(candidate),
                            candidate_tb=sum(r['harmonized_group']=='Active_TB' for r in candidate),
                            candidate_od=sum(r['harmonized_group']=='OD' for r in candidate),
                            excluded_or_separate=len(cohort)-len(candidate),
                            uk_source_block_raw=len(cohort) if acc in UK else 0,
                            technical_only_raw=len(cohort) if acc==TECH else 0,
                            missing_subject_keys=sum(not r['subject_id_if_any'] for r in cohort),
                            partition_counts=';'.join(f'{key}={value}' for key,value in sorted(categories.items()))))
    write('cohort_summary.csv',summary)
    write('cohort_strata.csv',strata)
    write('stage02_gaps.csv',gaps,['gse','reason'])
    for row in summary:
        print(row)
    return 2 if gaps else 0


if __name__=='__main__':
    raise SystemExit(main())
