"""Rebuild deposited flow and audit source-to-release discrepancies without scoring."""
import csv
import gzip
import re
import zlib
from collections import Counter
from xml.etree import ElementTree

from audit_common import field, parse_series, soft_record
from phase1d_common import DEV, E3, IDEA, KAFOROU, LOG, NEW, OUT, RAW, dump, rows, stage_module, write
from turner_release import audit as turner_audit

FIGURE2 = dict(zip(((site, hiv, group) for site in ('Cape Town','Malawi') for hiv in ('+','-')
                    for group in ('Active_TB','LTBI','OD')), (47,48,62,46,48,49,50,36,30,51,35,34)))
TABLE1 = dict(zip(((site,hiv,group) for group in ('Active_TB','LTBI','OD') for hiv in ('+','-')
                   for site in ('Cape Town','Malawi')), (49,60,47,59,48,41,50,36,68,38,49,39)))


def reconcile_kaforou(ledger, series):
    paper=ElementTree.parse(RAW/'PMID24167453_Kaforou.xml')
    captions=[' '.join(node.itertext()) for node in paper.findall('.//supplementary-material')]
    assert any('active TB HIV+ from Malawi' in caption and 'removed' in caption for caption in captions)
    table=next(node for node in paper.findall('.//table-wrap') if node.findtext('label')=='Table 1')
    number=next(row for row in table.findall('.//tr') if ''.join(row[0].itertext()).strip()=='Number')
    assert tuple(TABLE1.values()) == tuple(int(''.join(cell.itertext())) for cell in number[1:])
    source_counts=Counter(('Cape Town' if 'Cape Town' in row['country_site'] else 'Malawi',row['hiv_status'],row['harmonized_group'])
                          for row in ledger if row['gse']==KAFOROU)
    output=[]
    for (site,hiv,group), assessed in FIGURE2.items():
        recruited=TABLE1[(site,hiv,group)]
        deposited=source_counts[(site,hiv,group)]
        output.append(dict(site=site,hiv=hiv,group=group,table1_recruited=recruited,figure2_analyzed=assessed,
                           excluded_preprocessing=recruited-assessed,geo_rows=deposited,geo_minus_paper=deposited-assessed))
    plausible={tag for tag,n in source_counts.items() if n>FIGURE2.get(tag,0)}
    assert sum(TABLE1.values())==584 and sum(FIGURE2.values())==536 and sum(source_counts.values())==537
    assert plausible=={('Malawi','+','Active_TB')} and sum(source_counts.values())-sum(FIGURE2.values())==1
    write('kaforou_site_hiv_group_reconciliation.csv',output)
    header=zlib.decompressobj(31).decompress((NEW/'kaforou_normalized_header.gz').read_bytes()).split(b'\n',1)[0].decode().strip().split('\t')
    supplement={column.removesuffix('.AVG_Signal') for column in header if column.endswith('.AVG_Signal')}
    with gzip.open(NEW/'GSE162330_sample_references.txt.gz','rt',encoding='utf-8-sig') as file:
        reanalysis={row[0] for row in csv.reader(file,delimiter='\t') if len(row)>3 and row[3]==KAFOROU}
    sample_keys={gsm:field(sample,'description').removeprefix('Sample name: ') for gsm,sample in series.samples.items()}
    titles=[field(sample,'title') for sample in series.samples.values()]
    matches=[]
    for row in ledger:
        gsm=row['gsm']
        if row['gse']==KAFOROU and row['hiv_status']=='+' and row['harmonized_group']=='Active_TB' and 'Malawi' in row['country_site']:
            matches.append(dict(gsm=gsm,title=field(series.samples[gsm],'title'),site='Malawi',group='Active_TB',hiv='+',
                                deposited_array_key=sample_keys[gsm],in_normalized_supplement=sample_keys[gsm] in supplement,
                                in_GSE162330_reanalysis=gsm in reanalysis,qc_flag='not_deposited',
                                disposition='plausible_surplus_not_individually_identified'))
    write('kaforou_surplus_plausible_gsms.csv',matches)
    official=soft_record(KAFOROU,{'GSE37250_series_record.txt':True})
    assert set(official['sample_id'])==set(series.matrix_ids)==set(series.samples)
    assert len(matches)==51 and all(item['in_normalized_supplement'] for item in matches)
    assert len(titles)==len(set(titles)) and len(sample_keys)==len(set(sample_keys.values()))
    result=dict(status='unresolved_exact_gsm',paper_pretechnical=584,paper_analyzed=536,geo=537,plausible=len(matches),
                paper_hiv_positive_malawi_TB=50,geo_hiv_positive_malawi_TB=51,figure_s1='one Malawi HIV+ TB QC removal; no GSM or chip key',
                geo_normalized_array_columns=len(supplement),geo_chip_keys_in_normalized=len(set(sample_keys.values()) & supplement),
                supplement_only_chip_keys=sorted(supplement-set(sample_keys.values())),reanalysis_GSMs=len(reanalysis),
                reanalysis_in_plausible_set=sum(item['in_GSE162330_reanalysis'] for item in matches),
                next_evidence='Author or GEO release crosswalk identifying the Figure S1/QC excluded GSM or array key')
    dump(OUT/'kaforou_reconciliation.json', result)
    print(result)


def main():
    base=stage_module('02_v12_flow').main()
    if base:
        return base
    ledger=rows(OUT/'sample_inclusion_exclusion.csv')
    for accession in DEV:
        series=parse_series(RAW/f'{accession}_series_matrix.txt.gz')
        if accession==KAFOROU:
            reconcile_kaforou(ledger,series)
        for row in ledger:
            if row['gse']!=accession:
                continue
            sample=series.samples[row['gsm']]
            row['geo_data_processing']=field(sample,'data_processing')
            row['collection_evidence_v13']={IDEA:'Methods: before treatment; exclude blank t0 and under 18',
                     KAFOROU:'Methods: recruitment before or within 24h of start; individual interval not deposited',
                     DEV[2]:'Prospective ePAT recruitment specimen; individual relative treatment timing not recorded'}[accession]
    idea=[row for row in ledger if row['gse']==IDEA]
    write('idea_date_missing.csv',[dict(gsm=row['gsm'],age=row['age_raw'],group=row['harmonized_group'],
                                        reference=row['reference_code']) for row in idea if row['primary_category']=='excluded_timing'])
    pins={row['path'].rsplit('/',1)[-1] for row in rows(OUT/'raw_files_sha256.csv') if row['status']=='verified'}
    measured,pairs,_,gap=turner_audit(pins)
    e3={row['gsm']:row for row in ledger if row['gse']==E3}
    assert not gap and len(pairs)==len(e3)==181
    assert all(e3[row['gsm']]['matrix_key']==row['matrix_key'] and e3[row['gsm']]['reference_stratum']==row['reference_stratum']
               and e3[row['gsm']]['hiv_status']==row['hiv_status'] and e3[row['gsm']]['age_raw']==row['age_raw']
               and (e3[row['gsm']]['primary_category']=='external_candidate')==row['eligible_baseline'] for row in measured)
    text=' '.join(ElementTree.parse(NEW/'turner_full.xml').getroot().itertext())
    exact='received tuberculosis treatment at enrolment'
    assert exact in text
    with (RAW/E3/f'{E3}.sdrf.txt').open(encoding='utf-8-sig') as handle:
        fields=next(csv.reader(handle,delimiter='\t'))
    treatment_fields=[name for name in fields if re.search(r'treatment|therapy',name,re.I)]
    dump(OUT/'turner_sampling_evidence.json',dict(status='strict_pretreatment_order_unverified',
         audited_interpretation='Prospective enrollment blood; all treated at enrolment were within the 54 TB, but blood-to-dose order not stated',
         quoted_phrase=exact, sdrf_therapy_fields=treatment_fields,
         reference_partitions=dict(Counter(row['reference_stratum'] for row in e3.values())),
         next_evidence='Source protocol confirming blood before first dose, or precise per-assay first-dose/blood chronology',
         sources=['Turner Methods, Results, Appendix 1 pp 1 and 15 and BioStudies SDRF/IDF', 'Mishra PMID 32066534 cohort A Methods']))
    for row in e3.values():
        row['collection_evidence_v13']='Prospective enrollment blood confirmed; order before first dose not verified'
    write('sample_inclusion_exclusion.csv',ledger)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
