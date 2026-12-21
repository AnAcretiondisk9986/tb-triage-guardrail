"""Repeat primary metadata joins and preserve unresolved facts unchanged."""
from phase1e_common import E3, ESTIMAND, KAFOROU, KAFO_NAME, OUT, V13, rows, stage, write


def main():
    status=stage('02_v13_flow').main()
    if status:
        return status
    unchanged=('kaforou_reconciliation.json','kaforou_surplus_plausible_gsms.csv',
               'kaforou_site_hiv_group_reconciliation.csv','turner_sampling_evidence.json')
    if any((OUT/name).read_bytes()!=(V13/name).read_bytes() for name in unchanged):
        print('A v1.3 source fact changed; adjudication requires review')
        return 2
    flow=rows(OUT/'sample_inclusion_exclusion.csv')
    for row in flow:
        row['v14_source_name']=KAFO_NAME if row['gse']==KAFOROU else row['gse']
        row['v14_estimand']=ESTIMAND if row['gse']==E3 else ''
        row['v14_pre_dose_status']='unverified' if row['gse']==E3 else ''
    write('sample_inclusion_exclusion.csv',flow)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
