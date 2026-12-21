"""Conservative public-source blocks; never use correlation as independence evidence."""

from collections import defaultdict

from audit_common import DEV, E3, OUT, ROLES, read_csv, write_csv


PROVENANCE=[
('GSE19491','credible_unresolved','Berry et al. 2010; GSE19491 includes longitudinal/cell fraction and other-disease child series; many cells have no exact patient key. Public exact reanalysis relation links 54 GSE19444 specimens to GSE107991, but broader shared subjects across GSE19491/Bloom/Blankley are incompletely linked.', 'UK source block quarantine; do not define independent UK fold'),
('GSE107991','confirmed_overlap','Berry GSE19444 paired whole-blood pretreatment set; one exact public GSM reanalysis crosswalk per specimen.', 'technical_paired_only; comparison matrix only; cannot validate independently'),
('GSE42834','credible_unresolved','Bloom et al. 2013 DOI 10.1371/journal.pone.0070630 explicitly reanalyzes Berry samples; biopsy/specimen/site overlap and individually assignable cross-series edges are incomplete. Seven pretreatment GSE42831 design/title conflicts are quarantined separately.', 'conservative UK/Berry source block; external independent comparison downgraded pending crosswalk'),
('GSE83456','credible_unresolved','Blankley et al. 2016 DOI 10.1371/journal.pone.0162220 documents a bank of globin-reduced pulmonary-TB and healthy-control RNA; GSE428 series and stored source specimens share UK disease-study lineage. Individual GSEs are not independent folds.', 'conservative UK bank block; correct erroneous historical attribution additively; external validation downgraded'),
('GSE107994','sourced_no_overlap','Singhania et al. 2018 PMID 29921861/DOI 10.1038/s41467-018-04579-w reports a separately recruited new Leicester adult cohort, while the Berry London RNA cohort was previously published and distinct. This is source-level no-overlap evidence; 539 cross-platform high-rho pairs remain correlations, not person matches. Unlisted links/individual candidates remain unverified.', 'E1 source-level distinct recruitment supported; conservative pairwise comparison downgrade pending specimen crosswalk for 539 correlation candidates'),
('GSE37250','sourced_no_overlap','Kaforou et al. 2013 PMID 24167453/DOI 10.1371/journal.pmed.1001538 and Maertzdorf et al. 2011 PMID 22046420/DOI 10.1371/journal.pone.0026938 report independent adult recruitment at Cape Town/Karonga vs The Gambia, different studies and clinic sources; neither links RNA/specimens to the Gambian matrix. Rho is not evidence of identity.', 'primary-published site/recruitment scope, with separate source; no rho-only inference'),
('GSE39939','sourced_no_overlap','Anderson et al. NEJM 2014 DOI 10.1056/NEJMoa1303657 recruited Kenyan children in separate sites and prospective population.', 'E2a Kenya; separate label/reference support'),
('GSE39940','sourced_no_overlap','Anderson et al. NEJM 2014 separately reports prospective South Africa/Malawi pediatric discovery population; no public participant-level child-to-adult overlap crosswalk was found.', 'E2b supportive only if component checks pass'),
('E-MTAB-8290','credible_unresolved','Turner et al. 2020 PMID 32178775/DOI 10.1016/S2213-2600(19)30469-2 identifies symptomatic adults recruited at Scottsdene Cape Town South Africa (Feb 2016–Jul 2017); methods describe paired enrollment-visit blood but do not identify a previously banked RNA source. Links to Kaforou South African Cape Town adults and source/biobank separation are not proven. Geography alone cannot establish distinct participants.', 'Frozen E3; exclude from independent evaluation against Cape Town/African cohorts until sample-source boundary supported'),
('GSE28623','sourced_no_overlap','Maertzdorf et al. 2011 PMID 22046420/DOI 10.1371/journal.pone.0026938 reports a Gambian adult clinic and sample study distinct from the South Africa/Karonga Kaforou adult source; primary sources do not link specimens or a bank. Rho is not evidence of identity.', 'Gambian adult development source, separately recruited from South Africa/Malawi adult cohorts'),
]


def build():
    audit=[]
    for cohort,status,evidence,disposition in PROVENANCE:
        papers={
          'GSE19491':('Berry','2010','10.1038/nature09247','20725040','GSE19435;GSE19439;GSE19442;GSE19443;GSE19444;GSE22098'),
          'GSE37250':('Kaforou','2013','10.1371/journal.pmed.1001538','24167453',''),
          'GSE42834':('Bloom','2013','10.1371/journal.pone.0070630','23940611','GSE42825;GSE42826;GSE42827;GSE42830;GSE42831;GSE42832'),
          'GSE83456':('Blankley','2016','10.1371/journal.pone.0162220','27706152',''),
          'GSE107991':('Berry','2010','10.1038/nature09247','20725040','GSE19444'),
          'GSE107994':('Singhania','2018','10.1038/s41467-018-04579-w','29921861','GSE107995'),
          'GSE39939':('Anderson','2014','10.1056/NEJMoa1303657','24785206','GSE39941'),
          'GSE39940':('Anderson','2014','10.1056/NEJMoa1303657','24785206','GSE39941'),
          'E-MTAB-8290':('Turner','2020','10.1016/S2213-2600(19)30469-2','32178775',''),
          'GSE28623':('Maertzdorf','2011','10.1371/journal.pone.0026938','22046420','')}
        author,year,doi,pmid,children=papers[cohort]
        parents={'GSE107994':'GSE107995','GSE107991':'GSE107995','GSE39939':'GSE39941','GSE39940':'GSE39941'}
        recruitment={
          'GSE19491':'UK/London and South Africa; Berry 2010 prospective cohorts with follow-up, cells and child-study arms',
          'GSE37250':'South Africa/Cape Town and Malawi/Karonga adult clinics; Kaforou 2013; separately sourced from Gambian GPL4133 cohort',
          'GSE42834':'Bloom clinical disease-control subseries; UK/France sites, individual mapping incomplete',
          'GSE83456':'Blankley UK sputum pulmonary-TB and healthy-control RNA bank; per-sample site links incomplete',
          'GSE28623':'Maertzdorf 2011 Gambian adult clinic as GEO title; person links to other studies absent',
          'GSE107991':'London GSE19444 whole-blood technical specimens',
          'GSE107994':'Leicester UK adult clinic; Singhania Methods 2015-2016',
          'GSE39939':'Kenya pediatric cohort; article counts not assigned per GSM',
          'GSE39940':'Malawi and South Africa pediatric cohort; article/GEO denominator conflict',
          'E-MTAB-8290':'Scottsdene, Cape Town symptomatic adult TB clinic; paper 2016-02-12 to 2017-07-18; IDF protocol says 2016-04 to 2018-03; measured library dated Dec 2019; no per-person collection date'
        }[cohort]
        bank={
          'GSE19491':'GSE19444 RNA paired to GSE107991; wider Berry/Bloom/Blankley source links unresolved',
          'GSE107991':'archived GSE19444 RNA assayed by RNA-seq; exact 54 crosswalks',
          'GSE42834':'Bloom states reanalysis of Berry material; row-level source reuse incomplete',
          'GSE83456':'Blankley stored globin-depleted RNA bank; relation to Berry/Bloom not row resolved',
          'GSE39939':'Kenyan discovery children; any Kenya/Africa shared sources not individually resolved',
          'E-MTAB-8290':'separately deposited Tempus blood samples; no cross-study participant key located'
        }.get(cohort,'published source description; exact specimen reuse links not comprehensively deposited')
        relation=('GSE107991 is repeat technical assay of archived GSE19444 material; exact 54 public reanalysis links, same shared RNA/specimen and technical array versus RNA-seq measurement; subject identity is not inferred beyond depositor link' if cohort=='GSE107991' else
                  'participant/specimen/visit reuse unresolved unless exact GEO reanalysis relation exists; rho is not identity evidence')
        audit.append(dict(cohort=cohort, authors=author, year=year, doi=doi, pmid=pmid,
                          parent=parents.get(cohort,''), children=children if cohort in {'GSE19491','GSE42834'} else '',
                          bioproject_or_sra={'GSE19491':'PRJNA122283','GSE107994':'PRJNA422163 / SRP126691',
                             'GSE39939':'PRJNA172139','GSE39940':'PRJNA172140','E-MTAB-8290':'PRJEB34356'}.get(cohort,''),
                          recruitment=recruitment, bank_or_extraction=bank, relation=relation,
                          source_rule=status, rule_evidence=evidence,
                          evidence_locations='pinned GEO SOFT/Series records and publications in data/raw; exact sample relations in manifests/public_identity_links.csv; v1.0 identity audit retained',
                          conflicts='GSE107991 exact 54 same-specimen links; 539 London-Leicester and 3 Kenya-Malawi/SA rho candidates remain correlation-only; E2a/E2b release-paper count differences; E3 paper/IDF time-window discrepancy; Blankley authorship correction is additive',
                          disposition=disposition,
                          affected_denominators='technical-only/quarantine/downgrade are pairwise or fold-specific; no exclusion from rho alone',
                          biosample_sra='retain public deposited IDs; blank source keys remain blank; no fabricated participant keys'))
    write_csv('provenance_identity_audit.csv',list(audit[0]),audit)
    samples=read_csv(OUT/'sample_inclusion_exclusion.csv')
    components=[]
    linked={'GSE19491','GSE107991','GSE42834','GSE83456'}
    exact=read_csv(OUT/'public_identity_links.csv')
    specimens={}
    for link in exact:
        left=(link['gse_left'],link['gsm_left']); right=(link['gse_right'],link['gsm_right'])
        specimen=f"GEO:{link['gsm_left']}"
        for key in (left,right):
            if key in specimens and specimens[key]!=specimen:
                raise ValueError(f'Exact specimen link collision: {key}')
            specimens[key]=specimen
    for r in samples:
        acc=r['gse'];eligible=r['eligible_baseline']=='True'
        status=next(x[1] for x in PROVENANCE if x[0]==acc)
        site=r.get('country_site','unknown') or 'unknown'
        comp=('Berry_Bloom_Blankley_source_block' if acc in linked else
              f'GSE37250|{site}' if acc=='GSE37250' else
              f'{acc}|Gambia' if acc=='GSE28623' else
              f'{acc}|{site}' if acc in DEV else f'{acc}_source_block')
        candidate=eligible and acc in DEV and acc not in linked and site!='unknown'
        fold=comp if candidate else 'quarantine' if acc in linked else 'not_development_LOCO'
        reason=r.get('exclusion_reason','')
        if acc in linked and eligible: reason='pairwise/source-block quarantine: credible shared UK source block; excluded from LOCO/independent validation'
        role='technical_paired_only' if acc=='GSE107991' else ROLES[acc]
        subject=r.get('subject_id_if_any','')
        specimen=specimens.get((acc,r['gsm']),f"GEO:{r['gsm']}" if r['gsm'].startswith('GSM') else f"ENA:{r['gsm']}")
        comparison={'GSE107994':'E1 distinct Leicester study-level recruitment; 539 correlation candidates remain unverified; comparison downgraded until exact-source bridge reviewed',
                    'GSE39939':'E2a withheld: no individual confirmed-positive crosswalk',
                    'GSE39940':'E2b supportive only; provenance safety unverified',
                    E3:'E3 withheld pending independent source and release verification'}.get(acc,'none')
        components.append(dict(gse=acc,gsm=r['gsm'],subject_key=(f'GEO:{subject}' if acc=='GSE107991' and subject else f'{acc}:{subject}' if subject and acc!='E-MTAB-8290' else ''),specimen_key=specimen,
                                component_id=comp,source_rule=status,site=site,role=role,eligibility=eligible,
                                fold=fold,fold_role='development_candidate' if candidate else 'external_or_quarantined',
                                exclusion_reason=reason,row_excluded_from_baseline=not eligible,
                                overall_cohort_exclusion=acc=='GSE107991',pairwise_exclusion=bool(acc in linked and eligible),comparison_role=comparison))
    for row in components:
        if row['source_rule'] == 'credible_unresolved':
            row['fold_role'] = 'external_or_quarantined'
            row['pairwise_exclusion'] = bool(row['eligibility'])
            row['exclusion_reason'] = '; '.join(filter(None, [row['exclusion_reason'], 'credible shared-source uncertainty; do not use across folds']))
    component_members=defaultdict(list)
    for row in components:
        component_members[row['component_id']].append(row)
    for row in components:
        row['transitive_component_n']=len(component_members[row['component_id']])
        row['linked_cohorts']=';'.join(sorted({item['gse'] for item in component_members[row['component_id']]}))
    write_csv('connected_component_splits.csv',list(components[0]),components)
    edges=[]
    for left,right,status,kind,count in [
            ('GSE28623','GSE37250','sourced_no_overlap','Maertzdorf 2011 Gambian clinic and Kaforou 2013 Cape Town/Karonga are separately recruited primary-published source cohorts; correlation is not identity evidence.',''),
            ('GSE37250','E-MTAB-8290','credible_unresolved','Both papers recruit adult Cape Town/South African clinic populations; specimen, participant and stored RNA source separation not explicitly crosswalked. Do not treat rank correlations or site labels as evidence of identity or disjointness.',''),
            ('GSE19491','GSE107991','confirmed_overlap','GEO reanalysis same specimen',54),
            ('GSE19491','GSE42834','credible_unresolved','published reuse and shared recruitment lineage; exact affected rows unresolved',''),
            ('GSE42834','GSE83456','credible_unresolved','shared bank lineage; exact affected rows unresolved',''),
            ('GSE107991','GSE107994','credible_unresolved',"PMID 29921861 reports a distinct recent Leicester cohort and earlier separate Berry London RNAseq cohort; its 539 high-rho pairs remain non-identity evidence, but exact participant-level resolution of all candidate records is unavailable. Preserve pairwise comparison downgrade rather than promote either candidate hits or presumed no-overlap.",''),
            ('GSE39939','GSE39940','credible_unresolved','Published pediatric releases lack an individual-level participant/specimen crosswalk; 3 historical correlation candidates remain non-identity evidence. Do not assert independent validation or identify shared people from correlation.','')]:
        edges.append(dict(gse_left=left,gse_right=right,identity_type=kind,edge_status=status,candidate_n=count,
                          independence_rationale='Apply source block' if status in {'confirmed_overlap','credible_unresolved'} else 'Only author-explicit distinct recruitment is documented no-overlap evidence; any rho hits stay correlation-only' if status=='sourced_no_overlap' else 'No exclusion or independence inference from rho'))
    write_csv('provenance_edges.csv',list(edges[0]),edges)
    return components


if __name__=='__main__':
    build()
