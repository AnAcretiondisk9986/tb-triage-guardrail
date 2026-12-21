"""Benchmark metadata only. No score, predictor, fitter or expression imports."""
import json
from collections import Counter, defaultdict

from audit_common import field, parse_series
from phase1d_common import ACCESSIONS, DEV, E3, GAMBIA, IDEA, KAFOROU, OUT, PLAT, RAW, ROOT, WALTER, rows, write

PANEL=('GBP5','DUSP3','KLF2')
FORMULA='(log2_GBP5 + log2_DUSP3)/2 - log2_KLF2'
DOI='10.1016/S2213-2600(16)00048-5'
BRIDGE='Sweeney3-SingleSampleLog2CPM-ScaleBridged'
REFIT='Sweeney3-GeneSet-DevRefit'


def build():
    pins={row['path']:row for row in rows(OUT/'raw_files_sha256.csv') if row['status']=='verified'}
    paper='data/raw/PMID26907218_Sweeney_bioc.json'
    index='data/raw/PMID26907218_Sweeney_index.json'
    record=json.loads((ROOT/index).read_text(encoding='utf-8'))['resultList']['result']
    assert any(hit.get('pmid')=='26907218' and hit.get('doi','').lower()==DOI.lower() for hit in record)
    entries=json.loads((ROOT/paper).read_text(encoding='utf-8'))
    text=' '.join(s['text'] for doc in entries for man in doc['documents'] for s in man['passages'] if 'text' in s)
    assert all(token in text for token in ('We log2 transformed all data before use','normal-exponential method','gcRMA','(GBP5 + DUSP3) / 2','global mean'))
    write('benchmark_signature_registry.csv',[
        dict(name='Sweeney3',status='published_formula_replayable',doi=DOI,genes=';'.join(PANEL),definition=FORMULA,
             source=f'{paper};{index}',source_sha256=f'{pins[paper]["sha256"]};{pins[index]["sha256"]}',
             processing='Methods: gcRMA renormalization for Affymetrix; otherwise normal-exponential background correction and quantile normalization; log2; GEO probe-to-gene mappings as of 2015-01-09. Global-cutoff analyses recentered each gene within dataset to common global mean. Common-shift mean centering of plots was visualization only.',
             threshold='No transfer or fitting; future verified discrimination only'),
        dict(name=BRIDGE,status='scale_bridged_sensitivity_only',doi=DOI,genes=';'.join(PANEL),
             definition='Original arithmetic applied to log2(1e6*count/sum_counts+1) within one released E3 sample',
             source=f'data/raw/{E3}/{E3}.idf.txt;protocol/PRE_REGISTERED_COHORT_PLAN_v1.3.md',threshold='No transport or fit'),
        dict(name=REFIT,status='published_gene_set_dev_refit',doi=DOI,genes=';'.join(PANEL),
             definition='Written future L2 refit on three ranks extracted from the fixed 16829-gene representation; not authors model',
             source='protocol/PRE_REGISTERED_COHORT_PLAN_v1.3.md',threshold='Future developer-only OOF; no fit or score now')])
    write('benchmark_excluded_pre_analysis.csv',[
        dict(name=name,status='excluded_pre_analysis',reason=reason) for name,reason in {
            'Maertzdorf4':'e434; GBP1 absent in Walter and frozen universe',
            'Sambarey10':'e434; FCGR1A absent in Walter, Gambia and frozen universe',
            'RISK6':'Previously excluded; homolog specificity unresolved', 'Roe3':'Previously excluded; risk-only scope',
            'Berry86':'Previously excluded; exact probe panel unresolved'}.items()])
    mappings=defaultdict(dict)
    for row in rows(OUT/'annotation_targets.csv'):
        if row['symbol'] in PANEL:
            mappings[row['platform']][row['identifier']]=(row['symbol'],row['basis_or_release_id'])
    released=defaultdict(set)
    for row in rows(OUT/'assay_row_ids.csv'):
        released[row['gse']].add(row['identifier'])
    sample_masks=defaultdict(list)
    for row in rows(OUT/'sweeney3_sample_gene_availability.csv'):
        sample_masks[row['gse']].append(row)
    scales={
        IDEA:('not_computable','Hoang Methods; GEO signal intensities; normalized and non-normalized supplements named, no exact Series Matrix log base or procedure chain'),
        KAFOROU:('not_computable','GEO: background subtraction and quantile normalization; normalized supplement AVG_Signal/Detection Pval; Text S1 gives robust-spline and explicit base-2 for paper analysis, not a match to this deposited matrix'),
        WALTER:('not_computable','J Clin Microbiol Methods and GEO: Robust Multichip Average, log-transformed and batch-adjusted; log base and equivalence to Sweeney gcRMA not verified'),
        E3:('not_computable_raw_counts','Official IDF: Kallisto/tximport estimated counts; no author formula on raw counts'),
        GAMBIA:('not_computable','Deposited single-channel Cy3 linear gProcessedSignal contains finite negatives')}
    output=[]
    for accession in ACCESSIONS:
        processing=''
        path=RAW/f'{accession}_series_matrix.txt.gz'
        if accession!=E3 and path.is_file():
            parsed=parse_series(path)
            processing=' | '.join(sorted({field(sample,'data_processing') for sample in parsed.samples.values()}))
        identifiers=defaultdict(list)
        platform=PLAT[accession]
        for identifier,(gene,version) in mappings[platform].items():
            if identifier in released[accession] or (platform.startswith('Ensembl') and version in released[accession]):
                identifiers[gene].append(identifier)
        masks=sample_masks[accession]
        full=sum(all(row[gene]=='True' for gene in PANEL) for row in masks)
        status,reason=scales.get(accession,('not_computable','No verified exact deposit-to-author preprocessing/calibration chain; non-primary role'))
        evidence={IDEA:'PMID33508221_Hoang.xml; GSE144127_series_matrix.txt.gz',
                  KAFOROU:'PMID24167453_Kaforou.xml; v1.3/kaforou_text_s1.doc; v1.3/kaforou_normalized_header.gz; GSE37250_series_matrix.txt.gz',
                  WALTER:f'PMID26582831_Walter_full.html; {WALTER}_series_matrix.txt.gz; v1.3/walter_geo_filelist.txt',
                  E3:f'{E3}/{E3}.idf.txt; {E3}/ProcessedDataMatrix_counts.txt'}.get(accession,f'{accession} deposited files and versioned raw pin ledger')
        common=dict(gse=accession,platform=platform,series_processing=processing,evidence=evidence,mapped_gene_n=len(identifiers),
                    mapped_identifiers=';'.join(f'{gene}={"|".join(sorted(identifiers[gene]))}' for gene in PANEL),
                    assay_columns=len(masks),complete_3_gene_columns=full,incomplete_3_gene_columns=len(masks)-full,
                    threshold_calibration='not_transportable_or_fitted')
        output.append(dict(**common,benchmark='Sweeney3',status=status,reason=reason))
        output.append(dict(**common,benchmark=REFIT,status='coverage_verified_future_only' if len(identifiers)==3 and full==len(masks) and full else 'missing_gene_or_values',
                           reason='No actual analysis. Uses exactly these three predeclared ranks; no proxies or gene pruning.'))
        if accession==E3:
            output.append(dict(**common,benchmark=BRIDGE,status='scale_bridged_sensitivity_only',reason='Not an original-scale outcome; no executable score'))
    write('benchmark_signature_platform_applicability.csv',output)
    return True
