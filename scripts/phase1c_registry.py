"""Metadata-only literature authority and probe/identifier availability."""
from collections import defaultdict
import json

from phase1c_common import ACCESSIONS, E3, GAMBIA, OUT, PLAT, ROOT, rows, write

PANELS = {
    'Sweeney3': ('GBP5','DUSP3','KLF2'),
    'Maertzdorf4-GeneSet-DevRefit': ('GBP1','IFITM3','P2RY14','ID3'),
    'Sambarey10-GeneSet-DevRefit': ('FCGR1A','HK3','RAB13','RBBP8','IFI44L','TIMM10','BCL6','SMARCD3','CYP4F3','SLPI'),
}
AUTHORITY = {
    'Sweeney3': ('Sweeney et al. 2016','26907218','10.1016/S2213-2600(16)00048-5','original fixed formula, zero retraining',
                '(GBP5 + DUSP3)/2 - KLF2 on log2 gene expression; GBP5/DUSP3 up, KLF2 down',
                'Primary Methods: within-cohort gcRMA (Affymetrix) or normal-exponential background correction plus quantile normalization, then log2; global cutoff analysis recentered each gene by cohort. No portable threshold.',
                'Active-TB diagnosis; formula verified, compatible input/calibration unavailable'),
    'Maertzdorf4-GeneSet-DevRefit': ('Maertzdorf et al. 2016','26682570','10.15252/emmm.201505790','future gene-set refit only',
                'Four-gene qPCR delta-Ct classification tree; Fig. 4 cites TB branch GBP1 > -4.1, P2RY14 > 6.7, IFITM3 > -3.5. No transferable linear coefficient vector.',
                'Original Methods and Fig. 4: delta-Ct branch thresholds; planned independent L2 logistic comparator on one-sample ranks, protocol only.',
                'Active-TB diagnosis; future secondary comparator'),
    'Sambarey10-GeneSet-DevRefit': ('Sambarey et al. 2017','28065665','10.1016/j.ebiom.2016.12.009','future gene-set refit only',
                'Abstract lists these 10; Methods describe a 16-candidate and platform-specific LDA; portable coefficients, intercept and threshold unverified.',
                'Original abstract/Methods/Fig. 4; planned independent L2 logistic comparator on one-sample ranks, protocol only.',
                'Active-TB diagnosis; future secondary comparator'),
}


def build():
    pins=rows(OUT/'raw_files_sha256.csv')
    registry=[]
    for signature,(authors,pmid,doi,branch,definition,input_scale,role) in AUTHORITY.items():
        sources=[row for row in pins if f'PMID{pmid}_' in row['path'] and row['status']=='verified']
        indices=[row for row in sources if row['path'].endswith('_index.json')]
        hits=[hit for row in indices for hit in json.loads((ROOT/row['path']).read_text(encoding='utf-8'))['resultList']['result']
              if hit.get('source')=='MED' and hit.get('pmid')==pmid and hit.get('doi','').lower()==doi.lower()]
        registry.append(dict(signature=signature,authors=authors,pmid=pmid,doi=doi,gene_members=';'.join(PANELS[signature]),
                             branch=branch,original_definition=definition,scale_and_threshold=input_scale,role=role,
                             source_paths=';'.join(row['path'] for row in sources),source_sha256=';'.join(row['sha256'] for row in sources),
                             status='no_real_scoring',source_verified=len(hits)==1 and len(sources)>len(indices)))
    write('benchmark_signature_registry.csv',registry)
    write('benchmark_excluded_pre_analysis.csv',[
        dict(signature='RISK6',status='excluded_pre_analysis',original_use='progression risk; evaluated in other uses',
             reason='FCGR1B target/probe homolog specificity unresolved; no FCGR1BP substitution or surrogate'),
        dict(signature='Roe3',status='excluded_pre_analysis',original_use='progression risk',
             reason='Progression-risk design, unresolved portable formula'),
        dict(signature='Berry86',status='excluded_pre_analysis',original_use='diagnostic publication',
             reason='Owner removed; exact original probe panel remains unverified in historical evidence'),
    ])
    by_platform=defaultdict(lambda:defaultdict(list))
    for row in rows(OUT/'annotation_targets.csv'):
        if row['symbol']:
            by_platform[row['platform']][row['symbol']].append((row['identifier'],row['basis_or_release_id']))
    available=defaultdict(set)
    for row in rows(OUT/'assay_row_ids.csv'):
        available[row['gse']].add(row['identifier'])
    result=[]
    universe={row['symbol'] for row in rows(OUT/'frozen_annotation_universe.csv')}
    for acc in ACCESSIONS:
        platform=PLAT[acc]
        for signature,genes in PANELS.items():
            all_targets={gene:by_platform[platform].get(gene,[]) for gene in genes}
            released={gene:[key for key,version in all_targets[gene] if
                            key in available[acc] or (platform.startswith('Ensembl') and version in available[acc])]
                      for gene in genes}
            missing=[gene for gene in genes if not released[gene]]
            outside=[gene for gene in genes if gene not in universe]
            if missing:
                reason='Unmeasured or ambiguous: '+','.join(missing)
            elif acc==GAMBIA and signature=='Sweeney3':
                reason='Cy3 linear gProcessedSignal includes negative values; original log2 inputs incompatible'
            elif acc==E3 and signature=='Sweeney3':
                reason='Estimated counts; CPM rank QA is not the original log2 expression scale; no pseudocount or calibration authorized'
            elif signature=='Sweeney3':
                reason='Source formula verified, but published normalization and portable score scale/threshold bridge unverified'
            elif outside:
                reason='Full panel ranks unavailable in frozen primary annotation universe: '+','.join(outside)
            else:
                reason='Future L2 refit comparator only; no fitted artifact'
            result.append(dict(gse=acc,platform=platform,signature=signature,requested_n=len(genes),
                               measured_target_n=len(genes)-len(missing),missing_genes=';'.join(missing),
                               outside_frozen_universe=';'.join(outside),
                               observed_target_ids=';'.join(f'{gene}={"|".join(released[gene])}' for gene in genes),
                               status='not_computable' if signature=='Sweeney3' or missing or outside else 'future_protocol_only',
                               reason=reason,denominator='Future paired denominator is intersection of role-eligible and both scoreable records; report abstentions separately'))
    write('benchmark_signature_platform_applicability.csv',result)
    return all(row['source_verified'] for row in registry)
