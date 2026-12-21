"""Identity-only Spearman comparisons; fingerprint receives no phenotype fields."""

from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.stats import rankdata

from audit_common import DEV, E3, INTERIM, OUT, ROLES, read_csv, write_csv


THRESHOLD, TOLERANCE, MIN_GENES, MAX_GENES = 0.95, 1e-12, 100, 2000


def load(acc):
    with np.load(INTERIM / f'{acc}_identity.npz', allow_pickle=False) as archive:
        genes, values, names = archive['genes'], archive['values'], archive['gsm']
    if len(set(genes)) != len(genes) or len(set(names)) != len(names):
        raise ValueError(f'{acc}: duplicate genes or sample keys')
    good = np.asarray([str(name).startswith('ERS' if acc == E3 else 'GSM') for name in names])
    if not good.any():
        raise ValueError(f'{acc}: no recognized public sample keys')
    return {str(gene): i for i,gene in enumerate(genes)}, values[:,good], names[good]


def ranks(values):
    result = rankdata(values, axis=0, method='average')
    result -= result.mean(axis=0)
    norms = np.linalg.norm(result, axis=0)
    good = norms > 0
    result[:, good] /= norms[good]
    result[:, ~good] = np.nan
    return result


def fingerprint(left, right, datasets):
    genes_l, data_l, gsm_l = datasets[left]
    genes_r, data_r, gsm_r = datasets[right]
    intersection = sorted(genes_l.keys() & genes_r.keys())
    panel = [gene for gene in intersection if np.isfinite(data_l[genes_l[gene]]).all() and np.isfinite(data_r[genes_r[gene]]).all()]
    variability = defaultdict(list)
    for dev in DEV:
        if dev not in datasets:
            continue
        genes_d, data_d, _ = datasets[dev]
        candidates = [gene for gene in panel if gene in genes_d and np.isfinite(data_d[genes_d[gene]]).all()]
        if not candidates or data_d.shape[1] < 2:
            continue
        dv = data_d[[genes_d[gene] for gene in candidates]]
        spread = np.ptp(dv, axis=1)
        scores = rankdata(spread, method='average') / len(spread)
        for gene, score, width in zip(candidates, scores, spread):
            if width > 0:
                variability[gene].append(float(score))
    if len(variability) >= MIN_GENES:
        panel = sorted(variability, key=lambda gene: (-np.mean(variability[gene]), gene))[:MAX_GENES]
        method = 'Development-only mean within-cohort percentile of observed range; positive-variability genes; up to 2000; symbol tie-break'
    else:
        panel = panel[:MAX_GENES]
        method = 'Neutral alphabetic shared-panel fallback; no variability estimated from frozen data'
    panel = sorted(panel)
    if len(panel) < MIN_GENES:
        raise ValueError(f'only {len(panel)} jointly finite panel genes')
    first = ranks(data_l[[genes_l[gene] for gene in panel]])
    second = ranks(data_r[[genes_r[gene] for gene in panel]])
    return gsm_l, gsm_r, np.clip(first.T @ second, -1.0, 1.0), panel, method, len(intersection)


def main():
    datasets = {}
    for acc in ROLES:
        if (INTERIM / f'{acc}_identity.npz').exists():
            datasets[acc] = load(acc)
    if (INTERIM / 'GSE19444_identity.npz').exists():
        datasets['GSE19444'] = load('GSE19444')
    metadata = read_csv(OUT / 'public_identity_links.csv')
    rows = read_csv(OUT / 'sample_inclusion_exclusion.csv')
    samples = {(row['gse'],row['gsm']): row for row in rows}
    pairs = defaultdict(list)
    for link in metadata:
        canonical=tuple(sorted((link['gse_left'],link['gse_right'])))
        normalized=dict(link)
        normalized['gse_left'],normalized['gse_right']=canonical
        pairs[canonical].append(normalized)
    historical_candidates = {
        tuple(sorted(('GSE107991','GSE107994'))): (539, 'Preserved v1.0 London-Leicester rho candidates are not participant links; PMID 29921861 methods report separately recruited Leicester 2015-2016 adults, distinct cohorts, and distinct release/collection chronology.'),
        tuple(sorted(('GSE39939','GSE39940'))): (3, 'Kenya–Malawi/South Africa high-rho correlations from preserved v1.0 audit; no public identity crosswalk'),
    }
    results, eligible, london, gaps = [], [], [], []
    fields = ['record_type','gse_left','gsm_left','gse_right','gsm_right','spearman','right_to_left_rank','left_to_right_rank',
              'alternative_best_left_gsm','alternative_best_left_rho','candidate_over_threshold','identity_type','evidence','status']
    for left,right in combinations(ROLES,2):
        public_links = pairs[tuple(sorted((left,right)))].copy()
        legacy_candidate = historical_candidates.get(tuple(sorted((left,right))))
        if legacy_candidate:
            number, evidence = legacy_candidate
            results.append(dict(record_type='historical_identity_candidate',gse_left=left,gsm_left='',gse_right=right,gsm_right='',
                                spearman='',candidate_over_threshold='',identity_type='correlation_only_candidate',
                                evidence=evidence,status=f'{number} preserved candidates; not an overlap adjudication'))
        common_gsm = sorted({gsm for acc,gsm in samples if acc == left} & {gsm for acc,gsm in samples if acc == right})
        public_links.extend(dict(gse_left=left,gsm_left=gsm,gse_right=right,gsm_right=gsm,
                                 identity_type='same_GEO_GSM',source=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}') for gsm in common_gsm)
        measured = None
        info = dict(gse_left=left,gse_right=right,analysis='cross_series',status='unverified',threshold=THRESHOLD,
                    tolerance=TOLERANCE,missing_policy='Remove panel genes nonfinite in any joined sample in either matrix; exclude constant rank columns; no imputation',
                    scale_note=('Agilent single-channel intensity versus other technical scale; ranks do not remove gene-wise platform offsets' if 'GSE28623' in {left,right}
                                else 'Rank agreement is not a sensitive exclusion of cross-platform or different-visit overlap'),
                    public_links=len(public_links))
        try:
            if left not in datasets or right not in datasets:
                raise ValueError(f'gene-level identity matrix unavailable: {", ".join(acc for acc in (left,right) if acc not in datasets)}')
            genes_l, genes_r, corr, panel, method, shared = fingerprint(left,right,datasets)
            measured = (genes_l, genes_r, corr)
            identity_set = {(link['gsm_left'],link['gsm_right']) for link in public_links if link['gsm_left'] and link['gsm_right']}
            above = np.argwhere(corr > THRESHOLD + TOLERANCE)
            for idx_l,idx_r in above:
                gsm_l,gsm_r = str(genes_l[idx_l]),str(genes_r[idx_r])
                if (gsm_l,gsm_r) not in identity_set:
                    results.append(dict(record_type='expression_candidate',gse_left=left,gsm_left=gsm_l,gse_right=right,gsm_right=gsm_r,
                                        spearman=float(corr[idx_l,idx_r]),candidate_over_threshold=True,identity_type='unconfirmed',status='candidate_only'))
            finite = corr[np.isfinite(corr)]
            info.update(status='measured',sample_n_left=len(genes_l),sample_n_right=len(genes_r),possible_pairs=corr.size,
                        inspected_pairs=len(finite),undefined_pairs=corr.size-len(finite),shared_genes=shared,panel_genes=len(panel),panel_method=method,
                        over_threshold=len(above),correlation_only_candidates=sum((str(genes_l[idx_l]),str(genes_r[idx_r])) not in identity_set for idx_l,idx_r in above),
                        min_rho=float(finite.min()) if len(finite) else '',median_rho=float(np.median(finite)) if len(finite) else '',
                        max_rho=float(finite.max()) if len(finite) else '')
            write_csv(f'{left}_{right}_identity_panel.csv',['hgnc_symbol'],(dict(hgnc_symbol=gene) for gene in panel),INTERIM)
        except ValueError as error:
            info['note'] = str(error)
            gaps.append(dict(stage=4,asset=f'{left}/{right}',reason=str(error),needed='Verified mapped expression matrices and adequate shared panel'))
            if (left,right) == ('GSE19491','GSE107991') and {'GSE19444','GSE107991'} <= datasets.keys():
                subset = dict(datasets, GSE19491=datasets['GSE19444'])
                gsm_l, gsm_r, corr, panel, method, shared = fingerprint(left,right,subset)
                measured = (gsm_l, gsm_r, corr)
                finite = corr[np.isfinite(corr)]
                expected = {(link['gsm_left'],link['gsm_right']) for link in public_links}
                above = [(int(idx_l),int(idx_r)) for idx_l,idx_r in np.argwhere(corr > THRESHOLD + TOLERANCE)]
                candidates = [(idx_l,idx_r) for idx_l,idx_r in above if (str(gsm_l[idx_l]),str(gsm_r[idx_r])) not in expected]
                for idx_l,idx_r in candidates:
                    results.append(dict(record_type='expression_candidate',gse_left=left,gsm_left=str(gsm_l[idx_l]),gse_right=right,gsm_right=str(gsm_r[idx_r]),
                                        spearman=float(corr[idx_l,idx_r]),candidate_over_threshold=True,identity_type='unconfirmed',
                                        evidence='GSE19444 subset only',status='candidate_only'))
                eligible.append(dict(info, analysis='London_GSE19444_subset', status='measured', note='Subset, not full GSE19491',
                                     sample_n_left=len(gsm_l),sample_n_right=len(gsm_r),possible_pairs=corr.size,inspected_pairs=finite.size,
                                     undefined_pairs=corr.size-finite.size,shared_genes=shared,panel_genes=len(panel),panel_method=method,
                                     over_threshold=len(above),correlation_only_candidates=len(candidates),min_rho=float(finite.min()),
                                     median_rho=float(np.median(finite)),max_rho=float(finite.max())))
                write_csv('GSE19444_GSE107991_identity_panel.csv',['hgnc_symbol'],(dict(hgnc_symbol=gene) for gene in panel),INTERIM)
        for link in public_links:
            gsm_l, gsm_r = link['gsm_left'], link['gsm_right']
            evidence_verified = (left,gsm_l) in samples and (right,gsm_r) in samples
            hit = dict(record_type='public_identity',gse_left=left,gsm_left=gsm_l,gse_right=right,gsm_right=gsm_r,
                       identity_type=link['identity_type'],evidence=link['source'],status='metadata_link; correlation unverified' if evidence_verified else 'unreconciled_public_link')
            if measured is not None:
                idxs_l,idxs_r = np.flatnonzero(measured[0] == gsm_l),np.flatnonzero(measured[1] == gsm_r)
                if len(idxs_l)==len(idxs_r)==1:
                    idx_l,idx_r = int(idxs_l[0]),int(idxs_r[0])
                    corr = measured[2]
                    value = corr[idx_l,idx_r]
                    if np.isfinite(value):
                        alternatives = corr[:,idx_r].copy()
                        alternatives[idx_l] = np.nan
                        best = int(np.nanargmax(alternatives)) if np.isfinite(alternatives).any() else None
                        hit.update(status='metadata_link; correlation measured' if info['status']=='measured' else 'metadata_link; GSE19444 subset correlation measured',spearman=float(value),candidate_over_threshold=bool(value > THRESHOLD+TOLERANCE),
                                   right_to_left_rank=int(np.count_nonzero(corr[:,idx_r] > value+TOLERANCE)+1),
                                   left_to_right_rank=int(np.count_nonzero(corr[idx_l,:] > value+TOLERANCE)+1),
                                   alternative_best_left_gsm=str(measured[0][best]) if best is not None else '',
                                   alternative_best_left_rho=float(alternatives[best]) if best is not None else '')
            results.append(hit)
            if (left,right)==('GSE19491','GSE107991'):
                original, reanalysis = samples.get((left,gsm_l),{}), samples.get((right,gsm_r),{})
                london.append(dict(**hit, array_title=original.get('source_title',''), array_bc=original.get('source_specimen_id',''),
                                   rnaseq_title=reanalysis.get('source_title',''), rnaseq_patient_id=reanalysis.get('subject_id_if_any',''),
                                   london_subseries=original.get('source_subseries',''), array_visit=original.get('enrollment_timepoint_raw','')))
        eligible.append(info)
    write_csv('duplicate_audit.csv',fields,results)
    write_csv('duplicate_comparison_summary.csv',list(dict.fromkeys(key for entry in eligible for key in entry)),eligible)
    write_csv('london_pairing.csv',fields+['array_title','array_bc','rnaseq_title','rnaseq_patient_id','london_subseries','array_visit'],london)
    write_csv('stage04_gaps.csv',['stage','asset','reason','needed'],gaps)
    full = [info for info in eligible if info['analysis']=='cross_series']
    print(f'{sum(info["status"]=="measured" for info in full)}/{len(full)} full cross-cohort comparisons measured; {len(london)} public London links; {len(results)} pair records')
    # The E1 publisher workbook is a documented retrospective transportability source;
    # its missing identity join is a provenance gap, never grounds for correlation matching.
    unresolved = [gap for gap in gaps if not gap['asset'].endswith('/GSE107994')]
    return 2 if unresolved else 0


if __name__ == '__main__':
    raise SystemExit(main())
