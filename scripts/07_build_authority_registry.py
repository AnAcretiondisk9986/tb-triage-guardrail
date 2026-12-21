"""Index publication definitions and assay availability without scoring samples."""

from audit_common import INTERIM, OUT, PLATFORMS, read_csv, verified_files, write_csv


ENTRIES = [
    ('Sweeney3', 'diagnosis', 'GBP5;DUSP3;KLF2', 'Sweeney et al. 2016', '10.1016/S2213-2600(16)00048-5', '26907218',
     'GBP5/DUSP3 up; KLF2 down', '(GBP5 + DUSP3)/2 - KLF2', 'log expression; published cross-cohort cutoff analysis recentered genes by dataset',
     'Paper derives Youden and 95%-sensitivity cutoffs; not portable to unreconciled inputs', 'Methods, tuberculosis score and global cutoff analysis', 'scale_bridge_unverified'),
    ('Maertzdorf4', 'diagnosis', 'GBP1;IFITM3;P2RY14;ID3', 'Maertzdorf et al. 2016', '10.15252/emmm.201505790', '26682570',
     'Apply branch-specific directions, not a linear sign vector', 'Published four-gene classification tree, not a linear score', 'RT-qPCR delta-Ct; original paper also validates on microarray datasets',
     'Use published assay-specific tree branches; no portable cutoff verified', 'Results, Model training and validation on RT-PCR dataset; Fig. 1/tree', 'assay_bridge_unverified'),
    ('Roe3', '90-day progression risk', 'BATF2;GBP5;SCARF1', 'Roe et al. 2019', '10.1093/cid/ciz252', '30919880',
     'Not verified in pinned primary full text', 'Unverified; PubMed verifies membership, not coefficients', 'Blood transcriptional signature; exact implementation scale unverified',
     'Original 90-day progression horizon, not a diagnostic threshold', 'PubMed abstract and bibliographic record; full-text requests failed', 'definition_unresolved'),
    ('Sambarey10', 'diagnosis', 'FCGR1A;HK3;RAB13;RBBP8;IFI44L;TIMM10;BCL6;SMARCD3;CYP4F3;SLPI',
     'Sambarey et al. 2017', '10.1016/j.ebiom.2016.12.009', '28065665',
     'Fixed gene signs not verified for portable LDA', 'Published cohort-specific LDA workflow; no locked coefficients/intercept located in pinned article',
     'Whole-blood RNA-seq discovery and microarray classification; no portable sample scale verified',
     'No fixed portable published cutoff located; paper excludes absent FCGR1A in relevant LDA, not an authorized 9-gene replacement',
     'Abstract (exact 10 genes), Fig. 4 caption, methods and Discussion', 'definition_unresolved'),
    ('RISK6', 'progression risk; evaluated for diagnosis and monitoring', 'GBP2;FCGR1B;SERPING1;TUBGCP6;TRMT2A;SDR39U1',
     'Penn-Nicholson et al. 2020', '10.1038/s41598-020-65043-8', '32451443',
     'GBP2/FCGR1B/SERPING1 up; TUBGCP6/TRMT2A/SDR39U1 down',
     'PCR: exact nine source pairs pinned in data/interim/RISK6_exact_qpcr_pairs.tsv. Paper uses paired raw-Ct differences and defined pair-ratio aggregation; the pair identity is not a signed gene set. RISK6geo on log2 expression: geometric-mean(up) minus geometric-mean(down); Equb reverses group order for Ct convention. Exact published PCR score aggregation/threshold not reconstructed from the image-only equation/pair table.',
     'PCR raw Ct pairs; distinct RISK6geo formula on summarized array/RNA-seq log2 values',
     'Study-specific thresholds are not portable across assays/use cases', 'Results, Fig. 1, Methods, Equa/Equb, Supplementary Table 1', 'homolog_target_unresolved'),
]
FIELDS = ('signature', 'intended_use', 'requested_and_publication_members', 'publication', 'doi', 'pmid',
          'direction', 'author_definition', 'input_scale', 'threshold', 'evidence_location', 'authority_status')


def main():
    pins = verified_files()
    registry = [dict(zip(FIELDS, entry)) for entry in ENTRIES]
    for row in registry:
        source = [pin for name, pin in pins.items() if name.startswith(f'PMID{row["pmid"]}_')]
        if not source:
            row['authority_status'] = 'source_unavailable'
        row['source_paths'] = ';'.join(pin['path'] for pin in source)
        row['source_sha256'] = ';'.join(pin['sha256'] for pin in source)
        if row['signature'] == 'Sambarey10':
            row['provenance_conflict'] = 'The abstract names the requested ten-gene signature; methods also assess a 16-candidate LDA and do not supply portable fixed coefficients/intercept or cutoff.'
        elif row['signature'] == 'RISK6':
            row['provenance_conflict'] = 'Supplementary Table 1 identifies the FCGR1B PCR primer; GEO GPL annotations do not independently establish FCGR1B versus FCGR1BP homolog specificity.'
        elif row['signature'] == 'Roe3':
            row['provenance_conflict'] = 'Pinned PubMed abstract supports a 90-day progression-risk signature, not active-TB diagnosis; full-text formula not verified.'
        else:
            row['provenance_conflict'] = 'Publication assay scale cannot be presumed equivalent to every deposited matrix.'
    coverage = {(row['gse'], row['signature']): row for row in read_csv(OUT/'benchmark_signature_gene_coverage.csv')}
    result = []
    for acc, platform in PLATFORMS.items():
        mapping = read_csv(INTERIM/f'{acc}_row_mapping.csv')
        for panel in registry:
            signature = panel['signature']
            measured = coverage[(acc, signature)]
            symbols = set(panel['requested_and_publication_members'].split(';'))
            if signature == 'RISK6':
                symbols.add('FCGR1BP')
            rows = {gene: [] for gene in sorted(symbols)}
            for entry in mapping:
                gene = entry['hgnc_symbol']
                if gene in rows:
                    rows[gene].append(entry['row_id'])
            reason = panel['authority_status']
            if measured['alias_resolved_missing_genes']:
                reason += '; missing ' + measured['alias_resolved_missing_genes']
            if signature == 'RISK6':
                reason += '; official Supplementary Table 1 names FCGR1B.Hs02341825_m1. GPL maps FCGR1BP probes to Ensembl IDs ENSEMBL target symbols, but without transcript/amplicon sequence comparison homolog specificity is unverified; do not substitute FCGR1BP.'
            elif signature == 'Roe3':
                reason += '; original progression-risk definition not a diagnostic benchmark'
            if acc == 'GSE28623':
                reason += '; single-channel gProcessedSignal with negatives is not documented compatible scoring input'
            result.append(dict(gse=acc, platform=platform, signature=signature, status='not_computable', reason=reason,
                               observed_mapping=';'.join(f'{gene}={"|".join(ids)}' for gene, ids in rows.items()),
                               historical_aliases=measured['historical_symbol_resolution'],
                               literal_present_n=measured['present_n'], alias_resolved_present_n=measured['alias_resolved_present_n'],
                               missing_genes=measured['alias_resolved_missing_genes'], mapping_source=f'data/interim/{acc}_row_mapping.csv',
                               denominator_policy='No applicable score comparison authorized; future paired studies must intersect eligible reference strata and samples scoreable by both assays, with abstentions/missingness separately counted'))
    write_csv('benchmark_signature_registry.csv', list(registry[0]), registry)
    write_csv('benchmark_signature_platform_applicability.csv', list(result[0]), result)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
