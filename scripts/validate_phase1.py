"""Check manifest pins, count conservation and audit-table completeness."""

import hashlib
import re
from collections import Counter
from itertools import combinations
from pathlib import Path

from audit_common import DEV, OUT, PLATFORMS, ROLES, ROOT, read_csv


def load(name):
    return read_csv(OUT / name)


def main():
    assets = [entry for entry in load('raw_files_sha256.csv') if entry['status'] == 'verified']
    for asset in assets:
        path = (ROOT / asset['path']).resolve()
        assert path.is_relative_to(ROOT / 'data' / 'raw')
        assert path.stat().st_size == int(asset['bytes']), path
        with path.open('rb') as handle:
            assert hashlib.file_digest(handle, 'sha256').hexdigest() == asset['sha256'], path
        assert asset['final_source_url'].startswith('https://'), path

    samples = load('sample_inclusion_exclusion.csv')
    summary = load('cohort_summary.csv')
    assert {row['gse'] for row in summary} == ROLES.keys() and len(summary) == len(ROLES)
    assert len({(row['gse'], row['gsm']) for row in samples}) == len(samples)
    assert all(bool(row['exclusion_reason']) == (row['eligible_baseline'] == 'False') for row in samples)
    raw_counts = Counter(row['gse'] for row in samples)
    baseline_counts = Counter(row['gse'] for row in samples if row['eligible_baseline'] == 'True')
    matrix_counts = Counter(row['gse'] for row in samples if row['matrix_status'] == 'present')
    for row in summary:
        cohort = row['gse']
        assert row['platform'] == PLATFORMS[cohort]
        assert int(row['raw_count']) == int(row['geo_record_count']) == raw_counts[cohort]
        assert int(row['baseline_count']) == baseline_counts[cohort]
        if row['matched_matrix_count']:
            assert int(row['matched_matrix_count']) == matrix_counts[cohort]
        else:
            assert not matrix_counts[cohort]
    assert not baseline_counts.keys() & {'GSE107991', 'GSE79362'}

    pair_universe = set(combinations(ROLES,2))
    coverage = load('platform_gene_coverage.csv')
    intersection_pairs = [(row['gse'], row['other_gse']) for row in coverage if row['kind'] == 'pairwise']
    assert set(intersection_pairs) == pair_universe and len(intersection_pairs) == 45
    signatures = load('benchmark_signature_gene_coverage.csv')
    assert len(signatures) == len({(row['gse'], row['signature']) for row in signatures}) == 50
    for row in signatures:
        if row['status'] != 'measured':
            assert not row['present_n'] and not row['missing_genes']
        else:
            assert int(row['present_n']) <= int(row['expected_n'])
            assert int(row['alias_resolved_present_n']) <= int(row['expected_n'])

    comparisons = load('duplicate_comparison_summary.csv')
    full_pairs = [(row['gse_left'],row['gse_right']) for row in comparisons if row['analysis'] == 'cross_series']
    assert len(full_pairs) == 45 and set(full_pairs) == pair_universe
    candidates = [row for row in load('duplicate_audit.csv') if row['record_type'] == 'expression_candidate']
    assert sum(int(row['correlation_only_candidates']) for row in comparisons if row['status'] == 'measured') == len(candidates)
    assert all(float(row['spearman']) > 0.95 and row['identity_type'] == 'unconfirmed' for row in candidates)
    london = load('london_pairing.csv')
    assert len(london) == len({row['gsm_left'] for row in london}) == len({row['gsm_right'] for row in london}) == 54
    assert all('GSE19444' in row['london_subseries'] for row in london)
    for name in ('README.md','reports/PHASE1_DATA_AUDIT_REPORT.md','protocol/PRE_REGISTERED_COHORT_PLAN.md'):
        path = ROOT / name
        relative = re.findall(r'\]\(([^):<>]+)\)', path.read_text(encoding='utf-8'))
        assert all((path.parent / link).exists() for link in relative), path
    print(f'PASS: {len(assets)} SHA-256 pins, {len(samples)} GEO records, {len(summary)} cohort totals, '
          f'{len(intersection_pairs)} intersections, {len(signatures)} panel records, {len(london)} London links, '
          f'{len(candidates)} correlation candidates, and relative documentation links.')


if __name__ == '__main__':
    main()
