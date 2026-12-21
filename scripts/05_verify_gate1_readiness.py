"""Verify evidence-flow, connected-source support and outcome-free replay readiness."""

import hashlib
import json
import random
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from audit_common import DEV, E3, INTERIM, OUT, ROOT, ROLES, read_csv, write_csv
from turner_release import MATRIX, official_join, api_records, sdrf_records
from audit_common import verified_files


def rank_matrix(values):
    ranks = np.full(values.shape, np.nan, dtype=np.float64)
    mask = np.isfinite(values)
    for column in range(values.shape[1]):
        finite = mask[:, column]
        if finite.any():
            ranks[finite, column] = rankdata(values[finite, column], method='average')
    return ranks, mask


def replay_columns(genes, values, samples):
    if (values.ndim != 2 or values.shape != (len(genes), len(samples)) or
            len(set(genes)) != len(genes) or len(set(samples)) != len(samples) or
            not all(genes) or not all(samples)):
        raise ValueError('malformed representation dimensions or duplicate/blank identifiers')
    candidates = np.flatnonzero(np.isfinite(values).sum(axis=0) >= 100)
    indices = random.Random(20261203).sample(list(map(int, candidates)), len(candidates))
    distinct, seen = [], set()
    for index in indices:
        ranks, mask = rank_matrix(values[:, [index]])
        if np.unique(ranks[mask]).size < 2:
            continue
        fingerprint = (ranks[mask].tobytes(), mask.tobytes())
        if fingerprint not in seen:
            distinct.append(index)
            seen.add(fingerprint)
        if len(distinct) == 4:
            break
    if len(distinct) < 4:
        raise ValueError('need four distinct nonconstant rank vectors with >=100 finite features')
    target, second, third, fourth = distinct
    reference, reference_mask = rank_matrix(values[:, [target]])
    batches = ((target, second, third), (fourth, third, target), (third, target, second))
    comparisons = [rank_matrix(values[:, batch]) for batch in batches]
    masks_equal = all(np.array_equal(mask[:, batch.index(target)], reference_mask[:, 0])
                      for batch, (_, mask) in zip(batches, comparisons))
    finite = reference_mask[:, 0]
    max_diff = max(float(np.max(np.abs(ranks[finite, batch.index(target)] - reference[finite, 0])))
                   for batch, (ranks, _) in zip(batches, comparisons)) if masks_equal else np.nan
    vector_distinct = all(not np.array_equal(ranks[:, batch.index(target)], ranks[:, other_index], equal_nan=True)
                          for batch, (ranks, _) in zip(batches, comparisons)
                          for other_index in range(len(batch)) if other_index != batch.index(target))
    if not vector_distinct:
        raise ValueError('representative rank vectors are not distinct in batch')
    return target, masks_equal, max_diff, int(finite.sum()), len(batches)


def replay_check():
    results = []
    for cohort in ROLES:
        path = INTERIM / f'{cohort}_identity.npz'
        item = dict(gse=cohort,status='blocked',sample_key='',features=0,vector_dimensions='',finite_features='',
                    batches_tested=0,finite_mask_exact=False,max_abs_diff='',notes='missing outcome-free mapped representation')
        if not path.exists():
            results.append(item)
            continue
        try:
            with np.load(path, allow_pickle=False) as archive:
                genes, values, samples = archive['genes'], archive['values'], archive['gsm']
            target, equal_mask, difference, finite_count, batches = replay_columns(genes, values, samples)
            item.update(sample_key=str(samples[target]), features=len(genes), vector_dimensions=len(genes),
                        finite_features=finite_count, batches_tested=batches, finite_mask_exact=equal_mask,
                        max_abs_diff=difference, status='pass' if equal_mask and difference == 0.0 else 'fail',
                        notes='single-column input versus two distinct batches and reordered batch')
        except (ValueError, OSError, KeyError) as exc:
            item['notes'] = str(exc)
        results.append(item)
    write_csv('replay_assertions.csv',list(results[0]),results)
    return results


def exact_keys(rows, fields):
    keys = [tuple(row.get(field, '') for field in fields) for row in rows]
    return bool(keys) and all(all(key) for key in keys) and len(keys) == len(set(keys))


def flow_check(rows, summaries):
    failures=[]
    if not exact_keys(rows, ('gse', 'gsm')) or {row['gse'] for row in rows} != set(ROLES):
        failures.append('sample ledger has missing, duplicate, blank or extra release keys')
    if not exact_keys(summaries, ('gse',)) or {row['gse'] for row in summaries} != set(ROLES):
        failures.append('summary has missing, duplicate, blank or extra cohort keys')
    for cohort in ROLES:
        cohort_rows=[r for r in rows if r['gse']==cohort]
        if not cohort_rows or len({r['gsm'] for r in cohort_rows})!=len(cohort_rows):
            failures.append(f'{cohort}: missing/duplicate keys')
            continue
        partitions=sum(r['eligible_baseline']=='True' for r in cohort_rows)+sum(r['eligible_baseline']=='False' for r in cohort_rows)
        if partitions!=len(cohort_rows) or any((r['eligible_baseline']=='False') != bool(r['exclusion_reason']) for r in cohort_rows):
            failures.append(f'{cohort}: nonexclusive flow')
        summary=next((r for r in summaries if r['gse']==cohort),{})
        if int(summary.get('raw_count',-1))!=len(cohort_rows):
            failures.append(f'{cohort}: raw denominator mismatch')
        if int(summary.get('baseline_count', -1)) != sum(row['eligible_baseline']=='True' for row in cohort_rows):
            failures.append(f'{cohort}: baseline denominator mismatch')
        matrix_rows=sum(r['matrix_status']=='present' for r in cohort_rows)
        if matrix_rows!=int(summary.get('matched_matrix_count',-1)):
            failures.append(f'{cohort}: matrix-available flow does not reconcile to summary')
        if cohort==E3:
            if sum(r['harmonized_group']=='Active_TB' for r in cohort_rows)!=54 or sum(r['harmonized_group']=='OD' for r in cohort_rows)!=127:
                failures.append('E3: TB/OD flow does not conserve the repository declaration')
            baseline=sum(r['eligible_baseline']=='True' for r in cohort_rows)
            e3_excluded=sum(r['eligible_baseline']=='False' for r in cohort_rows)
            if baseline+e3_excluded!=181 or baseline!=178 or e3_excluded!=3:
                failures.append(f'E3: expected reviewable reference-stratum partition 178/3, found {baseline}/{len(cohort_rows)-baseline}')
            if sum(r['eligible_baseline']=='True' and r['harmonized_group']=='Active_TB' for r in cohort_rows)!=54 or sum(r['eligible_baseline']=='True' and r['harmonized_group']=='OD' for r in cohort_rows)!=124:
                failures.append('E3 strict eligible reference subset must have 54 TB and 124 reference-concordant OD')
            if sum(r['hiv_status']=='+' for r in cohort_rows)!=44 or sum(r['hiv_status']=='unknown' for r in cohort_rows)!=1:
                failures.append('E3 HIV status counts do not match released participant fields')
            if any(not r.get('subject_id_if_any') for r in cohort_rows):
                failures.append('E3: participant key missing')
            if sum(r['matrix_status']=='present' for r in cohort_rows)!=181:
                failures.append('E3: matrix-to-SDRF joins do not cover all release samples')
            if len({r['matrix_key'] for r in cohort_rows})!=len(cohort_rows):
                failures.append('E3: matrix key not one-to-one')
        if cohort=='GSE39939':
            confirmed=sum('culture confirmed' in r.get('diagnostic_confirmation','').lower() for r in cohort_rows)
            clinical=sum('clinical/culture-negative sensitivity-only' in r.get('diagnostic_confirmation','') for r in cohort_rows)
            ltbi=sum(r['harmonized_group']=='LTBI' for r in cohort_rows)
            od=sum(r['harmonized_group']=='OD' for r in cohort_rows)
            od_igra_plus=sum(row['harmonized_group']=='OD' and 'IGRA+' in row.get('diagnostic_confirmation','') for row in cohort_rows)
            od_igra_negative=sum(row['harmonized_group']=='OD' and row.get('raw_disease_label')=='other disease'
                                 and 'IGRA+' not in row.get('diagnostic_confirmation','') for row in cohort_rows)
            if (confirmed,clinical,ltbi,od,od_igra_plus,od_igra_negative)!=(35,44,14,64,9,55):
                failures.append(f'E2a reference strata not preserved: confirmed/clinical/LTBI/OD={confirmed}/{clinical}/{ltbi}/{od}')
        if cohort == 'GSE107994':
            eligible_rows=[row for row in cohort_rows if row['eligible_baseline']=='True']
            counts=Counter(row['harmonized_group'] for row in eligible_rows)
            if counts != {'Active_TB':53,'IGRA_positive_contact':47,'IGRA_negative_contact':46} or sum(row['eligible_baseline']=='False' and row['age_group']=='Pediatric' for row in cohort_rows)!=6:
                failures.append('E1 age-qualified active/OD denominator or pediatric exclusions differ from declared main flow')
            if sum(row['eligible_baseline']=='False' and 'progression arm' in row['exclusion_reason'].lower() for row in cohort_rows)!=23:
                failures.append('E1 progression-arm exclusion count differs from source flow')
            if sum(row['source_outlier'].lower() in {'yes','true','1'} for row in cohort_rows)!=17:
                failures.append('E1 source outlier flags are not retained as declared sensitivity metadata')
        if cohort == 'GSE39940':
            strata = Counter(row['harmonized_group'] for row in cohort_rows)
            if strata != {'Active_TB':111, 'OD':169, 'LTBI':54} or any(
                row['harmonized_group'] == 'Active_TB' and row['diagnostic_confirmation'] !=
                'GEO Active TB; individual confirmation status unknown' for row in cohort_rows):
                failures.append('E2b source reference categories/unknown status changed')
    return failures


def crossing_keys(held, train, keys):
    return [key for key in keys if {row.get(key) for row in held if row.get(key)} &
            {row.get(key) for row in train if row.get(key)}]


def split_check(rows, ledger, links):
    failures=[]
    if not exact_keys(rows, ('gse','gsm')) or {(row['gse'],row['gsm']) for row in rows} != {(row['gse'],row['gsm']) for row in ledger}:
        return ['component manifest missing keys, contains duplicates, or differs from the active ledger']
    by_key = {(row['gse'], row['gsm']): row for row in rows}
    for link in links:
        left = by_key.get((link['gse_left'],link['gsm_left']))
        right = by_key.get((link['gse_right'],link['gsm_right']))
        if not left or not right or left['component_id'] != right['component_id'] or left['specimen_key'] != right['specimen_key']:
            failures.append('confirmed public specimen links do not resolve to one component and specimen')
    eligible=[r for r in rows if r['eligibility']=='True' and r['fold_role']=='development_candidate']
    folds=sorted({row['fold'] for row in eligible})
    for fold in folds:
        held=[r for r in eligible if r['fold']==fold]
        train=[r for r in eligible if r['fold']!=fold]
        if not held or not train: failures.append(f'{fold}: empty held-out or training set')
        crossing = crossing_keys(held, train, ('component_id', 'subject_key', 'specimen_key'))
        if crossing:
            failures.append(f'{fold}: crossing keys {crossing}')
    if len(folds)<2: failures.append('no nonempty supported held-out LOCO folds')
    expected=set(DEV)-{'GSE19491','GSE42834','GSE83456'}
    if {r['gse'] for r in eligible}!=expected: failures.append('supported nonempty LOCO component/cohort set is incomplete')
    if any(r['gse']=='GSE107991' and (r['role']!='technical_paired_only' or r['fold_role']=='development_candidate') for r in rows):
        failures.append('GSE107991 is not quarantined technical_paired_only')
    if any('GSE107991' in r.get('linked_cohorts','') and r['fold_role']=='development_candidate' for r in rows):
        failures.append('a GSE107991-linked participant crosses into a development fold')
    return failures


def asset_matches(row, path):
    try:
        if row.get('status') != 'verified' or path.stat().st_size != int(row['bytes']):
            return False
        with path.open('rb') as handle:
            return hashlib.file_digest(handle, 'sha256').hexdigest() == row['sha256']
    except (OSError, ValueError, KeyError):
        return False


def negative_controls(ledger, summaries, all_active):
    no_samples = np.zeros((100,0))
    identical = np.tile(np.arange(100.0)[:,None], (1,4))
    replay_rejections = []
    for values, keys in ((no_samples, []), (identical, ['s1','s2','s3','s4']), (identical, ['s1']*4)):
        try:
            replay_columns([f'gene{offset}' for offset in range(100)], values, keys)
            replay_rejections.append(False)
        except ValueError:
            replay_rejections.append(True)
    fixture = np.array([-3.,-2.,-2.,0.,np.nan,np.inf])[:,None]
    ranks, mask = rank_matrix(fixture)
    asset = next((row for row in all_active if asset_matches(row, ROOT/row['path'])), None)
    digest_rejected = bool(asset and not asset_matches(dict(asset, sha256='0'*64), ROOT/asset['path']))
    leakage = crossing_keys([{'subject_key':'p1','specimen_key':'s1','component_id':'bank'}],
                           [{'subject_key':'p1','specimen_key':'s1','component_id':'bank'}],
                           ('subject_key','specimen_key','component_id'))
    corrupt_summaries = [dict(row, baseline_count=int(row['baseline_count'])+1) for row in summaries[:1]] + summaries[1:]
    return {
        'negative_hash_control': (digest_rejected, 'same verified file with incorrect pinned digest is rejected by asset matcher'),
        'negative_flow_control': (bool(ledger and flow_check(ledger+[ledger[0]], summaries) and flow_check(ledger, corrupt_summaries)),
                                  'duplicated release row and changed baseline denominator are rejected by flow checker'),
        'negative_leakage_control': (len(leakage) == 3, f'crossing detector rejected: {leakage}'),
        'negative_empty_or_identical_replay_control': (all(replay_rejections), 'empty columns, identical rank vectors, and duplicate keys are rejected'),
        'negative_ties_nonfinite_replay_control': (np.array_equal(ranks[:,0], [1.,2.5,2.5,4.,np.nan,np.nan], equal_nan=True)
                                                   and np.array_equal(mask[:,0], [True,True,True,True,False,False]),
                                                   'average ties and finite negatives retained; NaN and infinity masked'),
    }


def main():
    pins=verified_files()
    assertions=[]
    errors=[]
    all_active=[row for row in read_csv(OUT/'raw_files_sha256.csv') if str(row.get('required','')).lower()=='true']
    ledger=read_csv(OUT/'sample_inclusion_exclusion.csv')
    summaries=read_csv(OUT/'cohort_summary.csv')
    for row in all_active:
        valid=asset_matches(row,ROOT/row['path'])
        assertions.append(dict(assertion='active_hash',asset=row['path'],status='pass' if valid else 'fail'))
        if not valid: errors.append(f'hash mismatch {row["path"]}')
    if len(all_active)!=len({row['path'] for row in all_active}):
        errors.append('duplicate active required asset path')
    e3_source=[r for r in ledger if r['gse']==E3]
    e3_error=0
    for file in (MATRIX,f'{E3}.idf.txt',f'{E3}.sdrf.txt'):
        active_path=f'data/raw/{E3}/{file}'
        status='pass' if file in pins and (path_row:=next((row for row in all_active if Path(row['path']).as_posix()==f'data/raw/{E3}/{file}'),None)) and path_row.get('status')=='verified' else 'fail'
        assertions.append(dict(assertion='E3_official_release_asset',asset=f'{E3}/{file}',status=status))
        if status!='pass':errors.append(f'missing official E3 asset {file}')
        if file == MATRIX and file in pins and len([r for r in e3_source if r['matrix_status']=='present'])!=181:
            e3_error+=1
    if any(row.get('status')!='verified' for row in all_active):
        failed=[f"{row['path']} ({row.get('status')}: {row.get('error','')})" for row in all_active if row.get('status')!='verified']
        assertions.append(dict(assertion='required_source_availability',asset='pinned_active_sources',status='blocked',details='; '.join(failed)))
        errors.append('one or more required active assets are unavailable/unverified')
    else:
        assertions.append(dict(assertion='required_source_availability',asset='pinned_active_sources',status='pass',details=f'{len(all_active)} required assets verified'))
    e3_counts={}
    try:
        api=api_records(pins)
        sdrf=sdrf_records(pins,api)
        individual=[row['Characteristics[individual]'] for row in sdrf]
        if len(individual)!=181 or len(set(individual))!=181: raise ValueError('E3 SDRF individual denominator not one-to-one')
        e3_counts=dict(samples=181,distinct_individuals=len(set(individual)),HIV_positive=sum(r.get('hiv status','').strip().lower()=='positive' for r in api.values()),
                       TB=sum(r.get('disease')=='tuberculosis' for r in api.values()),OD=sum(r.get('disease')=='no tuberculosis' for r in api.values()))
        pairs,basis=official_join(pins,api,sdrf)
        assertion=dict(assertion='E3_matrix_SDRF_join',asset=E3,status='pass',sample_n=len(pairs),join=basis,counts=e3_counts)
        if len(pairs)!=181: errors.append('E3 matrix sample count mismatch')
    except (ValueError,OSError,StopIteration) as exc:
        assertion=dict(assertion='E3_matrix_SDRF_join',asset=E3,status='blocked',details=str(exc),SDRF_and_API=e3_counts)
        errors.append(str(exc))
    assertions.append(assertion)
    if e3_error:
        errors.append('E3 sample ledger missing matrix join despite verified matrix asset')
    if assertion['status']!='pass':
        errors.append('E3 matrix-to-SDRF participant mapping is unresolved')
    counts_by_cohort={cohort:sum(row['gse']==cohort for row in ledger) for cohort in ROLES}
    missing_cohorts={cohort:n for cohort,n in counts_by_cohort.items() if n==0}
    if missing_cohorts:
        errors.append(f'sample flow missing cohorts: {missing_cohorts}')
    flow=flow_check(ledger,summaries)
    assertions.append(dict(assertion='sample_flow_partition',asset='all_cohorts',status='pass' if not flow else 'fail',details=';'.join(flow)))
    errors.extend(flow)
    history_rows=read_csv(OUT/'v1.0'/'sample_inclusion_exclusion.csv') if (OUT/'v1.0'/'sample_inclusion_exclusion.csv').exists() else []
    historical_e3=sum(row['gse']=='GSE79362' for row in history_rows)
    assertions.append(dict(assertion='historical_v1_evidence_preserved',asset='manifests/v1.0/sample_inclusion_exclusion.csv',status='pass' if historical_e3==355 else 'blocked',details=f'GSE79362 historical observations retained={historical_e3}; never an active v1.1 exit condition'))
    if historical_e3!=355: errors.append('historical v1.0 sample evidence missing or changed')
    identity=read_csv(OUT/'provenance_identity_audit.csv') if (OUT/'provenance_identity_audit.csv').exists() else []
    invalid=[row['cohort'] for row in identity if row.get('source_rule') not in {'confirmed_overlap','credible_unresolved','sourced_no_overlap','no_evidence_only'}]
    assertions.append(dict(assertion='provenance_identity_adjudication',asset='all_cohorts',status='pass' if len(identity)==len(ROLES) and not invalid else 'blocked',details=f'{len(identity)}/{len(ROLES)} cohorts; invalid={invalid}'))
    if len(identity)!=len(ROLES) or invalid: errors.append('provenance adjudication missing or invalid')
    uncertain=[row['cohort'] for row in identity if row.get('source_rule') in {'credible_unresolved','no_evidence_only'}]
    assertions.append(dict(assertion='independent_external_provenance',asset='external_comparisons',status='blocked' if uncertain else 'pass',details=f'credible unresolved/no-evidence-only cohorts: {uncertain}'))
    if uncertain: errors.append('external comparison independence cannot be asserted for unresolved/no-evidence-only source records')
    edges=read_csv(OUT/'provenance_edges.csv') if (OUT/'provenance_edges.csv').exists() else []
    unsupported=[(r['gse_left'],r['gse_right']) for r in edges if r.get('edge_status') in {'credible_unresolved','no_evidence_only'}]
    if unsupported: errors.append(f'LOCO/source-component claims blocked by unresolved/no-evidence-only identity edges: {unsupported}')
    split_rows=read_csv(OUT/'connected_component_splits.csv') if (OUT/'connected_component_splits.csv').exists() else []
    public_links=read_csv(OUT/'public_identity_links.csv') if (OUT/'public_identity_links.csv').exists() else []
    split=split_check(split_rows,ledger,public_links)
    assertions.append(dict(assertion='connected_source_splits',asset='all_cohorts',status='pass' if not split else 'blocked',details=';'.join(split)))
    errors.extend(split)
    signature_rows=read_csv(OUT/'benchmark_signature_registry.csv') if (OUT/'benchmark_signature_registry.csv').exists() else []
    unresolved_signatures=[row['signature'] for row in signature_rows if row.get('authority_status') in {'definition_unresolved','homolog_target_unresolved','source_unavailable'}]
    if len(signature_rows)!=5 or len(set(row['signature'] for row in signature_rows))!=5:
        unresolved_signatures.append('registry_incomplete')
    assertions.append(dict(assertion='authority_registry',asset='benchmark_signatures',status='blocked' if unresolved_signatures else 'pass',details=f'authority conflicts/open definitions: {unresolved_signatures}'))
    if unresolved_signatures: errors.append('one or more signature definitions or assay-specific targets remain unresolved')
    e2a=[row for row in ledger if row['gse']=='GSE39939']
    e2a_counts={'culture_confirmed':sum('culture confirmed' in row.get('diagnostic_confirmation','').lower() for row in e2a),
                'clinical_or_culture_negative_sensitivity':sum('clinical/culture-negative sensitivity-only' in row.get('diagnostic_confirmation','').lower() for row in e2a),
                'LTBI':sum(row['harmonized_group']=='LTBI' for row in e2a),'OD':sum(row['harmonized_group']=='OD' for row in e2a)}
    e2a_ok=e2a_counts=={'culture_confirmed':35,'clinical_or_culture_negative_sensitivity':44,'LTBI':14,'OD':64}
    assertions.append(dict(assertion='E2a_source_confirmed_reference_strata',asset='GSE39939',status='pass' if e2a_ok else 'blocked',details=json.dumps(e2a_counts)))
    if not e2a_ok: errors.append('E2a GEO diagnostic labels do not conserve paper 35/44/14/64 strata')
    replay=replay_check()
    assertions.append(dict(assertion='batch_replay',asset='all_ten',status='pass' if len(replay)==len(ROLES) and all(r['status']=='pass' for r in replay) else 'blocked',details=f'{sum(r["status"]=="pass" for r in replay)}/{len(ROLES)} passed'))
    if len(replay)!=len(ROLES) or any(r['status']!='pass' for r in replay):errors.append('non-vacuous replay incomplete')
    array_annotation_verified=all(f'{platform}.annot.gz' in pins for platform in ('GPL6947','GPL10558','GPL4133')) and 'hgnc_complete_set_2025-12-02.tsv' in pins
    rna_annotation_verified=any(name in pins for name in ('ensembl_release_86_gene_map.tsv','ensembl_release_95_gene_map.tsv'))
    universe_verified=array_annotation_verified and rna_annotation_verified
    assertions.append(dict(assertion='annotation_only_universe',asset='identifier_mapping',status='pass' if universe_verified else 'blocked',details='Pinned platform and Ensembl annotation maps plus dated HGNC inputs, independent of measured values' if universe_verified else 'GEO array annotations and HGNC are pinned, but independent Ensembl release-matched gene maps for the filtered RNA-seq workbooks/Turner matrix are not; observed matrix rows cannot freeze this universe'))
    if not universe_verified: errors.append('annotation-only RNA feature universe is not independently enumerated or frozen')
    for name,(success,details) in negative_controls(ledger,summaries,all_active).items():
        assertions.append(dict(assertion=name,asset='synthetic_nonstudy_fixture',status='pass' if success else 'fail',details=details))
        if not success: errors.append(f'negative control failed: {name}')
    result=dict(status='blocked' if errors else 'evidence_checks_complete', assertions=assertions,
                error_count=len(errors),errors=errors,gate_decision='not issued; reviewer HOLD remains authoritative',modeling='HOLD')
    path=OUT/'gate1_assertions.json';path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    write_csv('gate1_assertions.csv',['assertion','asset','status','details'],[
        dict(assertion=r['assertion'],asset=r['asset'],status=r['status'],details=r.get('details',r.get('join',''))) for r in assertions])
    print(json.dumps(result,indent=2,ensure_ascii=False))
    return 2 if errors else 0


if __name__=='__main__':
    raise SystemExit(main())
