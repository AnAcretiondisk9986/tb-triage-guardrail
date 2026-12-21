"""Revalidate raw evidence, history, and direct decision attribution."""
from phase1e_common import ANCHOR, LOG, OUT, UNIVERSE_SHA, V13, dump, historical_checks, project_file, rows, sha, write
from phase1e_exceptions import authority_snapshot, validate_authority, decision_pins


def main():
    archive = historical_checks()
    write('historical_hash_audit.csv',archive)
    source = rows(V13/'raw_files_sha256.csv')
    bad = []
    for row in source:
        if row['status']=='verified':
            path = project_file(row['path'])
            if not path.is_file() or path.stat().st_size != int(row['bytes']) or sha(path) != row['sha256']:
                row.update(status='hash_error',required='True',error='Phase 1D pinned asset no longer matches')
        if row['required']=='True' and row['status']!='verified':
            bad.append(row['path'])
    write('raw_files_sha256.csv', source)
    write('scope_evidence_sha256.csv',rows(V13/'scope_evidence_sha256.csv'))
    (OUT/'annotation_pins.json').write_bytes((V13/'annotation_pins.json').read_bytes())
    snapshot = authority_snapshot()
    try:
        validate_authority(snapshot)
    except ValueError as exc:
        bad.append(str(exc))
    write('decisions_and_protocol_sha256.csv',decision_pins(snapshot))
    result = dict(verified_assets=sum(row['status']=='verified' for row in source), errors=bad,
                  historical_files=len(archive), historical_unchanged=bool(archive) and all(row['observed']==row['sha256'] for row in archive),
                  universe_anchor_sha256=sha(ANCHOR/'frozen_annotation_universe.csv'))
    dump(LOG/'01_sources_summary.json',result)
    print(result)
    return 0 if not bad and result['historical_unchanged'] and result['universe_anchor_sha256']==UNIVERSE_SHA else 2


if __name__=='__main__':
    raise SystemExit(main())
