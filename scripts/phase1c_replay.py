"""Run single-column encoder QA independently of the clinical ledger."""
import random
import sys
from pathlib import Path

import numpy as np

from phase1c_common import ACCESSIONS, HISTORY, OUT, write
from phase1c_matrix import load_map, matrix, prepare


def differs(left, right):
    return not (np.array_equal(left[1],right[1]) and np.array_equal(left[0],right[0],equal_nan=True))


def replay(acc, maps, universe):
    identifiers, columns, values = matrix(acc)
    encoder = prepare(acc, identifiers, maps, universe)
    if len(set(columns))!=len(columns):
        raise ValueError('duplicate assay column key')
    order = random.Random(424).sample(range(len(columns)),len(columns))
    picked, distinct = [], set()
    for candidate in order:
        vector, mask = encoder.encode(values[:,candidate])
        if mask.sum()<100 or np.unique(vector[mask]).size<2:
            continue
        fingerprint=(mask.tobytes(),vector[mask].tobytes())
        if fingerprint not in distinct:
            picked.append(candidate)
            distinct.add(fingerprint)
        if len(picked)==4:
            break
    if len(picked)<4:
        raise ValueError('four distinct nonconstant sample encodings required')
    target, second, third, fourth = picked
    reference = encoder.encode(values[:,target].copy())
    value_reference = encoder.encode(values[:,target].copy(),ranks=False)
    batches=((target,second,third),(fourth,target,third),(third,second,target))
    ranked_ok = value_ok = True
    max_diff = 0.0
    for batch in batches:
        samples = values[:,batch].copy()
        index=batch.index(target)
        encoded=tuple(encoder.encode(samples[:,col]) for col in range(samples.shape[1]))
        value_encoded=tuple(encoder.encode(samples[:,col],ranks=False) for col in range(samples.shape[1]))
        ranked_ok &= not differs(reference,encoded[index])
        value_ok &= not differs(value_reference,value_encoded[index])
        common=reference[1] & encoded[index][1]
        max_diff=max(max_diff,float(np.max(np.abs(reference[0][common]-encoded[index][0][common]))))
    return dict(gse=acc,sample_key=columns[target],dimension=len(universe),finite_n=int(reference[1].sum()),
                missing_n=int((~reference[1]).sum()),batch_n=len(batches),mask_exact=ranked_ok,value_exact=value_ok,
                valid_zero=int(np.count_nonzero(value_reference[1] & (value_reference[0]==0))),
                max_abs_diff=max_diff,status='pass' if ranked_ok and value_ok and max_diff==0 else 'fail')


def main():
    allowed={OUT/name for name in ('annotation_targets.csv','frozen_annotation_universe.csv',
                                    'encoding_replay.csv','encoding_replay.csv.part')}

    def guard(event, args):
        if event=='open' and not isinstance(args[0],int):
            path=Path(args[0]).resolve()
            if path.is_relative_to(HISTORY) and path not in allowed:
                raise PermissionError(f'Replay cannot access manifest {path.name}')

    sys.addaudithook(guard)
    for name in ('sample_inclusion_exclusion.csv','benchmark_signature_registry.csv'):
        try:
            (OUT/name).read_bytes()
        except PermissionError:
            continue
        raise AssertionError(f'Replay guard allowed {name}')
    maps, universe = load_map()
    results=[]
    for acc in ACCESSIONS:
        try:
            result=replay(acc,maps,universe)
        except (OSError,ValueError,KeyError) as exc:
            result=dict(gse=acc,status='fail',detail=str(exc))
        result['manifest_access_guard']=True
        print(result,flush=True)
        results.append(result)
    write('encoding_replay.csv',results)
    return 0 if all(row['status']=='pass' for row in results) else 2


if __name__=='__main__':
    raise SystemExit(main())
