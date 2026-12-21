"""Verify regenerated annotation bytes before measuring outcome-free assay coverage."""
import json

import numpy as np
import phase1c_matrix as matrix_io
from phase1c_encoder import MINIMUM_VALID
from phase1d_common import ACCESSIONS, ANCHOR, OUT, PLAT, UNIVERSE_SHA, dump, sha, write

PANEL = ('GBP5','DUSP3','KLF2')


def main():
    frozen=OUT/'frozen_annotation_universe.csv'
    anchor=ANCHOR/frozen.name
    metadata=json.loads((OUT/'annotation_universe.json').read_text(encoding='utf-8'))
    identical=frozen.read_bytes()==anchor.read_bytes() and sha(frozen)==sha(anchor)==UNIVERSE_SHA
    dump(OUT/'annotation_anchor_equality.json',dict(identical=identical,sha256=sha(frozen),
         anchor='manifests/v1.2/frozen_annotation_universe.csv',regenerated='manifests/v1.3/frozen_annotation_universe.csv'))
    if not identical or metadata['size']!=16829 or not all(metadata['verified_inputs'].values()) or not metadata['matrix_guard'] or not metadata['label_guard']:
        return 2
    matrix_io.OUT=OUT
    maps,universe=matrix_io.load_map()
    support={platform:{gene for gene,_ in targets.values() if gene} for platform,targets in maps.items()}
    indices=tuple(universe.index(gene) for gene in PANEL)
    sizes, samples, assay_ids, panel_mask=[],[],[],[]
    for accession in ACCESSIONS:
        identifiers,columns,values=matrix_io.matrix(accession)
        if len(set(columns))!=len(columns):
            raise ValueError(f'{accession}: duplicate matrix columns')
        encoder=matrix_io.prepare(accession,identifiers,maps,universe)
        mapped=np.array([bool(group) for group in encoder.groups])
        finite=np.zeros(len(universe),dtype=bool)
        nonfinite=zero_cells=0
        for column_index,column in enumerate(columns):
            vector,mask=encoder.encode(values[:,column_index],ranks=False)
            present=int(mask.sum())
            zeros=int(np.count_nonzero(mask & (vector==0)))
            nonfinite+=int(np.count_nonzero(mapped & ~mask))
            zero_cells+=zeros
            finite |= mask
            samples.append(dict(gse=accession,matrix_key=column,valid_features=present,valid_zero=zeros,
                                enough_valid=present/len(universe)>=MINIMUM_VALID))
            panel_mask.append(dict(gse=accession,matrix_key=column,**{gene:bool(mask[idx]) for gene,idx in zip(PANEL,indices)}))
        fraction=int(finite.sum())/len(universe)
        sizes.append(dict(gse=accession,platform=PLAT[accession],status='measured',raw_rows=len(identifiers),
                         matrix_columns=len(columns),universe_n=len(universe),
                         annotation_supported=len(support[PLAT[accession]].intersection(universe)),
                         present_mapped_rows=int(mapped.sum()),missing_universe_rows=int((~mapped).sum()),
                         finite_any_gene_n=int(finite.sum()),measured_fraction=fraction,
                         present_but_nonfinite_cells=nonfinite,valid_zero_cells=zero_cells,total_universe_cells=len(universe)*len(columns),
                         finite_negative_raw_cells=int(np.count_nonzero(np.isfinite(values)&(values<0))),low_coverage=fraction<MINIMUM_VALID))
        assay_ids.extend(dict(gse=accession,identifier=identifier) for identifier in identifiers)
        print(accession,len(columns),fraction,flush=True)
    write('platform_universe_coverage.csv',sizes)
    write('sample_universe_coverage.csv',samples)
    write('assay_row_ids.csv',assay_ids)
    write('sweeney3_sample_gene_availability.csv',panel_mask)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
