"""Matrix access for QA only; no clinical ledger or signature registry imports."""
import csv
import gzip
from collections import defaultdict

import numpy as np
import pandas as pd
from openpyxl import load_workbook

from audit_common import RNA_FILES, normalize_id
from phase1c_common import E3, OUT, PLAT, RAW, rows
from phase1c_encoder import Encoder


def load_map():
    maps = defaultdict(dict)
    for row in rows(OUT/'annotation_targets.csv'):
        maps[row['platform']][row['identifier']] = (row['symbol'],row['basis_or_release_id'])
    universe = tuple(row['symbol'] for row in rows(OUT/'frozen_annotation_universe.csv'))
    return maps,universe


def matrix(acc):
    if acc == E3:
        df = pd.read_csv(RAW/acc/'ProcessedDataMatrix_counts.txt',sep='\t',index_col=0)
        return df.index.astype(str).tolist(), list(df), df.to_numpy(dtype=np.float64)
    path = RAW/f'{acc}_series_matrix.txt.gz'
    if acc in RNA_FILES:
        # Exact technical title join; no characteristic, label, or score fields used.
        with gzip.open(path,'rt',encoding='utf-8',newline='') as source:
            selected = {}
            for line in source:
                if line.startswith(('!Sample_title\t', '!Sample_geo_accession\t')):
                    record=next(csv.reader([line],delimiter='\t'))
                    selected[record[0]]=record[1:]
                if line.strip()=='!series_matrix_table_begin':
                    break
        title_gsm = {title.casefold():key for title,key in zip(selected['!Sample_title'],selected['!Sample_geo_accession'],strict=True)}
        if len(title_gsm)!=len(selected['!Sample_title']):
            raise ValueError('Ambiguous RNA title alias')
        book = load_workbook(RAW/RNA_FILES[acc],read_only=True,data_only=True)
        try:
            entries=book.active.values
            header=next(entries)
            columns=[normalize_id(title) for title in header[3:]]
            if {title_gsm[title.casefold()] for title in columns} != set(title_gsm.values()):
                raise ValueError('RNA assay-to-GSM title join does not conserve samples')
            records=list(entries)
            return ([normalize_id(entry[0]) for entry in records],columns,
                    np.array([entry[3:] for entry in records],dtype=np.float64))
        finally:
            book.close()
    with gzip.open(path,'rt',encoding='utf-8',newline='') as source:
        for line in source:
            if line.strip()=='!series_matrix_table_begin':
                break
        header=next(csv.reader([source.readline()],delimiter='\t'))
        if not header or header[0]!='ID_REF' or len(set(header))!=len(header):
            raise ValueError('Malformed GEO matrix columns')
        df=pd.read_csv(source,sep='\t',names=header,index_col='ID_REF',comment='!',dtype={'ID_REF':str})
    return df.index.tolist(),list(df),df.to_numpy(dtype=np.float64)


def prepare(acc, identifiers, maps, universe):
    platform=PLAT[acc]
    return Encoder.prepare(identifiers,maps[platform],universe,ensembl=platform.startswith('Ensembl'),counts=acc==E3)
