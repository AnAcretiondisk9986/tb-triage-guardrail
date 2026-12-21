"""Pure single-sample representation; reads no files or labels."""
from dataclasses import dataclass
from collections import defaultdict
from functools import cached_property
import warnings

import numpy as np
from scipy.stats import rankdata

MINIMUM_VALID = 0.8


@dataclass(frozen=True)
class Encoder:
    groups: tuple
    input_size: int
    counts: bool = False

    @cached_property
    def groups_by_width(self):
        grouped = defaultdict(list)
        for index, probes in enumerate(self.groups):
            if probes:
                grouped[len(probes)].append((index, probes))
        return tuple((np.array([i for i,_ in items]), np.array([p for _,p in items]))
                     for _,items in sorted(grouped.items()))

    @classmethod
    def prepare(cls, identifiers, maps, universe, *, ensembl=False, counts=False):
        if len(set(identifiers))!=len(identifiers) or not universe or sorted(set(universe))!=list(universe):
            raise ValueError('Duplicate assay rows, or empty/noncanonical feature universe')
        positions = {gene:index for index,gene in enumerate(universe)}
        groups = [[] for _ in universe]
        for index,key in enumerate(identifiers):
            if ensembl:
                stable = key.partition('.')[0]
                target, version = maps.get(stable, ('',''))
                if '.' in key and key != version:
                    continue
            else:
                target = maps.get(key, ('',''))[0]
            if target in positions:
                groups[positions[target]].append(index)
        return cls(tuple(tuple(group) for group in groups),len(identifiers),counts)

    def encode(self, one_column, *, ranks=True):
        values = np.asarray(one_column,dtype=np.float64)
        if values.shape != (self.input_size,):
            raise ValueError('Encoder accepts exactly one sample column')
        if self.counts:
            if np.any(values[np.isfinite(values)]<0):
                raise ValueError('Raw count branch rejects negative values')
            # Library total is within this column, before row filtering.
            total = np.nansum(np.where(np.isfinite(values),values,np.nan))
            if total>0:
                values = values * (1e6/total)
        result = np.full(len(self.groups),np.nan,dtype=np.float64)
        for destination, indices in self.groups_by_width:
            raw = values[indices]
            finite_values = np.where(np.isfinite(raw), raw, np.nan)
            if indices.shape[1] == 1:
                result[destination] = finite_values[:, 0]
            else:
                with warnings.catch_warnings():
                    warnings.filterwarnings('ignore', 'All-NaN slice encountered')
                    result[destination] = np.nanmedian(finite_values, axis=1)
        mask = np.isfinite(result)
        if ranks and mask.any():
            result[mask] = rankdata(result[mask],method='average')
        return result, mask
