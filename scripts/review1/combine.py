"""Merge independent per-target reduction tables while preserving target labels."""
import pandas as pd
from common import OUT,TARGETS
for key in ['differences','comparison_stars','pair_failures']:
    paths=[OUT/f'{key}_{n}.csv' for n in TARGETS]
    tables=[pd.read_csv(p,dtype={'target':str}) for p in paths if p.exists()]
    pd.concat(tables,ignore_index=True).to_csv(OUT/f'{key}.csv',index=False)
