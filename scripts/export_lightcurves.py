"""Export the bundled archive extracts as readable per-source CSVs (no new analysis)."""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
inputs = ROOT / 'data/inputs'
output = ROOT / 'data/lightcurves'
output.mkdir(exist_ok=True)
sources = {'0558': 2992629136205665152, '0738': 5715469077082604032,
           '0514': 207188917421015808, '0646': 5266565932888683904,
           '0954': 5411745104625657344, '1455': 1188363918331170048}
for name, sid in sources.items():
    folder = inputs if name == '1455' else inputs / 'expand'
    d = pd.read_parquet(folder / 'gaia_lc' / f'{sid}.parquet')
    # Export the scalar photometry; array-valued flags remain intact in parquet.
    keep = [c for c in d.columns if c in ('source_id','transit_id','transit_proc_flags','transit_acq_flags') or
            c.startswith(('g_', 'bp_', 'rp_')) and not any(hasattr(v, '__len__') for v in d[c].dropna().head())]
    d[keep].to_csv(output / f'gaia_{name}.csv', index=False)
    path = (folder / 'ztf_lc' / f'{sid}.json') if name == '1455' else ROOT / f'data/review2/snad_{name}.json'
    if not path.exists():
        continue
    rows = []
    for oid, obj in json.loads(path.read_text()).items():
        meta = obj['meta']
        for epoch in obj['lc']:
            rows.append(dict(oid=oid, field=meta['fieldid'], band=meta['filter'], rcid=meta['rcid'], **epoch))
    pd.DataFrame(rows).to_csv(output / f'ztf_{name}.csv', index=False)
