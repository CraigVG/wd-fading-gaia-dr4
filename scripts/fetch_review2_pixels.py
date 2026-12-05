"""Fetch the exact successful cutouts in the saved review manifests.

No photometry, no fresh sample selection. Failed downloads remain failures.
"""
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / 'review2'))
from common import RECEIPTS
from images import download

if __name__ == '__main__':
    seen = set()
    for path in sorted(RECEIPTS.glob('frames_*.csv')):
        for row in pd.read_csv(path, dtype={'fid': str}).to_dict('records'):
            if row['status'] != 'ok' or row['file'] in seen:
                continue
            seen.add(row['file'])
            result = download({k: v for k, v in row.items() if k not in {'status','file'}})
            if result['status'] != 'ok':
                raise RuntimeError(f"Could not restore {row['file']}")
            if result['file'] != row['file']:
                raise RuntimeError(f"Filename mismatch: {row['file']} vs {result['file']}")
