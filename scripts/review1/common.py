from pathlib import Path
import io
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'data' / 'review1'
FIGURES = ROOT / 'figures' / 'review1'
DATA = ROOT / 'data' / 'inputs'
# J2016.0 positions, proper motions (mas/yr), and predeclared Gaia MJD windows (inclusive dates).
TARGETS = {
    '0646': (5266565932888683904, 101.644102, -71.131086, -12.388, -12.791, 57724, 57876, '191361_1781'),
    '0954': (5411745104625657344, 148.694838, -45.676872, 7.710, 12.014, 58319, 58675, '168244_18209'),
    '1513': (1211746751082986880, 228.357996, 18.674350, 0.383, 39.727, 57763, 57815, '67141_581'),
}

def sql(query):
    r = requests.get('https://datalab.noirlab.edu/query/query',
        params={'sql':query,'ofmt':'csv','async':'False'},
        headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'},timeout=60)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))
