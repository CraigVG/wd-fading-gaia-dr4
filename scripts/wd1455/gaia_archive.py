"""Retrieve narrow DR4 archive extracts for an independent transit and scan-angle test."""
from pathlib import Path
import io
import zipfile
import duckdb
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / 'data' / 'wd1455'
DATA = ROOT / 'data' / 'inputs'
SID = 1188363918331170048
RA, DEC = 223.920379, 17.897761
CDN = 'https://cdn.gea.esac.esa.int/Gaia/gdr4/'
COEFFICIENTS = 'https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-coefficients-for-photometric-error-renormalization.zip'


def urls(product, filename):
    if filename:
        index = (DATA / filename).read_text()
    else:
        response = requests.get(CDN + product + '/_data_file_sizes.txt', timeout=40)
        response.raise_for_status()
        index = response.text
    paths = [line.split()[0].removeprefix('./') for line in index.splitlines() if line.startswith('./')]
    # Hierarchical base-4 pixel label, per ESA bulk archive indexing.
    hp = SID >> 35
    label = f'{hp >> 24:X}' + ''.join(str((hp >> shift) & 3) for shift in range(22, -1, -2))
    return [CDN + product + '/' + p for p in paths if label.startswith(p.split('/')[1].split('=')[1])]


def fetch():
    con = duckdb.connect()
    con.execute('LOAD httpfs')
    gs = urls('GaiaSource', 'gaia_source_index.txt')
    c = np.cos(np.deg2rad(DEC))
    sky = con.execute(f"""
        SELECT source_id,ra,dec,phot_g_mean_mag AS g,bp_rp AS color,ruwe,
               ipd_frac_multi_peak,ipd_frac_odd_win,ipd_gof_harmonic_amplitude,
               unreliable_g_photometry,phot_variable_best_class,
               3600*sqrt(((ra-{RA})*{c})^2+(dec-{DEC})^2) AS arcsec
        FROM read_parquet(?) WHERE abs(ra-{RA})<0.65 AND abs(dec-{DEC})<0.60
        ORDER BY arcsec""", [gs]).df()
    core = sky[((sky.arcsec < 350) & sky.g.between(16,18)) | (sky.source_id == SID)]
    blue = sky[(sky.arcsec < 1800) & sky.g.between(16.8,18.1) & sky.color.between(-0.24,0.46)].head(16)
    # Additional local timing references for independently estimating orientations.
    field = sky[(sky.arcsec < 700) & sky.g.between(16.8,18.1)].head(25)
    sample = pd.concat([core, blue, field]).drop_duplicates('source_id').sort_values('arcsec')
    sample.to_csv(HERE/'field_sources.csv', index=False)
    sky[sky.arcsec < 30].to_csv(HERE/'nearby.csv', index=False)
    ids = ','.join(map(str, sample.source_id))
    # The catalog sample and the epoch table happen to share this region prefix.
    ep = con.execute(f'SELECT * FROM read_parquet(?) WHERE source_id IN ({ids}) ORDER BY source_id,g_obs_time',
                     [urls('Photometry/EpochPhotometry','epoch_phot_index.txt')]).df()
    assert set(ep.source_id) == set(sample.source_id), 'Source outside epoch region or missing photometry'
    ep.to_parquet(HERE/'field_epochs.parquet', index=False)
    v = con.execute('SELECT * FROM read_parquet(?) WHERE source_id=?',
                    [urls('Variability/VariEpochFlags','vari_epoch_flags_index.txt'),SID]).df()
    v.to_parquet(HERE/'vari_flags.parquet',index=False)
    spu = con.execute('SELECT * FROM read_parquet(?) WHERE source_id=?',
                      [urls('SpuriousSignal',None),SID]).df()
    spu.to_csv(HERE/'spurious_signal.csv',index=False)
    r = requests.get(COEFFICIENTS,timeout=30)
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        tables = []
        for band, product in [('g','Gfov'),('bp','Bp'),('rp','Rp')]:
            f = next(n for n in z.namelist() if n.endswith('/AdditionalErrors'+product+'.csv'))
            t = pd.read_csv(z.open(f)).iloc[:,:2]
            t.columns = ['mag','flux_error']
            tables.append(t.assign(band=band))
        pd.concat(tables).to_csv(HERE/'error_coefficients.csv',index=False)
    print(len(sample),'sources',len(ep),'transits',len(v),'flag rows',len(spu),'scan diagnostics')


if __name__ == '__main__':
    fetch()
