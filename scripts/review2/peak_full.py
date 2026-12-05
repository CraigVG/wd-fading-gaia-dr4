"""All orange exposures around the independently selected Gaia maximum, same dates two years later."""
from common import targets,RECEIPTS
from images import download
from concurrent.futures import ThreadPoolExecutor
from astropy.time import Time
import requests,pandas as pd,numpy as np
t=targets[2];peak=pd.read_csv(RECEIPTS/'clean_transits_0514.csv').query('event').nlargest(1,'diff').mjd.iloc[0]
records=[]
for phase,center in [('gaia_peak',peak),('reference',peak+730.5)]:
    start,stop=Time([center-90,center+90],format='mjd').isot
    resp=requests.get('https://catch-api.astro.umd.edu/fixed',params={'ra':t.ra,'dec':t.dec,'start_date':start[:10],'stop_date':stop[:10],'radius':0},timeout=60);resp.raise_for_status()
    for q in resp.json()['data']:
        if q['source'] in ['atlas_haleakela','atlas_mauna_loa'] and q['filter'] in ['o','c'] and q['maglimit']>=18.4:
            records.append(dict(t=t.name,phase=phase,survey=q['source']+'_deep_'+q['filter'],band=q['filter'],mjd=q['mjd_start'],kind='sci',fid=q['product_id'].split(':')[-1].split('.')[0],seeing=np.nan,url=q['cutout_url']))
for label,g in pd.DataFrame(records).groupby('survey'):
    if g.phase.nunique()!=2:continue
    with ThreadPoolExecutor(4) as pool:rows=list(pool.map(download,g.to_dict('records')))
    df=pd.DataFrame(rows);df.to_csv(RECEIPTS/f'frames_{label}_0514.csv',index=False);print(label,df.query("status=='ok'").groupby('phase').size().to_dict(),flush=True)
