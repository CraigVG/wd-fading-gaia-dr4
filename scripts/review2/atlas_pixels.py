"""Additional ATLAS epoch cutouts at the two southern stars. Same camera and filter per stack."""
from common import RECEIPTS,targets
from images import download
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,numpy as np,requests
sets={'0558':{'gaia':('2016-07-01','2017-01-31'),'ref':('2021-10-01','2022-03-31'),'late25':('2025-09-01','2025-12-05'),'fall26':('2026-09-01','2026-12-05')},
      '0738':{'gaia':('2018-09-01','2019-02-20'),'ref':('2021-10-01','2022-03-31'),'repeat':('2023-10-01','2024-04-30')}}
for t in targets[:2]:
    frames=[]
    for phase,(start,end) in sets[t.name].items():
        r=requests.get('https://catch-api.astro.umd.edu/fixed',params={'ra':t.ra,'dec':t.dec,'start_date':start,'stop_date':end,'radius':0},timeout=60);r.raise_for_status()
        frames.extend(dict(phase=phase,**x) for x in r.json()['data'] if str(x['source']).startswith('atlas_'))
    d=pd.DataFrame(frames);n=d.groupby(['source','filter','phase']).size().unstack().fillna(0)
    print(t.name,n.to_string(),flush=True)
    pairs=list(n[n.min(axis=1)>0].sort_values('ref',ascending=False).index[:2])
    for phase in n.columns.difference(['ref']):
        overlap=n[['ref',phase]].min(axis=1).sort_values(ascending=False)
        pairs.extend(overlap[overlap>0].head(1).index)
    for source,band in dict.fromkeys(pairs):
        if (RECEIPTS/f'frames_{source}_{band}_{t.name}.csv').exists(): continue
        group=d[(d.source==source)&(d['filter']==band)&(d.maglimit>=18)].copy(); rows=[]
        for phase,sub in group.groupby('phase'):
            sub=sub.sort_values('mjd_start')
            for i in np.linspace(0,len(sub)-1,min(80,len(sub))).astype(int):
                x=sub.iloc[i];fid=x.product_id.split(':')[-1].split('.')[0]
                rows.append(dict(t=t.name,phase='reference' if phase=='ref' else phase,band=band,mjd=x.mjd_start,kind='sci',fid=fid,seeing=np.nan,url=x.cutout_url))
        survey=source+'_'+band
        with ThreadPoolExecutor(4) as pool:res=list(pool.map(download,rows))
        pd.DataFrame(res).to_csv(RECEIPTS/f'frames_{survey}_{t.name}.csv',index=False)
        print(t.name,survey,len(rows),sum(x['status']=='ok' for x in res),flush=True)
