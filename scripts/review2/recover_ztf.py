from common import RECEIPTS,targets,DATA
from images import download
import requests,pandas as pd,numpy as np,json,time
from concurrent.futures import ThreadPoolExecutor
def lightcurves(t):
    r=requests.get('https://db.ztf.snad.space/api/v3/data/latest/circle/full/json',params={'ra':t.ra,'dec':t.dec,'radius_arcsec':2.3},timeout=45)
    r.raise_for_status(); (RECEIPTS/f'snad_{t.name}.json').write_text(r.text)
def raw(t):
    p=RECEIPTS/f'frames_ztf_{t.name}.csv';d=pd.read_csv(p)
    for (phase,kind),sub in d.groupby(['phase','kind']):
        # Try balanced, smaller sets across nights. A 503 is acquisition failure.
        missing=sub[sub.status!='ok']
        n=min(len(missing),max(0,10-sum(sub.status=='ok')))
        for i in np.linspace(0,len(missing)-1,n).astype(int):
            row=missing.iloc[i]; idx=row.name
            item=row.drop(['file','status']).to_dict()
            item['url']=item['url'].split('?')[0]+f'?center={t.ra:.6f},{t.dec:.6f}&size=100arcsec'
            res=download(item)
            if res['status']=='ok':
                for k in ['file','status','url']:d.loc[idx,k]=res[k]
        d.to_csv(p,index=False)
        print(t.name,phase,kind,sum(d.loc[sub.index].status=='ok'),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(lightcurves,targets))
    with ThreadPoolExecutor(3) as pool:list(pool.map(raw,targets))
