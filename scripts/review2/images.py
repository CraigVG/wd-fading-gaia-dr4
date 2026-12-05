"""Request exposure cutouts with no target-flux cut. Preserve IDs and unsuccessful requests."""
from common import DATA, RECEIPTS, targets
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from astropy.io import fits
import io, gzip, requests, pandas as pd, numpy as np
cache=RECEIPTS/'pixels'
cache.mkdir(exist_ok=True)
cases={'0558': [('late25','zr',60930,61000),('early26','zr',61000,61130),('ref','zr',58400,60100)],
       '0738':[('overlap','zg',58357,58535),('repeat','zg',60200,60800),('ref','zg',59100,59800)],
       '0514':[('tail','zg',58190,58210),('ref','zg',59000,59800)]}
def ztf(t):
    d=pd.read_csv(RECEIPTS/f'irsa_{t.name}.csv');d['mjd']=d.obsjd-2400000.5
    for phase,band,lo,hi in cases[t.name]:
        sub=d[(d.field=={'0558':306,'0738':310,'0514':703}[t.name])&(d.filtercode==band)&d.mjd.between(lo,hi)&(d.infobits==0)&(d.seeing<3.5)&(d.maglimit>19.1)].copy()
        sub=sub.sort_values('maglimit',ascending=False).drop_duplicates('filefracday')
        sub['night']=sub.mjd.astype(int); sub=sub.drop_duplicates('night').sort_values('mjd')
        for i in np.linspace(0,len(sub)-1,min(24,len(sub))).astype(int):
            row=sub.iloc[i]; fid=str(int(row.filefracday))
            base=f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fid[:4]}/{fid[4:8]}/{fid[8:]}/ztf_{fid}_{int(row.field):06d}_{band}_c{int(row.ccdid):02d}_o_q{int(row.qid)}_'
            for kind,product in [('sci','sciimg.fits'),('diff','scimrefdiffimg.fits.fz')]:
                yield dict(t=t.name,phase=phase,band=band,mjd=row.mjd,kind=kind,fid=fid,seeing=row.seeing,url=base+product+f'?center={t.ra},{t.dec}&size=124arcsec&gzip=false')
def atlas(t):
    field=pd.read_csv(DATA/'atlas_S15_WDJ0514_frames.csv').query("source=='wd'").set_index('product_id')
    for role,start,stop in [('event','2017-01-20','2018-04-01'),('reference','2018-10-01','2019-04-01')]:
        r=requests.get('https://catch-api.astro.umd.edu/fixed',params={'ra':t.ra,'dec':t.dec,'start_date':start,'stop_date':stop,'radius':0},timeout=60)
        r.raise_for_status()
        for row in r.json()['data']:
            if row['product_id'] in field.index and field.loc[row['product_id'],'role']==role:
                yield dict(t=t.name,phase=role,band='o',mjd=row['mjd_start'],kind='sci',fid=row['product_id'].split(':')[-1].split('.')[0],seeing=1.862*field.loc[row['product_id'],'fwhm'],url=row['cutout_url'])
def download(row):
    p=cache/f"{row['t']}_{row['fid']}_{row['kind']}.fits.gz"
    if p.exists():return dict(**row,file=p.name,status='ok')
    for k in range(2):
        try:
            r=requests.get(row['url'],timeout=45);r.raise_for_status()
            with fits.open(io.BytesIO(r.content)) as hd:
                h=next(h for h in hd if h.data is not None and h.data.ndim==2)
                # Save small native cutouts. CATCH supplies larger images.
                fits.PrimaryHDU(h.data,h.header).writeto(p,overwrite=True)
            return dict(**row,file=p.name,status='ok')
        except Exception as e: msg=str(e)[:400]
    return dict(**row,file='',status=msg)
if __name__=='__main__':
    for t in targets:
        for survey,jobs in [('ztf',list(ztf(t)))]+([('atlas',list(atlas(t)))] if t.name=='0514' else []):
            with ThreadPoolExecutor(6) as pool: results=list(pool.map(download,jobs))
            pd.DataFrame(results).to_csv(RECEIPTS/f'frames_{survey}_{t.name}.csv',index=False)
            print(t.name,survey,len(jobs),sum(x['status']=='ok' for x in results),flush=True)
