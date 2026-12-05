"""Red-band science cutouts, depth-selected within evenly spaced portions of each interval."""
from common import RECEIPTS,targets
from images import download
import pandas as pd,numpy as np,time
t=targets[1];d=pd.read_csv(RECEIPTS/'irsa_0738.csv');d['mjd']=d.obsjd-2400000.5
d=d[(d.field==310)&(d.filtercode=='zr')&(d.infobits==0)&(d.maglimit>=19.3)&(d.seeing<3.1)].copy()
d['night']=d.mjd.astype(int);d=d.sort_values('maglimit',ascending=False).drop_duplicates('night').sort_values('mjd')
rows=[]
for phase,lo,hi in [('overlap',58357,58535),('repeat',60200,60800),('ref',59100,59800)]:
    sub=d[d.mjd.between(lo,hi)]
    for bins in np.array_split(sub.index,min(12,len(sub))):
        x=sub.loc[bins].nlargest(1,'maglimit').iloc[0];fid=str(int(x.filefracday))
        url=f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fid[:4]}/{fid[4:8]}/{fid[8:]}/ztf_{fid}_{int(x.field):06d}_zr_c{int(x.ccdid):02d}_o_q{int(x.qid)}_sciimg.fits?center={t.ra},{t.dec}&size=124arcsec&gzip=false'
        rows.append(dict(t=t.name,phase=phase,band='zr',mjd=x.mjd,kind='sci',fid=fid,seeing=x.seeing,url=url))
path=RECEIPTS/'frames_ztf_red_0738.csv';results=[]
for item in rows:
    r=download(item)
    if r['status']!='ok':
        time.sleep(9);r=download(item)
    results.append(r);pd.DataFrame(results).to_csv(path,index=False)
    print(item['phase'],item['fid'],r['status'][:40],flush=True);time.sleep(2)
