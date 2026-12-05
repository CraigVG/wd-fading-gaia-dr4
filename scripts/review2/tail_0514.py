"""Both clean g exposures on 2018-03-29 versus same-calendar-month comparison nights."""
from common import RECEIPTS,targets
from images import download
from astropy.time import Time
import pandas as pd,numpy as np,time
t=targets[2];d=pd.read_csv(RECEIPTS/'irsa_0514.csv')
d=d[(d.field==703)&(d.filtercode=='zg')&(d.infobits==0)&(d.seeing<3.5)&(d.maglimit>19.1)].copy()
d['mjd']=d.obsjd-2400000.5;d['month']=pd.to_datetime(Time(d.mjd.values,format='mjd').isot).month;d['night']=d.mjd.astype(int)
quiet=d[d.mjd.between(58400,60500)&d.month.isin([3,4])].sort_values('maglimit',ascending=False).drop_duplicates('night').sort_values('mjd')
rows=[]
for phase,sub in [('tail',d[d.night==58206]),('ref',quiet.iloc[np.linspace(0,len(quiet)-1,min(len(quiet),12)).astype(int)])]:
    for x in sub.itertuples():
        fid=str(x.filefracday)
        url=f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fid[:4]}/{fid[4:8]}/{fid[8:]}/ztf_{fid}_{x.field:06d}_zg_c{x.ccdid:02d}_o_q{x.qid}_sciimg.fits?center={t.ra},{t.dec}&size=124arcsec&gzip=false'
        item=dict(t=t.name,phase=phase,band='zg',mjd=x.mjd,kind='sci',fid=fid,seeing=x.seeing,url=url)
        res=download(item);rows.append(res);time.sleep(2)
        print(phase,fid,res['status'][:40],flush=True)
df=pd.DataFrame(rows);df.to_csv(RECEIPTS/'frames_ztf_march_0514.csv',index=False)
for x in df[df.phase=='tail'].itertuples():
    df[(df.phase=='ref')|(df.fid==x.fid)].to_csv(RECEIPTS/f'frames_ztf_{x.fid}_0514.csv',index=False)
