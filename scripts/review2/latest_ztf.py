"""Use the final available i-band visit and the other March visits, with same-field historical references."""
from common import targets,RECEIPTS
from images import download
import pandas as pd,numpy as np,time
t=targets[0];d=pd.read_csv(RECEIPTS/'irsa_0558.csv');d['mjd']=d.obsjd-2400000.5
d=d[(d.field==306)&(d.filtercode=='zi')&(d.infobits==0)&(d.maglimit>19.1)&(d.seeing<3.5)];rows=[]
for phase,sub in [('march26',d[d.mjd>61100]),('ref',d[d.mjd.between(58400,60100)].sort_values('maglimit',ascending=False).head(6))]:
    for x in sub.itertuples():
        fid=str(x.filefracday)
        url=f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fid[:4]}/{fid[4:8]}/{fid[8:]}/ztf_{fid}_{x.field:06d}_zi_c{x.ccdid:02d}_o_q{x.qid}_sciimg.fits?center={t.ra},{t.dec}&size=124arcsec&gzip=false'
        res=download(dict(t=t.name,phase=phase,band='zi',mjd=x.mjd,kind='sci',fid=fid,seeing=x.seeing,url=url))
        rows.append(res);pd.DataFrame(rows).to_csv(RECEIPTS/'frames_ztf_latest_0558.csv',index=False);print(phase,fid,res['status'][:40],flush=True);time.sleep(2)
