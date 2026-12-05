"""Retrieve detector pixels by NSC filename. Some NSC endpoints return an entire CCD."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D
from common import OUT, TARGETS

CACHE=OUT/'pixels'
CACHE.mkdir(exist_ok=True)
def get(row,kind,wide=False):
    name=row.target
    ra,dec=TARGETS[name][1:3]
    ref=row.exposure.replace('_ooi_', '_ood_' if kind=='dq' else '_ooi_')+'.fits.fz'
    label='_wide' if wide else ''
    dest=CACHE/f'{row.expnum}_{kind}{label}.fits'
    if dest.exists(): return 'cached'
    # Missing detectors change HDU ordering in some archive versions.
    old=CACHE/f'{row.expnum}_{kind}.fits'
    offsets=[int(fits.getheader(old)['ARCHHDU'])-int(row.ccdnum)] if wide and old.exists() else [0,-1,-2,1,-3,2]
    for offset in offsets:
        ext=int(row.ccdnum)+offset
        if ext<1: continue
        u='https://datalab.noirlab.edu/svc/cutout'
        res=requests.get(u,params=dict(col='nsc_dr2',siaRef=ref,extn=ext,POS=f'{ra},{dec}',SIZE='0.033,0.033'),timeout=100)
        res.raise_for_status()
        with fits.open(BytesIO(res.content)) as hdus:
            h=hdus[0]
            ccd=int(h.header.get('CCDNUM',-1))
            if ccd!=row.ccdnum: continue
            w=WCS(h.header).celestial
            x,y=w.world_to_pixel_values(ra,dec)
            if not (0<=x<h.data.shape[1] and 0<=y<h.data.shape[0]): continue
            cut=Cutout2D(h.data,(float(x),float(y)),((901,901) if wide else (481,481)),wcs=w,mode='trim')
            hdr=cut.wcs.to_header(relax=True)
            for key in ['EXPNUM','CCDNUM','EXTNAME','MJD-OBS','FILTER','AIRMASS','EXPTIME','SATURATE','FWHM','SKYBRITE','PLVER']:
                if key in h.header:hdr[key]=h.header[key]
            if 'EXPNUM' in hdr and hdr['EXPNUM']!=row.expnum: raise ValueError('exposure mismatch')
            hdr['ARCHFILE']=ref
            hdr['ARCHHDU']=ext
            hdr['ORIGW']=h.data.shape[1]
            hdr['ORIGH']=h.data.shape[0]
            hdr['XORIG']=float(x)
            hdr['YORIG']=float(y)
            fits.writeto(dest,cut.data,hdr,overwrite=True)
            return 'downloaded'
    return 'CCD not identified'
def fetch(row):
    ans=[]
    for kind in ['image','dq']:
        try: ans.append(get(row,kind))
        except Exception as exc:ans.append(str(exc)[:180])
    print(row.target,row.expnum,*ans,flush=True)
    return [row.target,row.expnum,*ans]
if __name__=='__main__':
    t=pd.read_csv(OUT/'exposures.csv',dtype={'target':str})
    with ThreadPoolExecutor(max_workers=3) as pool:
        result=list(pool.map(fetch,t.itertuples(index=False)))
    pd.DataFrame(result,columns=['target','expnum','image','mask']).to_csv(OUT/'downloads.csv',index=False)
