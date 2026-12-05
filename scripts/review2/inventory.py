from common import targets, RECEIPTS, DATA
from astropy.table import Table
from io import BytesIO
import pandas as pd
import requests
from concurrent.futures import ThreadPoolExecutor
def fetch(t):
    p=RECEIPTS/f'irsa_{t.name}.csv'
    if not p.exists():
        url='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci'
        r=requests.get(url,params={'POS':f'{t.ra},{t.dec}','COLUMNS':'filefracday,field,ccdid,qid,filtercode,obsjd,seeing,maglimit,infobits,exptime,airmass'},timeout=120);r.raise_for_status()
        df=Table.read(r.content.decode().splitlines(),format='ascii.ipac').to_pandas()
        df.to_csv(p,index=False)
    df=pd.read_csv(p)
    print(t.name,len(df),df.obsjd.min()-2400000.5,df.obsjd.max()-2400000.5,flush=True)
    for name,url,params in [
        ('ps1','https://ps1images.stsci.edu/cgi-bin/ps1filenames.py',{'ra':t.ra,'dec':t.dec,'filters':'gri','type':'stack','format':'csv'}),
        ('legacy','https://www.legacysurvey.org/viewer/fits-cutout',{'ra':t.ra,'dec':t.dec,'layer':'ls-dr10','size':121,'pixscale':0.262,'bands':'r'}),
        ('ztf_live','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',{'POS':f'CIRCLE {t.ra} {t.dec} 0.00065','FORMAT':'CSV'})]:
        try:
            r=requests.get(url,params=params,timeout=60);r.raise_for_status()
            ext='fits' if name=='legacy' and r.content.startswith(b'SIMPLE') else 'csv'
            if name=='ps1':
                table=Table.read(r.text.splitlines(),format='ascii')
                table.to_pandas().to_csv(RECEIPTS/f'{name}_{t.name}.csv',index=False)
                row=next(row for row in table if row['filter']=='r')
                im=requests.get('https://ps1images.stsci.edu/cgi-bin/fitscut.cgi',params={'ra':t.ra,'dec':t.dec,'size':121,'format':'fits','red':row['filename']},timeout=60);im.raise_for_status()
                assert im.content.startswith(b'SIMPLE')
                (RECEIPTS/f'ps1_{t.name}.fits').write_bytes(im.content)
            else: (RECEIPTS/f'{name}_{t.name}.{ext}').write_bytes(r.content)
            print(name,t.name,len(r.content),flush=True)
        except Exception as exc: print(name,t.name,str(exc)[:250],flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool: list(pool.map(fetch,targets))
