from common import OUT,RECEIPTS,targets
import numpy as np,pandas as pd,requests,json,io
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import matplotlib.pyplot as plt
def ps1(t):
    p=pd.read_csv(RECEIPTS/f'ps1_field_{t.name}.csv')
    p['sep']=3600*np.hypot((p.raMean-t.ra)*np.cos(np.deg2rad(t.dec)),p.decMean-t.dec)
    return p[(p.nDetections>=3)&(p.rMeanPSFMag>0)].sort_values('sep')
def run():
    fig,axs=plt.subplots(1,3,figsize=(11,4))
    for t,ax in zip(targets,axs):
        p=ps1(t);p.to_csv(RECEIPTS/f'ps1_field_{t.name}.csv',index=False)
        d,h=fits.getdata(RECEIPTS/f'ps1_{t.name}.fits',header=True)
        xy=WCS(h).all_world2pix(p[['raMean','decMean']],0)
        ax.imshow(d,origin='lower',cmap='gray',vmin=np.nanpercentile(d,30),vmax=np.nanpercentile(d,99))
        for i in range(min(3,len(p))):ax.plot(*xy[i],'o',mfc='none',mec=['lime','orange','cyan'][i],ms=12)
        ax.set(xlim=(0,120),ylim=(0,120),title='WDJ'+t.name+' · PS1 r',xlabel='Native pixel (0.25″)')
        try:
            r=requests.get('https://api.alerce.online/ztf/v1/objects/',params={'ra':t.ra,'dec':t.dec,'radius':4,'page_size':10},timeout=30);r.raise_for_status()
            (RECEIPTS/f'alerce_{t.name}.json').write_text(json.dumps(r.json(),indent=2))
        except Exception as e:print(t.name,str(e))
    fig.tight_layout();fig.savefig(OUT/'ps1_fields.png',dpi=150)
if __name__=='__main__':run()
