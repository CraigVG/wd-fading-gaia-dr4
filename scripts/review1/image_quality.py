"""CCD boundaries and flagged-pixel distances in native cells for every downloaded image."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from common import OUT,TARGETS
rows=[]
for e in pd.read_csv(OUT/'exposures.csv',dtype={'target':str}).itertuples():
    d=OUT/'pixels'/f'{e.expnum}_dq.fits'
    if not d.exists():continue
    im,h=fits.getdata(d,header=True)
    x,y=WCS(h).celestial.world_to_pixel_values(*TARGETS[e.target][1:3])
    yy,xx=np.where(im!=0)
    sep=np.hypot(xx-x,yy-y)
    edge=min(h['XORIG'],h['YORIG'],h['ORIGW']-1-h['XORIG'],h['ORIGH']-1-h['YORIG'])
    rows.append(dict(target=e.target,exp=e.expnum,band=e.filter,mjd=e.mjd,ccd=e.ccdnum,edge_pix=edge,
        nearest_DQ_pix=sep.min() if len(sep) else np.nan,bad_in_9pix=sum(sep<9),airmass=e.airmass,seeing=e.fwhm,exptime=e.exptime))
pd.DataFrame(rows).to_csv(OUT/'ccd_quality.csv',index=False)
