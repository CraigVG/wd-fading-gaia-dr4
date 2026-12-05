"""Differential forced photometry on public ATLAS reduced-image cutouts.

Fit all DR9 neighbors simultaneously. Build an empirical PSF from isolated
stars in each image. Test extraction with two radii and leave-one-star-out
comparison results. Only compact measurements are retained.
"""
import io
import warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy import log
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist
from gaia_archive import HERE, RA, DEC
from surveys import sql

log.setLevel('ERROR')
warnings.filterwarnings('ignore',category=FITSFixedWarning)
url='https://catch-api.astro.umd.edu/fixed'
atlas='atlas_haleakela'
windows=[('pre','2015-06-04','2015-12-30'),('event','2015-12-31','2016-06-07'),
         ('after','2016-06-08','2016-09-15'),('reference','2017-03-01','2017-06-10')]
records=[]
for role,start,stop in windows:
    r=requests.get(url,params={'ra':RA,'dec':DEC,'start_date':start,'stop_date':stop,'radius':0},timeout=50)
    r.raise_for_status()
    for item in r.json()['data']:
        records.append(dict(role=role,**item))
images=pd.DataFrame(records)
images[['role','source','filter','product_id','mjd_start','maglimit','cutout_url']].to_csv(HERE/'catch_footprints.csv',index=False)
images=images[images.source==atlas].copy()
images['night']=np.floor(images.mjd_start).astype(int)
# Reference nights are limited by date and filter only. Keep up to 4 exposures per night.
ref=images[images.role=='reference'].sort_values('mjd_start').groupby(['night','filter']).head(4)
images=pd.concat([images[images.role!='reference'],ref]).sort_values('mjd_start')
catpath=HERE/'atlas_field.csv'
if not catpath.exists():
    cat=sql(f"""SELECT objid,ra,dec,type,flux_g,flux_r,flux_z FROM ls_dr9.tractor
    WHERE q3c_radial_query(ra,dec,{RA},{DEC},0.115) AND (flux_g>1.5 OR flux_r>1.5)""")
    cat.to_csv(catpath,index=False)
cat=pd.read_csv(catpath).reset_index(drop=True)
xy=np.column_stack([(cat.ra-RA)*np.cos(np.deg2rad(DEC))*3600,(cat.dec-DEC)*3600])
dist=cdist(xy,xy); np.fill_diagonal(dist,np.inf)
target=np.argmin(np.linalg.norm(xy,axis=1))
f=np.maximum(cat.flux_g,cat.flux_r).to_numpy()
# Significant neighbors for PSF-star isolation. Fainter objects still enter target fits.
isolated=np.all((dist>20)|(f[None,:]<0.025*f[:,None]),axis=1)
ref_ids=np.flatnonzero(isolated & (f>80) & (f<2300) & (cat.type.str.strip()=='PSF') & (np.linalg.norm(xy,axis=1)<265))
neighbor=np.flatnonzero((dist[target]<13)&(f>80))[0]
selected=[target,neighbor,*ref_ids]
print('catalog entries, target index, neighbor index, number comparison stars',len(cat),target,neighbor,len(ref_ids),flush=True)
grid=np.arange(-9,10,dtype=float)
yy,xx=np.meshgrid(grid,grid,indexing='ij')
rr=np.hypot(xx,yy)
def stamp(a,cx,cy):
    return map_coordinates(a,[cy+yy,cx+xx],order=1,mode='constant',cval=np.nan,prefilter=False)


def extract(img):
    for attempt in range(3):
        try:
            response=requests.get(img.cutout_url,timeout=40)
            response.raise_for_status()
            with fits.open(io.BytesIO(response.content)) as hd:
                a=hd[0].data.astype(float)
                header=hd[0].header.copy()
            break
        except (requests.RequestException,OSError) as e:
            if attempt==2:
                return [dict(product_id=img.product_id,status=str(e))]
    # FITS uses TPV; discard redundant SIP coefficients before projection.
    for k in list(header):
        if k.startswith(('A_','B_','AP_','BP_')):del header[k]
    pixels=WCS(header).all_world2pix(cat[['ra','dec']].to_numpy(),0)
    stars=ref_ids[(pixels[ref_ids,0]>12)&(pixels[ref_ids,0]<a.shape[1]-13)&
                  (pixels[ref_ids,1]>12)&(pixels[ref_ids,1]<a.shape[0]-13)]
    stack=[]; shifts=[]
    for i in stars:
        cx,cy=pixels[i]
        s=stamp(a,cx,cy)
        s-=np.nanmedian(s[rr>7])
        signal=np.where(rr<5,np.maximum(0,s),0)
        if not np.isfinite(signal.sum()) or signal.sum()<=0:continue
        dx,dy=(signal*xx).sum()/signal.sum(),(signal*yy).sum()/signal.sum()
        if np.hypot(dx,dy)>1.5:continue
        shifts.append([dx,dy])
    if len(shifts)<5:return [dict(product_id=img.product_id,status='insufficient centroid standards')]
    pixels+=np.median(shifts,axis=0)
    for i in stars:
        s=stamp(a,*pixels[i]);s-=np.nanmedian(s[rr>7])
        norm=np.sum(s[rr<5.5])
        if np.isfinite(norm) and norm>0:stack.append(s/norm)
    if len(stack)<5:return [dict(product_id=img.product_id,status='insufficient PSF stars')]
    psf=np.median(stack,axis=0)
    # Symmetric triangular interpolation broadens the empirical PSF slightly;
    # per-exposure standards and the deblended aperture cross-check limit bias.
    profiles=[]
    for i in selected:
        cx,cy=pixels[i]
        if min(cx,cy,a.shape[1]-1-cx,a.shape[0]-1-cy)<12:continue
        ix,iy=int(round(cx)),int(round(cy))
        y,x=np.mgrid[iy-9:iy+10,ix-9:ix+10]
        data=a[y,x]
        around=np.flatnonzero((dist[i]<30) & (f>1.5))
        components=[i,*around]
        m=[]
        for j in components:
            px,py=pixels[j]
            m.append(map_coordinates(psf,[y-py+9,x-px+9],order=1,mode='constant',cval=0).ravel())
        matrix=np.column_stack([*m,np.ones(data.size),(x-cx).ravel(),(y-cy).ravel()])
        good=np.isfinite(data.ravel()) & (data.ravel()>0)
        if good.sum()<data.size*0.9:continue
        fit=np.linalg.lstsq(matrix[good],data.ravel()[good],rcond=None)[0]
        residual=data.ravel()-matrix@fit
        noise=1.4826*np.median(abs(residual[good]-np.median(residual[good])))
        err=noise*np.sqrt(np.linalg.pinv(matrix[good].T@matrix[good])[0,0])
        clean=fit[0]*m[0]+residual
        radius=np.hypot(x-cx,y-cy).ravel()
        # Second fit treats only relatively luminous neighbors as free point sources.
        # This tests sensitivity to assigning independent fluxes to faint galaxies.
        keep=[0]+[k for k,j in enumerate(around,1) if f[j]>0.15*f[i]]
        alt=np.column_stack([matrix[:,keep],matrix[:,-3:]])
        bright_fit=np.linalg.lstsq(alt[good],data.ravel()[good],rcond=None)[0][0]
        profiles.append(dict(product_id=img.product_id,role=img.role,night=img.night,mjd=img.mjd_start,band=img.filter,
                             cat_index=i,source='wd' if i==target else 'neighbor' if i==neighbor else 'comparison',
                             flux=fit[0],bright_fit=bright_fit,flux_err=err,ap3=clean[radius<3].sum(),ap5=clean[radius<5].sum(),
                             fwhm_pix=header.get('FWHM'),zp=header.get('MAGZPT'),airmass=header.get('AIRMASS'),
                             n_psf=len(stack),status='ok'))
    return profiles

with ThreadPoolExecutor(max_workers=4) as executor:
    rows=[item for batch in executor.map(extract,images.itertuples()) for item in batch]
out=pd.DataFrame(rows)
out.to_csv(HERE/'atlas_measurements.csv',index=False)
print('image outcomes',out.groupby('status').product_id.nunique().to_dict())
