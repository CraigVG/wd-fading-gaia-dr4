from common import FIGURES
"""Independent DECam reduction. All photometric estimates use pixels; catalogs give only coordinates/IDs."""
from functools import lru_cache
import warnings
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as nd
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import OUT,TARGETS

P=0.262
C=310
Y,X=np.mgrid[:2*C+1,:2*C+1]
def scatter(a):
    a=np.array(a)
    return 1.4826*np.nanmedian(abs(a-np.nanmedian(a)))
def stamp(im,x,y,r):
    v=np.arange(-r,r+1)
    xx,yy=np.meshgrid(x+v,y+v)
    return nd.map_coordinates(im,[yy,xx],order=1,mode='constant',cval=np.nan)
def apert(im,x,y,r):
    box=stamp(im,x,y,16)
    yy,xx=np.mgrid[-16:17,-16:17]
    rad=np.hypot(xx,yy)
    sky=np.nanmedian(box[(rad>=12)&(rad<16)])
    return (box[rad<r]-sky).sum()
def cen(im,x,y):
    v=stamp(im,x,y,7)
    yy,xx=np.mgrid[-7:8,-7:8]
    sky=np.nanmedian(v[np.hypot(xx,yy)>6])
    wt=np.maximum(v-sky,0)*np.exp(-(xx**2+yy**2)/28)
    return np.array([x+np.sum(xx*wt)/wt.sum(),y+np.sum(yy*wt)/wt.sum()])
def peaks(im):
    noise=scatter(im[np.isfinite(im)])
    smooth=nd.gaussian_filter(np.nan_to_num(im),1.4)
    yy,xx=np.where((smooth==nd.maximum_filter(smooth,11))&(smooth>5*noise)&
        (X>20)&(Y>20)&(X<2*C-20)&(Y<2*C-20))
    xy=np.column_stack([xx,yy])
    if len(xy)<4:raise ValueError('too few isolated peaks')
    dist=cKDTree(xy).query(xy,k=2)[0][:,1]
    return np.array([cen(im,x,y) for (x,y),d in zip(xy,dist) if d>16 and np.hypot(x-C,y-C)>14])
@lru_cache(30)
def image(n,exp):
    suffix='_wide' if (OUT/'pixels'/f'{exp}_image_wide.fits').exists() and (OUT/'pixels'/f'{exp}_dq_wide.fits').exists() else ''
    im,h=fits.getdata(OUT/'pixels'/f'{exp}_image{suffix}.fits',header=True)
    dpath=OUT/'pixels'/f'{exp}_dq{suffix}.fits'
    if dpath.exists(): mask=fits.getdata(dpath)!=0
    else: mask=np.zeros_like(im,dtype=bool)
    _,ra,de,*_=TARGETS[n]
    w=WCS(naxis=2)
    w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.crval=[ra,de]
    w.wcs.crpix=[C+1,C+1]
    w.wcs.cdelt=[-P/3600,P/3600]
    sx,sy=WCS(h).celestial.world_to_pixel_values(*w.pixel_to_world_values(X,Y))
    valid=np.isfinite(im)&~mask
    sky=np.nanmedian(im[valid])
    a=nd.map_coordinates(np.where(valid,im-sky,0),[sy,sx],order=3,mode='constant',cval=0)
    m=nd.map_coordinates(valid.astype(float),[sy,sx],order=1,mode='constant',cval=0)
    a[m<.999]=np.nan
    return a,h,dpath.exists()
def align(ref,im):
    pairs=peaks(ref)
    centers=np.array([cen(im,x,y) for x,y in pairs])
    shift=centers-pairs
    keep=np.isfinite(shift).all(axis=1)&(np.linalg.norm(shift,axis=1)<3)
    if sum(keep)<4: raise ValueError('insufficient registration stars')
    dx,dy=np.median(shift[keep],axis=0)
    v=nd.shift(np.nan_to_num(im),(-dy,-dx),order=3)
    v[nd.shift(np.isfinite(im).astype(float),(-dy,-dx),order=1)<.999]=np.nan
    return pairs,v,dx,dy
def empirical(im,xy):
    cubes=[]
    for x,y in xy:
        ctr=cen(im,x,y)
        box=stamp(im,*ctr,11)
        rr=np.hypot(*np.mgrid[-11:12,-11:12])
        box-=np.median(box[rr>9])
        box[rr>10]=0
        if np.isfinite(box).all() and box.sum()>0:cubes.append(box/box.sum())
    if len(cubes)<3:raise ValueError('insufficient PSF stars')
    p=np.median(cubes,axis=0)
    return np.asarray(p,dtype=float)/p.sum()
def convolve(a,k):
    b=fftconvolve(np.nan_to_num(a),k,mode='same')
    b[nd.minimum_filter(np.isfinite(a).astype('uint8'),size=k.shape[0])==0]=np.nan
    return b
def freefit(d,psf,x,y,limit=6):
    p=stamp(d,x,y,12)
    yy,xx=np.mgrid[-12:13,-12:13]
    pc=(psf.shape[0]-1)/2
    ok=np.isfinite(p)
    if ok.sum()<500:raise ValueError('masked or truncated fit')
    def model(v):
        dx,dy,amp,bg=v
        return amp*nd.map_coordinates(psf,[pc+yy-dy,pc+xx-dx],order=3)+bg
    init=max(np.nansum(p-np.nanmedian(p)),1)
    f=least_squares(lambda v:(p-model(v))[ok], [0,0,init,np.nanmedian(p)],
        bounds=([-limit,-limit,-np.inf,-np.inf],[limit,limit,np.inf,np.inf]),x_scale=[1,1,init,1])
    return f.x
def ratio(a,b):return -2.5*np.log10(a/b) if a>0 and b>0 else np.nan
def reduce_pair(n,r,e,plot=False):
    a,ah,_=image(n,r.expnum)
    b,bh,hasmask=image(n,e.expnum)
    peaks0,b,dx,dy=align(a,b)
    noise_a=scatter(a)
    noise_b=scatter(b)
    pool=[]
    for x,y in peaks0:
        fa,fb=apert(a,x,y,8),apert(b,x,y,8)
        if fa>150*noise_a and fb>100*noise_b and np.isfinite([fa,fb]).all():pool.append([x,y,fa,fb])
    if len(pool)<5: raise ValueError('too few scale stars')
    pool=np.array(sorted(pool,key=lambda v:-v[2]))
    # Reserve every third star and the nearest resolved reference peak as check stars.
    nearest=np.argmin(np.hypot(pool[:,0]-C,pool[:,1]-C))
    train=np.arange(len(pool))%3!=2
    train[nearest]=False
    rate=pool[:,3]/pool[:,2]
    med=np.median(rate[train])
    train &= abs(rate/med-1)<max(.05,4*scatter(rate[train]/med))
    if sum(train)<3:raise ValueError('insufficient independent calibrators')
    scale=np.median(rate[train])
    pa=empirical(a,pool[train,:2])
    pb=empirical(b,pool[train,:2])
    ref=convolve(a,pb)
    sci=convolve(b,pa)/scale
    diff=ref-sci
    psf=fftconvolve(pa,pb,mode='full')
    _,_,_,pmra,pmdec,*_=TARGETS[n]
    tx=C-pmra*(r.mjd-57388.5)/365.25/1000/P
    ty=C+pmdec*(r.mjd-57388.5)/365.25/1000/P
    tx,ty=cen(a,tx,ty)
    fr=apert(ref,tx,ty,9)
    fs=apert(sci,tx,ty,9)
    dm=ratio(fs,fr)
    ax,ay,amp,bg=freefit(diff,psf,tx,ty)
    dfit=ratio(fr-amp*psf_fraction(psf,9),fr)
    check=[]
    for i,(x,y,fa,fb) in enumerate(pool):
        check.append(dict(target=n,ref=r.expnum,exp=e.expnum,x=x,y=y,sep=P*np.hypot(x-tx,y-ty),
            trained=bool(train[i]),dm=ratio(apert(sci,x,y,9),apert(ref,x,y,9))))
    rng=np.random.default_rng(101)
    blanks=[]
    for x,y in rng.uniform(24,2*C-24,(550,2)):
        if (min(np.hypot(pool[:,0]-x,pool[:,1]-y))>19 and np.hypot(x-tx,y-ty)>20):
            box=stamp(diff,x,y,12)
            if np.isfinite(box).all():blanks.append((x,y))
    sigma=scatter([apert(diff,x,y,9) for x,y in blanks])
    held=[v['dm'] for v in check if not v['trained']]
    error=np.hypot(max(1.085736*sigma/fs,np.hypot(r.magerr_auto,e.magerr_auto)),scatter(held)/np.sqrt(sum(train)))
    inject=[]
    if plot and amp>0 and len(blanks)>10:
        for x,y in blanks[:70]:
            sim=stamp(diff,x,y,22)+amp*psf
            inject.append(freefit(sim,psf,22,22)[:2])
    spread=np.array([scatter(v) for v in np.array(inject).T])*P if inject else [np.nan,np.nan]
    nearest=min(check,key=lambda v:v['sep'])
    mask_target=np.sum(~np.isfinite(stamp(b,tx,ty,6)))
    for_other=abs(amp)>0 and np.isfinite(dm)
    if plot and for_other:
        fig,axs=plt.subplots(1,3,figsize=(9,3.2),layout='constrained')
        common_z=np.nanpercentile(abs(stamp(ref,tx,ty,35)),99.5)
        for axis,im,title in zip(axs,[ref,sci,diff],['Reference','Observation','Reference − observation']):
            cut=stamp(im,tx,ty,35)
            z=np.nanpercentile(abs(cut),99.5) if im is diff else common_z
            axis.imshow(cut,origin='lower',cmap='RdBu_r' if im is diff else 'gray',vmin=-z if im is diff else 0,vmax=z,extent=[-35*P,35*P,-35*P,35*P])
            axis.plot(0,0,'+',color='#ffc400',ms=10)
            if im is diff:axis.plot(ax*P,ay*P,'x',color='black',ms=7)
            axis.set_title(title)
            axis.set_xlabel('West (arcsec)')
        axs[0].set_ylabel('North (arcsec)')
        fig.suptitle(f'WDJ{n} · {e.filter} · MJD {e.mjd:.2f} · Δm {dm:+.3f}')
        fig.savefig(FIGURES/f'diff_{n}_{e.filter}_{e.expnum}.png',dpi=145)
        plt.close(fig)
    edge=min(bh['XORIG'],bh['YORIG'],bh['ORIGW']-bh['XORIG'],bh['ORIGH']-bh['YORIG'])
    return dict(target=n,ref=r.expnum,exp=e.expnum,ref_mjd=r.mjd,mjd=e.mjd,band=e.filter,
        dm=dm,err=error,dm_free=dfit,dm_ap7=ratio(apert(sci,tx,ty,7),apert(ref,tx,ty,7)),
        dx_west=ax*P,dy_north=ay*P,offset=P*np.hypot(ax,ay),sig_x=spread[0],sig_y=spread[1],
        refx_west=(tx-C)*P,refy_north=(ty-C)*P,
        reg_x_pix=dx,reg_y_pix=dy,edge_pix=edge,mask_available=hasmask,target_masked=mask_target,
        nscale=sum(train),ncheck=len(held),check_med=np.nanmedian(held),check_scatter=scatter(held),
        near_sep=nearest['sep'],near_dm=nearest['dm'],fwhm=e.fwhm,airmass=e.airmass),check
def psf_fraction(p,r):
    c=(p.shape[0]-1)/2
    y,x=np.indices(p.shape)
    return p[np.hypot(x-c,y-c)<r].sum()
def main():
    t=pd.read_csv(OUT/'exposures.csv',dtype={'target':str})
    rows,stars,fail=[],[],[]
    for (n,band),g in t.groupby(['target','filter']):
        if len(sys.argv)>1 and n!=sys.argv[1]:continue
        lo,hi=TARGETS[n][5:7]
        have=g.expnum.map(lambda i:(OUT/'pixels'/f'{i}_image.fits').exists())
        g=g[have]
        ref=g[(g.mjd<lo-30)|(g.mjd>hi+30)].sort_values('magerr_auto')
        event=g[g.mjd.between(lo-30,hi+30)]
        if not len(ref):continue
        # Two best independent references when available; include a baseline null pair.
        chosen=ref.head(2)
        if n=='0954':
            chosen=ref.loc[~ref.mjd.astype(int).duplicated()].head(3)
        for j,r in enumerate(chosen.itertuples()):
            tests=event if j else pd.concat([event,pd.concat([ref.iloc[1:3],chosen.iloc[1:]]).drop_duplicates('expnum')])
            for e in tests.itertuples():
                try:
                    plot=j==0 and (n in ('0646','1513') or abs(e.mjd-58601)<.2) and e.mjd in event.mjd.values
                    row,checks=reduce_pair(n,r,e,plot)
                    rows.append(row)
                    stars.extend(checks)
                except (ValueError,RuntimeError,IndexError) as ex:fail.append([n,band,r.expnum,e.expnum,str(ex)])
    suffix=('_'+sys.argv[1]) if len(sys.argv)>1 else ''
    pd.DataFrame(rows).to_csv(OUT/f'differences{suffix}.csv',index=False)
    pd.DataFrame(stars).to_csv(OUT/f'comparison_stars{suffix}.csv',index=False)
    pd.DataFrame(fail,columns=['target','band','ref','exp','reason']).to_csv(OUT/f'pair_failures{suffix}.csv',index=False)
    print('completed',len(rows),'pairs;',len(fail),'excluded')
if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=RuntimeWarning)
        main()
