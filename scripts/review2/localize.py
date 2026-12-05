"""Registered calibrated coadds, empirical cross-convolution, competing one-source fits and blank-sky injections."""
from common import OUT,RECEIPTS,targets
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np,pandas as pd,io,json,sys,warnings
from scipy.ndimage import map_coordinates, shift
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
import matplotlib.pyplot as plt
import zlib
warnings.filterwarnings('ignore')

def sample(a,x,y):
    return map_coordinates(a,[y,x],order=1,mode='constant',cval=np.nan,prefilter=False)
def stamp(a,x,y,r):
    Y,X=np.mgrid[-r:r+1,-r:r+1]
    return sample(a,x+X,y+Y)
def scatter(v):
    return 1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
def emp(a,cal,r=7):
    y,x=np.mgrid[-r:r+1,-r:r+1]; rad=np.hypot(x,y)
    pieces=[]
    for cx,cy in cal:
        v=stamp(a,cx,cy,r)
        v-=np.nanmedian(v[rad>r-1]);f=np.sum(v[rad<r-.5])
        if f>0 and np.isfinite(f):pieces.append(v/f)
    if len(pieces)<2:raise ValueError('Too few PSF stars')
    p=np.median(pieces,axis=0);p[rad>=r-.5]=0
    return p/p.sum()
def measure(t,survey):
    rng=np.random.default_rng(zlib.crc32((t.name+survey).encode()))
    raw=pd.read_csv(RECEIPTS/f'frames_{survey}_{t.name}.csv',dtype={'fid':str})
    raw=raw[(raw.status=='ok')&(raw.kind=='sci')].copy()
    ref='reference' if survey.startswith('atlas') else 'ref'
    if ref not in set(raw.phase) or len(set(raw.phase))<2:return []
    scale=1.862 if survey.startswith('atlas') else 1.0
    n=52 if survey.startswith('atlas') else 59
    YY,XX=np.mgrid[-n:n+1,-n:n+1];c=np.cos(np.deg2rad(t.dec))
    sky=np.stack((t.ra-XX*scale/3600/c,t.dec+YY*scale/3600),axis=-1)
    cat=pd.read_csv(RECEIPTS/f'neighbors_{t.name}.csv')
    from field import ps1
    deep=ps1(t)
    extra=[]
    for row in deep.itertuples():
        sep=3600*np.hypot((cat.ra-row.raMean)*c,cat.dec-row.decMean)
        if sep.min()>1.25 and row.sep<30:
            extra.append(dict(ra=row.raMean,dec=row.decMean,phot_g_mean_mag=row.rMeanPSFMag))
    cat=pd.concat([cat,pd.DataFrame(extra)],ignore_index=True)
    pos=np.c_[n-(cat.ra-t.ra)*c*3600/scale,n+(cat.dec-t.dec)*3600/scale]
    rad=np.linalg.norm(pos-n,axis=1)
    ti=np.argmin(rad); ni=np.argsort(rad)[1]
    dij=cdist(pos,pos);np.fill_diagonal(dij,np.inf)
    clean=(dij.min(axis=1)>7)&(np.max(abs(pos-n),axis=1)<n-8)&(rad>9)&cat.phot_g_mean_mag.between(13.5,18.5)
    cal=pos[clean]
    if len(cal)<4:cal=pos[(np.max(abs(pos-n),axis=1)<n-8)&(rad>10)&cat.phot_g_mean_mag.between(13,19.3)&(dij.min(axis=1)>4)]
    if len(cal)<2:return []
    checks=cal[::3].copy() if len(cal)>=6 else np.empty((0,2))
    if len(checks):cal=np.delete(cal,np.arange(0,len(cal),3),axis=0)
    images=[];shifts=[];weights=[];phases=[];ids=[]
    for row in raw.itertuples():
        h=fits.getheader(RECEIPTS/'pixels'/row.file)
        for k in list(h):
            if k.startswith(('A_','B_','AP_','BP_')):del h[k]
        a=fits.getdata(RECEIPTS/'pixels'/row.file).astype(float)
        xy=WCS(h).all_world2pix(sky.reshape(-1,2),0).reshape(sky.shape)
        v=sample(a,xy[:,:,0],xy[:,:,1]);v-=np.nanmedian(v)
        zp=h.get('MAGZPT',h.get('MAGZP'));v*=10**(-.4*(zp-22))
        shifts_local=[]
        sy,sx=np.mgrid[-4:5,-4:5]
        for cx,cy in cal:
            z=stamp(v,cx,cy,4); z=np.maximum(z-np.nanmedian(z[np.hypot(sx,sy)>3.6]),0);z[np.hypot(sx,sy)>3.5]=0
            if z.sum()>0:shifts_local.append([np.sum(sx*z)/z.sum(),np.sum(sy*z)/z.sum()])
        if not shifts_local:continue
        dx,dy=np.median(shifts_local,axis=0)
        v=sample(v,XX+n+dx,YY+n+dy)
        noise=scatter(v)
        if np.isfinite(noise) and noise>0:
            images.append(v);shifts.append((dx,dy));weights.append(noise**-2);phases.append(row.phase);ids.append(row.fid)
    imgs=np.array(images); weights=np.array(weights);phases=np.array(phases)
    def stack(mask):
        w=weights[mask];v=imgs[mask];w=np.minimum(w,np.median(w)*4)
        return np.nansum(v*w[:,None,None],axis=0)/np.maximum(np.sum(np.isfinite(v)*w[:,None,None],axis=0),1.e-12)
    R=stack(phases==ref);pr=emp(R,cal);out=[]
    for phase in sorted(set(phases)-{ref}):
        E=stack(phases==phase);pe=emp(E,cal)
        e=fftconvolve(E,pr,mode='same');r=fftconvolve(R,pe,mode='same')
        # Independent scalar calibration on bright stars in cross-convolved coadds.
        ratios=[]
        for cx,cy in cal:
            def aperture(a):
                v=stamp(a,cx,cy,7);yy,xx=np.mgrid[-7:8,-7:8];d=np.hypot(xx,yy)
                return (v-np.median(v[d>6]))[d<4.5].sum()
            if aperture(r)>0:ratios.append(aperture(e)/aperture(r))
        gain=np.median(ratios)
        diff=r-e/gain # positive = fade
        p=fftconvolve(pr,pe,mode='full');p/=p.sum()
        nr=13 if survey.startswith('atlas') else 12
        Y,X=np.mgrid[-nr:nr+1,-nr:nr+1];pc=(p.shape[0]-1)/2
        delta=pos[ni]-n
        def psf(x,y):
            return np.nan_to_num(sample(p,pc+X-x,pc+Y-y))
        others=[psf(*(pos[j]-n)) for j in range(len(pos)) if j not in (ti,ni) and np.max(abs(pos[j]-n))<nr+3 and cat.phot_g_mean_mag.iat[j]<22.5]
        bg=[np.ones_like(X),X/nr,Y/nr]+others
        def fit(z,source):
            A=np.stack([psf(*s) for s in source]+bg,axis=-1).reshape(z.size,-1)
            beta=np.linalg.lstsq(A,z.ravel(),rcond=None)[0]
            return beta,z.ravel()-A@beta
        def loss_residual(z,v):
            beta,resid=fit(z,[v])
            return resid if beta[0]>=0 else fit(z,[])[1]
        def free(z,initial):
            return least_squares(lambda v:loss_residual(z,v),initial,bounds=(-nr+1,nr-1),max_nfev=40).x
        z=stamp(diff,n,n,nr); pos0=[(0.,0.)]; close=np.max(abs(delta))<nr-2
        sources=pos0+[delta] if close else pos0
        fit0,err0=fit(z,pos0);fit2,_=fit(z,sources)
        nbz=stamp(diff,*pos[ni],nr)
        def isolated_flux(v):
            A=np.stack([psf(0,0),np.ones_like(X),X/nr,Y/nr],axis=-1).reshape(v.size,4)
            return np.linalg.lstsq(A,v.ravel(),rcond=None)[0][0]
        nbf=fit2[1] if close else isolated_flux(nbz)
        pairref=fit(stamp(r,n,n,nr),sources)[0]
        # Blank patches can overlap. They estimate noise scale, not a count of independent measurements.
        blanks=[]
        for cx,cy in rng.uniform(nr+1,2*n-nr-1,size=(2200,2)):
            if np.min(np.linalg.norm(pos-[cx,cy],axis=1))<5:continue
            v=stamp(diff,cx,cy,nr)
            if np.isfinite(v).all():blanks.append(v)
            if len(blanks)>=160:break
        amps=np.array([fit(v,sources)[0][0] for v in blanks]);sigma=scatter(amps)
        fpos=free(z,[0,0])
        if close:
            other=free(z,delta)
            if np.linalg.norm(loss_residual(z,other))<np.linalg.norm(loss_residual(z,fpos)):fpos=other
        injected=np.array([free(v+fit0[0]*psf(0,0),[0,0]) for v in blanks])
        serr=np.array([scatter(injected[:,j]) for j in [0,1]])*scale
        contrast_error=scatter(np.array([fit(v,sources)[0][0]-fit(v,sources)[0][1] for v in blanks])) if close else np.nan
        nb_sigma=scatter(np.array([fit(v,sources)[0][1] for v in blanks])) if close else sigma
        valid_checks=[xy for xy in checks if np.max(abs(xy-n))<n-nr]
        if len(valid_checks)<3:
            for j,xy in enumerate(pos):
                if rad[j]>12 and np.max(abs(xy-n))<n-nr and dij[j].min()>5 and 16.5<=cat.phot_g_mean_mag.iat[j]<=20.0 and np.linalg.norm(cal-xy,axis=1).min()>1:
                    if not any(np.linalg.norm(xy-ck)<1 for ck in valid_checks): valid_checks.append(xy)
        controls=[isolated_flux(stamp(diff,*xy,nr))/isolated_flux(stamp(r,*xy,nr)) for xy in valid_checks]
        val=dict(target=t.name,survey=survey,phase=phase,n=int(sum(phases==phase)),nr=int(sum(phases==ref)),ncal=len(cal),n_holdout=len(controls),gain=gain,wd_flux=fit2[0],error=sigma,wd_snr=fit2[0]/sigma,ref_flux=pairref[0],fraction=fit2[0]/pairref[0],neighbour_flux=nbf,neighbour_error=nb_sigma,neighbour_snr=nbf/nb_sigma,wd_minus_nb_z=(fit2[0]-nbf)/contrast_error,nearest_sep_arcsec=rad[ni]*scale,free_e=-scale*fpos[0],free_n=scale*fpos[1],sigma_e=serr[0],sigma_n=serr[1],free_sep_nb=np.linalg.norm(fpos-delta)*scale,ctrl_med_frac=float(np.nanmedian(controls)),ctrl_scatter=scatter(np.array(controls)),blank_n=len(blanks),astrometric_shift_pix=np.median(shifts,axis=0).tolist())
        out.append(val)
        fig,axs=plt.subplots(1,3,figsize=(9,3.2));extent=np.array([-nr-.5,nr+.5,-nr-.5,nr+.5])*scale
        for ax,im,ttl in zip(axs,[r,e/gain,diff],['Reference',phase,'Reference minus event']):
            v=stamp(im,n,n,nr);v-=np.median(v); lim=np.percentile(abs(v),95)
            ax.imshow(v,origin='lower',extent=extent,vmin=-lim if ttl.startswith('Reference minus') else 0,vmax=lim,cmap='coolwarm' if ttl.startswith('Reference minus') else 'gray')
            ax.plot(0,0,'o',mfc='none',mec='lime',ms=10)
            if max(abs(delta))<=nr:ax.plot(*(delta*scale),'o',mfc='none',mec='orange',ms=10)
            ax.set_title(ttl);ax.set_xlabel('West (arcsec)')
        axs[0].set_ylabel('North (arcsec)');axs[2].plot(*(fpos*scale),'k+',ms=9);fig.tight_layout();fig.savefig(OUT/f'{survey}_{t.name}_{phase}.png',dpi=150);plt.close(fig)
    return out
if __name__=='__main__':
    for t in targets:
        for survey in [p.name[len('frames_'):-len('_'+t.name+'.csv')] for p in sorted(RECEIPTS.glob('frames_*_'+t.name+'.csv'))]:
            rows=measure(t,survey)
            print(rows,flush=True)
            if rows:pd.DataFrame(rows).to_csv(RECEIPTS/f'localization_{survey}_{t.name}.csv',index=False)
