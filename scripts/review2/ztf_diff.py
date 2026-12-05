"""Measure signed IRSA pipeline difference residuals, with no positive-detection cut."""
from common import targets,RECEIPTS,OUT
from field import ps1
import numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
rng=np.random.default_rng(449)
def run(t):
    df=pd.read_csv(RECEIPTS/f'frames_ztf_{t.name}.csv')
    filt=df[(df.status=='ok')&(df.kind=='diff')]
    n=44;y,x=np.mgrid[-n:n+1,-n:n+1];cos=np.cos(np.deg2rad(t.dec))
    sky=np.stack([t.ra-x/cos/3600,t.dec+y/3600],axis=-1)
    rows=[]
    for phase,sub in filt.groupby('phase'):
        stack=[];errs=[];widths=[]
        for row in sub.itertuples():
            a,h=fits.getdata(RECEIPTS/'pixels'/row.file,header=True)
            pp=WCS(h).all_world2pix(sky.reshape(-1,2),0).reshape(sky.shape)
            img=-map_coordinates(a,[pp[:,:,1],pp[:,:,0]],order=1,cval=np.nan)
            img*=10**(-.4*(h['MAGZP']-22));img-=np.nanmedian(img)
            stack.append(img);errs.append(1.4826*np.nanmedian(abs(img)));widths.append(row.seeing/2.355)
        weights=1/np.square(errs);img=np.average(stack,weights=weights,axis=0)
        p=ps1(t);nb=p.iloc[1];dx=-(nb.raMean-t.ra)*cos*3600;dy=(nb.decMean-t.dec)*3600
        sz=6;yy,xx=np.mgrid[-sz:sz+1,-sz:sz+1]
        def model(pos):
            return np.average([np.exp(-((xx-pos[0])**2+(yy-pos[1])**2)/2/s**2)/(2*np.pi*s**2) for s in widths],weights=weights,axis=0)
        def fit(z,pos):
            A=np.c_[model(pos).ravel(),np.ones(z.size),xx.ravel(),yy.ravel()]
            c,_,_,_=np.linalg.lstsq(A,z.ravel(),rcond=None);return c[0],z.ravel()-A@c
        def cut(cx,cy):return map_coordinates(img,[n+cy+yy,n+cx+xx],order=1,cval=np.nan)
        z=cut(0,0)
        skypos=np.c_[-(p.raMean-t.ra)*cos*3600,(p.decMean-t.dec)*3600]
        blanks=[]
        for a,b in rng.uniform(-34,34,size=(850,2)):
            if np.min(np.linalg.norm(skypos-[a,b],axis=1))>5:
                blanks.append(cut(a,b))
        f=fit(z,[0,0])[0];vals=np.array([fit(b,[0,0])[0] for b in blanks])
        sig=1.4826*np.nanmedian(abs(vals-np.nanmedian(vals)))
        def locate(a):
            return least_squares(lambda pos: fit(a,pos)[1],[0,0],bounds=(-4,4),max_nfev=60).x
        center=locate(z);sim=np.asarray([locate(b+f*model([0,0])) for b in blanks[:120]])
        err=1.4826*np.median(abs(sim-np.median(sim,axis=0)),axis=0)
        rows.append(dict(t=t.name,phase=phase,n=len(sub),start=sub.mjd.min(),end=sub.mjd.max(),wd_signed_loss=f,sky_err=sig,z=f/sig,nb_signed_loss=fit(cut(dx,dy),[0,0])[0],sep_nb=np.hypot(dx,dy),fit_e=-center[0],fit_n=center[1],sigma_e=err[0],sigma_n=err[1],distance_from_nb=np.hypot(center[0]-dx,center[1]-dy)))
        fig,ax=plt.subplots(figsize=(3.8,3.6));im=cut(0,0);v=np.nanpercentile(abs(im),96)
        ax.imshow(im,origin='lower',extent=(-sz-.5,sz+.5,-sz-.5,sz+.5),vmin=-v,vmax=v,cmap='coolwarm')
        ax.plot(0,0,'o',mec='green',mfc='none');ax.plot(*center,'k+');ax.set(xlabel='West (arcsec)',ylabel='North (arcsec)',title=f'WDJ{t.name} · {phase} · {len(sub)} ZTF images');fig.tight_layout();fig.savefig(OUT/f'pipeline_{t.name}_{phase}.png',dpi=140);plt.close(fig)
    return rows
if __name__=='__main__':
    pd.DataFrame([v for t in targets for v in run(t)]).to_csv(RECEIPTS/'ztf_difference.csv',index=False)
