from common import FIGURES
"""Blind PSF-amplitude map within 25 arcsec; fixed-position fits at every resolved reference peak."""
import numpy as np
import pandas as pd
from scipy.signal import fftconvolve
from scipy import ndimage as nd
import matplotlib.pyplot as plt
from reduce import image,align,empirical,convolve,apert,cen,freefit,stamp,scatter,P,C,X,Y,OUT,TARGETS

def main():
    allrows=[]
    data=pd.read_csv(OUT/'differences.csv',dtype={'target':str})
    jobs=[('0646',623402),('0646',623403),('0646',651242),('0954',812512),('0954',813061),('0954',850868),('1513',634241),('1513',634242)]
    rng=np.random.default_rng(220)
    fig,axs=plt.subplots(2,4,figsize=(13,7),layout='constrained')
    for (n,exp),ax in zip(jobs,axs.flat):
        pair=data[(data.target==n)&(data.exp==exp)]
        if not len(pair):ax.axis('off');continue
        row=pair.iloc[0]
        a,_,_=image(n,row.ref)
        b,_,_=image(n,exp)
        _,b,_,_=align(a,b)
        checks=pd.read_csv(OUT/'comparison_stars.csv',dtype={'target':str})
        use=checks[(checks.exp==exp)&(checks.ref==row.ref)&checks.trained]
        xy=use[['x','y']].to_numpy()
        scale=np.median([apert(b,x,y,8)/apert(a,x,y,8) for x,y in xy])
        pa,pb=empirical(a,xy),empirical(b,xy)
        p=fftconvolve(pa,pb,mode='full')
        diff=convolve(a,pb)-convolve(b,pa)/scale
        # Constant-background projection inside the compact PSF fit support.
        ker=p[10:-10,10:-10].copy()
        ker-=ker.mean()
        amp=fftconvolve(np.nan_to_num(diff),ker[::-1,::-1],mode='same')/(ker**2).sum()
        amp[nd.minimum_filter(np.isfinite(diff).astype('uint8'),size=len(ker))==0]=np.nan
        tx=C+row.refx_west/P
        ty=C+row.refy_north/P
        wx,wy,wdamp,_=freefit(diff,p,tx,ty)
        pc=(len(p)-1)/2
        model=wdamp*nd.map_coordinates(p,[pc+Y-ty-wy,pc+X-tx-wx],order=3)
        cleaned=fftconvolve(np.nan_to_num(diff-model),ker[::-1,::-1],mode='same')/(ker**2).sum()
        cleaned[~np.isfinite(amp)]=np.nan
        disk=np.hypot(X-tx,Y-ty)<25/P
        iy,ix=np.unravel_index(np.nanargmax(np.where(disk,amp,np.nan)),amp.shape)
        dx,dy,_,_=freefit(diff,p,float(ix),float(iy))
        offset=P*np.hypot(ix+dx-tx,iy+dy-ty)
        noise=scatter(amp[disk])
        # All independently detected local maxima in the reference; no Gaia magnitude limit.
        a0=nd.gaussian_filter(np.nan_to_num(a),1.2)
        ys,xs=np.where(disk&(a0==nd.maximum_filter(a0,7))&(a0>3*scatter(a))&(np.hypot(X-tx,Y-ty)>1.3/P))
        nearby=sorted([(P*np.hypot(x-tx,y-ty),x,y) for x,y in zip(xs,ys)])
        wav=apert(a,tx,ty,8)
        direct= -2.5*np.log10(apert(b,tx,ty,8)/scale/wav)
        id0=int(round(ty)),int(round(tx))
        field=pd.read_csv(OUT/'field_peaks.csv',dtype={'target':str})
        positions=[('target',0.,id0[1],id0[0])]+[('DECam',s,x,y) for s,x,y in nearby]
        ra0,de0=TARGETS[n][1:3]
        for star in field[(field.target==n)&(field.sep>1.3)].itertuples():
            x=int(round(C-(star.ra-ra0)*3600*np.cos(np.deg2rad(de0))/P))
            y=int(round(C+(star.dec-de0)*3600/P))
            positions.append((star.survey,star.sep,x,y))
        for source,sep,x,y in positions:
            nb_amp=amp[y,x]
            allrows.append(dict(target=n,exp=exp,ref=row.ref,band=row.band,source=source,sep=sep,west=(x-tx)*P,north=(y-ty)*P,
                residual_after_WD_subtraction_over_WD=cleaned[y,x]/amp[id0],amplitude=nb_amp,amplitude_over_wd=nb_amp/amp[id0],ref_small_ap_over_wd=apert(a,x,y,4)/apert(a,tx,ty,4),map_sigma=noise,amp_snr=nb_amp/noise,aperture_direct=direct,brightest_fade_sep=offset,
                brightest_west=(ix+dx-tx)*P,brightest_north=(iy+dy-ty)*P))
        # Mark both the target and the strongest fading position without constraining the search to the target.
        v=stamp(amp,tx,ty,96)/noise
        ax.imshow(v,origin='lower',cmap='RdBu_r',vmin=-8,vmax=8,extent=[-96*P,96*P,-96*P,96*P])
        ax.plot(0,0,'+',color='gold',ms=14)
        ax.plot((ix+dx-tx)*P,(iy+dy-ty)*P,'o',ms=8,mfc='none',mec='black')
        ax.set_title(f'WDJ{n} · {row.band} · {int(row.mjd)}')
        ax.set_xlabel('West (arcsec)')
        ax.set_ylabel('North (arcsec)')
    fig.savefig(FIGURES/'localization.png',dpi=160)
    pd.DataFrame(allrows).to_csv(OUT/'localization.csv',index=False)
if __name__=='__main__':main()
