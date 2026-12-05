"""Current state, previous fall versus this fall, and within-season slope, all per camera/band."""
from common import targets,RECEIPTS,OUT
from photometry import read, contrast,tdate,cut
import pandas as pd,numpy as np
rng=np.random.default_rng(7955)
def summary():
    t=targets[0];a=read(t)['ATLAS'];rows=[];slopes=[]
    for (camera,band),sub in a.groupby(['camera','band']):
        base=sub[sub.mjd.between(58400,60100)]
        if len(base)<4:continue
        for label,lo,hi in [('Oct25',60940,60980),('fall25',60920,61000),('spring26',61041,61131),('fall26',61286,cut),('Oct26',61314,61345),('Nov26',61345,61375),('last30',cut-30,cut),('last14',cut-14,cut),('last7',cut-7,cut)]:
            now=sub[sub.mjd.between(lo,hi,inclusive='left')]
            v=contrast(now,base)
            if v:rows.append(dict(cam=camera,band=band,period=label,n=len(now),first=tdate(now.mjd.min()),last=tdate(now.mjd.max()),delta_uJy=v[0],se_uJy=v[1]))
        now=sub[sub.mjd.between(61286,cut)]
        if len(now)<5 or np.ptp(now.mjd)<15:continue
        x=now.mjd.values; f=now.val.values; w=np.minimum(now.w.values,3*now.w.median())
        def slope(ix):
            xx=x[ix]-np.average(x[ix],weights=w[ix]);den=np.sum(w[ix]*xx**2)
            return np.sum(w[ix]*xx*f[ix])/den if den>0 else np.nan
        b=slope(np.arange(len(x))); boot=[slope(rng.integers(0,len(x),len(x))) for _ in range(2000)]
        formal=(np.sum(w*(x-np.average(x,weights=w))**2))**-.5
        slopes.append(dict(cam=camera,band=band,n=len(x),first=tdate(x.min()),last=tdate(x.max()),slope_uJy_per_day=b,se=max(np.nanstd(boot),formal)))
    raw=pd.DataFrame(rows);raw.to_csv(RECEIPTS/'current_per_camera.csv',index=False)
    sl=pd.DataFrame(slopes);sl.to_csv(RECEIPTS/'current_slopes.csv',index=False)
    combined=[]
    for (band,phase),d in raw.groupby(['band','period']):
        w=1/d.se_uJy**2;mean=np.average(d.delta_uJy,weights=w);chi=np.sum(w*(d.delta_uJy-mean)**2)
        combined.append(dict(band=band,period=phase,cameras=','.join(d.cam),camera_nights=d.n.sum(),first=d['first'].min(),last=d['last'].max(),delta_uJy=mean,se_uJy=np.sqrt(max(1,chi/max(len(d)-1,1))/w.sum())))
    pd.DataFrame(combined).to_csv(RECEIPTS/'current_combined.csv',index=False)
if __name__=='__main__':summary()
