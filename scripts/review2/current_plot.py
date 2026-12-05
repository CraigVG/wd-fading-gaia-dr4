from common import RECEIPTS,OUT
from astropy.time import Time
from photometry import contrast
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
d=pd.read_csv(RECEIPTS/'nights_ATLAS_0558.csv')
fig,ax=plt.subplots(figsize=(10,4))
rows=[]
for (band,cam),sub in d.groupby(['band','camera']):
    ref=sub[sub.mjd.between(58400,60100)]
    if len(ref)<4:continue
    a=sub[sub.mjd>Time('2024-09-01').mjd].copy()
    a['month']=pd.to_datetime(Time(a.mjd.values,format='mjd').isot).to_period('M').astype(str)
    for m,k in a.groupby('month'):
        v=contrast(k,ref)
        if v:rows.append(dict(month=m,band=band,cam=cam,delta=v[0],se=v[1]))
for b,z in pd.DataFrame(rows).groupby('band'):
    x=[];y=[];err=[]
    for m,g in z.groupby('month'):
        w=1/g.se**2;mu=np.average(g.delta,weights=w);dis=np.sum(w*(g.delta-mu)**2)
        x.append(pd.Timestamp(m+'-15'));y.append(mu);err.append(np.sqrt(max(1,dis/max(1,len(g)-1))/w.sum()))
    ax.errorbar(x,y,yerr=err,fmt='o',ls='none',ms=4,label={'o':'Orange','c':'Cyan'}[b],color={'o':'#b95318','c':'#007e90'}[b])
ax.axhline(0,color='0.3',ls='--',lw=.8,label='Historical baseline')
ax.set_ylabel('Flux change relative to baseline (µJy)')
ax.set_title('WDJ0558−1449 remained faint into December 2026')
ax.text(.01,.03,'December bin uses data through December 5. Points show camera-combined calendar months.',transform=ax.transAxes,fontsize=8)
ax.legend(ncol=3,loc='upper left',fontsize=9);fig.autofmt_xdate();fig.tight_layout();fig.savefig(OUT/'current_0558.png',dpi=150)
