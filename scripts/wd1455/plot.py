"""Plot measured epochs without interpolating across gaps."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from datetime import timezone
from astropy.time import Time
from matplotlib.dates import DateFormatter, MonthLocator
from gaia_archive import HERE, ROOT

t=pd.read_csv(HERE/'transits.csv')
t=t[t.clean & t.mjd.between(57235,57638)]
a=pd.read_csv(HERE/'atlas_nights.csv')
a=a[a.night.between(57235,57638)]
d=lambda s:Time(s.to_numpy(),format='mjd').to_datetime(timezone=timezone.utc)
fig,(ax,ctr)=plt.subplots(2,1,sharex=True,figsize=(10,5.9),height_ratios=[3,1],layout='constrained')
for sub in [ax,ctr]:
    sub.axhline(0,color='0.48',lw=.8)
    sub.grid(axis='y',alpha=.18)
for name,sub in [('wd',ax),('neighbor',ctr)]:
    for band,color,symbol in [('c','#176473','o'),('o','#a54a17','s')]:
        r=a[(a.source==name)&(a.band==band)]
        sub.errorbar(d(r.mjd),r.ratio_dm,yerr=r.white_noise_se,fmt=symbol,markersize=4,
                     color=color,alpha=.85,capsize=2,lw=1,label='ATLAS '+band)
ax.errorbar(d(t.mjd),t.dg_mag,yerr=t.err_g,fmt='D',color='#252437',markersize=4,
            capsize=2,lw=1,label='Gaia G')
ax.set_title('WDJ145540.89+175351.74',loc='left',weight='bold')
ax.set_ylabel('Fading from baseline (mag)')
ctr.set_ylabel('Neighbor fading\n(mag)')
ctr.xaxis.set_major_locator(MonthLocator(interval=2))
ctr.xaxis.set_major_formatter(DateFormatter('%b %Y',tz=timezone.utc))
ax.legend(ncol=3,loc='upper left',frameon=False)
fig.savefig(ROOT/'figures'/'wd1455'/'gaia_atlas.png',dpi=160)
