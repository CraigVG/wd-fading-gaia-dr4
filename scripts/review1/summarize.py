from common import FIGURES
"""Create report tables and light curves from transit-, exposure- and pixel-level outputs."""
import json
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from astropy.time import Time
from common import OUT,TARGETS,sql
d=pd.read_csv(OUT/'differences.csv',dtype={'target':str})
rows=[]
fig,axes=plt.subplots(3,1,figsize=(10.2,8.5),layout='constrained')
for (n,(_,ra,dec,_,_,lo,hi,_)),ax in zip(TARGETS.items(),axes):
    t=pd.read_csv(OUT/f'gaia_{n}.csv')
    ev=t[t.event]
    baseline=t[~t.event]
    rows.append(dict(target=n,n_all=len(t),n_window=len(ev),visits=ev.visit.nunique(),span=ev.mjd.max()-ev.mjd.min(),
        start=Time(ev.mjd.min(),format='mjd').isot[:10],end=Time(ev.mjd.max(),format='mjd').isot[:10],
        peak=ev.dg.max(),median=ev.dg.median(),min_g=ev.dg.min(),med_bp=ev.dbp.median(),med_rp=ev.drp.median(),
        min_comp=ev.comp.min(),max_comp=ev.comp.max(),min_ncomp=ev.ncmp.min(),max_ncomp=ev.ncmp.max(),
        angles=ev.angle_match_n.gt(0).sum(),max_match_quiet=ev.angle_match_dg.max(),
        pre=baseline[baseline.mjd<lo].mjd.max(),post=baseline[baseline.mjd>hi].mjd.min(),
        legacy_sources_in_43arcsec=int(sql(f'SELECT count(*) AS n FROM ls_dr10.tractor WHERE q3c_radial_query(ra,dec,{ra},{dec},0.012)').n.iloc[0])))
    ax.errorbar(t.mjd,t.dg,yerr=t.err_g,fmt='.',color='#27272a',label='Gaia G',capsize=0)
    ax.plot(t.mjd,t.comp,'.',color='#a5a4a1',label='Gaia field median')
    obs=d[d.target==n].drop_duplicates('exp')
    colors={'g':'#35845d','r':'#c64b36','i':'#715aa2','z':'#b97818','Y':'#87745c'}
    for band,g in obs.groupby('band'):
        ax.errorbar(g.mjd,g.dm,yerr=g.err,fmt='s',ms=4,capsize=2,color=colors[band],label='DECam '+band)
    ax.axvspan(lo,hi,alpha=.08,color='black')
    ax.axhline(0,color='gray',lw=.6)
    ax.set_xlim(lo-115,hi+130)
    ax.invert_yaxis()
    ax.set_ylabel('Δ magnitude')
    ax.set_title('WDJ'+n,loc='left')
    ax.legend(ncol=4,fontsize=8,loc='best')
axes[-1].set_xlabel('Modified Julian date')
fig.savefig(FIGURES/'lightcurves.png',dpi=160)
pd.DataFrame(rows).to_csv(OUT/'gaia_summary.csv',index=False)
