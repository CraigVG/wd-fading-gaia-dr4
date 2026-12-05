from common import targets, RECEIPTS,DATA
import numpy as np,pandas as pd,sys
from gaia import lib
out=[]
for t in targets:
    epochs=pd.read_parquet(DATA/'gaia_lc'/f'{t.sid}.parquet')
    visits=pd.read_csv(RECEIPTS/f'gaia_{t.name}.csv')
    epochs=lib.clean_gaia_epochs(epochs)
    joined=epochs.merge(visits[['transit_id','ctrl_g','ncomp']],on='transit_id',validate='1:1')
    f=lib.fetch_vari_epoch_flags_batch([t.sid])[t.sid]
    if not len(f):raise ValueError('No variability transit flags')
    d=joined[joined.is_clean].merge(f,on=['source_id','transit_id'],how='left')
    d['event']=d.mjd.between(*t.window)
    for b in ['g','bp','rp']:
        used=np.ones(len(d),bool) if b=='g' else d[b+'_used'].fillna(False).astype(bool)
        d['delta_'+b]=d[b+'_mag'].where(used)-d.loc[used & ~d.event,b+'_mag'].median()
    d['diff']=d.delta_g-d.ctrl_g
    d=d.sort_values('mjd');d['visit']=d.mjd.diff().gt(.5).cumsum()
    e=d[d.event]
    out.append(dict(t=t.name,n=len(e),visits=e.visit.nunique(),time1=e.mjd.min(),time2=e.mjd.max(),span=e.mjd.max()-e.mjd.min(),gap=e.mjd.diff().max(),peak=e['diff'].max(),median=e['diff'].median(),ctrl_abs=e.ctrl_g.abs().max(),ncomp_min=e.ncomp.min(),ncomp_max=e.ncomp.max(),bp=e.delta_bp.median(),rp=e.delta_rp.median(),n_bp=e.delta_bp.count(),n_rp=e.delta_rp.count()))
    d[['transit_id','mjd','event','visit','ncomp','ctrl_g','diff','delta_g','delta_bp','delta_rp','g_mag_err','bp_mag_err','rp_mag_err','bp_used','rp_used']].to_csv(RECEIPTS/f'clean_transits_{t.name}.csv',index=False)
pd.DataFrame(out).to_csv(RECEIPTS/'gaia_summary.csv',index=False)
