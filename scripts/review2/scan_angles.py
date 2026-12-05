"""Estimate Gaia scan orientation from the on-board acquisition clock of same-row field transits."""
from common import targets, RECEIPTS
import numpy as np,pandas as pd
output=[]
for t in targets:
    cat=pd.read_csv(RECEIPTS/f'gaia_field_{t.name}.csv')
    ep=pd.read_parquet(RECEIPTS/f'gaia_controls_{t.name}.parquet').merge(cat[['source_id','ra','dec']],on='source_id')
    ep['mjd']=ep.g_obs_time+55197; tid=ep.transit_id.to_numpy('int64');ep['clock']=tid>>17;ep['fov']=(tid>>15)&3;ep['row']=(tid>>12)&7
    q=ep[ep.source_id==t.sid].merge(pd.read_csv(RECEIPTS/f'clean_transits_{t.name}.csv')[['transit_id','event','diff','visit']],on='transit_id')
    q['pa']=np.nan
    for i,r in q.iterrows():
        same=ep[(ep.source_id!=t.sid)&(abs(ep.mjd-r.mjd)<.002)&(ep['row']==r['row'])&(ep.fov==r.fov)].drop_duplicates('source_id')
        A=np.c_[(same.ra-r.ra)*np.cos(np.deg2rad(t.dec))*3600,(same.dec-r.dec)*3600]
        if len(A)>=5 and np.linalg.cond(A)<12:
            y=same.clock-r.clock;vec=np.linalg.lstsq(A,y,rcond=None)[0]
            rms=np.sqrt(np.mean((A@vec-y)**2))/np.linalg.norm(vec)
            if rms<1:q.loc[i,'pa']=np.rad2deg(np.arctan2(*vec))%180
    base=q[~q.event].dropna(subset=['pa'])
    for i,r in q[q.event].iterrows():
        da=abs((base.pa-r.pa+90)%180-90);m=base[da<=5]
        output.append(dict(t=t.name,mjd=r.mjd,visit=r.visit,event_diff=r['diff'],pa=r.pa,n_out=len(m),out_median=m['diff'].median(),out_max=m['diff'].max()))
pd.DataFrame(output).to_csv(RECEIPTS/'angle_controls.csv',index=False)
