"""Field-matched time series. Exclude the whole claimed interval from every baseline."""
from common import DATA, RECEIPTS, OUT, targets
import sys, io, duckdb, requests
from pathlib import Path
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import expand_lib as lib
def tap(q):
    r=requests.get(lib.ARI_TAP,params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout=100)
    r.raise_for_status()
    if '<' in r.text[:40]: raise ValueError(r.text[:500])
    return pd.read_csv(io.StringIO(r.text))
def run(t):
    p=RECEIPTS/f'gaia_field_{t.name}.csv'
    dist=f"DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{t.ra},{t.dec}))"
    if not p.exists():
        q=f"SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,ruwe,parallax,parallax_error,pmra,pmdec,{dist} AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t.ra},{t.dec},0.04)) AND (source_id={t.sid} OR (phot_g_mean_mag BETWEEN 18.0 AND 20.0 AND ruwe<1.3))"
        tap(q).sort_values("sep").head(30).to_csv(p,index=False)
    cat=pd.read_csv(p)
    epfile=RECEIPTS/f'gaia_controls_{t.name}.parquet'
    if not epfile.exists():
        ix=lib.load_cdn_index('Photometry/EpochPhotometry',DATA.parent/'epoch_phot_index.txt')
        ids=cat.source_id.tolist()
        urls=sorted({u for sid in ids for u in lib.region_and_urls(ix,sid)[1]})
        con=duckdb.connect();con.execute('LOAD httpfs')
        ep=con.execute('SELECT source_id,transit_id,g_obs_time,g_n_obs,g_flux,g_flux_error,g_mag,bp_mag,rp_mag,transit_proc_flags FROM read_parquet(?) WHERE source_id IN ('+','.join(map(str,ids))+')',[urls]).df()
        ep.to_parquet(epfile,index=False)
    ep=pd.read_parquet(epfile)
    ep=ep[(ep.g_n_obs>=5)&ep.g_mag.notna()&((ep.transit_proc_flags.fillna(0).astype(int)&0xf800)==0)].copy()
    ep['mjd']=ep.g_obs_time+55197
    ep['fov']=(ep.transit_id.values>>15)&3
    ep['event']=ep.mjd.between(*t.window)
    for b in ['g','bp','rp']:
        base=ep[~ep.event].groupby('source_id')[b+'_mag'].median()
        ep['d'+b]=ep[b+'_mag']-ep.source_id.map(base)
    tg=ep[ep.source_id==t.sid].copy().sort_values('mjd')
    ctrl=ep[ep.source_id!=t.sid]
    for i,row in tg.iterrows():
        comp=ctrl[(abs(ctrl.mjd-row.mjd)<0.002)&(ctrl.fov==row.fov)].drop_duplicates('source_id')
        tg.loc[i,'ncomp']=len(comp)
        for b in ['g','bp','rp']:
            tg.loc[i,'ctrl_'+b]=comp['d'+b].median()
            tg.loc[i,'diff_'+b]=row['d'+b]-comp['d'+b].median()
    tg.to_csv(RECEIPTS/f'gaia_{t.name}.csv',index=False)
    print(t.name,'event rows',tg[tg.event][['mjd','dg','ctrl_g','ncomp','diff_g','diff_bp','diff_rp']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for t in targets: run(t)
