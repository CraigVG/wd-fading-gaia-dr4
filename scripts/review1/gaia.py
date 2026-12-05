"""ESA epoch photometry and local same-FoV controls. Position angles follow pilot review/measure.py."""
import duckdb
import numpy as np
import pandas as pd
from common import TARGETS, OUT, DATA
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wd1455'))
import gaia_archive as archive

def get_urls(product,index,ids):
    urls=set()
    for sid in ids:
        archive.SID=int(sid)
        urls.update(archive.urls(product,index))
    return sorted(urls)

def measure(name,config,db):
    sid,ra,dec,pmra,pmdec,lo,hi,oid=config
    fac=np.cos(np.deg2rad(dec))
    path=OUT/f'field_{name}.parquet'
    catpath=OUT/f'stars_{name}.csv'
    if not path.exists():
        cat=db.execute(f"""select source_id, ra, dec, phot_g_mean_mag as g, bp_rp as color,
        3600*sqrt(((ra-{ra})*{fac})^2+(dec-({dec}))^2) as sep from read_parquet(?)
        where abs(ra-{ra})<0.3/{fac} and abs(dec-({dec}))<0.3 and phot_g_mean_mag between 16.5 and 20.5
        order by sep limit 180""",[get_urls('GaiaSource','gaia_source_index.txt',[sid])]).df()
        cat.to_csv(catpath,index=False)
        ids=','.join(map(str,cat.source_id))
        ep=db.execute(f"""select source_id, transit_id, g_obs_time, g_n_obs, g_flux,g_flux_error,bp_flux,bp_flux_error,
        rp_flux,rp_flux_error,g_mag,bp_mag,rp_mag,transit_proc_flags,phot_ccd_proc_flags from read_parquet(?)
        where source_id in ({ids})""",[get_urls('Photometry/EpochPhotometry','epoch_phot_index.txt',cat.source_id)]).df()
        ep.to_parquet(path,index=False)
    ep=pd.read_parquet(path).merge(pd.read_csv(catpath),on='source_id')
    cached=pd.read_parquet(DATA/'expand'/'gaia_lc'/f'{sid}.parquet')
    cols=['transit_id','g_flux','bp_flux','rp_flux']
    fresh=ep[ep.source_id==sid]
    pd.testing.assert_frame_equal(fresh[cols].sort_values(cols[0]).reset_index(drop=True),
        cached[cols].sort_values(cols[0]).reset_index(drop=True))
    ep=ep[(ep.g_n_obs>=5)&((ep.transit_proc_flags&0xf800)==0)&(ep.g_flux>0)&
          (ep.phot_ccd_proc_flags.apply(lambda a:sum((a[1:10]&64)>0))<=2)].copy()
    ep['mjd']=ep.g_obs_time+55197
    tid=ep.transit_id.to_numpy('int64')
    ep['fov']=1+((tid>>15)&3)
    ep['row']=(tid>>12)&7
    ep['clock']=tid>>17
    ep['event']=ep.mjd.between(lo,hi+1,inclusive='left')
    coef=pd.read_csv(DATA/'expand'/'error_coefficients.csv')
    for b in ('g','bp','rp'):
        base=ep[~ep.event].groupby('source_id')[b+'_flux'].median()
        ep['d'+b]=-2.5*np.log10(ep[b+'_flux'].where(ep[b+'_flux']>0)/ep.source_id.map(base))
        c=coef[coef.band==b]
        ep['err_'+b]=1.085736*np.hypot(ep[b+'_flux_error'],np.interp(ep[b+'_mag'],c.mag,c.flux_error))/ep[b+'_flux']
    t=ep[ep.source_id==sid].sort_values('mjd').copy()
    t['visit']=t.mjd.diff().gt(.5).cumsum()
    ctrl=ep[ep.source_id!=sid]
    for k,r in t.iterrows():
        c=ctrl[(abs(ctrl.mjd-r.mjd)<.003)&(ctrl.fov==r.fov)].drop_duplicates('source_id')
        d=c[(abs(c.g-r.g)<1)&(abs(c.color-r.color)<.6)]
        t.loc[k,['ncmp','comp','ncolor','comp_color']]=[len(c),c.dg.median(),len(d),d.dg.median()]
        geom=c[c.row==r.row]
        xy=np.column_stack(((geom.ra-ra)*fac*3600,(geom.dec-dec)*3600))
        if len(geom)>=5 and np.linalg.cond(xy)<15:
            dc=geom.clock-r.clock
            v=np.linalg.lstsq(xy,dc,rcond=None)[0]
            rms=np.std(xy@v-dc)/np.linalg.norm(v)
            t.loc[k,['angle','rms_arcsec']]=[np.degrees(np.arctan2(*v))%180,rms]
    quiet=t[~t.event]
    for k,r in t[t.event].iterrows():
        near=quiet[(abs((quiet.angle-r.angle+90)%180-90)<5)&(quiet.fov==r.fov)]
        t.loc[k,['angle_match_n','angle_match_dg']]=[len(near),near.dg.median()]
    t.drop(columns=['phot_ccd_proc_flags']).to_csv(OUT/f'gaia_{name}.csv',index=False)
    print(name,t[t.event][['mjd','dg','dbp','drp','comp','angle','angle_match_n','angle_match_dg']].round(3).to_string(index=False),flush=True)

if __name__=='__main__':
    db=duckdb.connect()
    db.execute('LOAD httpfs')
    for name,config in TARGETS.items():
        measure(name,config,db)
