"""Measure band depths and reconstruct local scan orientations without the discovery code."""
import numpy as np
import pandas as pd
from gaia_archive import HERE, DATA, SID

ep = pd.read_parquet(HERE/'field_epochs.parquet')
catalog = pd.read_csv(HERE/'field_sources.csv')
coef = pd.read_csv(HERE/'error_coefficients.csv')
ep['mjd'] = ep.g_obs_time+55197.0  # barycentric MJD(TCB), not terrestrial UTC
tid = ep.transit_id.to_numpy(dtype=np.int64)
ep['fov'] = 1 + ((tid >> 15) & 3)
ep['row'] = (tid >> 12) & 7
ep['clock'] = tid >> 17
ep['prefilter'] = ep.phot_ccd_proc_flags.apply(lambda a: np.count_nonzero(a[1:10] & 64))
ep['rejected_mean'] = ep.phot_ccd_proc_flags.apply(lambda a: np.count_nonzero(a[1:10] & 128))
ep['clean'] = (ep.g_n_obs>=5) & ((ep.transit_proc_flags & 0xf800)==0) & (ep.prefilter<=2) & ep.g_flux.gt(0) & ep.g_flux_error.gt(0)
ep['event'] = ep.mjd.between(57380,57560)
target = ep[ep.source_id==SID].copy()
cached = pd.read_parquet(DATA/'gaia_lc'/f'{SID}.parquet').sort_values('transit_id').set_index('transit_id')
fresh = target.sort_values('transit_id').set_index('transit_id')
pd.testing.assert_frame_equal(cached[['g_flux','bp_flux','rp_flux']],fresh[['g_flux','bp_flux','rp_flux']])
print('Identical fresh vs cached fluxes',len(fresh))
base=target[target.clean & ~target.event]
for b in ['g','bp','rp']:
    col=b+'_mag'
    const=2.5/np.log(10)
    target['d'+b]= -2.5*np.log10(target[b+'_flux']/base[b+'_flux'].median())
    # Use catalog magnitude median to reconstruct published report for even sample sizes.
    target['d'+b+'_mag']=target[col]-base[col].median()
    cf=coef[coef.band==b]
    extra=np.interp(target[col],cf.mag,cf.flux_error)
    target['err_'+b]=const*np.hypot(target[b+'_flux_error'],extra)/target[b+'_flux']
    mad=1.4826*np.median(abs(base[col].dropna()-base[col].median()))
    print(b,'baseline, MAD, n',base[col].median(),mad,base[col].count())
    if b=='g':
        rz=target["dg_mag"] / np.hypot(const/target.g_flux_over_error,mad)
        print('Published score recomputed',np.linalg.norm(rz[target.event & target.clean]))
target=target.merge(pd.read_parquet(HERE/'vari_flags.parquet')[['transit_id','bp_used','rp_used','g_ccd_used','g_rfov_ccd_used']],on='transit_id',validate='1:1')
target['num_g_used']=target.g_ccd_used.apply(sum)
target['num_g_reconstructed']=target.g_rfov_ccd_used.apply(sum)
target['visit']=target.mjd.diff().gt(0.5).cumsum()
pool=ep[ep.source_id!=SID].merge(catalog[['source_id','ra','dec','color','arcsec']],on='source_id')
field_base=pool[pool.clean & ~pool.event].groupby('source_id').g_mag.median()
pool['residual']=pool.g_mag-pool.source_id.map(field_base)
target_sky=catalog[catalog.source_id==SID].iloc[0]
groups=[]
for r in target.itertuples():
    same=pool[(abs(pool.mjd-r.mjd)<0.003) & (pool.fov==r.fov)].copy()
    comp=same[same.clean]
    # Linear fit of AF1 acquisition times on east/north offsets, within the same
    # detector row. Across-scan CCD-stagger offsets then cancel. Retain only
    # well-conditioned planes with enough local sources.
    geom=same[same.row==r.row]
    x=(geom.ra-target_sky.ra)*np.cos(np.deg2rad(target_sky.dec))*3600
    y=(geom.dec-target_sky.dec)*3600
    mat=np.column_stack([x,y])
    angle=np.nan
    rms=np.nan
    if len(geom)>=5 and np.linalg.cond(mat)<15:
        diff=geom.clock-r.clock
        vec=np.linalg.lstsq(mat,diff,rcond=None)[0]
        angle=np.degrees(np.arctan2(vec[0],vec[1]))%180
        rms=np.sqrt(np.mean((mat@vec-diff)**2))/np.linalg.norm(vec)
    blue=comp[abs(comp.color-target_sky.color)<=0.35]
    groups.append([len(comp),comp.residual.median(),len(blue),blue.residual.median(),len(geom),angle,rms])
target[['n_control','control_median','n_blue','blue_median','n_angle','pa_mod180','plane_rms_arcsec']]=groups
target['differential_g']=target.dg_mag-target.control_median
cols='transit_id mjd visit event clean fov row g_n_obs transit_acq_flags transit_proc_flags prefilter rejected_mean num_g_used num_g_reconstructed bp_used rp_used dg_mag dbp_mag drp_mag err_g err_bp err_rp n_control control_median n_blue blue_median n_angle pa_mod180 plane_rms_arcsec differential_g'.split()
target[cols].to_csv(HERE/'transits.csv',index=False)
t=target[target.clean].copy()
e=t[t.event]
quiet=t[~t.event]
print('Clean and all',len(t),len(target),'visits',t.visit.nunique(),'event spans/gaps',e.mjd.max()-e.mjd.min(),e.mjd.diff().max(),'mean individual G',e.dg_mag.mean(),'shallow mean',e.iloc[:4].dg_mag.mean())
print('Bracketing clean transits',quiet[quiet.mjd<e.mjd.min()].mjd.max(),quiet[quiet.mjd>e.mjd.max()].mjd.min())
print('Post-event max absolute G, count >0.010, count after',quiet[quiet.mjd>e.mjd.max()].dg_mag.abs().agg(['max','count']).tolist(),sum(quiet.loc[quiet.mjd>e.mjd.max(),'dg_mag'].abs()>.01))
print('Visits')
vis=e.groupby('visit')[['mjd','dg_mag','dbp_mag','drp_mag','differential_g','control_median','pa_mod180']].mean()
print(vis.round(5).to_string(index=False))
print('Peak rows')
peak=e[e.mjd.between(57538,57539)]
print(peak[cols[-15:]].round(4).to_string(index=False))
rng=np.random.default_rng(1455)
basecolor=(quiet.bp_mag-quiet.rp_mag).dropna().to_numpy()
base_color_err=np.std(np.median(rng.choice(basecolor,(10000,len(basecolor))),axis=1))
delta=peak.dbp_mag.mean()-peak.drp_mag.mean()
stat=np.sqrt((peak.err_bp**2+peak.err_rp**2).sum()/len(peak)**2+base_color_err**2)
print('Peak BP-RP, SE conditional on independent passbands/transits, 95% normal CI',delta,stat,(delta-1.96*stat,delta+1.96*stat))
print('Peak FOV groups',peak.groupby('fov').dg_mag.agg(['min','max','mean']).to_string())
print('Control counts, ensemble median range',e.n_control.agg(['min','max']).tolist(),e.control_median.agg(['min','max']).tolist())
print('Color control counts & residual range',e.n_blue.to_list(),e.blue_median.agg(['min','max']).tolist())
for _,v in e.groupby('visit'):
    angle=v.pa_mod180.median()
    ad=abs((quiet.pa_mod180-angle+90)%180-90)
    near=quiet[ad<=5]
    print('Angle match',round(v.mjd.mean(),2),round(angle,1),'within 5 deg',len(near), 'median and range',near.dg_mag.agg(['median','min','max']).round(4).tolist())
print('Event angles finite, maximum spatial fit RMS in arcsec',e.pa_mod180.count(),e.plane_rms_arcsec.max())
print('Strongest five visit mean offsets among usable visits (rank only)')
print(t.groupby('visit').agg(mjd=('mjd','mean'),dg=('differential_g','mean'),n=('mjd','size')).nlargest(5,'dg').round(5).to_string(index=False))
