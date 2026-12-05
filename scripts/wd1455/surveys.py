"""Independent single-exposure archive checks at the DR4 position."""
import gzip
import io
import json
import numpy as np
import pandas as pd
import requests
from astropy.io import ascii, fits
from gaia_archive import HERE, DATA, SID, RA, DEC


def get(url, params=None, **kwargs):
    r = requests.get(url,params=params,timeout=50,**kwargs)
    r.raise_for_status()
    return r.content


def sql(query):
    return pd.read_csv(io.BytesIO(get('https://datalab.noirlab.edu/query/query',
        {'sql':query,'ofmt':'csv','async':'False'},headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'})))


def summarize(name, ts):
    print(name, 'n',len(ts),'range', [ts.min(),ts.max()] if len(ts) else None,
          'in window',sum((ts >= 57387.5) & (ts <= 57545.1)))


def main():
    nsc=sql(f"SELECT id,ra,dec FROM nsc_dr2.object WHERE q3c_radial_query(ra,dec,{RA},{DEC},0.001)")
    assert len(nsc)==1
    ns=sql("SELECT objectid,mjd,exposure,filter,ra,dec,mag_auto,magerr_auto,flags,fwhm FROM nsc_dr2.meas WHERE objectid='%s' ORDER BY mjd" % nsc.id.iloc[0])
    ns.to_csv(HERE/'nsc_dr2.csv',index=False)
    summarize('NSC DR2',ns.mjd)
    url='https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr9/south/forced-brick/223/forced-2239p180.fits.gz'
    with fits.open(io.BytesIO(gzip.decompress(get(url)))) as h:
        a=h[2].data
        near=np.hypot((a['ra']-RA)*np.cos(np.deg2rad(DEC)),a['dec']-DEC)<2/3600
        cols='release brickid objid ra dec mjd expnum camera filter flux flux_ivar dqmask fracflux'.split()
        f=pd.DataFrame({key:a[key][near].tolist() for key in cols}).sort_values('mjd')
    f.to_csv(HERE/'legacysurvey_dr9.csv',index=False)
    summarize('Legacy Surveys forced',f.mjd)
    neowise=get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',
                {'catalog':'neowiser_p1bs_psd','spatial':'cone','objstr':f'{RA} {DEC}','radius':3,'radunits':'arcsec','outfmt':1,
                 'selcols':'ra,dec,mjd,w1mpro,w1sigmpro,w1snr,w2mpro,w2sigmpro,w2snr,ph_qual,cc_flags'})
    ir=ascii.read(neowise.decode(),format='ipac').to_pandas().sort_values('mjd')
    ir.to_csv(HERE/'neowise.csv',index=False)
    summarize('NEOWISE',ir.mjd)
    for name,file,col in [('PS1','wd1455_ps1_det.csv','obsTime'),('PTF','wd1455_ptf.csv','obsmjd')]:
        summarize(name,pd.read_csv(DATA/file)[col])
    z=[]
    for oid,o in json.loads((DATA/'ztf_lc'/f'{SID}.json').read_text()).items():
        f=pd.DataFrame(o['lc'])
        if 'catflags' in f: f=f[f.catflags==0].copy()
        if len(f)<15:continue
        f['dm']=f.mag-f.mag.median()
        f['oid']=oid
        z.append(f)
    z=pd.concat(z);z['bin']=np.floor(z.mjd/30)
    med=z.groupby(['oid','bin']).dm.agg(['size','median'])
    print('ZTF N, bounds, largest gap, 30-day bin median range for >=5 points',len(z),z.mjd.min(),z.mjd.max(),
          np.diff(np.sort(z.mjd)).max(),med.loc[med['size']>=5,'median'].agg(['min','max']).tolist())
    for t in [58864.46,59051.174,59187.55138,59189.555,59443.24580]:
        print('ZTF extrema',t,z.loc[(z.mjd-t).abs()<0.02,'dm'].agg(['count','min','max']).tolist())
    with fits.open(DATA/'wd1455_tess_s51_lc.fits') as h:
        print('TESS timing, aperture crowding',h[1].header.get('TIMEDEL'),h[1].header.get('CROWDSAP'),h[1].header.get('FLFRCSAP'))


if __name__=='__main__':
    main()
