from common import TARGETS, OUT, sql
import pandas as pd
rows=[]
for name, (_, ra, dec, *_, oid) in TARGETS.items():
    query=f"""SELECT m.exposure, m.filter, m.mjd, m.ccdnum, m.x, m.y, m.ra, m.dec, m.mag_auto, m.magerr_auto,
      m.flags, m.fwhm, e.expnum, e.airmass, e.exptime FROM nsc_dr2.meas m
      JOIN nsc_dr2.exposure e ON e.exposure=m.exposure WHERE m.objectid='{oid}' ORDER BY m.mjd"""
    rows.append(sql(query).assign(target=name))
pd.concat(rows).to_csv(OUT/'exposures.csv',index=False)
