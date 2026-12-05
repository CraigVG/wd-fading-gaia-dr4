"""Differential forced fluxes with no detection threshold on the white dwarf.

Calibrate each frame against reference-season medians of isolated stars. Report
independent nights, control residuals, a brighter-neighbor check and alternate
scene fits. White-noise errors describe repeatability under the fitted PSF.
"""
import numpy as np
import pandas as pd
from gaia_archive import HERE


def calibrate(q, measure):
    # Counts at a common zero point. This preserves even negative forced fluxes.
    scaled=q[measure]*10**(-0.4*(q.zp-22))
    ref=scaled[q.role=='reference'].groupby([q.cat_index,q.band]).median()
    normalized=scaled/q.set_index(['cat_index','band']).index.map(ref).astype(float)
    q['raw_ratio']=normalized
    q[measure+'_ratio']=np.nan
    for _,d in q.groupby('product_id'):
        stars=d[(d.source=='comparison') & (d.flux/d.flux_err>=10) & (d.raw_ratio>0)]
        if len(stars)<4:continue
        for idx,r in d.iterrows():
            scale=stars.loc[stars.cat_index!=r.cat_index,'raw_ratio'].median()
            q.loc[idx,measure+'_ratio']=r.raw_ratio/scale
    col=measure+'_ratio'
    center=q[q.role=='reference'].groupby(['cat_index','band'])[col].median()
    q[col]/=q.set_index(['cat_index','band']).index.map(center).astype(float)


src=pd.read_csv(HERE/'atlas_measurements.csv')
q=src[src.status=='ok'].copy()
for measure in ['flux','bright_fit','ap3','ap5']:
    calibrate(q,measure)
q=q[q.flux_ratio.notna()].copy()
q['fractional_err']=np.abs(q.flux_ratio*q.flux_err/q.flux)
groups=q.groupby(['role','source','cat_index','band','night'])
n=groups.agg(n=('flux_ratio','count'),ratio=('flux_ratio','mean'),bright=('bright_fit_ratio','mean'),
             ap3=('ap3_ratio','mean'),ap5=('ap5_ratio','mean'),mjd=('mjd','mean'),seeing=('fwhm_pix','median'),
             airmass=('airmass','median'),err=('fractional_err',lambda x: np.sqrt((x**2).sum())/len(x)),
             ratio_scatter=('flux_ratio','std')).reset_index()
for c in ['ratio','bright','ap3','ap5']:
    n[c+'_dm']=-2.5*np.log10(n[c].where(n[c]>0))
n['white_noise_se']=1.085736*n.err/n.ratio
n.to_csv(HERE/'atlas_nights.csv',index=False)
print('All products, successful, differential frames for target',src.product_id.nunique(),src[src.status=='ok'].product_id.nunique(),q[q.source=='wd'].product_id.nunique())
wd=n[n.source=='wd'].sort_values('night')
print(wd[['role','band','night','n','ratio_dm','bright_dm','ap3_dm','ap5_dm','white_noise_se','seeing','airmass']].round(4).to_string(index=False))
print('Within reference season, independent-night RMS about the reference')
print(wd[wd.role=='reference'].groupby('band').ratio_dm.apply(lambda s:np.sqrt((s**2).mean())))
print('Median of nightly offsets by source and season')
print(n[n.source!='comparison'].groupby(['role','source','band']).ratio_dm.agg(['count','median']).round(4))
print('Event comparison nightly residual quantiles')
print(n[(n.source=='comparison') & (n.role=='event')].groupby('band').ratio_dm.quantile([.1,.5,.9]).round(4))
print('Peak week vs later baseline')
print(n[(n.source!='comparison') & n.night.isin([57487,57537,57543,57547,57626,57633])][['source','night','ratio_dm','bright_dm']].round(4))
t=pd.read_csv(HERE/'transits.csv')
times=np.sort(np.r_[t.loc[t.event,'mjd'],wd.loc[wd.role=='event','mjd']])
print('Largest gap between observed Gaia transits or ATLAS event nights',np.diff(times).max())
print('Restricted cyan test at similar FWHM (3.5-4.1 pixels) and airmass (<1.10)')
print(wd[(wd.band=='c') & wd.seeing.between(3.5,4.1) & (wd.airmass<1.10)][['role','night','ratio_dm']].round(4))
